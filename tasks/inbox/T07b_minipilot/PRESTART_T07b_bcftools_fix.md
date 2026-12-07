# T07b 启动前准备：`bcftools -mv` 漏 0/0 的修复落地

- **Task ID**: `T07_pc_real_tomato_fasttrack` / Part 2 `T07b`
- **执行机**: `pc-20240723nbsk`
- **日期**: 2026-12-07
- **状态**: **PRE-START（已消除接口缺陷，尚未跑真实 FASTQ）**
- **依据**: `tasks/verified/T06_norm_v2_and_snp_verified.md` §2

---

## 1. 为什么没有直接开跑 T07b

T07b 要拉 12 个样本的原始 FASTQ（6–10 GB）并在 WSL2 里装 `fasterq-dump`/`seqtk`/
`fastp`/`salmon`/`minimap2`/`bcftools`。**没有启动的三条理由**：

1. **链路不可控**：本次 T07a 抓取期间到 NCBI 出现过零吞吐（34 MB 用 24 s 后降到
   0 KB/s，最差时 DNS `getaddrinfo` 失败）。12 个样本按乐观 2 MB/s 也要 1 小时。
2. **P0 缺陷尚未落地**：`scripts/cloud/01_run_sample_worker.sh` 仍用
   `bcftools call -mv`。在修复前跑 SNP 部分，**产出的会是错的数**。
   T05 红队规范要求对云端脚本只读、只提补丁，所以我不能直接改它。
3. **标签问题未解**：T07a 暴露的 23 样本 / 单类别研究问题依旧，
   12 个样本跑完也难有跨研究可比对。

**结论：先把接口修对，再跑数据。** 在错误的接口上跑真实数据，跑得越快错得越远。

---

## 2. 已落地的修复（两件）

### 2.1 `scripts/sandbox/rna_snp/two_pass_genotype.sh` —— 队列级两遍分型

```
Pass 1  每个样本 mpileup | call -mv         → 发现变异位点
        ↓
        merge + 仅保留双等位 SNP + AC>=2    → cohort_sites.tsv（队列候选位点）
        ↓
Pass 2  每个样本 mpileup -R cohort_sites.tsv | call -m  （关键：不加 -v）
        → 每个样本在每个候选位点都输出显式 0/0、0/1 或 1/1，附带真实 AD/DP
```

**为什么不是简单地去掉 `-v`**：直接 `call -m` 会在**每个样本的全部覆盖位点**上出记录，
体积爆炸（全基因组 × 12 样本）。先用 pass 1 把候选位点压到几千个，
pass 2 只在 `-R` 指定的位点上重分型——**多一次 mpileup（几分钟），不是重比对**。

脚本末尾自带验证段：对比 `pass2/*.vcf.gz` 的 `hom_ref` 计数。
修复前 pass1 的 `hom_ref` 恒为 0；修复后应约为"候选位点数 − 该样本变异数"。

### 2.2 `vcf_fingerprint.py` —— 检测到 `-mv` 特征就拒绝运行

只修 shell 不够：如果上游仍然给出 `-mv` 的输出，Python 侧会**静默**把诊断位点当缺失，
然后被覆盖率过滤掉，最后给出一个"看起来正常"的错误结论。

因此在 `build_matrices()` 加了守卫：

```python
if require_hom_ref and hom_ref_frac < 0.05:
    raise ValueError("... this is the `bcftools call -mv` signature ...")
```

判据来自真实数据的统计：正常队列里 **50–70% 的基因型调用是 `0/0`**。
若 `0/0` 占比趋近 0，唯一合理解释就是被 `-v` 过滤了。

- 合成队列实测 `hom_ref_fraction = 0.6416` → 正常通过；
- 人为删掉所有 `0/0` 记录后 → `0/512 (0.0%)` → **报错并指向修复方案**；
- 可用 `--allow-no-homref` 显式绕过（仅当你确实预期没有纯合参考位点）。

新增 3 项测试（`TestHomRefGuard`），全套 **65 passed / 11 skipped**。

---

## 3. 给 T05 云端脚本的精确补丁建议

**对象**：`scripts/cloud/01_run_sample_worker.sh`（我不改它，只提补丁）

### 3.1 现状（问题所在）

```sh
bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP -Ou "$cds_bam" \
  | bcftools call -mv -Oz -o "${GSM}_coding_snps.vcf.gz"
```

`-mv` 同时限制"变异位点"和"变异样本"，**纯合参考位点不输出**。

### 3.2 建议改法（两阶段，可跨样本复用）

```sh
# ---- 阶段 A：单样本可变位点（可在 worker 内完成，保持无状态）
bcftools mpileup -f "$REF" -a FORMAT/AD,FORMAT/DP,FORMAT/SP -q 20 -Q 20 -Ou "$cds_bam" \
  | bcftools call -mv -Oz -o "${GSM}_varsites.vcf.gz"

# ---- 阶段 B：批次汇总后，对所有样本在联合位点集上重分型
#      （这一步需要看到整个批次的位点集，因此必须在 driver 里做，不能在单个 worker 里做）
bcftools merge -m none -Ou batch/*_varsites.vcf.gz \
  | bcftools view -v snps -m2 -M2 -Oz -o batch/cohort_sites.vcf.gz
bcftools query -f '%CHROM\t%POS\n' batch/cohort_sites.vcf.gz > batch/cohort_sites.tsv

for bam in batch/*.cds.bam; do
  gsm=$(basename "$bam" .cds.bam)
  bcftools mpileup -f "$REF" -R batch/cohort_sites.tsv \
      -a FORMAT/AD,FORMAT/DP,FORMAT/SP -q 20 -Q 20 -Ou "$bam" \
    | bcftools call -m -Oz -o "batch/${gsm}_coding_snps.vcf.gz"    # 注意：没有 -v
done
```

### 3.3 对 T05 架构的影响（需要总控确认）

- 现在的 worker 是**无状态单样本**的。两遍分型要求 worker 之间共享批次位点集，
  **这与当前 `01_run_sample_worker.sh` 的单样本设计冲突**。
- 两个可选架构：
  - **A（改动小）**：worker 仍只产出 `_varsites.vcf.gz`，由 driver
    （`02_run_pilot_batch.sh`）在批次完成后跑阶段 B。代价：多一次 mpileup。
  - **B（改动大）**：worker 之间通过 S3/EFS 共享一个"已见位点集"再重跑。
    不推荐——引入同步复杂度。
- **建议 A**。多一次 mpileup 在 CDS BED（几千位点）上只需几分钟，
  相比 272 样本的比对时间可以忽略。

---

## 4. 启动 T07b 还缺什么

| 前置 | 状态 |
|---|---|
| P0 修复（两遍分型） | ✅ 本文件的 `two_pass_genotype.sh` |
| Python 侧防误用守卫 | ✅ 已实现 + 3 项测试 |
| T05 云端脚本应用补丁 | ❌ **待总控决定并派单** |
| 12 个样本的 FASTQ（6–10 GB） | ❌ 网络不稳，未下载 |
| WSL2 工具链（samtools/bcftools/minimap2/salmon/fastp/seqtk） | ⏳ 未验证安装 |
| 参考（ITAG4.0 CDS/cDNA + 叶绿体） | ⏳ 未下载 |

---

## 5. 复现

```bash
# 两遍分型（需要 BAM + 参考；当前无数据，仅作接口就绪）
bash scripts/sandbox/rna_snp/two_pass_genotype.sh \
     /path/to/bams ITAG4.0_cds.fasta 8 /path/to/out

# Python 守卫的单元测试
pytest tests/test_rna_snp.py -k HomRefGuard -v
```
