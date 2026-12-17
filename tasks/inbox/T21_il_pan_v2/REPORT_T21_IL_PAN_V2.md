# T21 · IL Pan v2：三层同源归组、原生 counts、均匀抽稀与 two-pass 基因型匹配参考

- **Task ID**: `T21_il_pan_v2_homolog_tiers_and_unification`
- **执行机**: `pc-deepseek`
- **执行日期**: 2026-12-17
- **状态**: 四项升级全部完成；`tests/test_il_pan.py` **30 passed**（原有 21 项全部保留，新增 9 项 T21 测试）；整套 `pytest` **273 passed / 11 skipped**；`preflight_selfaudit.py --report` **0 problems**。
- **输入性质**: 零大文件下载、零硬编码；全部 T21 测试使用合成双亲玩具数据。仓库当前没有真实 IL12-2 12 库的数据文件，因此未重跑真实 IL12-2；从接口到输出均已在合成数据上端到端验证。

---

## 0. 先给结论

1. **三层同源归组已完成**：`build_dual_parent_pantranscriptome.py` 新增可选参数 `--homolog-links <tsv>`（`la_id\tm82_id\tident\tcov`）。严格 1:1 RBH 仍是 `ORTHO_1TO1`；通过 homolog-link 关联的基因与对应 M82 基因共享同一个 `orthogroup_id`，在 index map 中为 `is_pav=0`、`allele_resolvable=0`、`tier=HOMOLOG_LINKED`；无链接的未配对基因为 `TRUE_PAV`。输出 map 同时新增 `homology_tier` 列，显式记录 `ORTHO_1TO1 / HOMOLOG_LINKED / TRUE_PAV` 三级。
2. **非 1:1 同源 reads 不再分流到孤立 PAV**：一个 M82 基因可挂多个 LA0716 同源拷贝；定量时统一按 `orthogroup_id` 把所有拷贝求和。合成夹具中 1 个 M82 + 2 个 LA0716 同源拷贝合并为同一 OG，3 个转录本全部为 `HOMOLOG_LINKED`；三个样本中该 OG 的 counts/TPM 均大于 0，且不再产生独立 PAV 行。该 OG 的 ratios 行 `segment_callable=0`，不进入 AA/AB/BB 断点调用。
3. **原生 counts 已导出**：`parse_il_pan_quant.py` 复用合成 TPM 时的同一份 `reads[orthogroup]`，原生写出 `il_unified_gene_counts.tsv`、`il_unified_gene_counts_sly_indexed.tsv`（有 Solyc 桥时）与 `il_unified_gene_counts_m82_indexed.tsv`，与 TPM 共享行顺序、样本列和基因归组。M82-only 索引中，无 M82 基因的 LA-only true PAV 使用其 orthogroup id 作为确定性 fallback。
4. **抽稀已原生支持**：`run_il_pan_salmon.sh` 新增 `--subsample-reads <N>`（默认 0 = 全深度；`N > 0` 为每个样本保留 N 条 read / read pair）。优先 `seqtk sample -s<seed>`；找不到 seqtk 时回退 Python **Algorithm R 水塘抽样**，双端 R1/R2 共用同一组被选记录索引，保持配对同步；绝不使用 `head`。支持可选 `--subsample-seed`（默认 42），以及 `SEQTK_BIN` 覆盖（设为空可强制 Python fallback，便于测试）。
5. **two-pass 已原生支持**：`--two-pass` 先以双亲泛转录组做 Pass 1 并调用 AA/AB/BB 单倍型区间；随后为每个样本裁剪基因型匹配参考：AA 区间只留 M82，BB 区间只留 LA0716（含 true PAV），AB 区间保留双亲，无区间/未定区域保留双亲。每个样本用裁剪后的 reference 重新建索引并做 Salmon 定量；Pass 2 的 counts 与 TPM 写入 `two_pass/il_unified_gene_counts.tsv`、`two_pass/il_unified_gene_tpm.tsv` 及索引化版本。
6. **向后兼容**：原有 `tests/test_il_pan.py` 的 21 项测试全部保持通过；方法/函数新增参数都追加为 keyword-only-like 的尾参数（或保持关键字调用），没有破坏既有 positional 调用路径。

---

## 1. 三层同源归组（build）

### 1.1 输入与规则

- 新参数：`--homolog-links <tsv>`，默认不启用（v1 行为完全保持）。
- 文件列：`la_id`、`m82_id`（`ident`、`cov` 若有则保留在输入表中，当前不做阈值过滤；同源显著性由上游生成该表时决定）。
- 规则：
  1. `--ortho` 中通过 `--tiers` 且双方 fasta/长度通过的记录仍为严格 1:1 pair，原 1:1 检查继续生效，pair 的 OG 编号与旧版一致（按 M82 坐标排序的 `OG00001...`）。
  2. `--homolog-links` 中一条 LA→M82 链接把 LA 归入该 M82 的 OG；同一个 M82 可以接收多个 LA0716 同源拷贝（多拷贝/旁系同源）。一个 LA 同时链接多个 M82 会因 OG 不唯一而报 `BuildError`；链接与已有 1:1 pair 冲突（把某个已结对的 LA 改链到另一 M82）也会报错。
  3. 重复链接与重复的严格 1:1 pair 会被幂等忽略，并计入 summary 的冗余计数。
  4. `link-only` 组从严格 pair 的 OG 编号之后继续编号；严格 pair 的 IDs 不因新增同源组而改变。
  5. true PAV 的定义：既不在有效 1:1 pair 中、也不在任何 homolog link 中的 usable 基因保留 `is_pav=1`；`--skip-missing`/`--drop-short` 下转成 PAV 的旧行为继续保持（原有测试覆盖）。
- 链接组继承对应 M82 的坐标（M82-only 的 `--ortho` 坐标行也可提供坐标；没有坐标时为空）。坐标只用于 map 记录；`allele_resolvable=0` 保证不会进入断点。

### 1.2 index map 字段

在原有列之后新增 `homology_tier`：

- 严格 1:1 pair 的转录本：`homology_tier=ORTHO_1TO1`，`tier` 保留原有的 `HIGH`/`MEDIUM` 来源 tier；`allele_resolvable` 按旧规则（两条 CDS 不同且无重复序列时为 1）；`is_pav=0`。
- homolog-linked 转录本：`tier=HOMOLOG_LINKED`、`homology_tier=HOMOLOG_LINKED`、`is_pav=0`、`allele_resolvable=0`。
- true PAV：`is_pav=1`、`tier` 为空、`homology_tier=TRUE_PAV`。
- 混合组（一个严格 1:1 的 M82 又接收额外 LA 同源拷贝）在 `homology_tier=HOMOLOG_LINKED` 的组内；额外 LA 行明确为 `HOMOLOG_LINKED`，同时该 OG 的所有行 `allele_resolvable=0`，因此整个组不进入断点。

### 1.3 合成夹具验证

`tests/test_il_pan.py::test_homolog_links_three_tier_grouping` 与 `test_homolog_linked_reads_are_summed_and_do_not_contaminate_breakpoints` 使用：

- 原有玩具数据：2 条染色体 × 18 对 1:1 ortholog + 每亲本每染色体 2 个 PAV 基因；
- 额外一条 M82-only 坐标行给 `M82PAV_chr01_0`，再把 `LAPAV_chr01_0` 与 `LAPAV_chr01_1` 两个 LA0716 基因都链接到它；
- 结果：strict 1:1 pair 仍为 36；1 个 homolog-linked 组（1 个 M82 + 2 个 LA0716 转录本）；true PAV 从每亲本 4 个降为 M82 3 个、LA0716 2 个；同组 3 个转录本均为 `is_pav=0`、`allele_resolvable=0`、`tier=HOMOLOG_LINKED`。
- 定量检查：该 OG 在 M82/IL/LA0716 三个样本中的 counts 都等于三个转录本 NumReads 的精确和且大于 0；ratio 行 `segment_callable=0`；IL 样本的 callable gene 数不因该同源组增加（仍因一个 identical allele 与一个低 reads 基因各少 1，为 34）；没有任何 segment 的 `first_gene`/`last_gene` 指向该同源组。

---

## 2. 原生 counts 导出（parse_il_pan_quant.py）

### 2.1 新增文件

- `il_unified_gene_counts.tsv`：`orthogroup_id`、`sly_id` + 每个样本；与 `il_unified_gene_tpm.tsv` 完全相同的行顺序、sly 桥和样本列，只是值为 `sum(salmon NumReads)`。
- `il_unified_gene_counts_sly_indexed.tsv`：存在 Solyc 桥时写出，`gene_id` + 样本；同一 Solyc 基因对应的多个 orthogroup counts 求和（与 TPM 的 Sly 索引规则完全一致）。
- `il_unified_gene_counts_m82_indexed.tsv`：`m82_gene_id` + 样本；一行一个 orthogroup，M82 侧 gene id 作为键；对没有 M82 基因的 LA-only true PAV，使用 `orthogroup_id` 作为 fallback，使所有 TPM 行都有对应 counts 行。

counts 与 TPM 都来自同一轮 `quantify_sample()` 累积的 `reads[orthogroup]`/`tpm[orthogroup]`，并非重新读 `quant.sf` 的第二次计算；因此逐行逐样本严格同源。

### 2.2 多拷贝与比例表

- `_pan_index()` 的每个非 PAV orthogroup 现在保存 **每条亲本的转录本列表**，允许同源组有两个及以上 LA0716（或 M82）拷贝。
- `quantify_sample()` 对每个 OG 累加所有拷贝的 TPM/reads；分母为 M82 全部拷贝 reads + LA0716 全部拷贝 reads。
- `HOMOLOG_LINKED`/多拷贝组的 `segment_callable` 一律为 0；它们可以保留在 `il_allelic_ratio_by_gene.tsv` 中供透明审计（`m82_gene_id`/`la_gene_id` 用 `;` 连接多拷贝 ID），但不会进入 AA/AB/BB 分析。严格 1:1 且 `allele_resolvable=0` 的 identical-allele 行继续保持旧的 `segment_callable=0` 行为。
- summary 新增 `n_homolog_groups`、`homology_tier_counts`；`n_ortholog_pairs` 在 T21 语境下表示严格 `ORTHO_1TO1` 组数（没有 homolog links 时与原值完全相同）。

### 2.3 验证

- `test_native_unified_gene_counts_and_indexed_views`：逐样本逐 OG 核对 base counts = 所有转录本 NumReads 之和；Sly-indexed counts = 共享同一 Sly id 的 base counts 之和；M82-indexed 对 strict pair 的键和值正确，并验证 LA-only true PAV fallback 行存在。
- `test_counts_exports_without_a_sly_bridge`：无 Sly 桥时 base counts 与 M82-indexed counts 仍写出，Sly-indexed files 不写出，`sly_bridge.sly_indexed_matrix_written=False`。

---

## 3. 均匀随机抽稀（run_il_pan_salmon.sh + parse utility）

### 3.1 行为

- `--subsample-reads <N>`，默认 `0` = 不抽稀，直接使用原始 reads。
- `N > 0` 时：
  - 若找到 `seqtk`（或设置 `SEQTK_BIN` 为可执行路径），对每条 read file 调用 `seqtk sample -s<seed> <input> <N>`；R1/R2 使用同一个 seed 与同一个 N，保留 mate 对齐；
  - 无 seqtk（或 `SEQTK_BIN=""`）时，`parse_il_pan_quant.py subsample` 使用**Algorithm R 水塘抽样**，按 4 行 FASTQ record 读取；双端文件逐 record 同步，同一个 reservoir 选择完整 record。输出按原文件 record 顺序排列，绝不截取前 N 条；
  - 采样文件放在 `<out-dir>/subsample/N<N>_s<seed>/`，同一 N/seed 可复用；`--force` 会重新采样；
  - 支持 gzip 输入（根据 `.gz` 或 gzip magic 判断），输出写入采样目录。
- `--subsample-seed` 默认 42；`SEQTK_BIN` 可覆盖 seqtk 路径。

### 3.2 验证

- `test_algorithm_r_subsampling_is_uniform_and_pair_synced`：20 条 toy reads 保留 5 条；`reservoir_sample_indices` 与流式 `subsample_fastq_files` 选择索引完全一致；R1/R2 输出 header 同步；同 seed 重跑字节一致；不同 seed 选择不同；300 个 seed 下每个输入索引都能被抽到（宽均匀性下界/上界检查）。
- `test_runner_subsample_reads_falls_back_to_algorithm_r_and_keeps_pairs_synced`：`SEQTK_BIN=""` 强制 Python fallback，12 条双端 reads 抽 5 条、8 条单端 reads 抽 5 条；R1/R2 的 5 条 header 完全一致；两步 salmon quant 调用都指向 `subsample/N5_s42/` 路径。
- `test_runner_subsample_prefers_seqtk_and_passes_the_configured_seed`：fake seqtk 记录命令，验证优先调用 seqtk，命令为 `sample -s77 <input> 3`，R1/R2 各一次，且 seed/reads 参数正确传递。

---

## 4. two-pass 基因型匹配参考（run_il_pan_salmon.sh）

### 4.1 流程

- `--two-pass` 开启后：
  1. **Pass 1**：以双亲泛转录组运行全部样本（用原始或抽稀后 reads），照常写 `samplesheet.quant.csv`、unified TPM/counts 与 ratios/segments；
  2. 对每个样本调用 `parse_il_pan_quant.py two-pass-crop`：
     - 读取该样本在 `il_segments.tsv` 中的 AA/AB/BB 区间；
     - 对每个转录本（用其 M82 区间与 segment 求最大重叠）决定所属 state：
       * AA 只保留 M82；
       * BB 只保留 LA0716；
       * AB 保留双亲；
       * 无 M82 坐标的 true LA0716-only PAV 始终保留（对应“BB 含真 PAV”的语义）；无坐标的 M82 PAV 也保留；有坐标的 M82 PAV 按 AA/AB/BB 同一规则处理；
     - 写出裁剪 FASTA 与裁剪 map：`two_pass/refs/<sample>.fa`、`two_pass/refs/<sample>.map.tsv`；
  3. 每个样本用裁剪后的 reference 建立自己的 salmon index（`two_pass/index/<sample>`），并用同一批 reads 做 **Pass 2** quant（`two_pass/quant/<sample>`）；`--force` 会重做；
  4. Pass 2 parser 使用完整 index map，并加 `--allow-missing-transcripts`，使被裁剪掉的等位基因以 0 计，写出 `two_pass/` 下的 `il_unified_gene_tpm.tsv`、`il_unified_gene_counts.tsv`、Sly/M82 indexed counts 等。缺失的转录本不会触发 unknown 检查错误。
- `--allow-missing-transcripts` 也只在显式指定时生效，默认仍要求 quant.sf 与 map 完全一致，保持 v1 严格性。

### 4.2 验证

- `test_two_pass_transcript_cropping_logic`：手工构造 chr01 AA、chr04 BB、chr01 AB 三个 toy segment；验证 AA 只选 M82、BB 只选 LA0716、AB 双选；true LA0716 PAV 保留；另一个样本的 segment 不影响本样本；FASTA 与裁剪 map 的 header 与 selector 完全一致。
- `test_runner_two_pass_writes_two_pass_counts_and_tpm`：用 stub salmon 端到端运行 `--two-pass`；验证 `two_pass/il_unified_gene_counts.tsv`、`il_unified_gene_tpm.tsv`、`il_unified_gene_counts_m82_indexed.tsv` 以及 per-sample reference FASTA/map 均写出；日志证明两次 index、两次 quant（Pass 1 + Pass 2）都被执行。

---

## 5. 测试、回归与合规

- `tests/test_il_pan.py`：**30 passed**（原有 21 项 + 新增 9 项）。
- 整套 `pytest`：**273 passed / 11 skipped**（Windows 需将 Git Bash 置于 PATH 前部，避免既有 shell 测试路径问题）：
  ```powershell
  $env:Path = "C:\Users\Administrator\AppData\Local\Programs\Git\bin;" + $env:Path
  python -m pytest -q
  ```
- T21 定向:
  ```powershell
  python -m pytest -q tests/test_il_pan.py
  ```
- `preflight_selfaudit.py --report tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md`：**0 problems**。
- 未修改 `PROJECT_STATE.md`、`README.md`、`data/canonical/`、`deliverables/`；只改动 `scripts/sandbox/il_pan/` 下三个脚本与 `tests/test_il_pan.py`，并新增本报告目录。

---

## 6. 交付文件与用法

- `scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py`（`--homolog-links`、`homology_tier` 与 summary 三层计数）
- `scripts/sandbox/il_pan/parse_il_pan_quant.py`（多拷贝/同源组求和、counts 三视图、Algorithm R、`two-pass-crop` / `subsample` 子命令、`--allow-missing-transcripts`）
- `scripts/sandbox/il_pan/run_il_pan_salmon.sh`（`--subsample-reads`、`--subsample-seed`、`--two-pass`）
- `tests/test_il_pan.py`（保留全部 21 项原测试 + 9 项 T21 测试）
- `tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md`

示例：

```bash
python scripts/sandbox/il_pan/build_dual_parent_pantranscriptome.py \
  --m82-cds M82_T2T.cds.fa --la-cds LA0716_T2T.cds.fa \
  --ortho orthologs.tsv --homolog-links homolog_links.tsv \
  --sly-map m82_to_solyc.tsv --out-dir pan

bash scripts/sandbox/il_pan/run_il_pan_salmon.sh \
  --samplesheet samplesheet.csv \
  --pantranscriptome pan/m82_la0716_pantranscriptome.fa \
  --map pan/pantranscriptome_index_map.tsv --out-dir il_pan_out \
  --subsample-reads 2000000 --two-pass
```
