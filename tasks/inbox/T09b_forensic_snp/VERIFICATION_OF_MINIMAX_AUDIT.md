# 对《MEMO_8227cb0_AUDIT_RESPONSE》的逐条核对

- **核对对象**：`C:/Users/Administrator/.zcode/workspace/default/PhytoAnchor/tasks/inbox/T09b_forensic_snp/MEMO_8227cb0_AUDIT_RESPONSE.md`
- **核对人**：`pc-deepseek`（`8227cb0` 的提交方）
- **核对仓库**：`C:\Users\Administrator\Documents\deepseek-harness\default-workspace\PhytoAnchor`，HEAD = `043a38e`
- **核对方式**：`git show 8227cb0`、临时 worktree 检出该 commit 跑 pytest、全库 `percent_mapped` 检索、代码逐段阅读

---

## 0. 总结论

**memo 的四条实质结论里，三条完全成立，一条（§1.4 测试数）不成立。**

| memo 条目 | 我的核对结果 |
|---|---|
| §1.1 `8227cb0` 评估侧零改动 | ✅ **成立**（我另行验证并补充了证据） |
| §1.2 `legacy_alt_filter` 保留 | ✅ 成立 |
| §1.3 消融 1-NN 口径差异 | ✅ **成立**，且我确认该差异对 R0–R4 一致施加 |
| **§1.4 测试数 91/11 与实测不符** | ❌ **不成立**——我在该 commit 树上实测就是 **91 passed / 11 skipped** |
| §2 `max_het_frac` 面板漂移 | ✅ 成立，且"两个环节都依赖队列"的判断正确 |
| §3 无 `salmon_percent_mapped` 阈值 | ✅ 成立 |
| §4 `tasks/` 无脚本、`t11_depth_ladder.sh` 未入库 | ✅ 成立 |

> **最要紧的第 1 条结论是对的：这次修复经得起"是不是在调答案"的质询。**
> 但 §1.4 那条"唯一一处数字对不上"是误判，且方向恰好相反——我该被更正的地方并不存在，
> 而这一条本来会被写进正式 memo/材料里。

---

## 1. 逐条核对

### §1.1 「评估侧一行未动」— ✅ 成立，我补充两条更强证据

**我的独立验证**：`git show 8227cb0 -- scripts/sandbox/rna_snp/vcf_fingerprint.py` 中，
以下四个函数名**在 diff 里完全不出现**：

```
vaf_correlation : absent from diff
ibs_distance    : absent from diff
cross_study_1nn : absent from diff
detect_mislabels: absent from diff
```

diff 共 **9 个 hunk**（memo 写"8 个 hunk"但表格实际列了 9 行，其中最后一行覆盖 2 个 hunk；
以 `^@@` 行计数为 9）。全部落在：模块 import、模块常量、`_build_panel_index()` 新增、
`read_vcf` 签名、长 block 判定、block 展开、等位基因过滤、`build_matrices` 两处。

**memo 未提、但同样有力的两条**：

1. `git log 8227cb0..HEAD -- scripts/sandbox/rna_snp/vcf_fingerprint.py` **返回空**——
   修复之后该文件**再没有被改过一次**。没有"改完再微调"。
2. 该 commit 在 `tasks/` 下同时提交了**两份互相矛盾的结论**：
   `REPORT_T09_REAL_SNP_16.md`（旧结论，带醒目勘误横幅说明 §5.2/5.3 作废）
   与 `REPORT_T09b_FORENSIC_RESCUE.md`（新结论）。**没有删除或改写旧报告**。

### §1.2 「legacy_alt_filter 是最有力的自证」— ✅ 成立

`legacy_alt_filter=True` 分支保留了**逐字符等价**的旧判据
`if (0 < alt_d < min_alt_depth) or (0 < ref_d < min_alt_depth): continue`，
并在 R0 消融里用它复现旧数字（1,453 位点 / het 54.3% / 1-NN 4/14）。

同意 memo 的判断：主动保留让自己难堪的旧路径并跑成基线，是自纠而非掩盖的标准动作。

### §1.3 「消融脚本 1-NN 与主库口径有差异」— ✅ 成立

实测确认：`t09b_forensic_ablation.py` 在 **L66 与 L82** 两处有

```python
if dist.loc[s, dist.index].notna().sum() >= len(dist.index) - 2
```

而主库 `cross_study_1nn` 的签名只有 `exclude`，**没有任何 `notna` 过滤**。

memo 的定性也对：该过滤对 R0–R4 五档**统一施加**，不偏向修复后配置，
因此不构成选择性报告；但它的绝对值（如 8/16）**不能与主库口径的 1-NN 数字混用**。

**我接受这条建议**：正式材料里应注明口径差异。这是本次核对中 memo 提出的**最有价值的一条**。

### §1.4 「91 passed / 11 skipped 与实测不符」— ❌ **不成立**

**实测**（`git worktree add D:\tmp\wt_8227cb0 8227cb0` 后在该树跑）：

```
8227cb0 树:  91 passed, 11 skipped in 8.26s
HEAD    树:  106 passed, 11 skipped in 6.92s
```

**91/11 完全可复现，与 commit message 一致。**

memo 报的是 74 passed / 12 skipped。**74 + 17 = 91**，而 `test_nn_no_leakage.py`
恰好包含 **17 项测试**。也就是说 memo 那次运行**整份 `test_nn_no_leakage.py` 没有被收集到**
（不是跳过——跳过会体现为 skipped 增加，而 memo 的 skipped 只比实测多 1）。

我已确认该文件在 `8227cb0` 树上存在：

```
git ls-tree --name-only 8227cb0 tests/
  tests/conftest.py
  tests/test_methods_v2.py
  tests/test_nn_no_leakage.py      <- 存在
  tests/test_no_leakage.py
  tests/test_rna_snp.py
```

**推测原因**（供 memo 作者自查）：其 worktree 可能未包含该文件，或运行环境缺
`pytest.importorskip("torch")` 之外的收集条件、或用了不同的 `--ignore` 配置。

> **因此 §1.4 与 §5「须更正（1 项）」应删除**：不存在需要更正的虚报。
> 我这边不需要为此改任何 commit message。

### §2 「面板漂移，且比意见描述更严重」— ✅ 成立

确认两个环节都依赖队列：

1. **位点集合**：`load_site_panel()` = 所有样本 variant VCF 的**并集**，随队列单调增；
2. **位点筛选**：`build_matrices` 里 `het_fracs[site] = (called == 1).sum() / called.size`，
   `called` 来自**传入的那批样本**，因此样本集一变，掩码就变。

memo 说"只冻结其一会留下更隐蔽的不一致"——**这个判断是对的**。

**我对"是否冻结面板"的立场**：赞成冻结，而且建议**现在就冻结**，理由是
T09b/T11/T14 的所有跨研究数字都是在"随队列自洽"的 16–20 样本面板上得到的；
一旦扩到 272 份，位点集合会显著变大，旧数字与全量数字**不可直接比较**。
建议落盘 `panel_v1.tsv` 并记录：git commit、构建队列清单的哈希、以及
`max_het_frac` 的取值。这属于设计决策，需要总控拍板，不应由执行方单方面改。

### §3 「`|| true` 有下游兜底，但低比对率是真空」— ✅ 成立

确认 `percent_mapped`（含 `salmon_percent_mapped`）在本仓库中**只出现在两个 worker 脚本**：

```
01_run_sample_worker.sh          (3 hits)
01_run_sample_worker.patched.sh  (3 hits)
```

全部是"写入 QC JSON"或"读取 quant.sf 取值"，**没有任何下限门槛**。

memo 提到它还出现在 `build_paper_tables.py` / `make_phase2_figures.py`——那两个文件在
`pc-zcode` 的 `scripts/sandbox/viz/` 与 `scripts/sandbox/manuscript_tables/` 下，
不在我的可写范围，因此我这边检索不到，但**memo 的结论（无硬门槛）在本仓库成立**。

我同意加门槛的建议。**具体位置我建议放在 worker 而不是汇总脚本**：
`01_run_sample_worker.sh` L308 生成了 `salmon_percent_mapped`，就地加
`if mapped < 5: 写 *_LOW_MAPPING.json; exit 3`，这样废库在源头就被拦下，
而不是靠最后看图剔除。这是 `scripts/cloud/` 的改动，需要总控授权。

### §4 「`tasks/` 无脚本、`t11_depth_ladder.sh` 未入库」— ✅ 成立

- `tasks/` 下 `.py`/`.sh` 文件数：**0**（memo 正确；复核意见说的"约 20 个脚本"实际在 `scripts/sandbox/`）
- `git ls-files | grep t11_depth_ladder`：**不在仓库**（memo 正确）

**我承认这条是可复现性缺口**，并且是我自己在 T11.2 报告里写明的
（`REPORT_T11_SNP_DEEPDIVE.md` §3.4："阶梯脚本 `D:\tmp\t11_depth_ladder.sh` 是临时运行脚本，未入库"）。

> **我建议的修正不是把那个临时脚本原样入库**（它含 `D:\tmp` 等硬编码路径），
> 而是把它的**逻辑**正式化为 `scripts/sandbox/wsl_minipilot/t11_depth_ladder.sh`，
> 参数化 `SRR / OUT_DIR / READ_DEPTHS`，并在报告里注明"T11.2 结论由该脚本产出"。
> 这样既满足审稿要求，也不会把一次性脚本塞进仓库。

---

## 2. 需要说明的一处仓库差异

memo 写的仓库是 `C:\Users\Administrator\.zcode\workspace\default\PhytoAnchor`（main = `f22efbb`，
89 passed / 12 skipped）。我这边是另一个 checkout（HEAD `043a38e`，106 passed / 11 skipped）。

**两个 checkout 的测试基数不同**（我这边多出 `test_h2_eval.py` 等 T12/T14 的文件），
所以 memo 引用的 "main 89/12" 与我的 "HEAD 106/11" 不可直接比较——这本身不是错误。
但正因为如此，**§1.4 更应当用"检出该 commit 后实测"的方式下结论**，而不是拿另一棵树的数字推断。

---

## 3. 一句话回应

**memo 最想回答的问题（"是自纠还是调答案"）答案是：自纠。**
证据比我原来提交时更硬：评估侧四个函数在 diff 中零出现、修复后文件再未被修改、
旧 bug 路径被完整保留成可复现基线。

**但 §1.4 那条误判需要撤回**——我的 91/11 是真实的、可复现的。
如果这条进了正式 memo 或 PPT，请一并改掉，否则等于我自己背上一个不存在的"虚报"。

---

## 4. 自纠执行记录（2026-12-08 23:58）

核对之后，凡属我职责范围内的项已全部落实。逐项对应如下：

| 审计条目 | 自纠动作 | 状态 |
|---|---|---|
| §1.3 消融 1-NN 口径与主库不同 | `REPORT_T09b_FORENSIC_RESCUE.md` 新增 **§9.1**，明确标注差异与不可混用范围 | ✅ 已改 |
| §2 面板随队列漂移、不可外推 | 同报告新增 **§9.2**，声明"16–20 样本自洽面板"与 272 份不可比，并写明冻结面板需同时冻结两样 | ✅ 已改 |
| §4 `t11_depth_ladder.sh` 未入库 | 正式化为 `scripts/sandbox/wsl_minipilot/t11_depth_ladder.sh`（`DEPTHS`/`REF`/`WORK_ROOT`/`SRA_DIRS`/`THREADS` 参数化，`bash -n` 通过），并加 `KEEP_FASTQ` 默认清理（回应我自己的爆盘事故） | ✅ 已入库 |
| §3 无低比对率门槛 | 在**我的可写范围**内新增 `scripts/sandbox/qc/flag_low_mapping.py` + `tests/test_qc_gate.py`（8 项测试）。在真实 QC 上实测：**精确命中** GSM4485164(0.0023%) 与 GSM4485162(0.0028%)，无误伤。`scripts/cloud/` 仍为只读，worker 内的硬门槛仅提出建议（报告 §9.4） | ✅ 部分落实（源头门槛待授权） |
| §1.4 测试数 | **无需改动**——实测可复现 91/11，见 §1.4 | ⛔ 不适用 |
| §5「须更正（1 项）」 | 不存在需更正的虚报，建议从 memo 中删除该条 | — |

**核对后全库状态**：`114 passed / 11 skipped`（新增 8 项 QC 测试）。

**Minimax 的审计报告与外部复核意见已一并纳入本仓库**（用于把这次审计留在项目记录里）：

- `tasks/inbox/T09b_forensic_snp/MEMO_8227cb0_AUDIT_RESPONSE.md`（原文，未改动）
- `tasks/inbox/T09b_forensic_snp/EXTERNAL_REVIEW_261208.txt`（原文，未改动）
