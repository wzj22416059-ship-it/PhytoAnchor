# T03 Part B 深度代码审计与验收单（VERIFIED）

- **验收方**：Laptop Orchestrator (`laptop-4g54j6lm`)
- **提交方**：DeepSeek Harness (`pc-20240723nbsk`, commit `810b1d3`)
- **验收时间**：2026-12-07
- **验收结论**：**PASS / VERIFIED（附 3 条进入真实番茄数据前的 v2 工程打磨项）**

---

## 1. 逐行代码审计与核心核验结果

已逐文件审阅 `scripts/sandbox/norm_bench/`（`methods_a.py`、`methods_b.py`、`evaluate.py`、`simulate.py`）、`tests/test_no_leakage.py`、`tasks/inbox/T03_norm_sandbox/REPORT_NORM_SANDBOX.md`、`benchmark_sim_summary.csv` 与 `benchmark_sim_meta.json`：

1. **零泄露机制扎实可靠**：
   - `_run_loso` 与 `_run_inflated` 每折均重新实例化 normalizer，严格只在 `X[tr]` 上调用 `fit()`；
   - `tests/test_no_leakage.py`（33 passed / 9 skipped）不仅验证了 A 组单样本不变性（误差精确 `0.0`）与 `fit` 签名/调用隔离，还主动加入了**反向恶意对照**（`BatchCentred` 必须被抓住）和 LOSO 留出研究隔离断言，测试可信度高。
2. **数字与局限陈述完全诚实一致**：
   - `REPORT_NORM_SANDBOX.md` 所有指标与 `benchmark_sim_summary.csv`、`benchmark_sim_meta.json` 逐位一致；
   - 明确标注 `upc_approx` 为近似实现、8 折 LOSO 方差较大（`sd ≈ 0.30`）不可据单一种子做强排序、合成数据不可替代真实番茄矩阵。
3. **关键方法学结论合入主账本**：
   - 在 `Cramér's V = 0.8174` + 零样本重叠 + 10% 协议偏移下，同研究随机切分（`inflated`）全员 `0.98–0.99` 毫无区分度；切到跨研究 LOSO 后 **A 组（0.72–0.79）远胜 `fsqn (0.239)` / `combat_addon (0.242)`（暴跌 0.74）**。
   - 正式固化评审口径：**后续一切方法评估均以 LOSO 为准，`fsqn` 与 `combat_addon` 列为永久负对照，主线仅保留 A 组零泄露单样本方法**。

---

## 2. 深度代码审计发现的 3 条 v2 打磨项（接真实番茄 TPM 前必改，不阻塞本次 Part B 验收）

1. **[高优先级] `TSPRank` 零值并列偏倚（`methods_a.py` L80）**：
   - 当前用 `np.argsort(X[i], kind="stable")` 赋秩。合成数据全部为连续正值无并列，但**真实番茄 RNA-seq 有 30%–50% 基因为精确 `0.0` TPM**，`argsort` 会按基因列索引顺序给全零基因人为赋予单调递增秩（`0.0 → 0.4`），引入虚假特征！
   - **v2 修正**：改用 `scipy.stats.rankdata(row, method="average")` 使并列零值共享一致平均秩。
2. **[高优先级] `ComBatAddon` / `RUVgSEG` 在线性 TPM 尺度运行（`methods_b.py` L154–234）**：
   - 当前 A 组 `RawLog2TPM`/`UPCApprox` 做了 `log2(TPM+1)`，而 B 组 `ComBatAddon`（均值/方差）和 `RUVgSEG`（SVD 线性投影）直接跑在重尾线性 TPM 上，导致极少数超高表达基因主导 SVD 与均值方差，拉低了 `RUVgSEG`（0.433）且放大了 `max_abs_diff`（`~7,700`）。
   - **v2 修正**：在真实番茄评测前，统一让 `ComBatAddon`、`RUVgSEG`（以及 `QNTarget`/`TDM`/`FSQN`）在 `log2(TPM+1)` 尺度拟合，确保 B 组对照在审稿人眼里 100% 公平无懈可击。
3. **[低优先级] `evaluate.py` L160 探测方式微调**：
   - `evaluate_method()` 开头用全量 `cohort.X` 调了一次 `proto.fit()` 来探测 `MethodUnavailable`（随后丢弃 `proto`，不泄露至 CV）。v2 可改为在首个 train 子集上探测，形式上更干净。
