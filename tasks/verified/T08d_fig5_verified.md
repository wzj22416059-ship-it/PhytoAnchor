# T08d 验收单：Fig 5 真实番茄跨研究 RNA-SNP 证据图（VERIFIED）

- **Target-Agent**: `pc-zcode`（commit `339d4d9`, `f22efbb`）
- **验收结论**：**PASS / VERIFIED**
- **核验要点**：
  - 产出 300-DPI [fig5_real_tomato_rna_snp_proof.png](file:///d:/Gemini%20Workspace/phytoanchor/tasks/inbox/T08_figures/fig5_real_tomato_rna_snp_proof.png)（Panel A R0→R2+QC 救援阶梯；Panel B 14×14 按品种分组 IBS 热图）。
  - 运行时直接由 `t09b_r2_ibs_distance.csv` 重算统计，并成功纠出三处细微精确值（同品种跨研究 12 对中位数 `0.00077` → `38×` 分离；`scipy` 双侧 MW `p = 1.23e-6`；Ailsa Craig 范围 `0.0003–0.0018`）。
  - **2026-12-16 审计补注**：正文引用本图显著性时须同步报告研究级置换单侧 `p = 0.01905 (12/630)`，且不得将配对 `AUROC = 0.9398` 写作 1-NN 品种准确率（可评 12 样本中 `8/12`）。
