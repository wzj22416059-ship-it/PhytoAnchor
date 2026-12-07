# `scripts/sandbox/pxn_verify/` — PXN 可复现验证

T03 Part A 的可复现脚本。复现 PXN 论文 Simulation I（Table 2），并补充零配对对照。
报告见 `tasks/inbox/T03_pxn_verification/REPORT_PXN.md`。

## 产出

`run_pxn_verify.R` 运行后会**自动重写** `tasks/inbox/T03_pxn_verification/summary.json`
（用 `jsonlite::write_json`，非手工编辑），并在 stdout 打印与论文的逐项对照。

## 环境

| 组件 | 版本 |
|---|---|
| R | 4.6.2 |
| Bioconductor | 3.24 |
| PXN | 0.1.0 @ `66f1a4d` |
| Rfast | 2.1.5.2 |
| limma | 4.0.0 |

Windows 下 `sva` 等需编译的包要装 **Rtools 4.5**（R ≥ 4.5 统一用 4.5）；
`Rfast` / `limma` / `PXN` 本身在 R 4.6 + Bioc 3.24 上有二进制或纯 R，**不强制**要 Rtools。

## 安装

```powershell
install.packages("Rfast")
BiocManager::install("limma")

git clone https://github.com/zhiningsui/PXN
cd PXN
git checkout 66f1a4dc1960f87b6bf93e9d66e281c47c9cf4a2
R CMD INSTALL .
```

## 运行

```powershell
# 在 PhytoAnchor 仓库根目录
Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R

# 或指定输出位置
Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R --out D:\tmp\summary.json
```

预计耗时 **约 18 秒**（16 核；CV 占 13 秒）。

## 脚本结构

| 段 | 内容 |
|---|---|
| E1 | AB 集 5 折 CV 选潜维数 `L`（网格 0:8） |
| E2 | 按最优 `L` 重拟合，A→B 留出 8 样本预测 |
| E3 | BCD 集 B→C / B→D |
| E4 | `ModIntegrate` 桥接 AB+BCD+EF → grand model，A→B / B→C ／零样本 A→C |
| N1 | `K=1` 单平台：检查是否拒绝退化拟合（**不拒绝**，`b1` 不可识别） |
| N2 | 打乱 B 块列：模拟"配错了" |
| N3 | A/B 取不相交样本块且 `X=NULL`：模拟"完全不相交" |

## 两个必须知道的限制

1. **模拟数据同构性**：`sim_expres` 是作者按 PXN 自身模型生成的。此处的高分只证明**实现正确**，
   不证明真实跨平台数据上优于其他方法。真实数据评测不在本脚本范围。
2. **论文 "No pairing" 基线未随包发布**。论文 Table 2 的 `0.2589` 无法直接调用；
   本脚本的 N1/N2/N3 是**更严苛**的操作性对照，**不宣称**复现该具体数值。

## 不提交的东西

- PXN 源码克隆（按 commit 复现即可）
- 任何 >20 MB 中间矩阵（见 `GIT_SYNC_SOP.md` §4）
