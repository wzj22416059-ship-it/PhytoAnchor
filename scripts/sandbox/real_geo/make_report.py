#!/usr/bin/env python
"""T07a step 3 -- assemble REPORT_T07a_REAL_GEO.md from audit + meta + LOSO csvs."""
import json
from pathlib import Path
import pandas as pd

OUT = Path("tasks/inbox/T07a_real_geo_expr")

def md_table(df, cols=None, floatfmt=3):
    df = df.copy()
    if cols: df = df[[c for c in cols if c in df.columns]]
    for c in df.columns:
        if df[c].dtype.kind == "f": df[c] = df[c].round(floatfmt)
    return df.to_markdown(index=False)

def main():
    audit = pd.read_csv(OUT / "geo_suppl_audit.csv")
    meta = json.loads((OUT / "build_meta.json").read_text()) if (OUT / "build_meta.json").exists() else {}
    ok = audit[audit["status"] == "ok"]
    lines = ["# T07a 真实番茄 GEO 公开表达矩阵跨研究 LOSO 基准", "",
             "> 执行：claude-sandbox（云端 Python 沙箱，非 pc-deepseek 本机）", 
             "> 数据：NCBI GEO suppl 真实表达表；方法：`scripts/sandbox/norm_bench`（T06 已验收代码，未改动）", "",
             "## 1. 覆盖审计", "",
             f"- 扫描 GSE：**{len(audit)}**（task2+task4 清单并集）",
             f"- 有可用基因级表达表且 ≥3 个清单样本匹配：**{len(ok)}**", "",
             "状态分布：", "",
             audit["status"].value_counts().rename_axis("status").reset_index(name="n").to_markdown(index=False), "",
             "### 可用研究明细", "",
             md_table(ok, ["gse","file","unit","itag_guess","n_genes_total","n_gsm_matched","matched_task2","matched_task4"]), ""]
    comp = OUT / "real_cohort_composition.csv"
    if comp.exists():
        lines += ["## 2. 队列构成与量纲统一", "", md_table(pd.read_csv(comp)), ""]
    for task in ("task2", "task4"):
        f = OUT / f"real_{task}_loso.csv"
        lines += [f"## 3.{'12'[ 'task2task4'.index(task)//5 ]} {task} 真实 LOSO 结果", ""]
        if not f.exists():
            lines += [f"（{task}：{meta.get(task, {}).get('status', '未运行')}）", ""]
            continue
        m = meta.get(task, {})
        lines += [f"队列：{m.get('n_samples')} 样本 × {m.get('n_genes')} 基因，"
                  f"{m.get('n_studies')} 研究，标签 {m.get('labels')}", ""]
        df = pd.read_csv(f)
        piv = df.pivot_table(index=["group","method"], columns="classifier",
                             values=["f1_inflated_mean","f1_loso_mean"], aggfunc="first")
        lines += ["### inflated vs LOSO Macro-F1（3 分类器）", "",
                  md_table(df, ["method","group","classifier","status","f1_inflated_mean","f1_loso_mean","f1_drop","single_sample_invariant"]), ""]
    (OUT / "REPORT_T07a_REAL_GEO.md").write_text("\n".join(lines), encoding="utf-8")
    print("report written")

if __name__ == "__main__":
    main()
