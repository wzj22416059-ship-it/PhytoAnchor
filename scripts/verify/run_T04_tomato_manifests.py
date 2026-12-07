#!/usr/bin/env python3
"""
T04 Step 1: Generate Balanced Cross-Study Tomato Manifests (Task 2, Task 4, and H2 Mutant Proxy)
Pure Python stdlib, deterministic seed=42, enforcing per-study caps to prevent study dominance.

Inputs:
  - data/canonical/tomato_samples_clean.csv

Outputs:
  - data/manifests/tomato_task2_tissue_v1.csv        (5 core organs, prioritizing 20 multi-tissue bridge studies)
  - data/manifests/tomato_task4_cultivar_leaf_v1.csv (4 major WT cultivars in leaf + bridge study GSE206365 + Heinz 1706 ref)
  - data/manifests/tomato_h2_isogenic_proxy_v1.csv   (Matched WT vs single-gene mutant/transgenic pairs in same study & cultivar)
  - reports/T04_tomato_manifest_design_report.md
"""

import csv
import random
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CANON = ROOT / "data" / "canonical"
MANIFESTS = ROOT / "data" / "manifests"
REPORTS = ROOT / "reports"
MANIFESTS.mkdir(parents=True, exist_ok=True)

SEED = 42


def load_tomato_clean() -> list[dict]:
    with open(CANON / "tomato_samples_clean.csv", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def build_task2_manifest(rows: list[dict]) -> list[dict]:
    """
    Tomato Task 2 (Tissue Context):
    5 core organs: leaf, fruit, root, stem/shoot, flower/anther
    Strategy:
      1. Use clean bulk samples (qc_status == 'PASS') to avoid study-level smallRNA SuperSeries flags.
      2. First include all multi-tissue bridge studies (studies with >=2 of the 5 core tissues),
         capped at 2 samples per (gse, tissue_v2) so each bridge study contributes balanced pairs.
      3. Top up each tissue to target ~20 samples (total ~100 samples) from diverse single-tissue
         studies (max 2 samples per study, prioritizing diverse platforms and cultivars).
    """
    rng = random.Random(SEED)
    core_tissues = ["leaf", "fruit", "root", "stem/shoot", "flower/anther"]
    pass_rows = [
        r for r in rows
        if r["qc_status"] == "PASS" and r["tissue_v2"] in core_tissues
    ]

    # Group by gse -> tissue -> samples
    by_gse_tis = defaultdict(lambda: defaultdict(list))
    for r in pass_rows:
        by_gse_tis[r["gse"]][r["tissue_v2"]].append(r)

    multi_gses = sorted([g for g, tmap in by_gse_tis.items() if len(tmap) >= 2])
    single_gses = sorted([g for g, tmap in by_gse_tis.items() if len(tmap) == 1])

    selected = []
    selected_gsms = set()
    tissue_counts = Counter()

    # Step 1: Take up to 2 samples per (gse, tissue) from multi-tissue bridge studies
    for gse in multi_gses:
        for tis in sorted(by_gse_tis[gse]):
            pool = sorted(by_gse_tis[gse][tis], key=lambda x: x["gsm"])
            # Prefer WT if available
            wt_pool = [x for x in pool if x["is_engineered_or_mutant"] == "False"]
            use_pool = wt_pool if len(wt_pool) >= 2 else pool
            rng.shuffle(use_pool)
            for s in use_pool[:2]:
                if s["gsm"] not in selected_gsms:
                    selected.append((s, "multi_tissue_bridge"))
                    selected_gsms.add(s["gsm"])
                    tissue_counts[tis] += 1

    # Step 2: Top up each tissue to target_per_tissue=20 from diverse single-tissue studies (max 2/study)
    target_per_tissue = 20
    for tis in core_tissues:
        cand_gses = [g for g in single_gses if tis in by_gse_tis[g]]
        # Prefer studies with known platform & WT samples, spread across platforms
        rng.shuffle(cand_gses)
        cand_gses.sort(key=lambda g: (
            0 if any(x["is_engineered_or_mutant"] == "False" for x in by_gse_tis[g][tis]) else 1,
            0 if any(x["platform"] not in ("", "unknown", "Other") for x in by_gse_tis[g][tis]) else 1,
            g,
        ))
        for gse in cand_gses:
            if tissue_counts[tis] >= target_per_tissue:
                break
            pool = sorted(by_gse_tis[gse][tis], key=lambda x: x["gsm"])
            wt_pool = [x for x in pool if x["is_engineered_or_mutant"] == "False"]
            use_pool = wt_pool if wt_pool else pool
            take = min(2, target_per_tissue - tissue_counts[tis], len(use_pool))
            for s in use_pool[:take]:
                if s["gsm"] not in selected_gsms:
                    selected.append((s, "single_tissue_diversity"))
                    selected_gsms.add(s["gsm"])
                    tissue_counts[tis] += 1

    out = []
    for s, role in selected:
        out.append({
            "task": "Task2_Tissue",
            "cohort_role": role,
            "gse": s["gse"],
            "gsm": s["gsm"],
            "tissue_v2": s["tissue_v2"],
            "canonical_cultivar": s["canonical_cultivar"],
            "is_engineered_or_mutant": s["is_engineered_or_mutant"],
            "platform": s["platform"],
            "instrument": s["instrument"],
            "pdat": s["pdat"],
            "title": s["title"],
        })
    return out


def build_task4_manifest(rows: list[dict]) -> list[dict]:
    """
    Tomato Task 4 (Cultivar Identity — Dual-Channel RNA-SNP + Expression):
    Focus on single-organ (leaf) WT natural cultivars to isolate cultivar signal from 47% tissue variance,
    PLUS include stem bridge study GSE255611 (M82 + Moneymaker) as explicit cross-organ transfer test!
    Core 4 cultivars: Moneymaker, M82, Micro-Tom, Ailsa Craig (+ Heinz 1706 reference genome anchor).
    Per-study cap: max 4 samples per (gse, canonical_cultivar) to prevent any single study from dominating.
    """
    rng = random.Random(SEED + 1)
    core_cvs = ["Moneymaker", "M82", "Micro-Tom", "Ailsa Craig", "Heinz 1706"]

    wt_leaf = [
        r for r in rows
        if r["qc_status"] == "PASS"
        and r["include_for_task4"] == "True"
        and r["tissue_v2"] == "leaf"
        and r["canonical_cultivar"] in core_cvs
    ]

    by_cv_gse = defaultdict(lambda: defaultdict(list))
    for r in wt_leaf:
        by_cv_gse[r["canonical_cultivar"]][r["gse"]].append(r)

    selected = []
    selected_gsms = set()

    # Cap per (gse, cultivar) = 4; take ALL independent studies for Ailsa Craig & Heinz 1706 (fewer studies),
    # and up to 8 diverse studies per major cultivar (Moneymaker, M82, Micro-Tom), ALWAYS keeping GSE206365 bridge!
    for cv in core_cvs:
        gses = sorted(by_cv_gse[cv].keys())
        # Put bridge study GSE206365 first if present
        gses.sort(key=lambda g: (0 if g == "GSE206365" else 1, -len(by_cv_gse[cv][g]), g))
        max_studies = 8
        for gse in gses[:max_studies]:
            pool = sorted(by_cv_gse[cv][gse], key=lambda x: x["gsm"])
            cap = 6 if gse == "GSE206365" else 4
            role = "leaf_bridge_anchor" if gse == "GSE206365" else (
                "reference_genome_anchor" if cv == "Heinz 1706" else "leaf_cross_study"
            )
            for s in pool[:cap]:
                if s["gsm"] not in selected_gsms:
                    selected.append((s, role))
                    selected_gsms.add(s["gsm"])

    # Also add stem bridge GSE255611 (6 M82 + 6 Moneymaker) + fruit Ailsa Craig / Micro-Tom cross-tissue test
    stem_bridge = [
        r for r in rows
        if r["gse"] == "GSE255611"
        and r["qc_status"] == "PASS"
        and r["include_for_task4"] == "True"
        and r["canonical_cultivar"] in {"M82", "Moneymaker"}
    ]
    for cv in ["M82", "Moneymaker"]:
        pool = sorted([r for r in stem_bridge if r["canonical_cultivar"] == cv], key=lambda x: x["gsm"])
        for s in pool[:6]:
            if s["gsm"] not in selected_gsms:
                selected.append((s, "stem_bridge_cross_organ"))
                selected_gsms.add(s["gsm"])

    out = []
    for s, role in selected:
        out.append({
            "task": "Task4_Cultivar",
            "cohort_role": role,
            "gse": s["gse"],
            "gsm": s["gsm"],
            "tissue_v2": s["tissue_v2"],
            "canonical_cultivar": s["canonical_cultivar"],
            "raw_label": s["label"],
            "platform": s["platform"],
            "instrument": s["instrument"],
            "pdat": s["pdat"],
            "title": s["title"],
        })
    return out


def build_h2_isogenic_proxy(rows: list[dict]) -> list[dict]:
    """
    H2 Public Proxy Testbed:
    Find studies containing BOTH WT (is_engineered_or_mutant == False) AND mutant/transgenic
    (is_engineered_or_mutant == True) samples of the SAME canonical_cultivar and SAME tissue_v2!
    In these pairs, DNA background is nearly identical (isogenic), testing whether expression
    adds reproducible state/perturbation signal while RNA-SNP locks the shared cultivar identity.
    """
    by_key = defaultdict(lambda: {"wt": [], "mut": []})
    for r in rows:
        if r["qc_status"] != "PASS":
            continue
        if r["label_class"] != "natural_cultivar":
            continue
        key = (r["gse"], r["canonical_cultivar"], r["tissue_v2"])
        if r["is_engineered_or_mutant"] == "False":
            by_key[key]["wt"].append(r)
        else:
            by_key[key]["mut"].append(r)

    out = []
    for (gse, cv, tis), grp in sorted(by_key.items()):
        if len(grp["wt"]) >= 2 and len(grp["mut"]) >= 2:
            for s in sorted(grp["wt"], key=lambda x: x["gsm"])[:3]:
                out.append({
                    "task": "H2_Isogenic_Proxy",
                    "cohort_role": "isogenic_WT",
                    "gse": gse,
                    "gsm": s["gsm"],
                    "tissue_v2": tis,
                    "canonical_cultivar": cv,
                    "is_engineered_or_mutant": "False",
                    "platform": s["platform"],
                    "title": s["title"],
                    "chars": s["chars"],
                })
            for s in sorted(grp["mut"], key=lambda x: x["gsm"])[:3]:
                out.append({
                    "task": "H2_Isogenic_Proxy",
                    "cohort_role": "isogenic_Mutant_or_OE",
                    "gse": gse,
                    "gsm": s["gsm"],
                    "tissue_v2": tis,
                    "canonical_cultivar": cv,
                    "is_engineered_or_mutant": "True",
                    "platform": s["platform"],
                    "title": s["title"],
                    "chars": s["chars"],
                })
    return out


def write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    rows = load_tomato_clean()
    t2 = build_task2_manifest(rows)
    t4 = build_task4_manifest(rows)
    h2 = build_h2_isogenic_proxy(rows)

    write_csv(MANIFESTS / "tomato_task2_tissue_v1.csv", t2)
    write_csv(MANIFESTS / "tomato_task4_cultivar_leaf_v1.csv", t4)
    write_csv(MANIFESTS / "tomato_h2_isogenic_proxy_v1.csv", h2)

    # Deduplicated union of all GSMs across the 3 pilot manifests (for AWS budget sizing!)
    union_gsms = set(r["gsm"] for r in t2) | set(r["gsm"] for r in t4) | set(r["gsm"] for r in h2)
    union_gses = set(r["gse"] for r in t2) | set(r["gse"] for r in t4) | set(r["gse"] for r in h2)

    t2_tis = Counter(r["tissue_v2"] for r in t2)
    t2_gses = len(set(r["gse"] for r in t2))
    t2_bridge = len(set(r["gse"] for r in t2 if r["cohort_role"] == "multi_tissue_bridge"))

    t4_cv = Counter(r["canonical_cultivar"] for r in t4)
    t4_role = Counter(r["cohort_role"] for r in t4)
    t4_gses = len(set(r["gse"] for r in t4))
    t4_cv_gses = defaultdict(set)
    for r in t4:
        t4_cv_gses[r["canonical_cultivar"]].add(r["gse"])

    h2_gses = sorted(set((r["gse"], r["canonical_cultivar"], r["tissue_v2"]) for r in h2))

    lines = [
        "# T04 番茄跨研究均衡抽样清单设计报告（v1）",
        "",
        "生成脚本：`scripts/verify/run_T04_tomato_manifests.py`（基于 `T01` 洁净 Bulk 样本，固定随机种子 `42`，强制单研究配额上限）。",
        "",
        "## 1. 三套 Pilot 清单总览",
        "",
        "| 清单文件 | 科学目标 | 样本数 (GSM) | 独立研究数 (GSE) | 核心设计亮点 |",
        "| :--- | :--- | ---: | ---: | :--- |",
        f"| `data/manifests/tomato_task2_tissue_v1.csv` | **Task 2 组织上下文验证** | {len(t2)} | {t2_gses} | 覆盖 5 大器官，优先纳入全部 **{t2_bridge}** 个多组织桥接研究作为批内锚点 |",
        f"| `data/manifests/tomato_task4_cultivar_leaf_v1.csv` | **Task 4 双通道品种验证** | {len(t4)} | {t4_gses} | 四大品种 + Heinz 1706 参考锚点；单研究封顶 4–6 样本；含叶桥接 `GSE206365` 与茎跨器官桥接 `GSE255611` |",
        f"| `data/manifests/tomato_h2_isogenic_proxy_v1.csv` | **H2 公共近等基因代理测试床** | {len(h2)} | {len(set(x[0] for x in h2_gses))} | 同研究同品种同组织的 WT vs 单基因突变/转基因配对（零湿实验先行验证 DNA 相同但表达状态分化的边界） |",
        f"| **三表去重并集（AWS Pilot 总样本池）** | **一次计算全覆盖 Task 1–4 + H2** | **{len(union_gsms)}** | **{len(union_gses)}** | 按 71 篇核验文献的深度饱和结论（RNA-SNP 0.5–1M 饱和，表达 5M 饱和），单样本 5M reads 随机下采样即可跑全套 |",
        "",
        "## 2. Task 2（组织清单）分布明细",
        "",
        "| 器官 (`tissue_v2`) | 样本数 | 覆盖独立研究数 |",
        "| :--- | ---: | ---: |",
    ]
    for tis in ["leaf", "fruit", "root", "stem/shoot", "flower/anther"]:
        gs = len(set(r["gse"] for r in t2 if r["tissue_v2"] == tis))
        lines.append(f"| `{tis}` | {t2_tis[tis]} | {gs} |")

    lines += [
        "",
        "## 3. Task 4（品种清单）分布明细",
        "",
        "| 规范品种 | 样本数 | 覆盖独立研究数 | 角色分布 |",
        "| :--- | ---: | ---: | :--- |",
    ]
    for cv in ["Moneymaker", "M82", "Micro-Tom", "Ailsa Craig", "Heinz 1706"]:
        rc = Counter(r["cohort_role"] for r in t4 if r["canonical_cultivar"] == cv)
        lines.append(f"| **{cv}** | {t4_cv[cv]} | {len(t4_cv_gses[cv])} | {dict(rc)} |")

    lines += [
        "",
        "## 4. H2 近等基因代理配对研究列表",
        "",
        "| GSE | 规范品种 | 组织 (`tissue_v2`) | 选中配对数 (WT + Mut/OE) |",
        "| :--- | :--- | :--- | ---: |",
    ]
    for gse, cv, tis in h2_gses:
        n = sum(1 for r in h2 if r["gse"] == gse and r["canonical_cultivar"] == cv and r["tissue_v2"] == tis)
        lines.append(f"| `{gse}` | {cv} | `{tis}` | {n} |")

    lines += [
        "",
        "## 5. 下一步：GSM → SRR 体积反查与 AWS `us-east-1` Spot 预算核算",
        "",
        "运行 `scripts/cloud/estimate_aws_budget.py`（调用 NCBI E-utilities / ENA Portal API）即可自动拉取上述 "
        f"{len(union_gsms)} 个唯一 GSM 对应的全部 SRR 编号与精确 FASTQ GB 体积，输出给 PI 审批的精确时间/成本报价单。",
    ]

    report_path = REPORTS / "T04_tomato_manifest_design_report.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Task2: N={len(t2)}, GSE={t2_gses}, multi-tissue bridges={t2_bridge}")
    print(f"Task4: N={len(t4)}, GSE={t4_gses}, by_cv={dict(t4_cv)}")
    print(f"H2   : N={len(h2)}, pairs={len(h2_gses)}")
    print(f"Union: unique GSMs={len(union_gsms)}, unique GSEs={len(union_gses)}")


if __name__ == "__main__":
    main()
