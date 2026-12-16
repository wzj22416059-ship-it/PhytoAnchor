#!/usr/bin/env python
"""T20 Wave-2 auto-ingestion, canonical-study merge and evidence-card runner.

Usage (real Wave-2 directory):
    python scripts/sandbox/coexpr/merge_wave2_and_run_cards.py \
      --pilot-dir data/pilot_260 --wave2-dir /path/to/wave2 \
      --manifests data/manifests/tomato_pilot_284_srr_resolved.csv \
                  data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv \
      --clean-meta data/canonical/tomato_samples_clean.csv \
      --out-dir tasks/inbox/T20_evidence_cards_v2/wave2_merged

The merger enforces an identical transcript axis and ``salmon_percent_mapped >=
10.0``, deduplicates overlapping GSMs deterministically (pilot wins; TPM
difference > 1e-3 is recorded as a warning), writes ``joint_tpm_matrix.tsv.gz``
and ``joint_qc_fingerprints.csv``, rebuilds canonical study ids from BOTH
manifests + canonical metadata, computes before-vs-after coverage and ASAT
support gains (``wave2_gain_audit.json``), and runs the v2 evidence-card export
on the merged cohort.  Rerunning against the same inputs is deterministic and
overwrites the same outputs.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.sandbox.coexpr.evidence_cards import (  # noqa: E402
    GMT,
    GSE151451,
    MODULES,
    SHRINK_K_DEFAULT,
    export_evidence_cards,
    load_evidence_engine,
)

PILOT_MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
WAVE2_MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_wave2_trichome_pericarp_il_srr_resolved.csv"
CLEAN_META = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
DEFAULT_OUT = REPO_ROOT / "tasks" / "inbox" / "T20_evidence_cards_v2" / "wave2_merged"


def _read_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df


def _read_qc(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, low_memory=False)
    if "gsm" not in df.columns:
        raise ValueError(f"QC table has no gsm column: {path}")
    df["gsm"] = df["gsm"].astype(str)
    return df


def _mapping_value(qc_index: pd.DataFrame, gsm: str) -> float:
    if gsm not in qc_index.index:
        return float("nan")
    row = qc_index.loc[gsm]
    for col in ("salmon_percent_mapped", "percent_mapped", "mapping_rate"):
        if col in row.index:
            return float(pd.to_numeric(row[col], errors="coerce"))
    return float("nan")


def _gate_samples(samples: list[str], qc_index: pd.DataFrame, wave: str,
                  minimum: float) -> tuple[list[str], list[dict]]:
    kept, rejected = [], []
    for gsm in samples:
        if gsm not in qc_index.index:
            rejected.append({"gsm": gsm, "wave": wave, "reason": "missing_qc",
                             "salmon_percent_mapped": None})
            continue
        value = _mapping_value(qc_index, gsm)
        if not np.isfinite(value):
            rejected.append({"gsm": gsm, "wave": wave, "reason": "missing_mapping_rate",
                             "salmon_percent_mapped": None})
        elif value < float(minimum):
            rejected.append({"gsm": gsm, "wave": wave,
                             "reason": "mapped_below_threshold",
                             "salmon_percent_mapped": round(value, 4)})
        else:
            kept.append(gsm)
    return kept, rejected


def _categories(manifest_frames: list[pd.DataFrame],
                canonical: pd.DataFrame) -> tuple[set[str], set[str], set[str]]:
    cats: dict[str, set[str]] = defaultdict(set)
    for df in manifest_frames:
        for col, target in (("wave2_category", "category"),
                            ("category", "category")):
            if col not in df.columns:
                continue
            for gsm, value in zip(df["gsm"].astype(str), df[col]):
                if pd.isna(value):
                    continue
                s = str(value).strip().lower()
                cats[gsm].add(s)
    # Fall back to canonical free text for pilot samples that predate the
    # Wave-2 category column (trichome/pericarp labels are descriptive only).
    for col in ("tissue_raw", "tissue", "title", "chars"):
        if col not in canonical.columns:
            continue
        values = canonical[col].astype(str)
        for gsm, text in zip(canonical["gsm"].astype(str),
                             values.str.lower()):
            if "trichome" in text:
                cats[gsm].add("trichome")
            if "pericarp" in text:
                cats[gsm].add("pericarp_ripening")
    trichome = {g for g, cs in cats.items() if "trichome" in cs}
    pericarp = {g for g, cs in cats.items()
                if "pericarp_ripening" in cs or "pericarp" in cs}
    il_bil = {g for g, cs in cats.items()
              if any("il_bil" in x for x in cs)}
    return trichome, pericarp, il_bil


def _coverage(engine, trichome_set: set[str], pericarp_set: set[str],
              ilbil_set: set[str]) -> dict:
    meta = engine.meta
    gsms = pd.Index(meta.index.astype(str))
    study = meta["study"].astype(str).to_numpy()
    tissue = meta["tissue_v2"].astype(str).to_numpy()
    frame = pd.DataFrame({"gsm": gsms.to_numpy(), "study": study,
                          "tissue": tissue})
    valid_tissue = frame["tissue"].notna() & ~frame["tissue"].isin(
        ["other/unknown", "NA", "nan", "None", "", "unknown"])
    multi_studies = int(
        frame.loc[valid_tissue].groupby("study")["tissue"].nunique().ge(2).sum())

    def counts(mask: np.ndarray) -> tuple[int, int]:
        sub = frame.loc[mask]
        return int(len(sub)), int(sub["study"].nunique())

    is_trichome = frame["gsm"].isin(trichome_set) | frame["tissue"].str.contains(
        "trichome", case=False, na=False)
    is_fruit = frame["tissue"].eq("fruit")
    is_pericarp_cat = frame["gsm"].isin(pericarp_set)
    is_fruit_pericarp = is_fruit | is_pericarp_cat | frame["tissue"].str.contains(
        "pericarp", case=False, na=False)
    is_ilbil = frame["gsm"].isin(ilbil_set)
    ts, tst = counts(is_trichome)
    fs, fst = counts(is_fruit)
    ps, pst = counts(is_pericarp_cat)
    fps, fpst = counts(is_fruit_pericarp)
    ils, ilst = counts(is_ilbil)
    n_studies = int(frame["study"].nunique())
    return {
        "n_gsms": int(len(frame)),
        "total_gsms": int(len(frame)),
        "n_canonical_studies": n_studies,
        "canonical_studies": n_studies,
        "n_multi_tissue_studies": multi_studies,
        "multi_tissue_studies": multi_studies,
        "trichome_samples": ts,
        "trichome_studies": tst,
        "fruit_samples": fs,
        "fruit_studies": fst,
        "pericarp_ripening_samples": ps,
        "pericarp_ripening_studies": pst,
        "fruit_pericarp_samples": fps,
        "fruit_pericarp_studies": fpst,
        "il_bil_samples": ils,
        "il_bil_studies": ilst,
    }


def _asat_coverage(engine, shrink_k: float = SHRINK_K_DEFAULT) -> dict:
    out = {}
    for label, gid in MODULES["acylsugar_ASAT"]:
        if gid not in engine.gene_index:
            out[label] = {"gene_id": gid, "missing": True}
            continue
        bi = engine.gene_index[gid]
        bait_valid = int(sum(int(b.valid[bi]) for b in engine.main_blocks))
        cards = engine.cards_for_bait(gid, shrink_k=shrink_k)
        nv = pd.to_numeric(cards["n_valid_studies"], errors="coerce")
        ne = pd.to_numeric(cards["N_eff"], errors="coerce")
        out[label] = {
            "gene_id": gid,
            "bait_valid_studies": bait_valid,
            "max_pair_n_valid_studies": int(np.nanmax(nv)) if nv.notna().any() else 0,
            "median_pair_n_valid_studies": (round(float(np.nanmedian(nv)), 4)
                                            if nv.notna().any() else None),
            "max_pair_N_eff": (round(float(np.nanmax(ne)), 4)
                               if ne.notna().any() else None),
            "median_pair_N_eff": (round(float(np.nanmedian(ne)), 4)
                                  if ne.notna().any() else None),
            "n_candidates": int(len(cards)),
        }
    return out


def _gain_dict(before: dict, after: dict) -> dict:
    keys = [
        "n_gsms", "total_gsms", "n_canonical_studies", "canonical_studies",
        "n_multi_tissue_studies", "multi_tissue_studies",
        "trichome_samples", "trichome_studies", "fruit_samples",
        "fruit_studies", "pericarp_ripening_samples",
        "pericarp_ripening_studies", "fruit_pericarp_samples",
        "fruit_pericarp_studies", "il_bil_samples", "il_bil_studies",
    ]
    out = {}
    for k in keys:
        if k in before and k in after:
            out[f"{k}_gain"] = after[k] - before[k]
    out["n_gsms_added"] = after["n_gsms"] - before["n_gsms"]
    out["canonical_studies_added"] = (
        after["n_canonical_studies"] - before["n_canonical_studies"])
    out["multi_tissue_studies_added"] = (
        after["n_multi_tissue_studies"] - before["n_multi_tissue_studies"])
    out["trichome_samples_added"] = after["trichome_samples"] - before["trichome_samples"]
    out["trichome_studies_added"] = after["trichome_studies"] - before["trichome_studies"]
    out["fruit_pericarp_samples_added"] = (
        after["fruit_pericarp_samples"] - before["fruit_pericarp_samples"])
    out["fruit_pericarp_studies_added"] = (
        after["fruit_pericarp_studies"] - before["fruit_pericarp_studies"])
    return out


def _file_signature(path: str | Path) -> dict:
    p = Path(path)
    st = p.stat()
    return {"path": str(p.resolve()), "size": int(st.st_size),
            "mtime_ns": int(st.st_mtime_ns)}


def _input_signature(pilot_dir: Path, wave2_dir: Path,
                     manifest_paths: list[Path], clean_meta: str | Path,
                     min_mapped: float) -> dict:
    files = [
        pilot_dir / "tomato_full_tpm_matrix.tsv.gz",
        pilot_dir / "tomato_full_qc_fingerprints.csv",
        wave2_dir / "tomato_full_tpm_matrix.tsv.gz",
        wave2_dir / "tomato_full_qc_fingerprints.csv",
        *manifest_paths, Path(clean_meta),
    ]
    return {"min_mapped": float(min_mapped),
            "files": [_file_signature(p) for p in files]}


def run_merge(
    pilot_dir: str | Path,
    wave2_dir: str | Path,
    manifests: list[str | Path],
    clean_meta: str | Path,
    out_dir: str | Path,
    min_mapped: float = 10.0,
    top: int = 50,
    rank_by: str = "shrunk",
    shrink_k: float = SHRINK_K_DEFAULT,
    gmt_path: str | Path | None = GMT,
    gse_path: str | Path | None = GSE151451,
    do_cards: bool = True,
    force: bool = False,
) -> dict:
    t0 = time.time()
    pilot_dir = Path(pilot_dir)
    wave2_dir = Path(wave2_dir)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    manifest_paths = [Path(p) for p in manifests]

    checkpoint_path = out / "merge_checkpoint.json"
    joint_tpm_path = out / "joint_tpm_matrix.tsv.gz"
    joint_qc_path = out / "joint_qc_fingerprints.csv"
    signature = _input_signature(pilot_dir, wave2_dir, manifest_paths,
                                 clean_meta, min_mapped)
    merge_info = None
    resumed = False
    if (not force and checkpoint_path.is_file()
            and joint_tpm_path.is_file() and joint_qc_path.is_file()):
        try:
            ckpt = json.loads(checkpoint_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            ckpt = {}
        if ckpt.get("signature") == signature and "merge_info" in ckpt:
            merge_info = ckpt["merge_info"]
            resumed = True

    if merge_info is None:
        pilot_tpm = _read_matrix(pilot_dir / "tomato_full_tpm_matrix.tsv.gz")
        wave_tpm = _read_matrix(wave2_dir / "tomato_full_tpm_matrix.tsv.gz")
        if not pilot_tpm.index.equals(wave_tpm.index):
            raise ValueError(
                "Wave-2 matrix transcript axis is not identical to the pilot axis")
        pilot_qc = _read_qc(pilot_dir / "tomato_full_qc_fingerprints.csv")
        wave_qc = _read_qc(wave2_dir / "tomato_full_qc_fingerprints.csv")

        pilot_dups = [str(c) for c in
                      pilot_tpm.columns[pilot_tpm.columns.duplicated()]]
        wave_dups = [str(c) for c in
                     wave_tpm.columns[wave_tpm.columns.duplicated()]]
        if pilot_dups:
            pilot_tpm = pilot_tpm.loc[:, ~pilot_tpm.columns.duplicated()]
        if wave_dups:
            wave_tpm = wave_tpm.loc[:, ~wave_tpm.columns.duplicated()]
        pilot_qc = pilot_qc.drop_duplicates("gsm", keep="first")
        wave_qc = wave_qc.drop_duplicates("gsm", keep="first")
        pilot_qc_idx = pilot_qc.set_index("gsm")
        wave_qc_idx = wave_qc.set_index("gsm")

        pilot_cols = [str(c) for c in pilot_tpm.columns]
        wave_cols = [str(c) for c in wave_tpm.columns]
        overlap = [g for g in pilot_cols if g in set(wave_cols)]
        overlap_records = []
        warnings = []
        for gsm in overlap:
            diff = float(np.max(np.abs(
                pilot_tpm[gsm].to_numpy(dtype=float)
                - wave_tpm[gsm].to_numpy(dtype=float))))
            rec = {"gsm": gsm, "wave": "pilot+wave2", "chosen": "pilot",
                   "max_abs_tpm_diff": round(diff, 8),
                   "exceeds_1e-3": bool(diff > 1e-3)}
            overlap_records.append(rec)
            if diff > 1e-3:
                warnings.append(
                    f"overlapping GSM {gsm} has pilot-vs-wave2 max |TPM diff|={diff:.6g} > 1e-3; pilot retained")
        overlap_set = set(overlap)
        new_wave_cols = [g for g in wave_cols if g not in overlap_set]

        kept_pilot, rejected_pilot = _gate_samples(
            pilot_cols, pilot_qc_idx, "pilot", min_mapped)
        kept_wave2, rejected_wave2 = _gate_samples(
            new_wave_cols, wave_qc_idx, "wave2", min_mapped)
        kept_samples = kept_pilot + kept_wave2

        joint = pd.concat([pilot_tpm[kept_pilot], wave_tpm[kept_wave2]], axis=1)
        joint.to_csv(joint_tpm_path, sep="\t", compression="gzip")

        def qc_subset(qc_index: pd.DataFrame, samples: list[str]) -> pd.DataFrame:
            rows = []
            for gsm in samples:
                if gsm in qc_index.index:
                    d = qc_index.loc[gsm].to_dict()
                    d["gsm"] = gsm
                    rows.append(d)
            return pd.DataFrame(rows)

        joint_qc = pd.concat([
            qc_subset(pilot_qc_idx, kept_pilot),
            qc_subset(wave_qc_idx, kept_wave2),
        ], ignore_index=True)
        if "gsm" in joint_qc.columns:
            qc_cols = ["gsm"] + [c for c in joint_qc.columns if c != "gsm"]
            joint_qc = joint_qc[qc_cols]
        joint_qc.to_csv(joint_qc_path, index=False)
        merge_info = {
            "transcript_axis": {
                "identical": True,
                "n_genes": int(pilot_tpm.shape[0]),
                "pilot_rows": int(pilot_tpm.shape[0]),
                "wave2_rows": int(wave_tpm.shape[0]),
            },
            "samples": {
                "pilot_matrix": len(pilot_cols),
                "wave2_matrix": len(wave_cols),
                "overlaps": len(overlap),
                "new_wave2": len(new_wave_cols),
                "kept_pilot": len(kept_pilot),
                "kept_wave2": len(kept_wave2),
                "kept_total": len(kept_samples),
            },
            "duplicate_columns": {"pilot": pilot_dups, "wave2": wave_dups},
            "overlaps": overlap_records,
            "warnings": warnings,
            "rejected": {
                "pilot": rejected_pilot,
                "wave2": rejected_wave2,
                "n_pilot": len(rejected_pilot),
                "n_wave2": len(rejected_wave2),
            },
            "kept_pilot": kept_pilot,
            "kept_wave2": kept_wave2,
        }
        checkpoint_path.write_text(
            json.dumps({"signature": signature, "merge_info": merge_info},
                       indent=2, ensure_ascii=False) + "\n",
            encoding="utf-8")

    kept_pilot = [str(g) for g in merge_info.get("kept_pilot", [])]
    kept_wave2 = [str(g) for g in merge_info.get("kept_wave2", [])]

    # Manifests + canonical metadata for cross-wave study dedup and labels.
    manifest_frames = []
    for p in manifest_paths:
        df = pd.read_csv(p, low_memory=False)
        if "gsm" not in df.columns or "gse" not in df.columns:
            raise ValueError(f"manifest lacks gsm/gse columns: {p}")
        df["gsm"] = df["gsm"].astype(str)
        manifest_frames.append(df)
    canonical = pd.read_csv(clean_meta, low_memory=False)
    if "gsm" in canonical.columns:
        canonical["gsm"] = canonical["gsm"].astype(str)
    wave2_idx = [i for i, df in enumerate(manifest_frames)
                 if "wave2_category" in df.columns]
    if wave2_idx:
        pilot_idx = [i for i in range(len(manifest_paths)) if i not in wave2_idx]
        if not pilot_idx:
            pilot_idx = [0]
    else:
        pilot_idx = [0]
        wave2_idx = list(range(1, len(manifest_paths)))
    pilot_manifests = [manifest_paths[i] for i in pilot_idx]

    asat_baits = [g for _, g in MODULES["acylsugar_ASAT"]]
    all_baits = [g for baits in MODULES.values() for _, g in baits]
    # Before cohort: pilot gated samples only, pilot manifest only.
    engine_before = load_evidence_engine(
        extra_genes=asat_baits,
        tpm_path=pilot_dir / "tomato_full_tpm_matrix.tsv.gz",
        qc_path=pilot_dir / "tomato_full_qc_fingerprints.csv",
        canonical_path=clean_meta,
        manifest_path=pilot_manifests,
        gmt_path=None, gse_path=None,
        strict_extra_genes=False,
        samples=kept_pilot,
    )
    # After cohort: merged joint files, both manifests, GO + GSE external.
    engine_after = load_evidence_engine(
        extra_genes=all_baits,
        tpm_path=out / "joint_tpm_matrix.tsv.gz",
        qc_path=out / "joint_qc_fingerprints.csv",
        canonical_path=clean_meta,
        manifest_path=manifest_paths,
        gmt_path=gmt_path,
        gse_path=gse_path,
        strict_extra_genes=False,
    )

    trichome_set, pericarp_set, ilbil_set = _categories(
        manifest_frames, canonical)
    before_cov = _coverage(engine_before, trichome_set, pericarp_set, ilbil_set)
    after_cov = _coverage(engine_after, trichome_set, pericarp_set, ilbil_set)
    before_asat = _asat_coverage(engine_before, shrink_k=shrink_k)
    after_asat = _asat_coverage(engine_after, shrink_k=shrink_k)

    # Sample metadata for downstream audits / tests.
    meta_out = engine_after.meta.copy()
    meta_out.insert(0, "gsm", meta_out.index.astype(str))
    meta_out["in_pilot"] = meta_out["gsm"].isin(set(kept_pilot))
    meta_out["in_wave2"] = meta_out["gsm"].isin(set(kept_wave2))
    meta_out.to_csv(out / "joint_sample_metadata.csv", index=False)

    cards_result = None
    if do_cards:
        cards_result = export_evidence_cards(
            out_dir=out, top=top, engine=engine_after,
            rank_by=rank_by, shrink_k=shrink_k, include_pi_highlights=True)

    asat_gain = {}
    for label in after_asat:
        b = before_asat.get(label, {})
        a = after_asat.get(label, {})
        asat_gain[label] = {
            "gene_id": a.get("gene_id", b.get("gene_id")),
            "bait_valid_studies_gain": (a.get("bait_valid_studies", 0)
                                        - b.get("bait_valid_studies", 0)),
            "max_pair_n_valid_studies_gain": (
                a.get("max_pair_n_valid_studies", 0)
                - b.get("max_pair_n_valid_studies", 0)),
            "median_pair_n_valid_studies_gain": (
                round(a.get("median_pair_n_valid_studies") or 0, 4)
                - round(b.get("median_pair_n_valid_studies") or 0, 4)),
            "max_pair_N_eff_gain": (
                round((a.get("max_pair_N_eff") or 0)
                      - (b.get("max_pair_N_eff") or 0), 4)),
            "median_pair_N_eff_gain": (
                round((a.get("median_pair_N_eff") or 0)
                      - (b.get("median_pair_N_eff") or 0), 4)),
        }
    gain = _gain_dict(before_cov, after_cov)
    gain["asat"] = asat_gain

    audit = {
        "task": "T20 Wave-2 merge gain audit",
        "composition": "pilot gated samples + fresh wave2 samples",
        "min_mapped_percent": float(min_mapped),
        "transcript_axis": merge_info["transcript_axis"],
        "samples": merge_info["samples"],
        "duplicate_columns": merge_info["duplicate_columns"],
        "overlaps": merge_info["overlaps"],
        "warnings": merge_info["warnings"],
        "rejected": merge_info["rejected"],
        "before": before_cov,
        "after": after_cov,
        "gain": gain,
        "asat": {"before": before_asat, "after": after_asat,
                 "gain": asat_gain},
        "evidence_cards": cards_result,
        "gse151451": {
            "depth": engine_after.gse_depth,
            "caveat": engine_after.gse_caveat,
            "pooled_with_m2_m3": False,
        },
        "files": {
            "joint_tpm_matrix": str(out / "joint_tpm_matrix.tsv.gz"),
            "joint_qc_fingerprints": str(out / "joint_qc_fingerprints.csv"),
            "joint_sample_metadata": str(out / "joint_sample_metadata.csv"),
            "merge_checkpoint": str(checkpoint_path),
            "cards": cards_result["files"] if cards_result else {},
        },
        "resumed_from_checkpoint": bool(resumed),
        "runtime_seconds": round(time.time() - t0, 1),
    }
    (out / "wave2_gain_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8")
    return audit


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pilot-dir", default=str(REPO_ROOT / "data" / "pilot_260"))
    ap.add_argument("--wave2-dir", required=True)
    ap.add_argument("--manifests", nargs="+",
                    default=[str(PILOT_MANIFEST), str(WAVE2_MANIFEST)])
    ap.add_argument("--clean-meta", default=str(CLEAN_META))
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT))
    ap.add_argument("--min-mapped", type=float, default=10.0)
    ap.add_argument("--top", type=int, default=50)
    ap.add_argument("--rank-by", choices=["shrunk", "raw", "lcb90"],
                    default="shrunk")
    ap.add_argument("--shrink-k", type=float, default=SHRINK_K_DEFAULT)
    ap.add_argument("--gmt", default=str(GMT))
    ap.add_argument("--gse", default=str(GSE151451))
    ap.add_argument("--no-cards", action="store_true")
    ap.add_argument("--force", action="store_true",
                    help="ignore merge_checkpoint.json and rebuild the joint matrix")
    args = ap.parse_args(argv)
    audit = run_merge(
        pilot_dir=args.pilot_dir, wave2_dir=args.wave2_dir,
        manifests=args.manifests, clean_meta=args.clean_meta,
        out_dir=args.out_dir, min_mapped=args.min_mapped, top=args.top,
        rank_by=args.rank_by, shrink_k=args.shrink_k,
        gmt_path=args.gmt, gse_path=args.gse, do_cards=not args.no_cards,
        force=args.force,
    )
    for warning in audit.get("warnings", []):
        print(f"[WARN] {warning}", file=sys.stderr)
    print(json.dumps({
        "out_dir": args.out_dir,
        "kept_total": audit["samples"]["kept_total"],
        "kept_pilot": audit["samples"]["kept_pilot"],
        "kept_wave2": audit["samples"]["kept_wave2"],
        "overlaps": audit["samples"]["overlaps"],
        "canonical_studies_before": audit["before"]["n_canonical_studies"],
        "canonical_studies_after": audit["after"]["n_canonical_studies"],
        "rejected": audit["rejected"]["n_pilot"] + audit["rejected"]["n_wave2"],
        "runtime_seconds": audit["runtime_seconds"],
    }, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
