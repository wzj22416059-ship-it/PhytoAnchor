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
10.0``.  Before any sample enters the pool, GSMs belonging to excluded studies
(default ``--exclude-studies GSE151451``; lookup unions all manifests and
clean_meta) or ``--exclude-gsms`` are hard-excluded and written to
``excluded_studies_ledger.tsv``.  Manifest rows without an SRR run_accession are
counted and not eligible.  Duplicate raw matrix headers and conflicting
duplicate-GSM mapping rates fail loudly.  QC gates BOTH wave copies first;
then passing pilot columns are preferred, with a passing wave2 copy replacing
a failed pilot overlap (TPM difference > 1e-3 is a warning).  It writes ``joint_tpm_matrix.tsv.gz``
and ``joint_qc_fingerprints.csv``, rebuilds canonical study ids from BOTH
manifests + canonical metadata, computes before-vs-after coverage and ASAT
support gains (``wave2_gain_audit.json``), and runs the v2 evidence-card export
on the merged cohort.  Rerunning against the same inputs is deterministic and
overwrites the same outputs.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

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
    """Read a TPM matrix and reject duplicate raw sample headers first.

    ``pandas.read_csv`` silently renames a duplicate column (``GSM1.1``),
    which would hide an upstream merge bug.  Inspect the raw first line with
    the standard ``csv`` reader *before* pandas gets a chance to do that.
    """
    path = Path(path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
            header = next(csv.reader(handle, delimiter="\t"))
    except StopIteration as exc:
        raise ValueError(f"matrix has no header: {path}") from exc
    sample_columns = [name.strip() for name in header[1:]]
    counts = Counter(sample_columns)
    duplicates = sorted(name for name, n in counts.items() if n > 1)
    if duplicates:
        raise ValueError(
            f"{path}: duplicate raw matrix column name(s): {duplicates}")
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df


def _read_qc(path: Path) -> pd.DataFrame:
    """Read QC rows, validating/ collapsing duplicate GSM rows deterministically.

    A duplicate GSM with a mapping-rate difference larger than 1e-6 is a
    conflict and must fail loudly.  Identical (or otherwise compatible)
    duplicates are collapsed in a row-order-independent way and recorded in
    ``df.attrs['warnings']``.
    """
    df = pd.read_csv(path, low_memory=False)
    if "gsm" not in df.columns:
        raise ValueError(f"QC table has no gsm column: {path}")
    df["gsm"] = df["gsm"].astype(str)
    warnings: list[str] = []
    if df["gsm"].duplicated().any():
        mapping_col = next(
            (c for c in ("salmon_percent_mapped", "percent_mapped", "mapping_rate")
             if c in df.columns), None)
        chosen = []
        for gsm, group in df.groupby("gsm", sort=True):
            if len(group) == 1:
                chosen.append(group)
                continue
            if mapping_col is not None:
                vals = pd.to_numeric(group[mapping_col], errors="coerce").to_numpy(
                    dtype=float)
                finite = np.isfinite(vals)
                if finite.any() and (~finite).any():
                    raise ValueError(
                        f"{path}: duplicate gsm {gsm!r} has conflicting missing "
                        f"{mapping_col}")
                if finite.any():
                    delta = float(np.nanmax(vals) - np.nanmin(vals))
                    if delta > 1e-6:
                        raise ValueError(
                            f"{path}: duplicate gsm {gsm!r} has conflicting "
                            f"{mapping_col} values (max difference {delta:.6g} > 1e-6)")
            record_cols = [c for c in group.columns if c != "gsm"]
            if record_cols:
                keys = group[record_cols].astype(str).agg("\x1f".join, axis=1)
                rep_index = keys.sort_values(kind="mergesort").index[0]
                distinct_other = len(group[record_cols].astype(str).drop_duplicates())
                if distinct_other > 1:
                    warnings.append(
                        f"duplicate QC rows for {gsm}: {mapping_col} is identical "
                        "but other fields differ; kept deterministic lexicographic row")
                else:
                    warnings.append(f"duplicate QC rows for {gsm} collapsed deterministically")
                chosen.append(group.loc[[rep_index]])
            else:
                chosen.append(group.iloc[[0]])
        df = (pd.concat(chosen, ignore_index=True)
              .sort_values("gsm", kind="mergesort").reset_index(drop=True))
    df.attrs["warnings"] = warnings
    return df


def _csv_tokens(value: str | Iterable[str] | None, default: str = "") -> tuple[str, ...]:
    """Normalise a comma-separated CLI value or an iterable to a sorted tuple."""
    if value is None:
        value = default
    parts = value.split(",") if isinstance(value, str) else list(value)
    return tuple(sorted({str(part).strip() for part in parts
                         if part is not None and str(part).strip()}))


def _gse_tokens(value) -> set[str]:
    """Split a GSE cell (single id or a ;/,/whitespace-separated list)."""
    if value is None or (not isinstance(value, str) and pd.isna(value)):
        return set()
    return {token for token in re.split(r"[;,|\s]+", str(value).strip())
            if token and token.lower() not in {"nan", "none", "na"}}


def _read_manifest_frame(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Read a manifest, returning (SRR-resolved frame, all rows, resolution info).

    Rows without a run_accession or with a non-SRR accession are not eligible
    for quantification.  They are reported, never deleted from the source
    manifest.  A manifest without a run_accession column (legacy synthetic
    fixtures) is treated as all-resolved so existing API tests remain valid.
    """
    df = pd.read_csv(path, low_memory=False)
    if "gsm" not in df.columns or "gse" not in df.columns:
        raise ValueError(f"manifest lacks gsm/gse columns: {path}")
    df["gsm"] = df["gsm"].astype(str)
    info = {
        "path": str(path),
        "manifest": Path(path).name,
        "rows": int(len(df)),
        "has_run_accession": "run_accession" in df.columns,
        "n_blank_run_rows": 0,
        "n_non_srr_run_rows": 0,
        "n_resolved_rows": int(len(df)),
        "n_resolved_gsms": int(df["gsm"].nunique()),
    }
    if "run_accession" not in df.columns:
        return df.copy(), df, info
    runs = df["run_accession"].fillna("").astype(str).str.strip()
    blank = runs.eq("")
    is_srr = runs.str.match(r"^SRR\d+$", case=False)
    info["n_blank_run_rows"] = int(blank.sum())
    info["n_non_srr_run_rows"] = int(((~blank) & (~is_srr)).sum())
    resolved = df.loc[is_srr].copy()
    resolved["run_accession"] = runs.loc[is_srr].to_numpy()
    info["n_resolved_rows"] = int(len(resolved))
    info["n_resolved_gsms"] = int(resolved["gsm"].nunique())
    return resolved, df, info


def _build_exclusions(manifest_frames_all: list[pd.DataFrame],
                      canonical: pd.DataFrame,
                      exclude_studies: tuple[str, ...],
                      exclude_gsms: tuple[str, ...],
                      out_dir: Path) -> tuple[set[str], dict]:
    """Find hard-excluded GSMs before any matrix sample enters the pool.

    Study membership is unioned over ALL supplied manifests (including
    GSMs absent from pilot and clean_meta) and clean_meta's gse column.
    """
    excluded_studies = set(exclude_studies)
    explicit_gsms = set(exclude_gsms)
    gsm_gse: dict[str, set[str]] = defaultdict(set)
    gsm_waves: dict[str, set[str]] = defaultdict(set)
    gsm_categories: dict[str, set[str]] = defaultdict(set)
    gsm_lines: dict[str, set[str]] = defaultdict(set)
    for frame in manifest_frames_all:
        wave = "wave2" if "wave2_category" in frame.columns else "pilot"
        has_category = "wave2_category" in frame.columns
        has_line = "line_name" in frame.columns
        for row in frame.itertuples(index=False):
            gsm = str(row.gsm)
            gsm_waves[gsm].add(wave)
            gsm_gse[gsm].update(_gse_tokens(getattr(row, "gse", "")))
            if has_category:
                value = getattr(row, "wave2_category")
                if pd.notna(value) and str(value).strip():
                    gsm_categories[gsm].add(str(value).strip())
            if has_line:
                value = getattr(row, "line_name")
                if pd.notna(value) and str(value).strip():
                    gsm_lines[gsm].add(str(value).strip())
    for row in canonical.itertuples(index=False):
        gsm = str(row.gsm)
        gsm_gse[gsm].update(_gse_tokens(getattr(row, "gse", "")))
        if gsm not in gsm_waves:
            gsm_waves[gsm].add("clean_meta")
    for gsm in explicit_gsms:
        gsm_waves[gsm].add("exclude_gsms")
        gsm_gse.setdefault(gsm, set())

    candidates = set(explicit_gsms)
    for gsm, gses in gsm_gse.items():
        if gses & excluded_studies:
            candidates.add(gsm)
    ledger_rows = []
    for gsm in sorted(candidates):
        matched = sorted(gsm_gse.get(gsm, set()) & excluded_studies)
        if not matched and gsm not in explicit_gsms:
            continue
        reasons = []
        if matched:
            reasons.append("excluded_study:" + "|".join(matched))
        if gsm in explicit_gsms:
            reasons.append("excluded_gsm")
        ledger_rows.append({
            "gsm": gsm,
            "wave": ";".join(sorted(gsm_waves.get(gsm, {"unknown"}))),
            "matched_study": ";".join(matched),
            "wave2_category": ";".join(sorted(gsm_categories.get(gsm, set()))),
            "line_name": ";".join(sorted(gsm_lines.get(gsm, set()))),
            "reason": ";".join(reasons),
        })
    ledger_path = out_dir / "excluded_studies_ledger.tsv"
    with ledger_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["gsm", "wave", "matched_study", "wave2_category",
                                "line_name", "reason"],
            delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(ledger_rows)
    summary = {
        "studies": sorted(excluded_studies),
        "gsms_explicit": sorted(explicit_gsms),
        "n_excluded_studies": len(excluded_studies),
        "n_excluded_gsms": len(ledger_rows),
        "n_excluded_pilot": sum(1 for row in ledger_rows if "pilot" in row["wave"]),
        "n_excluded_wave2": sum(1 for row in ledger_rows if "wave2" in row["wave"]),
        "ledger_path": str(ledger_path),
    }
    return {row["gsm"] for row in ledger_rows}, summary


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
                     min_mapped: float,
                     exclude_studies: Iterable[str] = (),
                     exclude_gsms: Iterable[str] = ()) -> dict:
    files = [
        pilot_dir / "tomato_full_tpm_matrix.tsv.gz",
        pilot_dir / "tomato_full_qc_fingerprints.csv",
        wave2_dir / "tomato_full_tpm_matrix.tsv.gz",
        wave2_dir / "tomato_full_qc_fingerprints.csv",
        *manifest_paths, Path(clean_meta),
    ]
    return {"min_mapped": float(min_mapped),
            "exclude_studies": sorted(str(x) for x in exclude_studies),
            "exclude_gsms": sorted(str(x) for x in exclude_gsms),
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
    exclude_studies: str | Iterable[str] | None = "GSE151451",
    exclude_gsms: str | Iterable[str] | None = None,
) -> dict:
    t0 = time.time()
    pilot_dir = Path(pilot_dir)
    wave2_dir = Path(wave2_dir)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    manifest_paths = [Path(p) for p in manifests]
    exclude_study_set = _csv_tokens(exclude_studies, "GSE151451")
    exclude_gsm_set = _csv_tokens(exclude_gsms, "")
    manifest_frames: list[pd.DataFrame] = []
    manifest_frames_all: list[pd.DataFrame] = []
    manifest_resolution: list[dict] = []
    for manifest_path in manifest_paths:
        resolved_frame, all_frame, resolution = _read_manifest_frame(manifest_path)
        manifest_frames.append(resolved_frame)
        manifest_frames_all.append(all_frame)
        manifest_resolution.append(resolution)
    canonical = pd.read_csv(clean_meta, low_memory=False)
    if "gsm" not in canonical.columns:
        raise ValueError(f"canonical metadata lacks gsm column: {clean_meta}")
    canonical["gsm"] = canonical["gsm"].astype(str)
    excluded_gsms, exclusions = _build_exclusions(
        manifest_frames_all, canonical, exclude_study_set, exclude_gsm_set, out)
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

    checkpoint_path = out / "merge_checkpoint.json"
    joint_tpm_path = out / "joint_tpm_matrix.tsv.gz"
    joint_qc_path = out / "joint_qc_fingerprints.csv"
    signature = _input_signature(pilot_dir, wave2_dir, manifest_paths,
                                 clean_meta, min_mapped,
                                 exclude_study_set, exclude_gsm_set)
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

        # _read_matrix rejected duplicate raw headers, and _read_qc either
        # rejected conflicting mapping values or collapsed identical copies.
        pilot_dups: list[str] = []
        wave_dups: list[str] = []
        warnings: list[str] = []
        warnings.extend(str(w) for w in pilot_qc.attrs.get("warnings", []))
        warnings.extend(str(w) for w in wave_qc.attrs.get("warnings", []))
        pilot_qc_idx = pilot_qc.set_index("gsm")
        wave_qc_idx = wave_qc.set_index("gsm")

        pilot_cols = [str(c) for c in pilot_tpm.columns if str(c) not in excluded_gsms]
        wave_cols = [str(c) for c in wave_tpm.columns if str(c) not in excluded_gsms]
        overlap = [g for g in pilot_cols if g in set(wave_cols)]
        overlap_records = []
        passed_pilot_all, rejected_pilot = _gate_samples(
            pilot_cols, pilot_qc_idx, "pilot", min_mapped)
        passed_wave2_all, rejected_wave2 = _gate_samples(
            wave_cols, wave_qc_idx, "wave2", min_mapped)
        pilot_pass_set = set(passed_pilot_all)
        wave_pass_set = set(passed_wave2_all)
        pilot_reject_reason = {r["gsm"]: r["reason"] for r in rejected_pilot}
        wave_reject_reason = {r["gsm"]: r["reason"] for r in rejected_wave2}
        for gsm in overlap:
            diff = float(np.max(np.abs(
                pilot_tpm[gsm].to_numpy(dtype=float)
                - wave_tpm[gsm].to_numpy(dtype=float))))
            pilot_ok = gsm in pilot_pass_set
            wave_ok = gsm in wave_pass_set
            if pilot_ok and wave_ok:
                chosen = "pilot"
            elif (not pilot_ok) and wave_ok:
                chosen = "wave2_replacement_for_failed_pilot"
                warnings.append(
                    f"overlapping GSM {gsm}: pilot rejected "
                    f"({pilot_reject_reason.get(gsm, 'unknown')}); wave2 copy retained")
            elif pilot_ok and not wave_ok:
                chosen = "pilot"
            else:
                chosen = "neither_failed_qc"
            rec = {"gsm": gsm, "wave": "pilot+wave2", "chosen": chosen,
                   "pilot_qc_ok": pilot_ok, "wave2_qc_ok": wave_ok,
                   "pilot_rejected_reason": pilot_reject_reason.get(gsm),
                   "wave2_rejected_reason": wave_reject_reason.get(gsm),
                   "max_abs_tpm_diff": round(diff, 8),
                   "exceeds_1e-3": bool(diff > 1e-3)}
            overlap_records.append(rec)
            if diff > 1e-3 and chosen in {"pilot", "wave2_replacement_for_failed_pilot"}:
                warnings.append(
                    f"overlapping GSM {gsm} has pilot-vs-wave2 max |TPM diff|={diff:.6g} > 1e-3; {chosen} retained")
        overlap_set = set(overlap)
        new_wave_cols = [g for g in wave_cols if g not in overlap_set]
        # Gate BOTH copies first; only then prefer the passing pilot copy.
        kept_pilot = passed_pilot_all
        kept_wave2 = [g for g in passed_wave2_all if g not in pilot_pass_set]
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
                "wave2_replacements": sum(
                    1 for rec in overlap_records
                    if rec["chosen"] == "wave2_replacement_for_failed_pilot"),
                "excluded_gsms": len(excluded_gsms),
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
        "manifest_resolution": {
            "per_manifest": manifest_resolution,
            "n_blank_run_rows": sum(int(x["n_blank_run_rows"]) for x in manifest_resolution),
            "n_non_srr_run_rows": sum(int(x["n_non_srr_run_rows"]) for x in manifest_resolution),
            "n_resolved_gsms": sum(int(x["n_resolved_gsms"]) for x in manifest_resolution),
        },
        "exclusions": exclusions,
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
            "excluded_studies_ledger": str(out / "excluded_studies_ledger.tsv"),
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
    ap.add_argument("--exclude-studies", default="GSE151451",
                    help="comma-separated study IDs to hard-exclude before matrix QC")
    ap.add_argument("--exclude-gsms", default="",
                    help="optional comma-separated GSM IDs to hard-exclude")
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
        force=args.force, exclude_studies=args.exclude_studies,
        exclude_gsms=args.exclude_gsms,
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
