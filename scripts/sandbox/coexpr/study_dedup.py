#!/usr/bin/env python
"""Canonical study deduplication for the 260-sample AWS tomato pilot.

The 260 GSMs in ``tomato_full_qc_fingerprints.csv`` include 35 GSMs that appear
under more than one GSE (GEO SuperSeries / SubSeries overlaps).  A naive
``drop_duplicates('gsm', keep='first')`` therefore depends on metadata row order:
the same sample can be labelled with a SuperSeries GSE or one of its SubSeries
GSEs.  This module resolves the biological study deterministically:

1. For the requested GSMs, take the union of GSE memberships from the canonical
   sample table and the resolved pilot manifest.
2. Build a GSE-overlap graph: two GSEs are connected when at least one GSM is a
   member of both.  GSMs in the same connected component can never be split
   across a leave-one-study-out fold.
3. Assign each component a canonical study id: the member GSE containing the
   largest number of the requested GSMs (the SuperSeries / broadest series when
   one exists); ties are broken by lexicographically smallest GSE id.
4. Every GSM receives the canonical id of its component.

The resulting assignment is invariant to metadata row order and is what T19 uses
for M3 and the leave-one-study-out re-verification.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

QC = REPO_ROOT / "data" / "pilot_260" / "tomato_full_qc_fingerprints.csv"
CANON = REPO_ROOT / "data" / "canonical" / "tomato_samples_clean.csv"
MANIFEST = REPO_ROOT / "data" / "manifests" / "tomato_pilot_284_srr_resolved.csv"
OUT = REPO_ROOT / "tasks" / "inbox" / "T19_evidence_cards"


def _clean_gse_set(gses: Iterable[object] | None) -> list[str]:
    out = set()
    for g in gses or []:
        if g is None:
            continue
        s = str(g).strip()
        if not s or s.lower() in ("nan", "none"):
            continue
        out.add(s)
    return sorted(out)


def _manifest_path_list(manifest_path) -> list[Path]:
    """Normalise a single manifest path or a sequence of paths to a list."""
    if manifest_path is None:
        return []
    if isinstance(manifest_path, (str, Path)):
        return [Path(manifest_path)]
    return [Path(p) for p in manifest_path]


def _manifest_frames(manifest_df) -> list[pd.DataFrame]:
    """Accept one frame or a sequence of frames (single-frame API is T19)."""
    if manifest_df is None:
        return []
    if isinstance(manifest_df, pd.DataFrame):
        return [manifest_df]
    return list(manifest_df)


def collect_gsm_gse_sets(
    canonical_df: pd.DataFrame,
    manifest_df: pd.DataFrame | list | tuple | None = None,
    gsms: Iterable[str] | None = None,
) -> dict[str, list[str]]:
    """Union GSE memberships per GSM from the supplied metadata frames.

    Only the requested ``gsms`` are returned (when supplied).  Both input frames
    are treated as unordered multiset evidence: duplicate rows and repeated GSE
    memberships collapse to one set entry, so shuffling rows cannot change the
    result.
    """
    requested = None if gsms is None else [str(g) for g in gsms]
    keep = None if requested is None else set(requested)
    out: dict[str, set[str]] = defaultdict(set)
    if requested is not None:
        for g in requested:
            out[g]  # keep even GSMs with no GSE membership
    frames = [canonical_df] + _manifest_frames(manifest_df)
    for df in frames:
        if df is None or len(df) == 0:
            continue
        if "gsm" not in df.columns or "gse" not in df.columns:
            continue
        for gsm, gse in zip(df["gsm"].astype(str), df["gse"]):
            if keep is not None and gsm not in keep:
                continue
            for g in _clean_gse_set([gse]):
                out[gsm].add(g)
    return {str(k): sorted(v) for k, v in out.items()}


def _canonical_components(
    gsm_gse_sets: Mapping[str, Iterable[str]],
) -> list[dict]:
    """Connected components of the GSE-overlap graph, deterministically ordered."""
    memberships = {
        str(gsm): _clean_gse_set(gses)
        for gsm, gses in gsm_gse_sets.items()
    }
    gse_adj: dict[str, set[str]] = defaultdict(set)
    for gses in memberships.values():
        for i in range(len(gses)):
            for j in range(i + 1, len(gses)):
                gse_adj[gses[i]].add(gses[j])
                gse_adj[gses[j]].add(gses[i])
    # Ensure isolated GSE nodes are present.
    for gses in memberships.values():
        for g in gses:
            gse_adj.setdefault(g, set())
    visited: set[str] = set()
    components: list[set[str]] = []
    for start in sorted(gse_adj):
        if start in visited:
            continue
        stack = [start]
        comp: set[str] = set()
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            comp.add(node)
            stack.extend(sorted(gse_adj[node] - visited))
        components.append(comp)

    out = []
    for comp in components:
        counts = {
            g: sum(1 for gses in memberships.values() if g in gses)
            for g in comp
        }
        max_n = max(counts.values()) if counts else 0
        candidates = sorted([g for g, n in counts.items() if n == max_n])
        canonical_id = candidates[0]
        component_gsms = [gsm for gsm, gses in memberships.items()
                          if any(g in comp for g in gses)]
        bridge_gsms = [gsm for gsm in component_gsms if len(memberships[gsm]) > 1]
        warnings = []
        if len(comp) > 1 and len(bridge_gsms) == 1:
            warnings.append(
                f"component {canonical_id}: {len(comp)} GSEs are linked by a single "
                f"bridge GSM ({bridge_gsms[0]}); review whether this is a true "
                "SuperSeries or a cross-listing error")
        out.append({
            "canonical_study": canonical_id,
            "gses": sorted(comp),
            "gse_gsm_counts": {g: counts[g] for g in sorted(counts)},
            "n_gsm": sum(1 for gsm, gses in memberships.items()
                         if any(g in comp for g in gses)),
            "bridge_gsm_count": len(bridge_gsms),
            "warnings": warnings,
        })
    out.sort(key=lambda x: (x["canonical_study"], x["gses"]))
    return out


def canonical_study_gse_map(
    gsm_gse_sets: Mapping[str, Iterable[str]],
) -> dict[str, dict]:
    """Map canonical study id -> component metadata (GSE set and GSM count)."""
    return {
        rec["canonical_study"]: {
            "gses": rec["gses"],
            "gse_gsm_counts": rec["gse_gsm_counts"],
            "n_gsm": rec["n_gsm"],
            "bridge_gsm_count": rec["bridge_gsm_count"],
            "warnings": rec["warnings"],
        }
        for rec in _canonical_components(gsm_gse_sets)
    }


def study_boundary_report(gsm_gse_sets: Mapping[str, Iterable[str]]) -> dict:
    """Audit bridge strength and unassigned labels without changing study IDs.

    ``bridge_gsm_count`` is the number of GSMs in a component that belong to
    more than one GSE.  Components whose multiple GSEs are linked by only one
    such GSM get an explicit warning (a single metadata cross-list can join
    whole study groups).  GSMs with no GSE membership also get a warning: they
    are not evidence of independent biological studies.
    """
    components = _canonical_components(gsm_gse_sets)
    warnings = [warning for rec in components for warning in rec["warnings"]]
    unassigned = sorted(str(gsm) for gsm, gses in gsm_gse_sets.items()
                        if not _clean_gse_set(gses))
    for gsm in unassigned:
        warnings.append(
            f"UNASSIGNED_{gsm}: no GSE membership; do not count it as an "
            "independent canonical study without review")
    return {
        "components": {
            rec["canonical_study"]: {
                "gses": rec["gses"],
                "n_gsm": rec["n_gsm"],
                "bridge_gsm_count": rec["bridge_gsm_count"],
                "warnings": rec["warnings"],
            }
            for rec in components
        },
        "unassigned_gsms": unassigned,
        "warnings": warnings,
    }


def canonical_study_assignment(
    gsm_gse_sets: Mapping[str, Iterable[str]],
) -> dict[str, str]:
    """Deterministic GSM -> canonical study id assignment.

    GSMs sharing any connected GSE component receive the same id.  GSMs with no
    GSE membership get a unique ``UNASSIGNED_<gsm>`` label rather than being
    merged together.
    """
    comps = _canonical_components(gsm_gse_sets)
    gse_to_study: dict[str, str] = {}
    for rec in comps:
        for g in rec["gses"]:
            gse_to_study[g] = rec["canonical_study"]
    out: dict[str, str] = {}
    for gsm, gses in gsm_gse_sets.items():
        gses = _clean_gse_set(gses)
        if not gses:
            out[str(gsm)] = f"UNASSIGNED_{gsm}"
        else:
            ids = {gse_to_study[g] for g in gses}
            if len(ids) != 1:
                raise RuntimeError(f"internal error: GSM {gsm} spans components {sorted(ids)}")
            out[str(gsm)] = next(iter(ids))
    return out


def canonical_study_fingerprint(mapping: Mapping[str, str]) -> str:
    """Stable hash of a GSM->study map (row-order independent)."""
    text = "\n".join(f"{k}\t{v}" for k, v in sorted(mapping.items()))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def load_membership_frames(
    canonical_path: str | Path = CANON,
    manifest_path: str | Path = MANIFEST,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    canon = pd.read_csv(canonical_path, low_memory=False,
                        usecols=["gsm", "gse", "tissue_v2"])
    manifest = pd.read_csv(manifest_path, low_memory=False,
                           usecols=["gsm", "gse"])
    canon["gsm"] = canon["gsm"].astype(str)
    manifest["gsm"] = manifest["gsm"].astype(str)
    return canon, manifest


def load_manifest_frames(
    manifest_path: str | Path | list | tuple = MANIFEST,
) -> list[pd.DataFrame]:
    """Load one or more resolved-sample manifests (gsm/gse columns only)."""
    frames = []
    for p in _manifest_path_list(manifest_path):
        manifest = pd.read_csv(p, low_memory=False, usecols=["gsm", "gse"])
        manifest["gsm"] = manifest["gsm"].astype(str)
        frames.append(manifest)
    return frames


def build_gsm_gse_sets_from_files(
    gsms: Iterable[str] | None = None,
    canonical_path: str | Path = CANON,
    manifest_path: str | Path | list | tuple = MANIFEST,
) -> dict[str, list[str]]:
    canon = pd.read_csv(canonical_path, low_memory=False,
                        usecols=["gsm", "gse", "tissue_v2"])
    canon["gsm"] = canon["gsm"].astype(str)
    manifests = load_manifest_frames(manifest_path)
    return collect_gsm_gse_sets(canon, manifests, gsms)


def canonical_study_map_from_files(
    gsms: Iterable[str],
    canonical_path: str | Path = CANON,
    manifest_path: str | Path | list | tuple = MANIFEST,
) -> dict[str, str]:
    return canonical_study_assignment(
        build_gsm_gse_sets_from_files(gsms, canonical_path, manifest_path)
    )


def attach_canonical_studies(
    meta: pd.DataFrame,
    canonical_path: str | Path = CANON,
    manifest_path: str | Path | list | tuple = MANIFEST,
    gsm_col: str | None = None,
    study_col: str = "study",
) -> pd.DataFrame:
    """Replace ``meta[study_col]`` with canonical study ids.

    The previous label is preserved in ``study_original_gse``.  ``meta`` may
    carry GSMs either in a column (``gsm_col``) or in its index (the convention
    of ``coexpr_engine.load_metadata``).
    """
    if gsm_col is None:
        gsms = meta.index.astype(str).tolist()
    else:
        gsms = meta[gsm_col].astype(str).tolist()
    mapping = canonical_study_map_from_files(gsms, canonical_path, manifest_path)
    out = meta.copy()
    if study_col in out.columns and "study_original_gse" not in out.columns:
        out["study_original_gse"] = out[study_col].astype(str).to_numpy()
    out[study_col] = [mapping[str(g)] for g in gsms]
    return out


def audit_multi_gse_260(
    canonical_path: str | Path = CANON,
    manifest_path: str | Path = MANIFEST,
    qc_path: str | Path = QC,
) -> pd.DataFrame:
    """Return the audit table of the 35 multi-GSE GSMs in the 260-sample pilot."""
    qc = pd.read_csv(qc_path, usecols=["gsm"])
    gsms = qc["gsm"].astype(str).tolist()
    gsm_sets = build_gsm_gse_sets_from_files(gsms, canonical_path, manifest_path)
    study_map = canonical_study_assignment(gsm_sets)
    comp_map = canonical_study_gse_map(gsm_sets)
    canon, _manifest = load_membership_frames(canonical_path, manifest_path)
    canon = canon[canon["gsm"].isin(set(gsms))]
    first = canon.drop_duplicates("gsm", keep="first").set_index("gsm")
    last = canon.drop_duplicates("gsm", keep="last").set_index("gsm")
    rows = []
    for gsm in sorted(gsms):
        gses = gsm_sets.get(gsm, [])
        if len(gses) <= 1:
            continue
        canon_study = study_map[gsm]
        comp = comp_map[canon_study]
        rows.append({
            "gsm": gsm,
            "n_gse": len(gses),
            "gse_memberships": ";".join(gses),
            "canonical_study": canon_study,
            "canonical_study_gses": ";".join(comp["gses"]),
            "canonical_study_n_gse": len(comp["gses"]),
            "canonical_study_n_gsm": comp["n_gsm"],
            "canonical_study_bridge_gsm_count": comp.get("bridge_gsm_count", 0),
            "canonical_study_warnings": ";".join(comp.get("warnings", [])),
            "canonical_first_row_gse": (
                first["gse"].get(gsm) if gsm in first.index else ""),
            "canonical_last_row_gse": (
                last["gse"].get(gsm) if gsm in last.index else ""),
            "tissue_v2": (
                first["tissue_v2"].get(gsm) if gsm in first.index else ""),
        })
    return pd.DataFrame(rows).sort_values("gsm").reset_index(drop=True)


def canonical_study_table_260(
    canonical_path: str | Path = CANON,
    manifest_path: str | Path = MANIFEST,
    qc_path: str | Path = QC,
) -> pd.DataFrame:
    """Full 260-row GSM -> canonical study table (useful for downstream joins)."""
    qc = pd.read_csv(qc_path, usecols=["gsm"])
    gsms = qc["gsm"].astype(str).tolist()
    gsm_sets = build_gsm_gse_sets_from_files(gsms, canonical_path, manifest_path)
    study_map = canonical_study_assignment(gsm_sets)
    comp_map = canonical_study_gse_map(gsm_sets)
    rows = []
    for gsm in sorted(gsms):
        gses = gsm_sets.get(gsm, [])
        cid = study_map[gsm]
        comp = comp_map.get(cid, {"gses": [], "n_gsm": 0})
        rows.append({
            "gsm": gsm,
            "n_gse": len(gses),
            "gse_memberships": ";".join(gses),
            "canonical_study": cid,
            "canonical_study_gses": ";".join(comp["gses"]),
            "canonical_study_n_gsm": comp["n_gsm"],
        })
    return pd.DataFrame(rows).sort_values("gsm").reset_index(drop=True)


def row_shuffle_invariance(
    n_shuffles: int = 10,
    seed: int = 20261216,
    canonical_path: str | Path = CANON,
    manifest_path: str | Path = MANIFEST,
    qc_path: str | Path = QC,
) -> dict:
    """Shuffle metadata rows ``n_shuffles`` times and verify the mapping is invariant."""
    qc = pd.read_csv(qc_path, usecols=["gsm"])
    gsms = qc["gsm"].astype(str).tolist()
    canon, manifest = load_membership_frames(canonical_path, manifest_path)
    base_sets = collect_gsm_gse_sets(canon, manifest, gsms)
    base_map = canonical_study_assignment(base_sets)
    base_fp = canonical_study_fingerprint(base_map)
    base_studies = len(set(base_map.values()))
    base_partition = hashlib.sha256(
        repr(sorted((s, tuple(sorted(g for g, v in base_map.items() if v == s)))
                    for s in set(base_map.values()))).encode()
    ).hexdigest()
    rng = np.random.default_rng(seed)
    identical = True
    counts_equal = True
    partitions_equal = True
    per_shuffle = []
    for i in range(n_shuffles):
        c2 = canon.iloc[rng.permutation(len(canon))].reset_index(drop=True)
        m2 = manifest.iloc[rng.permutation(len(manifest))].reset_index(drop=True)
        sets2 = collect_gsm_gse_sets(c2, m2, gsms)
        map2 = canonical_study_assignment(sets2)
        fp2 = canonical_study_fingerprint(map2)
        n2 = len(set(map2.values()))
        part2 = hashlib.sha256(
            repr(sorted((s, tuple(sorted(g for g, v in map2.items() if v == s)))
                        for s in set(map2.values()))).encode()
        ).hexdigest()
        identical &= (fp2 == base_fp and map2 == base_map)
        counts_equal &= (n2 == base_studies)
        partitions_equal &= (part2 == base_partition)
        per_shuffle.append({
            "shuffle": i, "fingerprint": fp2,
            "n_studies": n2, "mapping_equal": map2 == base_map,
            "partition_equal": part2 == base_partition,
        })
    return {
        "n_shuffles": int(n_shuffles),
        "seed": int(seed),
        "n_samples": int(len(gsms)),
        "n_canonical_studies": int(base_studies),
        "fingerprint": base_fp,
        "partition_fingerprint": base_partition,
        "identical_mapping": bool(identical),
        "identical_study_count": bool(counts_equal),
        "identical_partition": bool(partitions_equal),
        "boundary_warnings": study_boundary_report(base_sets)["warnings"],
        "per_shuffle": per_shuffle,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default=str(OUT))
    ap.add_argument("--shuffles", type=int, default=10)
    ap.add_argument("--seed", type=int, default=20261216)
    args = ap.parse_args(argv)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    audit = audit_multi_gse_260()
    audit.to_csv(out / "multi_gse_audit_260.csv", index=False, encoding="utf-8-sig")
    full = canonical_study_table_260()
    full.to_csv(out / "canonical_study_map_260.csv", index=False, encoding="utf-8-sig")
    check = row_shuffle_invariance(n_shuffles=args.shuffles, seed=args.seed)
    (out / "study_dedup_shuffle_invariance.json").write_text(
        json.dumps(check, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"multi-GSE GSMs: {len(audit)}")
    print(f"canonical studies: {check['n_canonical_studies']}")
    print(f"shuffle invariance: mapping={check['identical_mapping']} "
          f"study_count={check['identical_study_count']} "
          f"partition={check['identical_partition']} over {args.shuffles} shuffles")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
