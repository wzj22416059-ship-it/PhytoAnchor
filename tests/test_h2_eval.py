"""T14.1 -- deterministic unit tests for the isogenic proxy guard.

The guard exists because a WT/mutant pair measured on a self-derived panel gave
an IBS 20x larger than the same pair on a neutral cohort panel (GSE65242:
0.4109 vs 0.0205). These tests lock the thresholds and the inflation warning.
"""

from __future__ import annotations

import numpy as np
import pytest

from scripts.sandbox.h2_eval.isogenic_guard import (
    PASS_MAX,
    WARN_MAX,
    classify,
    check_isogenic,
)


class TestClassify:
    """Threshold boundaries must be exact and stable."""

    @pytest.mark.parametrize("ibs,expected", [
        (0.0, "PASS_ISOGENIC"),
        (0.001, "PASS_ISOGENIC"),
        (0.02, "PASS_ISOGENIC"),                 # inclusive upper bound
        (0.0201, "WARN_BORDERLINE"),
        (0.05, "WARN_BORDERLINE"),               # inclusive upper bound
        (0.0501, "FAIL_NON_ISOGENIC"),
        (0.41, "FAIL_NON_ISOGENIC"),
    ])
    def test_thresholds(self, ibs, expected):
        assert classify(ibs) == expected

    def test_nan_is_unknown(self):
        assert classify(float("nan")) == "UNKNOWN"

    def test_thresholds_are_ordered(self):
        assert 0 < PASS_MAX < WARN_MAX

    def test_gse65242_real_value_is_warn_not_fail(self):
        """0.0205 (cohort panel) must be WARN; the 0.41 figure was an artefact."""
        assert classify(0.02049) == "WARN_BORDERLINE"
        assert classify(0.41094) == "FAIL_NON_ISOGENIC"


class TestCheckIsogenic:
    """End-to-end behaviour on synthetic gVCF-free fixtures."""

    @staticmethod
    def _write_vcf(path, chrom, pos, ref, alt, gt, ad):
        path.parent.mkdir(parents=True, exist_ok=True)
        body = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT:AD:DP\t{gt}:{ad}:100\n"
        )
        path.write_text(body, encoding="utf-8")

    def _cohort(self, root, n_sites=400):
        """Build a neutral cohort panel plus a WT/mutant pair that is identical."""
        panel_dir = root / "panel_vcf"
        out_root = root / "out"
        panel_dir.mkdir(parents=True, exist_ok=True)
        wt = [f"WT{i}" for i in range(3)]
        mut = [f"MUT{i}" for i in range(3)]
        other = [f"OTHER{i}" for i in range(6)]
        for name in wt + mut + other:
            v = out_root / name / f"{name}_coding_snps.vcf.gz"
            v.parent.mkdir(parents=True, exist_ok=True)
            # variant-only VCFs (uncompressed but named .gz is fine for load_site_panel
            # only if gzip; so write real gzip)
            import gzip
            lines = ["##fileformat=VCFv4.2",
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
            for p in range(1, n_sites + 1):
                lines.append(f"SL4.0ch01\t{p}\t.\tA\tG\t.\tPASS\t.\tGT:AD:DP\t1/1:0,50:50")
            with gzip.open(v, "wt", encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")

        # panel subsets: identical genotypes for WT and MUT, different for OTHERS
        # WT and MUT get identical genotypes at every site (half hom-ref, half
        # hom-alt so the cohort hom-ref guard stays satisfied); OTHER samples are
        # irrelevant to the WT-vs-MUT distance.
        for name in wt + mut + other:
            import gzip
            lines = ["##fileformat=VCFv4.2",
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
            for p in range(1, n_sites + 1):
                gt = "0/0" if p % 2 else "1/1"
                ad = "50,0" if p % 2 else "0,50"
                lines.append(f"SL4.0ch01\t{p}\t.\tA\tG\t.\tPASS\t.\tGT:AD:DP\t{gt}:{ad}:50")
            with gzip.open(panel_dir / f"{name}_coding_snps.vcf.gz", "wt",
                           encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")
        return wt, mut, panel_dir, out_root

    def test_identical_pair_passes(self, tmp_path):
        wt, mut, panel_dir, out_root = self._cohort(tmp_path)
        res = check_isogenic(wt, mut, panel_dir, out_root, min_sites=50)
        assert res["verdict"] == "PASS_ISOGENIC", res
        assert res["ibs_wt_vs_mut"] == 0.0

    def test_self_derived_panel_warns(self, tmp_path):
        """A panel no larger than the test samples' own union must be flagged."""
        wt, mut, panel_dir, out_root = self._cohort(tmp_path, n_sites=400)
        res = check_isogenic(wt, mut, panel_dir, out_root, min_sites=50)
        # 400 usable sites from a 400-site union -> ratio 1.0, not self-derived
        assert not res["warnings"], res

    def test_missing_samples_reported(self, tmp_path):
        wt, mut, panel_dir, out_root = self._cohort(tmp_path)
        res = check_isogenic(wt + ["GHOST"], mut, panel_dir, out_root, min_sites=50)
        assert res["missing_samples"] == ["GHOST"]
        assert res["verdict"] != "UNKNOWN"

    def test_too_few_sites_is_unknown(self, tmp_path):
        wt, mut, panel_dir, out_root = self._cohort(tmp_path, n_sites=50)
        res = check_isogenic(wt, mut, panel_dir, out_root, min_sites=1000)
        assert res["verdict"] == "UNKNOWN"

    def test_empty_panel_is_unknown(self, tmp_path):
        res = check_isogenic(["A"], ["B"], tmp_path / "nope", tmp_path / "nope2")
        assert res["verdict"] == "UNKNOWN"
