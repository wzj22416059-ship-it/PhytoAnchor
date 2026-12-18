"""Tests for the pre-flight self-audit.

Each check exists because of one specific mistake that reached a report:

* fold_power          -- T07a's 6-fold LOSO where 5 folds were single-class
* panel_provenance    -- T12.1's 0.41 IBS measured on a self-derived panel
* claim_reproducible  -- an audit that disputed "91 passed" without checking out
                         the commit
* report_text         -- metrics quoted in prose with no fold count or n
"""

from __future__ import annotations

import pytest

from scripts.sandbox.qc import preflight_selfaudit as ps
from scripts.sandbox.qc.preflight_selfaudit import (
    MIN_FOLDS,
    SELF_DERIVED_RATIO,
    check_fold_power,
    check_panel_provenance,
    check_claim_reproducible,
    check_report_text,
    check_retraction_guard,
    parse_claim,
)


class TestFoldPower:
    def test_single_fold_mean_is_flagged(self):
        """T07a shape: one scorable fold reported as if it were many."""
        res = check_fold_power([{"method": "tsp_rank", "n_folds": 1, "f1": 0.1765}])
        assert not res["ok"]
        assert res["problems"][0]["label"] == "tsp_rank"

    def test_zero_folds_is_flagged(self):
        res = check_fold_power([{"method": "pxn", "n_folds": 0}])
        assert not res["ok"]

    def test_two_folds_passes(self):
        res = check_fold_power([{"method": "ok", "n_folds": MIN_FOLDS}])
        assert res["ok"]

    def test_missing_fold_key_is_skipped_not_failed(self):
        res = check_fold_power([{"method": "no_fold_column", "f1": 0.9}])
        assert res["ok"] and res["rows_checked"] == 0

    def test_non_integer_fold_count_is_flagged(self):
        res = check_fold_power([{"method": "bad", "n_folds": "many"}])
        assert not res["ok"]

    def test_real_t09b_shape(self):
        """R2 legitimately had 8 scorable folds; that must pass."""
        res = check_fold_power([{"method": "R2_drop_paralog", "n_folds": 8}])
        assert res["ok"]


class TestPanelProvenance:
    def test_self_derived_panel_is_flagged(self):
        """GSE65242 shape: 1231 usable sites from a 1231-site self union."""
        res = check_panel_provenance(1231, 1231)
        assert not res["ok"] and res["self_derived"]
        assert "inflated" in res["reason"]

    def test_neutral_cohort_panel_passes(self):
        """14-sample cohort panel vs 6-sample union: clearly not self-derived."""
        res = check_panel_provenance(400, 3000)
        assert res["ok"] and not res["self_derived"]

    def test_threshold_boundary(self):
        union = 1000
        at = int(union * SELF_DERIVED_RATIO)
        assert not check_panel_provenance(at, union)["ok"]
        assert check_panel_provenance(at - 1, union)["ok"]

    def test_zero_union_is_rejected(self):
        assert not check_panel_provenance(100, 0)["ok"]


class TestParseClaim:
    @pytest.mark.parametrize("text", [
        "91 passed / 11 skipped",
        "91 passed, 11 skipped",
        "= 91 passed / 11 skipped in 8.26s",
    ])
    def test_variants(self, text):
        assert parse_claim(text) == (91, 11)

    def test_no_claim(self):
        assert parse_claim("no numbers here") is None


class TestReportText:
    def test_metric_without_n_is_flagged(self):
        text = "the AUROC is 0.9398 which is excellent"
        res = check_report_text(text)
        assert not res["ok"] and res["problems"][0]["line"] == 1

    def test_metric_with_fold_count_passes(self):
        text = "AUROC 0.9398 across 6 folds"
        assert check_report_text(text)["ok"]

    def test_metric_with_n_passes(self):
        text = "LOSO 0.434 with n=23 samples"
        assert check_report_text(text)["ok"]

    def test_prose_without_metrics_is_clean(self):
        assert check_report_text("just prose, no numbers")["ok"]

    @pytest.mark.parametrize("text", [
        "AUROC 0.9398 across 17 折",
        "LOSO 0.434 across 23 样本",
        "AUROC 0.9398 across 4 例",
        "AUROC 0.9398 across 7 研究",
        "AUROC 0.9398 across 28 对",
        "AUROC 0.9398 with n＝23",
    ])
    def test_chinese_and_fullwidth_fold_hints_pass(self, text):
        assert check_report_text(text)["ok"]


class TestClaimReproducible:
    @staticmethod
    def _stub(monkeypatch, **overrides):
        actual = {"passed": 273, "skipped": 11, "failed": 0, "errors": 0,
                  "returncode": 0}
        actual.update(overrides)
        monkeypatch.setattr(ps, "run_pytest_at", lambda commit: dict(actual))

    def test_clean_matching_run_is_ok(self, monkeypatch):
        self._stub(monkeypatch)
        result = check_claim_reproducible("abc", "273 passed / 11 skipped")
        assert result["ok"] is True
        assert result["actual"]["failed"] == 0 and result["actual"]["errors"] == 0

    def test_failed_count_makes_claim_not_ok(self, monkeypatch):
        self._stub(monkeypatch, failed=1, returncode=1)
        assert check_claim_reproducible("abc", "273 passed / 11 skipped")["ok"] is False

    def test_errors_count_makes_claim_not_ok(self, monkeypatch):
        self._stub(monkeypatch, errors=1, returncode=1)
        assert check_claim_reproducible("abc", "273 passed / 11 skipped")["ok"] is False

    def test_nonzero_returncode_makes_claim_not_ok(self, monkeypatch):
        self._stub(monkeypatch, returncode=1)
        assert check_claim_reproducible("abc", "273 passed / 11 skipped")["ok"] is False


class TestRetractionGuardMarkdown:
    def test_backticked_negation_is_accepted(self):
        assert check_retraction_guard("`Solyc12g006820` 非 `SlASAT1`")["ok"]

    def test_unnegated_claim_is_still_rejected(self):
        assert not check_retraction_guard("`Solyc12g006820` is a `SlASAT1` candidate")["ok"]
