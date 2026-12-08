"""T09b-audit follow-up: the low-mapping gate that nothing in the repo had.

The audit of 8227cb0 found that ``salmon_percent_mapped`` was recorded and
displayed but never gated on, so the two Micro-Tom runs mapping at 0.0028%
travelled all the way to the panel and were only removed by hand. These tests
lock the replacement helper's behaviour.
"""

from __future__ import annotations

from scripts.sandbox.qc.flag_low_mapping import (
    DEFAULT_MIN_MAPPED,
    collect_qc,
    flag_low_mapping,
)


def _payload(gsm: str, mapped) -> dict:
    return {"gsm": gsm, "salmon_percent_mapped": mapped}


class TestFlagLowMapping:
    def test_broken_samples_are_flagged(self):
        qc = {
            "GOOD1": _payload("GOOD1", 74.6),
            "GOOD2": _payload("GOOD2", 85.3),
            "BROKEN1": _payload("BROKEN1", 0.0028),
            "BROKEN2": _payload("BROKEN2", 0.0023),
        }
        res = flag_low_mapping(qc, min_mapped=5.0)
        assert res["n_passed"] == 2 and res["n_flagged"] == 2
        assert {r["gsm"] for r in res["flagged"]} == {"BROKEN1", "BROKEN2"}
        # sorted worst-first so the worst offender is at index 0
        assert res["flagged"][0]["gsm"] == "BROKEN2"

    def test_threshold_is_inclusive_below(self):
        qc = {"EDGE": _payload("EDGE", 5.0), "JUST_BELOW": _payload("JUST_BELOW", 4.999)}
        res = flag_low_mapping(qc, min_mapped=5.0)
        assert res["passed"] == ["EDGE"]
        assert [r["gsm"] for r in res["flagged"]] == ["JUST_BELOW"]

    def test_missing_rate_is_not_a_pass(self):
        """Absence of evidence must not silently pass a sample."""
        qc = {"NORATE": {"gsm": "NORATE"}, "BAD": _payload("BAD", "not-a-number")}
        res = flag_low_mapping(qc, min_mapped=5.0)
        assert res["n_passed"] == 0
        assert set(res["missing"]) == {"NORATE", "BAD"}

    def test_none_rate_is_missing(self):
        res = flag_low_mapping({"X": _payload("X", None)}, min_mapped=5.0)
        assert res["missing"] == ["X"] and res["n_passed"] == 0

    def test_default_threshold_is_sane(self):
        assert 0 < DEFAULT_MIN_MAPPED <= 10

    def test_empty_input(self):
        res = flag_low_mapping({}, min_mapped=5.0)
        assert res["n_total"] == 0 and res["n_flagged"] == 0


class TestCollectQc:
    def test_reads_nested_qc_summaries(self, tmp_path):
        import json
        for gsm, mapped in (("GSM1", 74.6), ("GSM2", 0.0028)):
            d = tmp_path / gsm
            d.mkdir()
            (d / f"{gsm}_qc_summary.json").write_text(
                json.dumps({"gsm": gsm, "salmon_percent_mapped": mapped}),
                encoding="utf-8")
        qc = collect_qc(tmp_path)
        assert set(qc) == {"GSM1", "GSM2"}
        res = flag_low_mapping(qc, min_mapped=5.0)
        assert res["passed"] == ["GSM1"]
        assert [r["gsm"] for r in res["flagged"]] == ["GSM2"]

    def test_bad_json_is_skipped_not_fatal(self, tmp_path):
        d = tmp_path / "X"
        d.mkdir()
        (d / "X_qc_summary.json").write_text("{not json", encoding="utf-8")
        assert collect_qc(tmp_path) == {}
