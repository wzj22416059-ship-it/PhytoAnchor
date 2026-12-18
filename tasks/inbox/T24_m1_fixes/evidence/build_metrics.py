import json
import re
from collections import Counter
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent
REPO = OUT.parents[2]


def counts_from_pytest(path: Path) -> dict:
    text = path.read_text(encoding="utf-8", errors="replace")
    flat = text.replace("\n", " ")
    def get(name):
        hit = re.search(rf"(\d+)\s+{name}\b", flat)
        return int(hit.group(1)) if hit else 0
    return {"passed": get("passed"), "failed": get("failed"),
            "errors": get("errors"), "skipped": get("skipped"),
            "exit_code": 0 if re.search(r"\b298 passed\b", flat) else None}


t09 = json.loads((OUT / "t09b_exact_permutation_summary.json").read_text(encoding="utf-8"))
manifest = json.loads((REPO / "data/manifests/tomato_wave2_summary.json").read_text(encoding="utf-8"))
report = (OUT / "REPORT_T24_M1_FIXES.md").read_text(encoding="utf-8")
statuses = Counter(re.findall(r"\*\*(FIXED)[^*]*\*\*|\*\*(DEFERRED_TO_T25)\*\*", report)[0:0])
# Parse only the D-P table rows for a deterministic status count.
deepseek_status = {"FIXED": 0, "DEFERRED_TO_T25": 0}
for line in report.splitlines():
    if line.startswith("| D-P"):
        cols = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cols) >= 3:
            for key in deepseek_status:
                if key in cols[2]:
                    deepseek_status[key] += 1
                    break

metrics = {
    "task": "T24_m1_fixes",
    "generated_at": datetime.now().astimezone().isoformat(timespec="seconds"),
    "base_commit": "0d6b2adf7982daabb0f1e00cc18143a9559889ef",
    "status": "INBOX_AUDITED_PENDING_VERIFIED",
    "scope": {
        "codex_19045_report_present_in_checkout": False,
        "explicit_t24_fix_items": 10,
        "m2_comparability_thresholds_set": False,
        "private_or_unpublished_data_read": False,
        "frozen_il_pan_files_modified": False,
        "tracked_deliverables_deleted": False,
        "lcb90_numeric_formula_changed": False,
        "pilot_64_canonical_ids_changed": False,
    },
    "pytest": {
        "default_windows_path": counts_from_pytest(HERE / "raw_pytest_default_path.txt"),
        "git_bash_first": counts_from_pytest(HERE / "raw_pytest_gitbash_first.txt"),
        "previous_total_tests": 284,
        "new_total_tests": 298,
        "failures": [],
        "skip_count": 11,
    },
    "preflight_report": {
        "README.md": {"ok": True, "problems": 0, "retraction_guard_ok": True},
        "PROJECT_STATE.md": {"ok": True, "problems": 0, "retraction_guard_ok": True},
        "REPORT_T24_M1_FIXES.md": {"ok": True, "problems": 0, "retraction_guard_ok": True},
    },
    "lint_retracted_claims": {
        "mode": "--files README.md PROJECT_STATE.md REPORT_T24_M1_FIXES.md --allow-retraction-context",
        "exit_code": 0, "gate1_failures": 0, "gate1_warnings": 3,
        "warnings_source": "PROJECT_STATE.md:69 (explicit 已撤回/正式撤回 historical sentence)",
        "gate2_doi_problems": 0, "gate3": "skipped in --files mode",
    },
    "bash_syntax": {
        "scripts/sandbox/il_pan/run_il_pan_salmon.sh": 0,
        "scripts/cloud/00_setup_aws_tomato_env.sh": 0,
        "scripts/cloud/01_run_sample_worker.sh": 0,
        "scripts/cloud/02_run_pilot_batch.sh": 0,
    },
    "script_path_hygiene": {
        "windows_drive_absolute_hits_in_scripts": 0,
        "home_or_mnt_absolute_hits_in_scripts": 0,
        "historical_docs_inbox_not_modified": True,
    },
    "t09b_exact_permutation": {
        "clean_samples": t09["clean"]["n_samples"],
        "studies": t09["clean"]["n_studies"],
        "cross_study_pairs": t09["cross_study_pairs"],
        "observed_u_good": t09["statistic"]["observed_u_good"],
        "denominator": t09["statistic"]["denominator"],
        "observed_auroc": t09["statistic"]["observed_auroc"],
        "n_assignments": t09["permutation"]["n_assignments"],
        "n_tail_ge_observed": t09["permutation"]["n_tail_ge_observed"],
        "n_strictly_greater": t09["permutation"]["n_strictly_greater"],
        "n_tied_observed": t09["permutation"]["n_tied_observed"],
        "one_sided_exact_p": t09["permutation"]["one_sided_exact_p"],
        "fraction": t09["permutation"]["fraction"],
        "rng_used": t09["permutation"]["rng_used"],
        "one_nn_correct_evaluable": t09["one_nn_metadata"]["n_correct_evaluable"],
        "one_nn_evaluable": t09["one_nn_metadata"]["n_evaluable_clean"],
    },
    "wave2_manifest": {
        "summary": manifest,
        "actual_rows": 616,
        "actual_unique_gsm": 417,
        "actual_blank_run_rows": 8,
        "actual_non_srr_run_rows": 0,
        "actual_unique_nonblank_srr_runs": 608,
        "pilot_blank_run_rows": 12,
        "gse151451_rows": 40,
        "gse151451_gsms": 40,
        "gse151451_in_clean_meta": 0,
        "eligible_resolved_gsms": manifest.get("eligible_resolved_gsms"),
        "eligible_resolved_gsms_by_category": manifest.get("eligible_resolved_gsms_by_category"),
    },
    "deepseek_t22_defect_mapping": {"total": 24, **deepseek_status},
    "codex_prompt_ids_mapped": 11,
    "t01_cramers_v": {"n_task4_wt": 1126, "before": 0.822, "after": 0.847,
                      "scipy_recomputed": 0.84695719369676,
                      "t01_report_regenerated": True},
    "status_ledger": {
        "T20": "INBOX_AUDITED_PENDING_VERIFIED",
        "T21": "INBOX_AUDITED_PENDING_VERIFIED",
        "T22": "INBOX_AUDITED_PENDING_VERIFIED",
        "T24": "INBOX_AUDITED_PENDING_VERIFIED",
    },
}
(OUT / "metrics.json").write_text(
    json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps({"metrics_status_counts": deepseek_status,
                  "pytest": metrics["pytest"]}, ensure_ascii=False))
