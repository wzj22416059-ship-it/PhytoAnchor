# Task T22 (`M1`): Independent Read-Only Repository Audit & Clean-Worktree Reproducibility Check

- **Task-ID**: `T22_m1_repo_audit`
- **Target-Agent**: `pc-deepseek` (acting as **Independent Checker**)
- **Priority**: P0 (`M1` of `BENCHMARK_PROTOCOL.md`)
- **Base Commit to Audit**: `0dc1d9d` (`origin/main`)
- **Mode**: **STRICTLY READ-ONLY** on all repository source/data/doc files! Do **NOT** modify `scripts/`, `tests/`, `data/`, `PROJECT_STATE.md`, `README.md`, or `docs/`.
- **Allowed Write Paths**: `tasks/inbox/T22_m1_repo_audit/` and `board/CHANNEL.jsonl` ONLY.
- **Forbidden**: Do NOT invent new `M2` comparability thresholds; do NOT tune parameters; do NOT inspect or download any private unpublished data or held-out FASTQs.

---

## Objective
Produce an independent, evidence-backed audit answering: *"Can a stranger clone `PhytoAnchor` at `0dc1d9d`, verify every headline claim, and run every script without hidden assumptions or missing dependencies?"*

## Required Checks (6 Items)

1. **Clean-Worktree Reproducibility (`pytest`)**:
   - Run `python scripts/sandbox/qc/preflight_selfaudit.py --repro-commit 0dc1d9d --claimed "273 passed / 11 skipped"` (and note the actual `passed / skipped / failed` count plus exact Python/OS/package versions and whether `salmon`/`minimap2`/`bcftools` are required or skipped).
   - List every single `skipped` test and its exact skip reason.
   - Check why `T21` commit `0dc1d9d` reported `273 passed / 11 skipped` vs. any discrepancy with actual test count in `tests/` (note: if running inside `0dc1d9d` clean worktree without local untracked `test_il_pan_benchmark.py`, explain the exact count delta!).

2. **Claim-to-Evidence Traceability Matrix (`audit_claim_traceability.tsv`)**:
   - For every major completed row in `PROJECT_STATE.md` (especially `T01`, `T07b`, `T09b`, `T14`, `T16`, `T18`, `T19`) **plus** `T20` (`b7f05ae` / `0ffbed1`) and `T21` (`0dc1d9d`), record:
     `task_id | claim_summary | source_doc_line | input_files_exist | script_path | exact_params_recorded | output_file_exists | stat_test_verified | status (VERIFIED|PARTIAL|BROKEN|MISSING_RECEIPT) | notes`
   - Flag any claim in `README.md` or `PROJECT_STATE.md` whose numeric value cannot be directly traced to a committed artifact.

3. **Unreconciled `T20` & `T21` Code/Doc Audit (Prep for `tasks/verified/`)**:
   - Inspect `tasks/inbox/T20_*`, `scripts/sandbox/coexpr/{evidence_cards.py,query_coexpr_card.py,merge_wave2_and_run_cards.py}`, and `tests/test_wave2_merge.py`: confirm `r_within_shrunk`, `r_within_lcb90`, tier logic, `GSE151451` strict separation, and `Solyc12g006820 != SlASAT1` guard.
   - Inspect `tasks/inbox/T21_il_pan_v2/`, `scripts/sandbox/il_pan/{build_dual_parent_pantranscriptome.py,parse_il_pan_quant.py,run_il_pan_salmon.sh,README.md}`, and `tests/test_il_pan.py`:
     - Specifically check `select_transcripts_for_two_pass()` (`parse_il_pan_quant.py` ~L780–803): document exact behavior on (a) `is_pav` LA0716 transcripts outside `BB` blocks and (b) unpaired `M82` PAV transcripts inside `BB` blocks!
     - Check whether `scripts/sandbox/il_pan/README.md` and `README.md` are out of date relative to `T21` CLI flags (`--homolog-links`, `--subsample-reads`, `--two-pass`, `il_unified_gene_counts*.tsv`).
     - Check `run_il_pan_salmon.sh` with `bash -n` (and `scripts/cloud/*.sh` with `bash -n`).

4. **Linter, Preflight & Retracted-Claims Sweep**:
   - Run `scripts/sandbox/manuscript_tables/lint_retracted_claims.py` and `scripts/sandbox/qc/preflight_selfaudit.py --report` across `README.md`, `PROJECT_STATE.md`, and `tasks/inbox/T20_*` / `tasks/inbox/T21_*` reports.
   - Confirm `data/manifests/tomato_wave2_summary.json` matches actual row/unique-GSM/SRR counts in `data/manifests/tomato_wave2_trichome_pericarp_il_srr_resolved.csv` and verify overlap with `tomato_pilot_284_srr_resolved.csv` (check exact overlap count!).

5. **Stranger-Run / Packaging & Privacy Hygiene Check**:
   - Scan `scripts/` imports to list all third-party Python packages and external binaries required (check if `requirements.txt` / `environment.yml` / `pyproject.toml` exists and matches `HANDOFF_ENV_SETUP.md`).
   - Run a read-only `git grep` check across tracked files at `0dc1d9d` for hardcoded absolute paths (`C:\`, `D:\`, `F:\`, `G:\`, `/home/`), private IPs, tokens/secrets, or untracked sensitive folder patterns missing from `.gitignore`.

6. **Logic / Scientific-Validity Red-Team Check**:
   - Identify at least 3 subtle cases where code may be *"technically bug-free yet risks mis-answering the claimed scientific question"* (e.g., silent denominator drift, implicit assumptions in `two-pass-crop`, `study_dedup.py` edge cases, or `merge_wave2_and_run_cards.py` duplicate-GSM handling).

---

## Required Deliverables (`tasks/inbox/T22_m1_repo_audit/`)
1. `REPORT_T22_M1_AUDIT.md` — structured summary with **Severity-Ranked Defect List** (`P0-Blocker` / `P1-High` / `P2-Medium` / `P3-Low`), recommended minimal patches (described only, do NOT edit source files), and clean-worktree `pytest` output. Must pass `preflight_selfaudit.py --report`.
2. `audit_claim_traceability.tsv` — full claim-to-evidence matrix.
3. `audit_defects.json` — machine-readable defect list (`id, severity, category, file, line, summary, fix_needed_before`).
4. `metrics.json` — counts of claims verified/partial/broken, tests passed/skipped/failed, defects by severity, wave2-vs-pilot GSM overlap, bash syntax checks.

Commit ONLY `tasks/inbox/T22_m1_repo_audit/` (+ optional `board/CHANNEL.jsonl` post) on top of `origin/main` (if pushing, use `git pull --rebase origin main` first) and reply with the 4-line closing block.
