"""T24: generic --files mode and withdrawal-context downgrade for the linter."""

from __future__ import annotations

from scripts.sandbox.manuscript_tables import lint_retracted_claims as lint


def test_files_mode_rejects_retracted_number_without_context(tmp_path, capsys):
    report = tmp_path / "report.md"
    report.write_text("The withdrawn metric is 84.5% of snapshots.\n", encoding="utf-8")
    rc = lint.main(["--files", str(report)])
    out = capsys.readouterr().out
    assert rc == 1
    assert "gate 3: skipped" in out
    assert "LINTER FAIL" in out


def test_allow_retraction_context_downgrades_to_warning(tmp_path, capsys):
    report = tmp_path / "report.md"
    report.write_text("历史记录：已撤回 84.5% 误算；正式撤回 0.434 与 13×。\n",
                      encoding="utf-8")
    rc = lint.main(["--files", str(report), "--allow-retraction-context"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "WARNING:" in out and "withdrawal context" in out
    assert "gate 3: skipped" in out
    assert "LINTER OK" in out


def test_files_mode_clean_file_passes_without_a_manuscript_kit(tmp_path, capsys):
    report = tmp_path / "report.md"
    report.write_text("No withdrawn claims here.\n", encoding="utf-8")
    rc = lint.main(["--files", str(report)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "0 failures" in out and "0 warning(s)" in out
