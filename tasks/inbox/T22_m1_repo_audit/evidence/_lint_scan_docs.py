import importlib.util
import json
from pathlib import Path

repo = Path.cwd()
mod_path = repo / "scripts/sandbox/manuscript_tables/lint_retracted_claims.py"
spec = importlib.util.spec_from_file_location("lint_retracted_claims", mod_path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
targets = [
    repo / "README.md",
    repo / "PROJECT_STATE.md",
    repo / "tasks/inbox/T20_evidence_cards_v2/REPORT_T20_EVIDENCE_CARDS_V2.md",
    repo / "tasks/inbox/T21_il_pan_v2/REPORT_T21_IL_PAN_V2.md",
]
print(json.dumps({"_note": "direct module gate_retracted + gate_dois only; gate_numbers requires a T13 manuscript kit"}, ensure_ascii=False))
for path in targets:
    hits = mod.gate_retracted([path])
    doi_problems, n_doi = mod.gate_dois([path])
    print(json.dumps({
        "file": str(path.relative_to(repo)),
        "retracted_hits": hits,
        "n_doi": n_doi,
        "doi_problems": doi_problems,
    }, ensure_ascii=False))
