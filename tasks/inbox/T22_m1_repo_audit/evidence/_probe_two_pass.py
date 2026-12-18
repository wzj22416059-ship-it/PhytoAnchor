import sys
from pathlib import Path

REPO = Path.cwd()
sys.path.insert(0, str(REPO))
from scripts.sandbox.il_pan import parse_il_pan_quant as q

rows = [
    {"transcript_id": "LA_PAV_no_coords", "parent": "LA0716", "is_pav": 1,
     "m82_chr": "", "m82_start": "", "m82_end": ""},
    {"transcript_id": "LA_PAV_interval_in_AA", "parent": "LA0716", "is_pav": 1,
     "m82_chr": "chrAA", "m82_start": "100", "m82_end": "400"},
    {"transcript_id": "M82_PAV_interval_in_BB", "parent": "M82", "is_pav": 1,
     "m82_chr": "chrBB", "m82_start": "100", "m82_end": "400"},
    {"transcript_id": "M82_PAV_no_coords", "parent": "M82", "is_pav": 1,
     "m82_chr": "", "m82_start": "", "m82_end": ""},
    {"transcript_id": "M82_strict_in_AA", "parent": "M82", "is_pav": 0,
     "m82_chr": "chrAA", "m82_start": "100000", "m82_end": "100100"},
    {"transcript_id": "LA_strict_in_AA", "parent": "LA0716", "is_pav": 0,
     "m82_chr": "chrAA", "m82_start": "100000", "m82_end": "100100"},
    {"transcript_id": "AB_M82", "parent": "M82", "is_pav": 0,
     "m82_chr": "chrAB", "m82_start": "100000", "m82_end": "100100"},
    {"transcript_id": "AB_LA", "parent": "LA0716", "is_pav": 0,
     "m82_chr": "chrAB", "m82_start": "100000", "m82_end": "100100"},
]
segments = [
    {"sample_id": "S1", "state": "AA", "m82_chr": "chrAA", "m82_start": "1", "m82_end": "500"},
    {"sample_id": "S1", "state": "AA", "m82_chr": "chrAA", "m82_start": "90000", "m82_end": "110000"},
    {"sample_id": "S1", "state": "BB", "m82_chr": "chrBB", "m82_start": "1", "m82_end": "500"},
    {"sample_id": "S1", "state": "AB", "m82_chr": "chrAB", "m82_start": "90000", "m82_end": "110000"},
]
selected = q.select_transcripts_for_two_pass(rows, segments, "S1")
for row in rows:
    print(f"{row['transcript_id']}\tselected={row['transcript_id'] in selected}\tparent={row['parent']}\tis_pav={row['is_pav']}")
