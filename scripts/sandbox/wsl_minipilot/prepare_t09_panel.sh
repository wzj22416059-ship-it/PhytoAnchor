#!/usr/bin/env bash
# T09 step 2 (WSL side) -- build the cohort site panel and subset every gVCF.
#
# Why this is separate from analyze_t09.py: `bcftools` only exists inside WSL,
# while pandas/sklearn only exist in the Windows venv. So the C-speed part runs
# here and the statistics run on Windows against the produced files.
#
# Usage:
#   prepare_t09_panel.sh <OUT_ROOT> <PANEL_DIR>
# e.g.
#   prepare_t09_panel.sh /scratch/out /scratch/t09_panel

set -euo pipefail

OUT_ROOT=${1:-/scratch/out}
PANEL_DIR=${2:-/scratch/t09_panel}

export PATH="/scratch/micromamba/envs/phyto/bin:$PATH"
mkdir -p "$PANEL_DIR/panel_vcf"

echo "[1/3] union of variant sites (the panel)"
: > "$PANEL_DIR/sites.tsv"
for v in "$OUT_ROOT"/GSM*/*_coding_snps.vcf.gz; do
  case "$v" in
    *.g.vcf.gz) continue ;;
  esac
  [ -f "$v" ] || continue
  bcftools query -f '%CHROM\t%POS\n' "$v" >> "$PANEL_DIR/sites.tsv"
done
sort -u "$PANEL_DIR/sites.tsv" > "$PANEL_DIR/sites.uniq.tsv"
echo "      panel sites: $(wc -l < "$PANEL_DIR/sites.uniq.tsv")"

echo "[2/3] subset each gVCF to the panel"
for g in "$OUT_ROOT"/GSM*/*_coding_snps.g.vcf.gz; do
  [ -f "$g" ] || continue
  gsm=$(basename "$(dirname "$g")")
  out="$PANEL_DIR/panel_vcf/${gsm}_coding_snps.vcf.gz"
  bcftools view -R "$PANEL_DIR/sites.uniq.tsv" -Oz -o "$out" "$g" 2>/dev/null
  bcftools index -t -f "$out" 2>/dev/null || true
  n=$(bcftools view -H "$out" | wc -l)
  hr=$(bcftools query -f '[%GT]\n' "$out" | grep -c '^0/0' || echo 0)
  printf '      %-12s records=%-7s hom_ref=%s\n' "$gsm" "$n" "$hr"
done

echo "[3/3] done -> $PANEL_DIR/panel_vcf"
echo
echo "Next, on Windows:"
echo "  python scripts/sandbox/wsl_minipilot/analyze_t09.py \\"
echo "      --root '\\\\wsl.localhost\\Ubuntu${OUT_ROOT}' \\"
echo "      --panel-dir '\\\\wsl.localhost\\Ubuntu${PANEL_DIR}/panel_vcf'"
