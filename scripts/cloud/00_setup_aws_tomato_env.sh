#!/usr/bin/env bash
# T05 Step 0: Provision AWS us-east-1 Ubuntu EC2 (e.g., c6i.8xlarge + 400GB gp3 EBS)
# Installs micromamba + bioinfo tools and builds Tomato ITAG4.0 + Chloroplast + rRNA indices.
# Run once per EC2 instance: bash scripts/cloud/00_setup_aws_tomato_env.sh /scratch/phytoanchor_ref
#
# T05 red-team fixes (see tasks/inbox/T05_redteam_audit/REPORT_T05_REDTEAM.md):
#   - the SGN file is ITAG4.0_CDS.fasta (uppercase CDS); the old URL returned HTTP 404
#   - downloads are retried, validated and renamed atomically (no truncated reference is ever reused)
#   - ITAG4.0_cds.fasta is pinned by SHA256 (override ITAG40_CDS_SHA256 if SGN republishes it)
#   - micromamba installs without root and keeps its environment on /scratch, not on the 8 GB root volume
#   - a nuclear-only and an organelle-only Salmon index are built next to the composite index
#     so that bias models and TPM are not dominated by chloroplast / rRNA reads (QUANT_MODE=split)

set -euo pipefail

SCRATCH_ROOT="${SCRATCH_ROOT:-/scratch}"
REF_DIR="${1:-${SCRATCH_ROOT}/phytoanchor_ref}"
THREADS="${THREADS:-16}"
mkdir -p "$REF_DIR" "${SCRATCH_ROOT}/work" "${SCRATCH_ROOT}/out"

echo "[1/4] Checking / installing micromamba & bioinformatics environment..."
if ! command -v micromamba >/dev/null 2>&1; then
  MM_BIN="$HOME/.local/bin"                       # the default EC2 user cannot write /usr/local/bin
  if [ -w /usr/local/bin ]; then MM_BIN=/usr/local/bin; fi
  mkdir -p "$MM_BIN"
  curl -fL --retry 5 --retry-delay 10 https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | tar -xj -C "$MM_BIN" --strip-components=1 bin/micromamba
  export PATH="$MM_BIN:$PATH"
fi
# keep environment + package cache off the small root volume
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${SCRATCH_ROOT}/micromamba}"

if [ ! -d "$MAMBA_ROOT_PREFIX/envs/phyto" ]; then
  micromamba create -y -n phyto -c conda-forge -c bioconda \
    awscli sra-tools seqtk fastp salmon minimap2 samtools bcftools parallel pigz python=3.11
  micromamba clean -a -y >/dev/null 2>&1 || true
fi

eval "$(micromamba shell hook --shell bash)"
micromamba activate phyto

echo "[2/4] Downloading Tomato SL4.0/ITAG4.0 CDS + Chloroplast (NC_007898.3) + rRNA..."
cd "$REF_DIR"

ITAG40_CDS_URL="${ITAG40_CDS_URL:-https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/ITAG4.0_CDS.fasta}"
# SHA256 of ITAG4.0_CDS.fasta as published on 2026-12-07: 36,274,531 bytes, 633,471 lines, 34,075 records.
ITAG40_CDS_SHA256="${ITAG40_CDS_SHA256:-8ad9a0f858a940f78d0ff74eab11244a6718ab51d739bf6be1d53fb07ae23248}"
CHLORO_URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007898.3&rettype=fasta&retmode=text"
RRNA_URL="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X51576.1,X13557.1&rettype=fasta&retmode=text"

# fetch <url> <dest> <sha256 or -> <min_records> <min_bases>
# A file is only visible under its final name after it passed all checks; a leftover *.part is redownloaded.
fetch() {
  local url="$1" dest="$2" sha="$3" min_records="$4" min_bases="$5" records bases
  if [ -s "$dest" ]; then echo "  [ok] $dest exists"; return 0; fi
  local part="${dest}.part"
  rm -f "$part"
  curl -fL --retry 5 --retry-delay 10 --connect-timeout 30 "$url" -o "$part"
  records=$(grep -c '^>' "$part" || true)
  bases=$(tr -d '>\r\n' < "$part" | wc -c)
  if [ "$records" -lt "$min_records" ] || [ "$bases" -lt "$min_bases" ]; then
    rm -f "$part"; echo "[ERROR] $dest: got $records records / $bases bases (expected >= $min_records / $min_bases)" >&2; return 1
  fi
  if [ "$sha" != "-" ]; then
    if ! echo "$sha  $part" | sha256sum -c - >/dev/null; then rm -f "$part"; echo "[ERROR] $dest: SHA256 mismatch" >&2; return 1; fi
  fi
  mv -f "$part" "$dest"
}

# Nuclear CDS (Sol Genomics Network ITAG4.0). SGN occasionally throttles; if the corrected URL still
# fails, set ITAG40_CDS_URL to a mirror you control. Do NOT substitute the Ensembl Plants
# "SL4.0 cds" file without rewriting IDs: it prefixes every name with "mRNA-" and has 33,553 records.
fetch "$ITAG40_CDS_URL" ITAG4.0_cds.fasta "$ITAG40_CDS_SHA256" 34075 34900000

# Tomato Chloroplast complete genome (NCBI NC_007898.3) — critical for Choi 2026 poly(A) vs rRNA-depleted detection!
if [ ! -f "tomato_chloroplast_NC_007898.fa" ]; then
  fetch "$CHLORO_URL" tomato_chloroplast_NC_007898.fa.part.raw - 1 150000
  sed -i 's/^>/>CHLORO_/' tomato_chloroplast_NC_007898.fa.part.raw
  mv -f tomato_chloroplast_NC_007898.fa.part.raw tomato_chloroplast_NC_007898.fa
fi

# Tomato nuclear rRNA genes: X51576.1 (17S/SSU rRNA gene, 1,800 bp) + X13557.1 (25S rRNA gene, 3,381 bp).
# These are two separate gene records, not a complete rDNA unit; 5.8S and 5S rRNA are not represented.
if [ ! -f "tomato_rrna.fa" ]; then
  fetch "$RRNA_URL" tomato_rrna.fa.part.raw - 2 5000
  sed -i 's/^>/>RRNA_/' tomato_rrna.fa.part.raw
  mv -f tomato_rrna.fa.part.raw tomato_rrna.fa
fi
sha256sum ITAG4.0_cds.fasta tomato_chloroplast_NC_007898.fa tomato_rrna.fa > REFERENCE_SHA256SUMS.txt

echo "[3/4] Building Salmon indices (nuclear CDS / organelle / composite)..."
cat tomato_chloroplast_NC_007898.fa tomato_rrna.fa > tomato_organelle_tx.fa
cat ITAG4.0_cds.fasta tomato_organelle_tx.fa > tomato_composite_tx.fa
build_index() {  # build_index <transcripts.fa> <index dir>
  if [ ! -d "$2" ]; then
    rm -rf "${2}.tmp"
    salmon index -t "$1" -i "${2}.tmp" -k 31 -p "$THREADS"
    mv "${2}.tmp" "$2"
  fi
}
build_index ITAG4.0_cds.fasta salmon_index_tomato_nuclear
build_index tomato_organelle_tx.fa salmon_index_tomato_organelle
build_index tomato_composite_tx.fa salmon_index_tomato_composite

echo "[4/4] Indexing ITAG4.0 CDS for lightweight coding RNA-SNP extraction (minimap2 + samtools faidx)..."
samtools faidx ITAG4.0_cds.fasta
if [ ! -f "ITAG4.0_cds.mmi" ]; then
  minimap2 -d ITAG4.0_cds.mmi.tmp ITAG4.0_cds.fasta 2>/dev/null
  mv -f ITAG4.0_cds.mmi.tmp ITAG4.0_cds.mmi
fi

echo "[DONE] Reference & tool setup complete at: $REF_DIR"
ls -lh "$REF_DIR"
