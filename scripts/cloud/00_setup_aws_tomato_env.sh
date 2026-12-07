#!/usr/bin/env bash
# T05 Step 0: Provision AWS us-east-1 Ubuntu EC2 (e.g., c6i.8xlarge + 400GB gp3 EBS)
# Installs micromamba + bioinfo tools and builds Tomato ITAG4.0 + Chloroplast + rRNA indices.
# Run once per EC2 instance: bash scripts/cloud/00_setup_aws_tomato_env.sh /scratch/phytoanchor_ref

set -euo pipefail

REF_DIR="${1:-/scratch/phytoanchor_ref}"
THREADS="${THREADS:-16}"
mkdir -p "$REF_DIR" /scratch/work /scratch/out

echo "[1/4] Checking / installing micromamba & bioinformatics environment..."
if ! command -v micromamba >/dev/null 2>&1; then
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj -C /usr/local/bin --strip-components=1 bin/micromamba
fi

if [ ! -d "$HOME/micromamba/envs/phyto" ]; then
  micromamba create -y -n phyto -c conda-forge -c bioconda \
    awscli sra-tools seqtk fastp salmon minimap2 samtools bcftools parallel pigz python=3.11
fi

eval "$(micromamba shell hook --shell bash)"
micromamba activate phyto

echo "[2/4] Downloading Tomato SL4.0/ITAG4.0 CDS + Chloroplast (NC_007898.3) + rRNA..."
cd "$REF_DIR"

# Nuclear CDS (Sol Genomics Network ITAG4.0)
if [ ! -f "ITAG4.0_cds.fasta" ]; then
  curl -fL "https://solgenomics.net/ftp/tomato_genome/annotation/ITAG4.0_release/ITAG4.0_cds.fasta" -o ITAG4.0_cds.fasta
fi

# Tomato Chloroplast complete genome (NCBI NC_007898.3) — critical for Choi 2026 poly(A) vs rRNA-depleted detection!
if [ ! -f "tomato_chloroplast_NC_007898.fa" ]; then
  curl -fL "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_007898.3&rettype=fasta&retmode=text" \
    -o tomato_chloroplast_NC_007898.fa
  sed -i 's/^>/>CHLORO_/' tomato_chloroplast_NC_007898.fa
fi

# Tomato nuclear rRNA reference (18S/5.8S/25S rDNA unit X51576.1 + X13557.1) for Task 1 rRNA residual QC
if [ ! -f "tomato_rrna.fa" ]; then
  curl -fL "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X51576.1,X13557.1&rettype=fasta&retmode=text" \
    -o tomato_rrna.fa
  sed -i 's/^>/>RRNA_/' tomato_rrna.fa
fi

echo "[3/4] Building composite Salmon index (ITAG4.0 CDS + Chloroplast + rRNA)..."
cat ITAG4.0_cds.fasta tomato_chloroplast_NC_007898.fa tomato_rrna.fa > tomato_composite_tx.fa
if [ ! -d "salmon_index_tomato_composite" ]; then
  salmon index -t tomato_composite_tx.fa -i salmon_index_tomato_composite -k 31 -p "$THREADS"
fi

echo "[4/4] Indexing ITAG4.0 CDS for lightweight coding RNA-SNP extraction (minimap2 + samtools faidx)..."
samtools faidx ITAG4.0_cds.fasta
if [ ! -f "ITAG4.0_cds.mmi" ]; then
  minimap2 -d ITAG4.0_cds.mmi ITAG4.0_cds.fasta
fi

echo "[DONE] Reference & tool setup complete at: $REF_DIR"
ls -lh "$REF_DIR"
