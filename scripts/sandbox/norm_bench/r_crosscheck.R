# T06.4b -- cross-check the Python RUVgSEG implementation against Bioconductor
# RUVSeq::RUVg on the *same* cohort and the *same* control genes.
#
# The Python side (scripts/sandbox/norm_bench/methods_b.py::RUVgSEG) implements
# RUVg's core step (SVD of the control genes + frozen projection) in numpy. This
# script runs the reference implementation so the two can be compared.
#
# Agreement is never expected to be exact: RUVg (R) re-estimates factors on the
# full expression set, while RUVgSEG uses a frozen per-sample projection. What
# must agree is the *structure* -- the induced sample-sample distances.
#
# Usage:
#   Rscript scripts/sandbox/norm_bench/r_crosscheck.R <cohort_dir>
#
# <cohort_dir> must contain:
#   X.tsv         samples x genes, raw TPM
#   meta.tsv      sample_id, study, label
#   controls.txt  one control gene per line (chosen by the Python side)
#
# Writes into the same directory:
#   r_adjusted.tsv   samples x genes, log2(TPM+1) after RUVg
#   r_W.tsv          samples x k factor estimates
#   r_info.json      RUVSeq version, k, dimensions

suppressPackageStartupMessages({
  library(RUVSeq)
  library(jsonlite)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript r_crosscheck.R <cohort_dir>")
cohort_dir <- args[1]

X_path <- file.path(cohort_dir, "X.tsv")
meta_path <- file.path(cohort_dir, "meta.tsv")
ctrl_path <- file.path(cohort_dir, "controls.txt")
for (p in c(X_path, meta_path, ctrl_path)) {
  if (!file.exists(p)) stop("missing input: ", p)
}

cat("reading", X_path, "\n")
# X.tsv is SAMPLES x GENES (rows = samples, first column = sample_id)
Xs <- as.matrix(fread(X_path, sep = "\t"), rownames = 1)
meta <- fread(meta_path, sep = "\t")
controls <- fread(ctrl_path, header = FALSE)[[1]]

cat("X.tsv (samples x genes):", paste(dim(Xs), collapse = " x "), "\n")

# RUVSeq wants GENES x SAMPLES, and the phenoData must follow the sample order
Y <- t(log2(Xs + 1))
stopifnot(all(colnames(Y) == as.character(meta$sample_id)))

controls <- intersect(controls, rownames(Y))          # gene names live in rownames(Y)
cat("genes:", nrow(Y), "| samples:", ncol(Y), "| controls matched:", length(controls), "\n")
if (length(controls) < 10) stop("need >= 10 control genes, got ", length(controls))

pheno <- data.frame(meta, row.names = as.character(meta$sample_id))
k <- 2

cat("running RUVg (k =", k, ")...\n")
# Pass the MATRIX directly with isLog = TRUE: RUVg rejects a SeqExpressionSet
# that already holds logged values ("cannot contain log counts"), but accepts a
# plain matrix plus the isLog flag.
res <- RUVg(Y, controls, k = k, isLog = TRUE)
# matrix input returns list(W, normalizedCounts); normalizedCounts is genes x samples
adj <- res$normalizedCounts
W <- res$W

cat("RUVSeq", as.character(packageVersion("RUVSeq")),
    "| adjusted (genes x samples):", paste(dim(adj), collapse = " x "), "\n")

# write back as SAMPLES x GENES so the Python side can compare directly
adj_out <- t(adj)
fwrite(data.frame(sample_id = rownames(adj_out), adj_out, check.names = FALSE),
       file.path(cohort_dir, "r_adjusted.tsv"), sep = "\t")
fwrite(as.data.frame(W), file.path(cohort_dir, "r_W.tsv"), sep = "\t")
write_json(
  list(r_version = as.character(getRversion()),
       ruvseq_version = as.character(packageVersion("RUVSeq")),
       k = k,
       n_controls = length(controls),
       dim = dim(adj)),
  file.path(cohort_dir, "r_info.json"), auto_unbox = TRUE, pretty = TRUE
)
cat("done\n")
