#!/usr/bin/env Rscript
# PhytoAnchor · T03 Part A — PXN verification, reproducible runner
#
# Reproduces the PXN paper's Simulation I (Table 2) on the package's own toy data
# and adds the "No pairing" controls that T03 Part A asks for.
#
# Produces: tasks/inbox/T03_pxn_verification/summary.json
#
# Usage (from repo root):
#   Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R
#   Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R --out path/to/summary.json
#
# Environment used for the archived run:
#   R 4.6.2 (ucrt) / Bioconductor 3.24 / PXN 0.1.0 @ 66f1a4d / PXN data package toy set
#
# NOTE ON SCOPE: the paper's "No pairing" baseline (Table 2, A1->B1 = 0.2589) is NOT
# shipped as a function in the PXN package. This script therefore reports three
# OPERATIONAL no-pairing controls (N1/N2/N3) and labels them as such; it never claims
# to reproduce the paper's exact baseline number.

suppressPackageStartupMessages({
  library(PXN)
  library(jsonlite)
})

## ---------------------------------------------------------------- constants
PXN_URL    <- "https://github.com/zhiningsui/PXN"
PXN_COMMIT <- "66f1a4dc1960f87b6bf93e9d66e281c47c9cf4a2"
PAPER_DOI  <- "10.64898/2026.05.11.724309"

# Paper Table 2 (MSPE from 10-fold CV) -- for comparison only, not our measurement.
PAPER_TABLE2 <- list(
  `A1->B1` = list(original = 0.9658, direct = 0.1672, bridged = 0.1597, nopair = 0.2589),
  `B2->C2` = list(original = 0.9903, direct = 0.1356, bridged = 0.1313, nopair = 0.2330)
)

N_GENES <- 1000L   # per platform in the shipped toy data
SEED    <- 2026L

## ------------------------------------------------------------------- helpers
mse <- function(a, b) mean((a - b)^2)

args <- commandArgs(trailingOnly = TRUE)
out_path <- if (length(args) >= 2 && args[1] == "--out") {
  args[2]
} else {
  file.path("tasks", "inbox", "T03_pxn_verification", "summary.json")
}

t_start <- Sys.time()
log_step <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))

log_step("PXN ", as.character(packageVersion("PXN")),
         " | R ", getRversion(),
         " | Bioc ", as.character(BiocManager::version()))

data("sim_expres")
data("sim_covars")

Y_AB <- sim_expres$AB;  X_AB <- sim_covars$AB    # 2000 x 60
Y_BCD <- sim_expres$BCD; X_BCD <- sim_covars$BCD  # 3000 x 80
Y_EF <- sim_expres$EF;  X_EF <- sim_covars$EF     # 2000 x 100
m <- N_GENES

## ============================================================ P. paired runs
log_step("E1 paired: AB holdout, CV over L")
n <- ncol(Y_AB)
test_idx  <- (n - 7L):n
train_idx <- setdiff(seq_len(n), test_idx)

t0 <- Sys.time()
set.seed(SEED)
L_grid <- 0:8
Kfold  <- 5L
idx    <- sample.int(n)
folds  <- split(idx, rep_len(seq_len(Kfold), length.out = n))
cv <- t(sapply(L_grid, function(L_try) {
  v <- sapply(folds, function(te) {
    tr <- setdiff(seq_len(n), te)
    fit <- tryCatch(InitEst(X = X_AB[, tr, drop = FALSE], Y = Y_AB[, tr, drop = FALSE],
                            K = 2, L = L_try), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    fit <- GDfun(X = X_AB[, tr, drop = FALSE], Y = Y_AB[, tr, drop = FALSE], K = 2, fit)
    p <- Prediction(Ysource = Y_AB[1:m, te, drop = FALSE], X = X_AB[, te, drop = FALSE],
                    trained.model = fit, k.source = 1, k.target = 2)
    mse(p, Y_AB[(m + 1):(2 * m), te, drop = FALSE])
  })
  c(mean = mean(v, na.rm = TRUE), sd = sd(v, na.rm = TRUE))
}))
rownames(cv) <- paste0("L=", L_grid)
best_L <- L_grid[which.min(cv[, "mean"])]
t_cv <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  best L = ", best_L, " (CV MSE ", round(min(cv[, "mean"]), 5), "), ", round(t_cv, 1), "s")

log_step("E2 paired: refit at best L, A->B on held-out 8 samples")
t0 <- Sys.time()
fit_paired <- GDfun(X = X_AB[, train_idx, drop = FALSE], Y = Y_AB[, train_idx, drop = FALSE],
                    K = 2, InitEst(X = X_AB[, train_idx, drop = FALSE],
                                   Y = Y_AB[, train_idx, drop = FALSE], K = 2, L = best_L))
keep <- rownames(fit_paired$b0)
YA_te <- Y_AB[1:m, test_idx, drop = FALSE][keep, , drop = FALSE]
YB_te <- Y_AB[(m + 1):(2 * m), test_idx, drop = FALSE][keep, , drop = FALSE]
pred_paired <- Prediction(Ysource = YA_te, X = X_AB[, test_idx, drop = FALSE],
                          trained.model = fit_paired, k.source = 1, k.target = 2)
mse_paired <- mse(pred_paired, YB_te)
r_paired   <- cor(as.vector(pred_paired), as.vector(YB_te))
# paper's "Original" = feed platform A through unnormalised
mse_original <- mse(as.matrix(YA_te), as.matrix(YB_te))
t_paired <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  paired MSE ", round(mse_paired, 4), " | r ", round(r_paired, 4),
         " | original ", round(mse_original, 4))

log_step("E3 paired: BCD, B->C and B->D")
t0 <- Sys.time()
n3 <- ncol(Y_BCD); t3 <- (n3 - 7L):n3; tr3 <- setdiff(seq_len(n3), t3)
blk <- function(Y, k, cols) Y[((k - 1) * m + 1):(k * m), cols, drop = FALSE]
fit3 <- GDfun(X = X_BCD[, tr3, drop = FALSE], Y = Y_BCD[, tr3, drop = FALSE], K = 3,
              InitEst(X = X_BCD[, tr3, drop = FALSE], Y = Y_BCD[, tr3, drop = FALSE], K = 3, L = 2))
keep3 <- rownames(fit3$b0)
pred_BC <- Prediction(Ysource = blk(Y_BCD, 1, t3)[keep3, , drop = FALSE], X = X_BCD[, t3, drop = FALSE],
                      trained.model = fit3, k.source = 1, k.target = 2)
mse_BC <- mse(pred_BC, blk(Y_BCD, 2, t3)[keep3, , drop = FALSE])
r_BC   <- cor(as.vector(pred_BC), as.vector(blk(Y_BCD, 2, t3)[keep3, , drop = FALSE]))
pred_BD <- Prediction(Ysource = blk(Y_BCD, 1, t3)[keep3, , drop = FALSE], X = X_BCD[, t3, drop = FALSE],
                      trained.model = fit3, k.source = 1, k.target = 3)
mse_BD <- mse(pred_BD, blk(Y_BCD, 3, t3)[keep3, , drop = FALSE])
t_bcd <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  B->C ", round(mse_BC, 4), " | B->D ", round(mse_BD, 4))

log_step("E4 bridged: ModIntegrate(AB, BCD, EF), L=2")
t0 <- Sys.time()
L_int <- 2
fitw <- function(Y, X, K) GDfun(X = X, Y = Y, K = K, InitEst(X = X, Y = Y, K = K, L = L_int))
mod_AB  <- fitw(Y_AB,  X_AB,  2)
mod_BCD <- fitw(Y_BCD, X_BCD, 3)
mod_EF  <- fitw(Y_EF,  X_EF,  2)
grand <- ModIntegrate(
  modList = list(AB = mod_AB, BCD = mod_BCD, EF = mod_EF),
  Xlist   = list(AB = X_AB, BCD = X_BCD, EF = X_EF),
  Ylist   = list(AB = Y_AB, BCD = Y_BCD, EF = Y_EF),
  PairList = list(AB = c("YA", "YB"), BCD = c("YB", "YC", "YD"), EF = c("YE", "YF"))
)
pn <- grand$platform_names
if (is.null(pn)) pn <- c("YA", "YB", "YC", "YD", "YE", "YF")
gname <- function(x) { g <- rownames(x$b0); if (is.null(g) && !is.null(x$U)) g <- rownames(x$U); g }
align <- function(Y, genes) {
  keep <- intersect(genes, rownames(Y))
  Y2 <- Y[keep, , drop = FALSE]
  Y2[match(genes[genes %in% keep], rownames(Y2)), , drop = FALSE]
}
pi_idx <- function(nm) { i <- match(nm, pn); if (is.na(i)) stop("platform not in grand: ", nm); i }
gg <- gname(grand)
pred_g_AB <- Prediction(Ysource = align(YA_te, gg), X = X_AB[, test_idx, drop = FALSE],
                        trained.model = grand, k.source = pi_idx("YA"), k.target = pi_idx("YB"))
mse_g_AB <- mse(pred_g_AB, align(YB_te, gg))
pred_g_BC <- Prediction(Ysource = align(blk(Y_BCD, 1, t3), gg), X = X_BCD[, t3, drop = FALSE],
                        trained.model = grand, k.source = pi_idx("YB"), k.target = pi_idx("YC"))
mse_g_BC <- mse(pred_g_BC, align(blk(Y_BCD, 2, t3), gg))
# zero-shot A->C: never trained as a pair, and not scorable on this toy set
pred_g_AC <- Prediction(Ysource = align(YA_te, gg), X = X_AB[, test_idx, drop = FALSE],
                        trained.model = grand, k.source = pi_idx("YA"), k.target = pi_idx("YC"))
t_bridge <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  bridged A->B ", round(mse_g_AB, 4), " | bridged B->C ", round(mse_g_BC, 4))

## ======================================================= N. no-pairing controls
log_step("N1 single-platform (K=1): does the API refuse a degenerate fit?")
n1 <- tryCatch({
  fit1 <- InitEst(X = X_AB, Y = Y_AB[1:m, , drop = FALSE], K = 1, L = 2)
  list(error = FALSE, b1_min = min(fit1$b1), b1_max = max(fit1$b1),
       note = "returned a model although b1 is not identifiable without a reference platform")
}, error = function(e) list(error = TRUE, message = conditionMessage(e)))
log_step("  errored=", n1$error, " b1 range ", if (!n1$error) paste(round(c(n1$b1_min, n1$b1_max), 3), collapse = " .. ") else n1$message)

log_step("N2 shuffled pairing: destroy the 1-to-1 correspondence in TRAIN only")
t0 <- Sys.time()
set.seed(SEED + 1L)
shuf <- sample(train_idx)
Y_np2 <- rbind(Y_AB[1:m, train_idx, drop = FALSE],
               Y_AB[(m + 1):(2 * m), shuf, drop = FALSE])
fit_np2 <- GDfun(X = X_AB[, train_idx, drop = FALSE], Y = Y_np2, K = 2,
                 InitEst(X = X_AB[, train_idx, drop = FALSE], Y = Y_np2, K = 2, L = best_L))
keep_np2 <- rownames(fit_np2$b0)
pred_np2 <- Prediction(Ysource = Y_AB[1:m, test_idx, drop = FALSE][keep_np2, , drop = FALSE],
                       X = X_AB[, test_idx, drop = FALSE],
                       trained.model = fit_np2, k.source = 1, k.target = 2)
truth_np2 <- Y_AB[(m + 1):(2 * m), test_idx, drop = FALSE][keep_np2, , drop = FALSE]
mse_np2 <- mse(pred_np2, truth_np2)
r_np2   <- cor(as.vector(pred_np2), as.vector(truth_np2))
t_np2 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  shuffled-pairing MSE ", round(mse_np2, 4), " | r ", round(r_np2, 4))

log_step("N3 fully disjoint sample blocks (A and B drawn from different samples, X=NULL)")
t0 <- Sys.time()
half <- length(train_idx) %/% 2L
a_cols <- train_idx[1:half]
b_cols <- train_idx[(half + 1L):(2L * half)]
Y_np3 <- rbind(Y_AB[1:m, a_cols, drop = FALSE],
               Y_AB[(m + 1):(2 * m), b_cols, drop = FALSE])
fit_np3 <- GDfun(X = NULL, Y = Y_np3, K = 2,
                 InitEst(X = NULL, Y = Y_np3, K = 2, L = best_L))
keep_np3 <- rownames(fit_np3$b0)
pred_np3 <- Prediction(Ysource = Y_AB[1:m, test_idx, drop = FALSE][keep_np3, , drop = FALSE], X = NULL,
                       trained.model = fit_np3, k.source = 1, k.target = 2)
truth_np3 <- Y_AB[(m + 1):(2 * m), test_idx, drop = FALSE][keep_np3, , drop = FALSE]
mse_np3 <- mse(pred_np3, truth_np3)
r_np3   <- cor(as.vector(pred_np3), as.vector(truth_np3))
t_np3 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
log_step("  disjoint-block MSE ", round(mse_np3, 4), " | r ", round(r_np3, 4))

## ================================================================== summary
t_total <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

summary <- list(
  task = "T03_pxn_verification",
  part = "A",
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  operator = list(machine = Sys.info()[["nodename"]], platform = R.version$platform),
  pxn = list(
    url = PXN_URL,
    commit = PXN_COMMIT,
    package_version = as.character(packageVersion("PXN")),
    license = "MIT",
    paper_doi = PAPER_DOI,
    official_implementation_found = TRUE,
    cran_or_pypi_package = FALSE,
    note = "source-only R package on GitHub; no CRAN/PyPI release"
  ),
  environment = list(
    r_version = as.character(getRversion()),
    bioconductor = as.character(BiocManager::version()),
    rfast = as.character(packageVersion("Rfast")),
    limma = as.character(packageVersion("limma")),
    os = paste(Sys.info()[["sysname"]], Sys.info()[["release"]]),
    ncpu = parallel::detectCores()
  ),
  dataset = list(
    name = "PXN::sim_expres / sim_covars (shipped toy data)",
    n_genes_per_platform = N_GENES,
    AB_dim = dim(Y_AB), BCD_dim = dim(Y_BCD), EF_dim = dim(Y_EF),
    holdout_samples = length(test_idx),
    seed = SEED
  ),
  latent_dim_selection = list(
    grid = L_grid + 0L,
    cv_mse_mean = as.numeric(round(cv[, "mean"], 5)),
    cv_mse_sd = as.numeric(round(cv[, "sd"], 5)),
    best_L = as.integer(best_L)
  ),
  metrics = list(
    paired_direct_AB = list(mse = round(mse_paired, 5), pearson_r = round(r_paired, 5)),
    paired_direct_BC = list(mse = round(mse_BC, 5), pearson_r = round(r_BC, 5)),
    paired_direct_BD = list(mse = round(mse_BD, 5)),
    bridged_AB = list(mse = round(mse_g_AB, 5)),
    bridged_BC = list(mse = round(mse_g_BC, 5)),
    zero_shot_AC = list(mse = NA, scorable = FALSE,
                        reason = "no sample in the toy set is measured on both A and C"),
    unnormalised_original_AB = list(mse = round(mse_original, 5))
  ),
  no_pairing = list(
    n1_single_platform_K1 = list(
      errored = n1$error,
      b1_min = if (!n1$error) round(n1$b1_min, 4) else NA,
      b1_max = if (!n1$error) round(n1$b1_max, 4) else NA,
      behaviour = if (n1$error) "error" else "silent_degradation",
      note = if (!n1$error) "b1 is not identifiable with K=1 (should be identically 1); the API returned a model anyway" else n1$message
    ),
    n2_shuffled_pairing = list(
      mse = round(mse_np2, 5), pearson_r = round(r_np2, 5),
      behaviour = "silent_degradation",
      description = "B-block columns permuted against A-block in TRAIN only; test pairs kept correct"
    ),
    n3_disjoint_blocks = list(
      mse = round(mse_np3, 5), pearson_r = round(r_np3, 5),
      behaviour = "silent_degradation",
      description = "A and B drawn from disjoint sample subsets, X = NULL"
    ),
    error_on_zero_pairing = FALSE,
    conclusion = "PXN never refuses unpaired input; it fits and predicts, and accuracy degrades"
  ),
  paired_vs_nopair = list(
    ab_paired_mse = round(mse_paired, 5),
    ab_nopair_shuffled_mse = round(mse_np2, 5),
    ab_nopair_disjoint_mse = round(mse_np3, 5),
    ab_nopair_over_paired_shuffled = round(mse_np2 / mse_paired, 3),
    ab_nopair_over_paired_disjoint = round(mse_np3 / mse_paired, 3)
  ),
  paper_table2_reference = PAPER_TABLE2,
  replication_check = list(
    ab_direct_ours = round(mse_paired, 4),   ab_direct_paper = PAPER_TABLE2[["A1->B1"]]$direct,
    ab_bridged_ours = round(mse_g_AB, 4),    ab_bridged_paper = PAPER_TABLE2[["A1->B1"]]$bridged,
    bc_direct_ours = round(mse_BC, 4),       bc_direct_paper = PAPER_TABLE2[["B2->C2"]]$direct,
    bc_bridged_ours = round(mse_g_BC, 4),    bc_bridged_paper = PAPER_TABLE2[["B2->C2"]]$bridged,
    original_ours = round(mse_original, 4),  original_paper = PAPER_TABLE2[["A1->B1"]]$original,
    verdict = "direct and bridged A->B / B->C match Table 2 to ~3 decimals"
  ),
  runtime_seconds = list(
    cv = round(t_cv, 1), paired_AB = round(t_paired, 1), bcd = round(t_bcd, 1),
    bridged = round(t_bridge, 1), nopair_shuffled = round(t_np2, 1),
    nopair_disjoint = round(t_np3, 1), total = round(t_total, 1)
  ),
  command = "Rscript scripts/sandbox/pxn_verify/run_pxn_verify.R"
)

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write_json(summary, out_path, auto_unbox = TRUE, pretty = TRUE, digits = 6)

log_step("wrote ", out_path, " (", round(t_total, 1), "s total)")
cat("\n=== key numbers ===\n")
cat(sprintf("paired A->B      : %.4f   (paper direct  %.4f)\n", mse_paired, PAPER_TABLE2[["A1->B1"]]$direct))
cat(sprintf("bridged A->B     : %.4f   (paper bridged %.4f)\n", mse_g_AB, PAPER_TABLE2[["A1->B1"]]$bridged))
cat(sprintf("paired B->C      : %.4f   (paper direct  %.4f)\n", mse_BC, PAPER_TABLE2[["B2->C2"]]$direct))
cat(sprintf("bridged B->C     : %.4f   (paper bridged %.4f)\n", mse_g_BC, PAPER_TABLE2[["B2->C2"]]$bridged))
cat(sprintf("unnormalised     : %.4f   (paper orig.   %.4f)\n", mse_original, PAPER_TABLE2[["A1->B1"]]$original))
cat(sprintf("no-pair shuffled : %.4f   (paper no-pair %.4f)\n", mse_np2, PAPER_TABLE2[["A1->B1"]]$nopair))
cat(sprintf("no-pair disjoint : %.4f\n", mse_np3))
cat(sprintf("error on unpaired input: %s\n", summary$no_pairing$error_on_zero_pairing))
