`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a
# =============================================================================
# init.R — standard bootstrap sourced at the top of every analysis script
#
# Purpose:          Locate the project root without setwd() or absolute paths,
#                   then load configuration and shared functions.
# Usage (first two lines of every script in R/):
#     .r <- getwd(); while(!file.exists(file.path(.r,"_targets.R"))) .r <- dirname(.r)
#     source(file.path(.r, "R", "functions", "init.R"))
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
# =============================================================================

.init_root <- local({
  d <- normalizePath(getwd(), mustWork = TRUE)
  while (!file.exists(file.path(d, "_targets.R"))) {
    p <- dirname(d)
    if (identical(p, d)) stop("Project root not found above ", getwd(), call. = FALSE)
    d <- p
  }
  d
})

source(file.path(.init_root, "R", "functions", "paths.R"))
source(file.path(.init_root, "R", "functions", "provenance.R"))
source(file.path(.init_root, "R", "functions", "data_access.R"))
source(file.path(.init_root, "R", "functions", "display_items.R"))

# ---- Deterministic linear algebra -------------------------------------------
# set.seed() controls the random number generator; it does NOT control the order
# in which a multi-threaded BLAS sums floating-point numbers. That order varies
# with thread scheduling, changes results in the last decimal places, and is
# enough to move a nucleus across a cluster boundary.
#
# Observed directly: rebuilding this analysis from scratch moved 195 nuclei
# (0.5%) between basal and luminal epithelium, changed the aligned embedding
# from 32 clusters to 31, and shifted LSI depth correlations by up to 0.67 -
# all with an identical seed. The malignancy calls then diverged much further,
# because a handful of reclassified nuclei change which cells form the diploid
# baseline.
#
# Every threaded numerical library is therefore pinned to a single thread. This
# is slower and it is the correct trade: a result that moves between runs cannot
# be reported as a finding.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1",
           RCPP_PARALLEL_NUM_THREADS = "1")
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}
if (requireNamespace("BiocParallel", quietly = TRUE)) {
  BiocParallel::register(BiocParallel::SerialParam())
}
options(future.globals.maxSize = 8 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")

set.seed(PROJECT_SEED)
options(stringsAsFactors = FALSE)

# Warn whenever `df$name` silently resolves to a DIFFERENT column by partial
# matching. One such case was found in R/33, where `raw_row$n_sig_sets` read
# the column n_sig_sets_raw. Warnings rather than errors, because some packages
# rely on partial matching internally; run logs are audited for any that come
# from this project's code.
options(warnPartialMatchDollar = TRUE)

message("── ", basename(current_script() %||% "session"), " ",
        strrep("─", max(0, 50 - nchar(basename(current_script() %||% "session")))))
message("   root: ", .init_root)
message("   commit: ", substr(git_commit() %||% "uncommitted", 1, 8),
        if (isFALSE(git_is_clean())) "  (working tree DIRTY)" else "")
