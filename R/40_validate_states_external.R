# =============================================================================
# 40_validate_states_external.R
#
# Purpose:          Ask whether the cell states defined here can be found in an
#                   independent prostate cohort, by scoring each state's own
#                   marker set across 160,000 cells that someone else annotated.
# Inputs:           results/investigations/{immune_substate,tissue_state}_markers.csv
#                   results/investigations/{immune_substate,tissue_state}_robustness_summary.csv
#                   data/validation/hirz2023_GSE181294/GSE181294_RAW.tar
#                   data/validation/hirz2023_GSE181294/GSE181294_scRNAseq.ano.csv.gz
#                   metadata/external_state_expected_labels.csv
# Outputs:          results/investigations/state_external_validation.csv
#                   results/investigations/state_external_scores_by_label.csv
# Statistical unit: CELL (external cohort); the states themselves were defined
#                   with the patient as the unit, in R/17.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHY THIS IS A REAL TEST AND NOT A CIRCLE
#   Our states were defined without reference to this dataset, and its cells were
#   annotated without reference to ours. The expected external label for each
#   state is fixed in metadata/external_state_expected_labels.csv BEFORE any
#   score is computed, from the state's markers alone. A state can therefore
#   fail: its markers can peak in the wrong population, or nowhere.
#
# WHAT THE SCORE IS
#   Mean log1p CPM over the state's consistent markers, per cell. Cells are
#   compared within one dataset, so no control gene set is needed for the
#   comparison to be meaningful; the statistic reported is the AUC, the
#   probability that a cell of the expected type scores above a cell of any other
#   type, which is independent of the score's scale.
#
# WHAT IT CANNOT SHOW
#   This is expression, and the states were defined on expression with chromatin
#   support. It tests that the populations exist in independent tissue; it does
#   not test their chromatin, and it says nothing about grade.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({ library(dplyr); library(data.table) })

HIRZ <- path_validation("hirz2023_GSE181294")
TAR  <- file.path(HIRZ, "GSE181294_RAW.tar")
stopifnot(file.exists(TAR))

# ---- Our states and their markers -------------------------------------------
markers <- bind_rows(
  read.csv(path_investigations("immune_substate_markers.csv"), stringsAsFactors = FALSE),
  read.csv(path_investigations("tissue_state_markers.csv"), stringsAsFactors = FALSE))
robust <- bind_rows(
  read.csv(path_investigations("immune_substate_robustness_summary.csv"), stringsAsFactors = FALSE),
  read.csv(path_investigations("tissue_state_robustness_summary.csv"), stringsAsFactors = FALSE))
expected <- read.csv(proj_path("metadata", "external_state_expected_labels.csv"),
                     stringsAsFactors = FALSE)

# Every state is tested, robust or not: a state that failed reproducibility here
# and also fails externally is a consistent story, and one that failed here but
# is found there is worth knowing.
states <- unique(markers[, c("cell_type", "state")])
states$robust <- robust$robust[match(paste(states$cell_type, states$state),
                                     paste(robust$cell_type, robust$state))]
states <- states[states$state %in% expected$state, ]
message(nrow(states), " states to test")

marker_sets <- split(markers$gene, markers$state)[states$state]

# ---- The external cohort's own annotation -----------------------------------
# The file's header line begins with an empty field, so it is read as data and
# the columns arrive unnamed; they are named here and the stray row dropped.
ano <- fread(cmd = paste("gunzip -c", shQuote(file.path(HIRZ, "GSE181294_scRNAseq.ano.csv.gz"))))
stopifnot(ncol(ano) == 3)
setnames(ano, c("cell_id", "cells", "sample"))
ano <- ano[nzchar(cell_id) & cells != "cells"]
message("external annotation: ", nrow(ano), " cells, ",
        length(unique(ano$cells)), " labels, ", length(unique(ano$sample)), " samples")

# Tumor samples only: the states were defined in tumors, and this cohort also
# contains matched normal and healthy prostate.
tumor_samples <- unique(ano$sample[grepl("-T-", ano$sample)])
message(length(tumor_samples), " tumor samples used")

files <- untar(TAR, list = TRUE)
files <- files[grepl("\\.count\\.csv\\.gz$", files)]
sample_of <- sub("^GSM[0-9]+_", "", sub("\\.count\\.csv\\.gz$", "", files))
files <- files[sample_of %in% tumor_samples]
sample_of <- sample_of[sample_of %in% tumor_samples]
stopifnot(length(files) > 0)

tmpdir <- file.path(tempdir(), "hirz_counts")
dir.create(tmpdir, showWarnings = FALSE, recursive = TRUE)

scores <- list()
for (i in seq_along(files)) {
  untar(TAR, files = files[i], exdir = tmpdir)
  fp <- file.path(tmpdir, files[i])
  m <- fread(cmd = paste("gunzip -c", shQuote(fp)))
  setnames(m, 1, "gene")
  genes <- m$gene
  cells <- setdiff(names(m), "gene")

  mat <- as.matrix(m[, ..cells])
  rownames(mat) <- genes
  total <- colSums(mat)
  keep <- total > 0
  # log1p CPM, computed only for the genes any state needs.
  wanted <- intersect(unique(unlist(marker_sets)), genes)
  lcpm <- log1p(sweep(mat[wanted, keep, drop = FALSE], 2, total[keep] / 1e4, "/"))

  s <- vapply(marker_sets, function(g) {
    g <- intersect(g, rownames(lcpm))
    if (!length(g)) return(rep(NA_real_, ncol(lcpm)))
    colMeans(lcpm[g, , drop = FALSE])
  }, numeric(ncol(lcpm)))
  scores[[i]] <- data.table(cell_id = colnames(lcpm), sample = sample_of[i], s)
  rm(m, mat, lcpm); unlink(fp)
  if (i %% 5 == 0 || i == length(files)) message("  ", i, "/", length(files), " samples")
}

sc <- rbindlist(scores)
sc <- merge(sc, ano[, c("cell_id", "cells")], by = "cell_id")
message(nrow(sc), " external cells scored")

# ---- Score by the cohort's own labels ---------------------------------------
by_label <- rbindlist(lapply(states$state, function(st) {
  v <- sc[[st]]
  data.table(state = st, external_label = sc$cells, score = v)[
    , list(n_cells = .N, mean_score = round(mean(score, na.rm = TRUE), 4)),
    by = list(state, external_label)]
}))
setorder(by_label, state, -mean_score)

# ---- Did each state's markers land where they were predicted to? ------------
res <- rbindlist(lapply(seq_len(nrow(states)), function(i) {
  st  <- states$state[i]
  exp_labels <- trimws(strsplit(expected$expected_external_labels[expected$state == st], ";")[[1]])
  v <- sc[[st]]
  is_exp <- sc$cells %in% exp_labels
  if (!any(is_exp) || all(is_exp) || all(is.na(v))) return(NULL)
  # AUC via the rank-sum statistic: P(cell of expected type scores higher).
  r <- rank(v, na.last = "keep")
  n1 <- sum(is_exp & !is.na(v)); n0 <- sum(!is_exp & !is.na(v))
  auc <- (sum(r[is_exp], na.rm = TRUE) - n1 * (n1 + 1) / 2) / (n1 * n0)
  top <- by_label[state == st][1]
  data.table(
    cell_type = states$cell_type[i], state = st, robust_here = states$robust[i],
    expected_external_label = paste(exp_labels, collapse = ";"),
    n_markers = length(marker_sets[[st]]),
    n_markers_in_external = length(intersect(marker_sets[[st]], unique(unlist(marker_sets)))),
    top_scoring_label = top$external_label,
    top_label_is_expected = top$external_label %in% exp_labels,
    n_cells_expected = n1, n_cells_other = n0,
    n_external_tumors = length(files),
    auc_expected_vs_rest = round(auc, 3),
    wilcoxon_p = signif(suppressWarnings(
      wilcox.test(v[is_exp], v[!is_exp], alternative = "greater")$p.value), 3))
}))
res$fdr <- signif(p.adjust(res$wilcoxon_p, "BH"), 3)

spec <- register_analysis(
  analysis_id     = "STATE_external_validation",
  cohort          = "external (Hirz 2023, GSE181294, tumor samples)",
  comparison      = "none (state identity, not grade)",
  cell_population = "matched compartments of an independent prostate cohort",
  method = paste("Mean log1p CPM of each state's consistent markers per external cell;",
                 "AUC and one-sided rank-sum test of the expected external label",
                 "against all other labels. Expected labels prespecified in",
                 "metadata/external_state_expected_labels.csv before scoring."),
  model = "none", covariates = "none", inference = "inferential",
  notes = "Expression only: tests that the populations exist independently, not their chromatin.")

write_result_table(as.data.frame(res), "state_external_validation", spec,
                   dir = path_investigations(),
                   inputs = c(TAR, file.path(HIRZ, "GSE181294_scRNAseq.ano.csv.gz"),
                              proj_path("metadata", "external_state_expected_labels.csv")))
write_result_table(as.data.frame(by_label), "state_external_scores_by_label", spec,
                   dir = path_investigations())

for (i in seq_len(nrow(res)))
  message(sprintf("  %-24s %-28s AUC %.3f  top: %-22s %s",
                  substr(res$state[i], 1, 24), substr(res$expected_external_label[i], 1, 28),
                  res$auc_expected_vs_rest[i], substr(res$top_scoring_label[i], 1, 22),
                  ifelse(res$top_label_is_expected[i], "MATCH", "miss")))
