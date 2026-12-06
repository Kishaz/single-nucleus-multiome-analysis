# =============================================================================
# 20_describe_cell_states.R
# Purpose:          Expression of every state's markers in every state of its
#                   compartment, for the cell-state figures.
# Inputs:           results/investigations/{immune_substate,tissue_state}_assignments.csv (R/17)
#                   results/investigations/{immune_substate,tissue_state}_markers.csv (R/17)
#                   results/qc/_decontx_cache/<fingerprint>/<ID>.rds (corrected counts)
#                   config/immune_state_labels.csv, config/tissue_state_labels.csv
#                   (labels given after the states were fixed)
# Outputs:          results/investigations/{immune_substate,tissue_state}_marker_expression.csv
#                   results/investigations/{immune_substate,tissue_state}_canonical_markers.csv
# Statistical unit: nuclei (description only)
# Author:           Samuel Mwamburi
# WHY A SEPARATE STEP
#   The figure code reads results tables, not caches. The states were found on
#   DecontX-corrected counts, so their markers are described on the same counts.
#   Nothing here uses grade.
# RULE SETS
#   Run once per rule set in the settings (STATE_SET), writing to
#   results/investigations/:
#   immune_substates (T cells, myeloid cells)
#     immune_substate_marker_expression.csv
#     immune_substate_canonical_markers.csv
#   tissue_states (luminal epithelium, fibroblasts, endothelium)
#     tissue_state_marker_expression.csv
#     tissue_state_canonical_markers.csv
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
suppressPackageStartupMessages({ library(dplyr); library(Matrix) })
PRIMARY_COHORT <- settings$cohorts$primary
# Which rule set: immune_substates (the default) or tissue_states, both in settings.
STATE_SET <- Sys.getenv("STATE_SET", "immune_substates")
CFG <- settings[[STATE_SET]]  # settings-scan: ignore; declared by step(env =)
if (is.null(CFG)) stop("No settings block named ", STATE_SET, call. = FALSE)
PREFIX <- CFG$output_prefix
out_name <- function(x) paste0(PREFIX, "_", x)

asg <- read.csv(path_investigations(paste0(out_name("assignments"), ".csv")), stringsAsFactors = FALSE)
mk  <- read.csv(path_investigations(paste0(out_name("markers"), ".csv")), stringsAsFactors = FALSE)
# Labels are an interpretation added after the states were fixed; the canonical
# genes behind each are described here so the label's evidence is on record.
# A rule set has labels only once its states have been fixed and reviewed.
labels <- if (is.null(CFG$labels_file)) data.frame(cell_type = character(), state = character(),
                                                    label = character(), canonical_markers = character()) else
  read.csv(path_config(CFG$labels_file), stringsAsFactors = FALSE)
stopifnot(all(paste(labels$cell_type, labels$state) %in% paste(asg$cell_type, asg$state)))
canon <- unique(unlist(strsplit(labels$canonical_markers, ";")))
genes <- unique(c(mk$gene, canon))

# Log-normalized expression (per 10,000 molecules), each nucleus scaled by its
# own corrected total, as in the clustering.
expr <- do.call(cbind, lapply(unique(asg$sample_id), function(id) {
  m <- readRDS(file.path(decontx_cache_dir(), paste0(id, ".rds")))$decont_counts
  b <- sub(paste0("^", id, "_"), "", asg$cell[asg$sample_id == id])
  stopifnot(all(b %in% colnames(m)))
  m <- round(m[, b, drop = FALSE])
  # Every man on the same gene rows; a gene absent from his counts is zero.
  x <- Matrix::Matrix(0, length(genes), ncol(m), sparse = TRUE, dimnames = list(genes, paste0(id, "_", b)))
  have <- intersect(genes, rownames(m))
  # A nucleus left with no molecules after correction detects nothing (not 0/0).
  x[have, ] <- log1p(sweep(m[have, , drop = FALSE], 2, pmax(Matrix::colSums(m), 1), "/") * 1e4)
  x }))
expr <- expr[, asg$cell]

rows <- list()
for (ct in unique(mk$cell_type)) {
  in_ct <- asg$cell_type == ct
  for (st in setdiff(unique(asg$state[in_ct]), "unresolved")) {
    sel <- in_ct & asg$state == st
    g <- intersect(mk$gene[mk$cell_type == ct], rownames(expr))
    rows[[length(rows) + 1]] <- data.frame(
      cell_type = ct, state = st, gene = g,
      percent_nuclei_detected = round(100 * Matrix::rowMeans(expr[g, sel, drop = FALSE] > 0), 2),
      mean_log_expression = round(Matrix::rowMeans(expr[g, sel, drop = FALSE]), 4),
      n_nuclei = sum(sel), stringsAsFactors = FALSE)
  }
}
out <- bind_rows(rows)

# Each label's canonical genes: nuclei detected in the state and in the rest of its compartment.
canon_rows <- lapply(seq_len(nrow(labels)), function(i) {
  in_ct <- asg$cell_type == labels$cell_type[i]
  sel <- in_ct & asg$state == labels$state[i]
  g <- strsplit(labels$canonical_markers[i], ";")[[1]]
  stopifnot(all(g %in% rownames(expr)))
  data.frame(cell_type = labels$cell_type[i], state = labels$state[i], label = labels$label[i], gene = g,
             percent_detected_state = round(100 * Matrix::rowMeans(expr[g, sel, drop = FALSE] > 0), 1),
             percent_detected_rest = round(100 * Matrix::rowMeans(expr[g, in_ct & !sel, drop = FALSE] > 0), 1),
             stringsAsFactors = FALSE) })
canon_tbl <- if (length(canon_rows)) bind_rows(canon_rows) else
  data.frame(cell_type = character(), state = character(), label = character(), gene = character(),
             percent_detected_state = numeric(), percent_detected_rest = numeric())

spec <- register_analysis(
  analysis_id = paste0("I7d_", PREFIX, "_markers_described"), cohort = PRIMARY_COHORT,
  comparison = "none (description)", cell_population = paste("states of", CFG$population_label, "from R/17"),
  method = paste0("For every marker of a compartment's states, the percentage of each state's nuclei ",
                  "in which it is detected and its mean log(1 + expression per 10,000 molecules), ",
                  "on DecontX-corrected counts"),
  model = "none", inference = "descriptive")
write_result_table(out, out_name("marker_expression"), spec, dir = path_investigations())
write_result_table(canon_tbl, out_name("canonical_markers"), spec, dir = path_investigations())
