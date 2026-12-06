# =============================================================================
# 37_locate_regions_in_states.R
#
# Purpose:          Say WHICH cell state carries each grade-associated region.
#                   The six robust regions (R/23) are defined per cell type; the
#                   cell states (R/17) subdivide those cell types. This script
#                   measures accessibility at each region across the states of
#                   its own compartment, so the regions can be located in a named
#                   population rather than in a whole compartment.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/robust_differential_peaks.csv        (R/23)
#                   results/investigations/immune_substate_assignments.csv (R/17)
#                   results/investigations/tissue_state_assignments.csv    (R/17)
# Outputs:          results/tables/candidate_region_state_accessibility.csv
# Statistical unit: NUCLEUS for the descriptive summaries, PATIENT for the
#                   per-man spread. No hypothesis is tested here.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHY THIS IS DESCRIPTIVE AND CONTAINS NO GRADE COMPARISON
#   The states hold 56-406 nuclei spread over 7-10 men, i.e. roughly 6-30 nuclei
#   per man. Differential testing by grade at that depth can only return nulls
#   that mean nothing, and R/26 already bounds what this cohort can resolve at
#   the much larger cell-type level. The question asked here is therefore not
#   "does this state differ between the grades" but "in which cells is the region
#   accessible at all", which the data can answer.
#
#   Grade is deliberately absent from every output column. A reader cannot mine
#   this table for a grade effect, because it does not contain one.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
})

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
meta <- disc@meta.data
samples <- read_samples(PRIMARY_COHORT)

regions <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
message("Regions to locate: ", nrow(regions))

# ---- State assignments, both families in one table ---------------------------
# A nucleus appears in at most one of the two families (they cover different
# compartments), so a simple row bind is unambiguous.
asg <- bind_rows(
  read.csv(path_investigations("immune_substate_assignments.csv"), stringsAsFactors = FALSE),
  read.csv(path_investigations("tissue_state_assignments.csv"), stringsAsFactors = FALSE)
)[, c("cell", "sample_id", "cell_type", "state")]
asg <- asg[asg$cell %in% colnames(atac), ]
stopifnot(!anyDuplicated(asg$cell))

# Only states that survived R/19 are named; everything else is pooled as
# "other nuclei of this compartment" so the denominators stay honest.
robust <- bind_rows(
  read.csv(path_investigations("immune_substate_robustness_summary.csv"), stringsAsFactors = FALSE),
  read.csv(path_investigations("tissue_state_robustness_summary.csv"), stringsAsFactors = FALSE)
) |> filter(robust) |> transmute(cell_type, state)
asg$state_reported <- ifelse(
  paste(asg$cell_type, asg$state) %in% paste(robust$cell_type, robust$state),
  asg$state, "not in a reproducible state")

# Total ATAC counts per nucleus: the denominator for CPM, taken over the whole
# peak set rather than the peaks of one compartment.
depth <- Matrix::colSums(atac)

out <- list()
for (i in seq_len(nrow(regions))) {
  pk <- regions$peak[i]
  ct <- regions$cell_type[i]
  # A missing peak becomes a flagged row, never a silently shorter table: the
  # manuscript states how many robust regions there are, and a table with fewer
  # rows than regions would contradict it without saying so.
  if (!pk %in% rownames(atac)) {
    message("  PEAK ABSENT FROM MATRIX: ", pk)
    out[[length(out) + 1L]] <- data.frame(
      peak = pk, assigned_gene = regions$assigned_gene[i], cell_type = ct,
      state = "peak absent from matrix", n_nuclei = NA_integer_, n_patients = NA_integer_,
      pct_nuclei_with_fragment = NA_real_, state_cpm = NA_real_,
      median_patient_cpm = NA_real_, min_patient_cpm = NA_real_, max_patient_cpm = NA_real_,
      n_patients_with_fragment = NA_integer_,
      states_defined_in_compartment = NA, stringsAsFactors = FALSE)
    next
  }

  # The region's own compartment, and the states inside it.
  in_ct <- asg[asg$cell_type == ct, ]
  if (!nrow(in_ct)) {
    message("  no state assignments for ", ct, " (states were not defined in this compartment)")
    out[[length(out) + 1L]] <- data.frame(
      peak = pk, assigned_gene = regions$assigned_gene[i], cell_type = ct,
      state = NA_character_, n_nuclei = NA_integer_, n_patients = NA_integer_,
      pct_nuclei_with_fragment = NA_real_, state_cpm = NA_real_,
      median_patient_cpm = NA_real_, min_patient_cpm = NA_real_, max_patient_cpm = NA_real_,
      n_patients_with_fragment = NA_integer_,
      states_defined_in_compartment = FALSE, stringsAsFactors = FALSE)
    next
  }

  counts <- atac[pk, in_ct$cell]
  dep    <- depth[in_ct$cell]

  for (s in sort(unique(in_ct$state_reported))) {
    k <- in_ct$state_reported == s
    # POOLED, NOT A MEAN OF PER-NUCLEUS RATIOS.
    #
    # Averaging counts/depth over nuclei weights every nucleus equally however
    # shallow it is, and these nuclei span 45 to 43,435 total counts: one
    # fragment in a 177-count nucleus scores 5,650 CPM and can set a state's
    # mean by itself. That estimator ranked the capillary state above the venous
    # one here while the capillary state had FEWER fragment-bearing nuclei
    # (6.8% against 8.3%) - a contradiction visible in the table it produced.
    # Pooling counts over depth is the accessibility of the state; the per-man
    # pseudobulk below then shows whether the men agree.
    state_cpm <- sum(counts[k]) / sum(dep[k]) * 1e6
    per_man <- tapply(seq_len(sum(k)), in_ct$sample_id[k], function(idx) {
      ck <- counts[k][idx]; dk <- dep[k][idx]
      sum(ck) / sum(dk) * 1e6
    })
    per_man <- per_man[!is.na(per_man)]
    out[[length(out) + 1L]] <- data.frame(
      peak = pk, assigned_gene = regions$assigned_gene[i], cell_type = ct, state = s,
      n_nuclei = sum(k), n_patients = length(per_man),
      pct_nuclei_with_fragment = round(100 * mean(counts[k] > 0), 1),
      state_cpm = round(state_cpm, 2),
      median_patient_cpm = round(stats::median(per_man), 2),
      min_patient_cpm = round(min(per_man), 2),
      max_patient_cpm = round(max(per_man), 2),
      # How many men carry any fragment at all: a state whose signal rests on one
      # man is not a localisation, and this column says so without interpretation.
      n_patients_with_fragment = length(unique(in_ct$sample_id[k][counts[k] > 0])),
      states_defined_in_compartment = TRUE, stringsAsFactors = FALSE)
  }
}

res <- bind_rows(out)

# How concentrated is accessibility across the states of the region's own
# compartment? The denominator is the compartment pooled over its nuclei, not the
# unweighted average of the state values, so states of very different size do not
# distort it. Grouping is by peak AND cell type because a peak can be robust in
# more than one compartment, and pooling those would be meaningless.
#
# The ratio is left NA where the compartment has fewer than two reproducible
# states: with one bucket the value is 1 by construction and would read as a
# measured enrichment.
res <- res |>
  group_by(peak, cell_type) |>
  mutate(
    n_reproducible_states = sum(states_defined_in_compartment %in% TRUE &
                                  !state %in% "not in a reproducible state"),
    compartment_cpm = ifelse(any(states_defined_in_compartment %in% TRUE),
                             round(weighted.mean(state_cpm, n_nuclei, na.rm = TRUE), 2),
                             NA_real_),
    state_enrichment_vs_compartment =
      ifelse(states_defined_in_compartment %in% TRUE & n_reproducible_states >= 2,
             round(state_cpm / weighted.mean(state_cpm, n_nuclei, na.rm = TRUE), 2),
             NA_real_)) |>
  ungroup() |>
  arrange(peak, desc(state_cpm))

spec <- register_analysis(
  analysis_id     = "STATE_region_localisation",
  cohort          = PRIMARY_COHORT,
  comparison      = "none (accessibility by cell state, not by grade)",
  cell_population = "the compartment of each robust region",
  method          = paste("Mean CPM at each robust region across the reproducible",
                          "cell states of its own compartment; CPM normalized to each",
                          "nucleus's total ATAC counts; per-man means summarized by",
                          "median and range. Descriptive only."),
  model           = "none",
  covariates      = "none",
  inference       = "descriptive",
  notes           = paste("States hold 6-30 nuclei per man, which cannot support a",
                          "grade test; grade is therefore absent from this table."))

write_result_table(res, "candidate_region_state_accessibility", spec,
                   inputs = c(path_results("_objects", "multiome_final.rds"),
                              path_tables("robust_differential_peaks.csv"),
                              path_investigations("immune_substate_assignments.csv"),
                              path_investigations("tissue_state_assignments.csv"),
                              # These decide which states are named at all.
                              path_investigations("immune_substate_robustness_summary.csv"),
                              path_investigations("tissue_state_robustness_summary.csv")))

for (pk in unique(res$peak)) {
  r <- res[res$peak == pk & res$states_defined_in_compartment, ]
  if (!nrow(r)) next
  g <- r$assigned_gene[1]
  message("\n", pk, "  (", g, ", ", r$cell_type[1], ")")
  for (j in seq_len(nrow(r))) {
    message(sprintf("    %-32s %5d nuclei  %4.1f%% with fragment (%d men)  CPM %7.2f%s",
                    substr(r$state[j], 1, 32), r$n_nuclei[j], r$pct_nuclei_with_fragment[j],
                    r$n_patients_with_fragment[j], r$state_cpm[j],
                    ifelse(is.na(r$state_enrichment_vs_compartment[j]), "",
                           sprintf("  (x%.2f of compartment)", r$state_enrichment_vs_compartment[j]))))
  }
}
