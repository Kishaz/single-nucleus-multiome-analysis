# =============================================================================
# 18_test_cell_states.R
# Purpose:          Compare the frozen cell states between the grades.
# Inputs:           results/investigations/{immune_substate,tissue_state}_assignments.csv (R/17, committed)
#                   results/investigations/{immune_substate,tissue_state}_definitions.csv (R/17, committed)
# Outputs:          results/investigations/{immune_substate,tissue_state}_shares_by_patient.csv
#                   results/investigations/{immune_substate,tissue_state}_grade_tests.csv
#                   results/investigations/{immune_substate,tissue_state}_null.csv
# Statistical unit: PATIENT (5 vs 5)
# Author:           Samuel Mwamburi
# WHY SEPARATE FROM R/17
#   The states were defined without grade. This script will not run unless the
#   state files are committed and unchanged, so the states cannot be adjusted
#   after their grade comparison has been seen.
# THE TEST
#   Each man's share of his compartment's nuclei in each state, compared with
#   all 126 divisions of the ten men (two-sided), with BH across the states of a
#   compartment. Sensitivity: men with fewer than grade_test_min_nuclei nuclei in
#   the compartment left out. Every state is reported, whichever way it falls.
#   The difference in share has a confidence interval from inverting the same
#   exact test: the shifts it does not reject (settings ci_level).
# RULE SETS
#   Run once per rule set in the settings (STATE_SET), writing to
#   results/investigations/:
#   immune_substates (T cells, myeloid cells)
#     immune_substate_shares_by_patient.csv
#     immune_substate_grade_tests.csv
#     immune_substate_null.csv
#   tissue_states (luminal epithelium, fibroblasts, endothelium)
#     tissue_state_shares_by_patient.csv
#     tissue_state_grade_tests.csv
#     tissue_state_null.csv
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))
suppressPackageStartupMessages(library(dplyr))

# Which rule set: immune_substates (the default) or tissue_states, both in
# settings; the same code runs either, so the two analyses cannot drift apart.
STATE_SET <- Sys.getenv("STATE_SET", "immune_substates")
CFG <- settings[[STATE_SET]]  # settings-scan: ignore; declared by step(env =)
if (is.null(CFG)) stop("No settings block named ", STATE_SET, call. = FALSE)
PREFIX <- CFG$output_prefix
out_name <- function(x) paste0(PREFIX, "_", x)
PRIMARY_COHORT <- settings$cohorts$primary
FROZEN <- path_investigations(paste0(out_name(c("assignments", "definitions")), ".csv"))
# The states must be the ones committed before any grade test: the definition
# step may rerun (a rebuild), but its states must come out identical to the
# committed files. Only the provenance columns (commit, software) may differ.
PROVENANCE <- c("analysis_id", "cohort", "comparison", "n_patients_group1", "n_patients_group2",
                "cell_population", "method", "model", "covariates", "inference",
                "software_version", "git_commit")
for (f in FROZEN) {
  rel <- .rel_to_root(f)
  committed <- tryCatch(read.csv(text = system2("git", c("-C", .r, "show", paste0("HEAD:", rel)), stdout = TRUE),
                                 stringsAsFactors = FALSE), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(committed)) stop(rel, " must be committed before the states are tested.", call. = FALSE)
  now <- read.csv(f, stringsAsFactors = FALSE)
  keep <- setdiff(names(committed), PROVENANCE)
  # Names are compared with the provenance columns removed from both sides, as
  # the note above says: the freeze is about the states, not the bookkeeping.
  # Compared whole, dropping the commit column from every result table would
  # have read as the states having changed.
  if (!identical(setdiff(names(now), PROVENANCE), keep) ||
      !isTRUE(all.equal(now[keep], committed[keep], check.attributes = FALSE)))
    stop(rel, " differs from its committed version: the states changed after they were frozen.", call. = FALSE)
}

samples  <- read_samples(PRIMARY_COHORT)
cov_all  <- grade_covariates(samples)
patients <- rownames(cov_all)
observed_4plus3 <- patients[cov_all$group == "gleason_4plus3"]
splits <- combn(patients, 5, simplify = FALSE)
splits <- splits[!duplicated(vapply(splits, function(x)
  min(paste(sort(x), collapse = "|"), paste(sort(setdiff(patients, x)), collapse = "|")),
  character(1)))]
stopifnot(length(splits) == 126)

# The exact null over the divisions, the age- and stage-adjusted coefficient,
# and the direction within the pT3 tumors alone.
source(file.path(.r, "R", "functions", "grade_test.R"))

asg <- read.csv(FROZEN[1], stringsAsFactors = FALSE)
defs <- read.csv(FROZEN[2], stringsAsFactors = FALSE)
stopifnot(setequal(unique(asg$sample_id), patients))

# Every state of a compartment for every man, zero where he has none.
shares <- merge(distinct(asg, cell_type, state), data.frame(sample_id = patients)) |>
  left_join(count(asg, cell_type, sample_id, state), by = c("cell_type", "state", "sample_id")) |>
  mutate(n = coalesce(n, 0L)) |>
  group_by(cell_type, sample_id) |> mutate(n_compartment = sum(n), share = n / n_compartment) |>
  ungroup() |> mutate(grade = as.character(cov_all[sample_id, "group"]))

# All 252 ways of choosing five of the ten men as "4+3", for the interval.
ASSIGN <- sapply(combn(10, 5, simplify = FALSE), function(i) as.numeric(seq_len(10) %in% i))
exact_ci <- function(v) {
  g <- as.character(cov_all[patients, "group"])
  a <- v[patients][g == "gleason_3plus4"]; b <- v[patients][g == "gleason_4plus3"]
  d_grid <- seq(-1, 1, by = CFG$ci_step)
  keep <- vapply(d_grid, function(d) {
    x <- c(a, b - d)
    null <- colSums(x * ASSIGN) / 5 - colSums(x * (1 - ASSIGN)) / 5
    mean(abs(null) >= abs(mean(b - d) - mean(a)) - 1e-12) > 1 - CFG$ci_level
  }, logical(1))
  stopifnot(any(keep), !keep[1], !keep[length(keep)])     # the interval lies inside the grid
  range(d_grid[keep])
}

tests <- list(); nulls <- list()
for (ct in unique(defs$cell_type)) {
  for (st in defs$state[defs$cell_type == ct]) {
    d <- shares |> filter(cell_type == ct, state == st)
    v <- setNames(d$share, d$sample_id)[patients]
    r <- grade_test(v, st, ct, expected_higher = NA)
    ci <- exact_ci(v)
    r$ci_low <- round(ci[1], 4); r$ci_high <- round(ci[2], 4)
    r$ci_level <- CFG$ci_level
    big <- d$sample_id[d$n_compartment >= CFG$grade_test_min_nuclei]
    rs <- grade_test(v, st, ct, expected_higher = NA, subgroup = intersect(patients, big))
    r$empirical_p_sensitivity <- if (is.null(rs)) NA_real_ else rs$empirical_p
    r$n_patients_sensitivity <- length(big)
    tests[[length(tests) + 1]] <- r
    nulls[[length(nulls) + 1]] <- attr(r, "null")
  }
}
tests <- bind_rows(tests) |> rename(state = axis) |>
  group_by(cell_type) |> mutate(fdr_within_compartment = signif(p.adjust(empirical_p, "BH"), 3)) |>
  ungroup() |> select(-matches_immunoregulatory_prediction) |> arrange(cell_type, empirical_p)
nulls <- bind_rows(nulls) |> rename(state = axis)

message("\n--- frozen states between the grades (share of the compartment's nuclei) ---")
print(as.data.frame(tests[, c("cell_type", "state", "mean_3plus4", "mean_4plus3",
                              "difference_4plus3_minus_3plus4", "ci_low", "ci_high", "empirical_p",
                              "fdr_within_compartment", "empirical_p_sensitivity",
                              "age_stage_adjusted_p", "keeps_direction_in_T3")]), row.names = FALSE)

spec <- register_analysis(
  analysis_id = paste0("I7b_", STATE_SET, "_by_grade"), cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3", n_group1 = 5, n_group2 = 5,
  cell_population = paste("states of", CFG$population_label, "from R/17"),
  method = paste0("Per-man share of the compartment's nuclei in each frozen state; two-sided exact ",
                  "test over all 126 divisions of the ten men; BH within compartment; sensitivity ",
                  "without men below ", CFG$grade_test_min_nuclei, " nuclei; ",
                  100 * CFG$ci_level, "% interval by inverting the exact test over all 252 assignments"),
  model = "~ gleason_group (+ age + stage in the adjusted coefficient)", inference = "inferential",
  notes = "States were defined without grade and committed before this test was run.")
write_result_table(as.data.frame(shares), out_name("shares_by_patient"), spec, dir = path_investigations())
write_result_table(as.data.frame(tests), out_name("grade_tests"), spec, dir = path_investigations())
write_result_table(as.data.frame(nulls), out_name("null"), spec, dir = path_investigations())
