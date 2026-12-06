# =============================================================================
# 42_partial_correlation_given_grade.R
#
# Purpose:          Separate the accessibility-expression correlation at the
#                   candidate regions from the grade contrast that selected
#                   them, so the correlation is not read as independent support.
# Inputs:           results/tables/candidate_region_patient_values.csv
# Outputs:          results/tables/candidate_region_partial_correlation.csv
# Statistical unit: PATIENT
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHY THIS EXISTS
#   R/28 reports, for each candidate region, the Spearman correlation between a
#   patient's accessibility at the region and their expression of the assigned
#   gene. For the lead region that value is 0.84, and read on its own it looks
#   like the chromatin and the transcript corroborate each other.
#
#   They corroborate each other less than that. The regions were SELECTED for
#   differing between Gleason 3+4 and 4+3, and a gene that also differs by grade
#   will correlate with them across these ten patients whether or not the region
#   has anything to do with it. Part of the 0.84 is the grade difference counted
#   twice.
#
#   This step holds grade constant and reports what is left. Both variables are
#   ranked, each is residualised on grade, and the residuals are correlated -
#   the Spearman analogue of a partial correlation. With ten patients in two
#   groups of five the estimate is itself imprecise, so the within-group
#   correlations are reported beside it: a link that is real should not change
#   sign between the two groups, and one that changes sign is noise.
#
# WHAT IT IS NOT
#   It is not a test. No P value is computed and none should be, because the
#   regions reaching this table were chosen on the same contrast being removed.
#   The numbers are here so the correlation in the text can be read with its
#   confound stated.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
spec <- register_analysis(
  analysis_id = "CAND_partial_correlation",
  cohort = "gleason7_all_races",
  comparison = "gleason_4plus3 vs gleason_3plus4",
  cell_population = "per cell type",
  method = "Spearman correlation of grade-residualised ranks",
  model = "rank(accessibility) ~ grade; rank(expression) ~ grade",
  covariates = "gleason_group",
  inference = "descriptive",
  notes = paste("No P values: the regions were selected on the contrast being",
                "removed, so a test here would be circular."))

pv <- read.csv(path_tables("candidate_region_patient_values.csv"), stringsAsFactors = FALSE)
pv <- pv[!is.na(pv$expression_log2_cpm), ]
stopifnot(nrow(pv) > 0, !anyNA(pv$log2_cpm), !anyNA(pv$grade))

one <- function(d) {
  stopifnot(length(unique(d$sample_id)) == nrow(d))
  x <- rank(d$log2_cpm); y <- rank(d$expression_log2_cpm); g <- factor(d$grade)
  # Residualising ranks on grade is what removes the contrast the region was
  # picked on; correlating the residuals is the partial Spearman.
  part <- suppressWarnings(cor(resid(lm(x ~ g)), resid(lm(y ~ g))))
  by_g <- vapply(levels(g), function(lv) {
    i <- d$grade == lv
    suppressWarnings(cor(d$log2_cpm[i], d$expression_log2_cpm[i], method = "spearman"))
  }, numeric(1))
  data.frame(
    peak = d$peak[1], cell_type = d$cell_type[1], gene = d$expression_gene[1],
    n_patients = nrow(d),
    spearman_all = round(suppressWarnings(
      cor(d$log2_cpm, d$expression_log2_cpm, method = "spearman")), 3),
    spearman_within_3plus4 = round(unname(by_g["gleason_3plus4"]), 3),
    spearman_within_4plus3 = round(unname(by_g["gleason_4plus3"]), 3),
    partial_given_grade = round(part, 3),
    sign_consistent_within_grade =
      !is.na(by_g["gleason_3plus4"]) && !is.na(by_g["gleason_4plus3"]) &&
      sign(by_g["gleason_3plus4"]) == sign(by_g["gleason_4plus3"]),
    stringsAsFactors = FALSE)
}

out <- do.call(rbind, lapply(split(pv, pv$peak), one))
out <- out[order(-abs(out$spearman_all)), ]
message("  regions: ", nrow(out),
        " | correlations that keep their sign within both grade groups: ",
        sum(out$sign_consistent_within_grade))
write_result_table(out, "candidate_region_partial_correlation", spec,
                   software_packages = "stats")
