# =============================================================================
# 38_quantify_composition_trends.R
#
# Purpose:          Put numbers on the compositional differences the primary test
#                   cannot resolve, so the manuscript can say how large they are,
#                   how consistent they are between men, and how many men it would
#                   take to test them — instead of reporting a non-significant P
#                   value and leaving the reader to guess.
# Inputs:           results/tables/composition_per_patient.csv       (R/16)
#                   results/tables/composition_propeller.csv         (R/16)
#                   results/tables/detection_limit_summary.csv       (R/26)
# Outputs:          results/tables/composition_trend_power.csv
# Statistical unit: PATIENT (5 vs 5)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHAT THIS IS AND IS NOT
#   It is NOT a second test of the same hypothesis. The inferential result for
#   composition is propeller in R/16, and it stands: nothing differs. Re-testing
#   the same data with a rank statistic and quoting whichever P value is smaller
#   would be test-shopping, so no new P value is computed here.
#
#   It IS a description of effect size, consistency and power:
#     - observed_difference    how big the shift is, in proportion points
#     - prob_superiority       in what fraction of the 25 cross-grade pairs the
#                              4+3 man is higher (0.5 = no ordering); this says
#                              whether a shift is consistent or driven by one man
#     - detection_limit        the smallest difference R/26 could recover at 80%
#     - power_at_current_n     power to detect the OBSERVED difference at 5 vs 5
#     - n_per_group_80/90      men per grade needed to test the observed shift
#
#   A difference below its detection limit means the study is blind to it, not
#   that it is absent. That distinction is the point of the table.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary
suppressPackageStartupMessages({ library(dplyr) })

per_pat <- read.csv(path_tables("composition_per_patient.csv"), stringsAsFactors = FALSE)
prop    <- read.csv(path_tables("composition_propeller.csv"), stringsAsFactors = FALSE)
limits  <- read.csv(path_tables("detection_limit_summary.csv"), stringsAsFactors = FALSE)
status  <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)

lim_comp <- limits[limits$modality == "composition", c("cell_type", "detection_limit")]

rows <- lapply(sort(unique(per_pat$cell_type_reviewed)), function(ct) {
  d <- per_pat[per_pat$cell_type_reviewed == ct, ]
  a <- d$proportion[d$gleason_group == "gleason_3plus4"]   # lower grade
  b <- d$proportion[d$gleason_group == "gleason_4plus3"]   # higher grade
  if (length(a) < 2 || length(b) < 2) return(NULL)

  delta <- mean(b) - mean(a)
  sd_p  <- sqrt(((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) /
                  (length(a) + length(b) - 2))
  # Probability of superiority: ties count a half, as in the Mann-Whitney U.
  ps <- mean(outer(b, a, ">")) + 0.5 * mean(outer(b, a, "=="))

  pw <- function(power, d = delta, s = sd_p) {
    if (!is.finite(d) || !is.finite(s) || d == 0 || s == 0) return(NA_integer_)
    as.integer(ceiling(power.t.test(delta = abs(d), sd = s,
                                    power = power, sig.level = 0.05)$n))
  }
  # Same finiteness guard as pw(): an NA proportion would otherwise make this
  # `if (NA)` and abort the run rather than produce NA.
  power_now <- if (!is.finite(delta) || !is.finite(sd_p) || delta == 0 || sd_p == 0)
    NA_real_ else power.t.test(n = length(a), delta = abs(delta), sd = sd_p,
                               sig.level = 0.05)$power

  # HOW UNCERTAIN IS THAT COHORT SIZE?
  #
  # n_per_group_for_80pct is computed from an effect estimated on five men per
  # arm, so it is a point estimate conditional on that estimate and nothing more.
  # Bootstrapping the men gives the interval, which is wide enough that quoting
  # the point estimate alone would misrepresent it. Seeded for reproducibility.
  set.seed(PROJECT_SEED)
  boot_n <- vapply(seq_len(2000L), function(z) {
    ab <- sample(a, length(a), replace = TRUE); bb <- sample(b, length(b), replace = TRUE)
    d <- mean(bb) - mean(ab)
    s <- sqrt(((length(ab) - 1) * var(ab) + (length(bb) - 1) * var(bb)) /
                (length(ab) + length(bb) - 2))
    v <- suppressWarnings(tryCatch(pw(0.80, d, s), error = function(e) NA_integer_))
    if (is.null(v)) NA_real_ else as.numeric(v)
  }, numeric(1))
  boot_n <- boot_n[is.finite(boot_n)]
  ci <- if (length(boot_n) >= 100) stats::quantile(boot_n, c(0.025, 0.975), names = FALSE)
        else c(NA_real_, NA_real_)

  lim <- lim_comp$detection_limit[lim_comp$cell_type == ct]
  lim <- if (length(lim)) lim[1] else NA_real_
  # propeller names its column cell_type_reviewed; naming it cell_type here would
  # partial-match silently (the very thing options(warnPartialMatchDollar) catches).
  pr  <- prop[prop$cell_type_reviewed == ct, ]

  data.frame(
    cell_type = ct,
    inference_status = status$inference_status[status$cell_type_reviewed == ct][1],
    mean_3plus4 = round(mean(a), 4), mean_4plus3 = round(mean(b), 4),
    observed_difference = round(delta, 4),
    observed_difference_points = round(100 * delta, 2),
    pooled_sd = round(sd_p, 4),
    standardised_effect = round(delta / sd_p, 2),
    prob_superiority_4plus3 = round(ps, 2),
    primary_p_propeller = if (nrow(pr)) pr$P.Value[1] else NA_real_,
    primary_fdr_propeller = if (nrow(pr)) pr$FDR[1] else NA_real_,
    detection_limit = round(lim, 4),
    difference_below_detection_limit = !is.na(lim) && abs(delta) < lim,
    power_at_current_n = round(power_now, 2),
    n_per_group_for_80pct = pw(0.80),
    n_per_group_for_90pct = pw(0.90),
    n_for_80pct_boot_lower = round(ci[1]), n_for_80pct_boot_upper = round(ci[2]),
    stringsAsFactors = FALSE)
})

res <- bind_rows(rows) |> arrange(desc(prob_superiority_4plus3))

spec <- register_analysis(
  analysis_id     = "POWER_composition_trends",
  cohort          = PRIMARY_COHORT,
  comparison      = "gleason_4plus3 vs gleason_3plus4",
  group1_label    = "gleason_3plus4", group2_label = "gleason_4plus3",
  # Counted over distinct men, not over the rows of whichever cell type happens
  # to sit first in the file.
  n_group1 = length(unique(per_pat$sample_id[per_pat$gleason_group == "gleason_3plus4"])),
  n_group2 = length(unique(per_pat$sample_id[per_pat$gleason_group == "gleason_4plus3"])),
  cell_population = "all annotated cell types",
  method = paste("Effect size, between-man consistency (probability of superiority)",
                 "and power for the OBSERVED difference in mean proportion.",
                 "No new hypothesis test: the inferential result is propeller in R/16,",
                 "whose P and FDR are carried here unchanged."),
  model = "two-sample t-test power for the observed difference and pooled SD",
  covariates = "none",
  inference = "descriptive",
  notes = paste("A difference below detection_limit means the design is blind to it;",
                "it is not evidence of absence."))

write_result_table(res, "composition_trend_power", spec,
                   inputs = c(path_tables("composition_per_patient.csv"),
                              path_tables("composition_propeller.csv"),
                              path_tables("detection_limit_summary.csv"),
                              path_tables("compartment_inference_status.csv")),
                   software_packages = "stats")

for (i in seq_len(nrow(res))) {
  message(sprintf("  %-24s %+.2f points  P(4+3 higher)=%.2f  floor %.2f points  power %.2f  n80=%s",
                  res$cell_type[i], res$observed_difference_points[i],
                  res$prob_superiority_4plus3[i], 100 * res$detection_limit[i],
                  res$power_at_current_n[i], res$n_per_group_for_80pct[i]))
}
