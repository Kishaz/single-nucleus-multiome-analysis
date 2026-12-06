# =============================================================================
# grade_test.R — the exact grade test of a per-man value (cell states, R/18)
# =============================================================================
# One value per man, compared between 3+4 and 4+3 against every division of the
# ten men; also fitted with age and stage, and checked within the pT3 tumors.
# It reads the caller's `patients`, `cov_all`, `splits` and `observed_4plus3`.
grade_test <- function(values, label, ct, expected_higher, subgroup = patients) {
  v <- values[subgroup]; g <- cov_all[subgroup, "group"]
  a <- v[g == "gleason_3plus4"]; b <- v[g == "gleason_4plus3"]
  if (!all(is.finite(c(a, b))) || length(a) < 3 || length(b) < 3) return(NULL)
  sp <- Filter(function(x) length(intersect(x, subgroup)) >= 3 &&
                 length(setdiff(subgroup, x)) >= 3, splits)
  null <- vapply(sp, function(x) {
    i <- intersect(subgroup, x); j <- setdiff(subgroup, x)
    abs(mean(values[i]) - mean(values[j])) }, numeric(1))
  obs <- abs(mean(b) - mean(a))
  # Grade is entangled with age and stage here, so any axis worth reporting is
  # also fitted with them in the model and within the T3 tumors alone.
  cv2 <- cov_all[subgroup, , drop = FALSE]
  fit <- tryCatch(summary(lm(v ~ cv2$group + cv2$age + cv2$stage))$coefficients, 
                  error = function(e) NULL)
  arow <- if (!is.null(fit) && any(grepl("^cv2\\$group", rownames(fit))))
    fit[grep("^cv2\\$group", rownames(fit))[1], ] else rep(NA_real_, 4)
  t3 <- subgroup[cv2$stage == "T3"]
  t3g <- cov_all[t3, "group"]
  t3d <- if (sum(t3g == "gleason_4plus3") >= 3 && sum(t3g == "gleason_3plus4") >= 2)
    mean(values[t3][t3g == "gleason_4plus3"]) - mean(values[t3][t3g == "gleason_3plus4"]) else NA_real_
  out_row <- data.frame(cell_type = ct, axis = label, n_patients = length(subgroup),
             mean_3plus4 = round(mean(a), 4), mean_4plus3 = round(mean(b), 4),
             difference_4plus3_minus_3plus4 = round(mean(b) - mean(a), 4),
             direction = ifelse(mean(b) > mean(a), "higher in 4+3", "higher in 3+4"),
             matches_immunoregulatory_prediction =
               if (is.na(expected_higher)) NA else (mean(b) > mean(a)) == expected_higher,
             wilcoxon_pvalue = signif(suppressWarnings(wilcox.test(b, a)$p.value), 3),
             n_splits = length(sp),
             n_splits_at_least_as_extreme = sum(null >= obs - 1e-12),
             empirical_p = signif(sum(null >= obs - 1e-12) / length(sp), 3),
             age_stage_adjusted_coefficient = round(arow[1], 4),
             age_stage_adjusted_p = signif(arow[4], 3),
             n_T3 = length(t3),
             difference_within_T3 = round(t3d, 4),
             keeps_direction_in_T3 = if (is.na(t3d)) NA else sign(t3d) == sign(mean(b) - mean(a)),
             stringsAsFactors = FALSE)
  # The 126 values themselves, so the null can be drawn rather than summarized.
  attr(out_row, "null") <- data.frame(
    cell_type = ct, axis = label, split = seq_along(sp), value = null,
    is_grade_split = vapply(sp, function(x)
      setequal(intersect(subgroup, x), intersect(subgroup, observed_4plus3)) ||
      setequal(setdiff(subgroup, x), intersect(subgroup, observed_4plus3)), logical(1)),
    observed = obs, stringsAsFactors = FALSE)
  out_row
}
