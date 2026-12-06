# =============================================================================
# 34_build_community_resource.R
#
# Purpose:          Assemble the shareable resource: the atlas description, the
#                   full result tables including NOMINAL-p exploratory tiers,
#                   and a README that tells a user exactly how much weight each
#                   tier carries.
# Inputs:           results/tables/*, metadata/*, results/qc/*
# Outputs:          results/resource/  (tables + RESOURCE_README.md)
# Statistical unit: varies by table; stated per table
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# ON NOMINAL p-VALUES
#   Exploratory tiers ARE included, because a hypothesis-generating table is
#   genuinely useful to the community and discarding everything below FDR<0.05
#   wastes real information. They are labeled `tier` = "exploratory (nominal p,
#   NOT corrected)" on every row, alongside the corrected q-value, and the
#   README states the expected false-positive count for each table: the
#   textbook 1% of features tested, and the count the exact permutation null
#   gives (median and 95th percentile over the 126 divisions of R/25), which in
#   this cohort can be several times larger.
#
#   Labeled this way the tables are a resource. Unlabeled they would be a
#   misrepresentation, which is the only reason the labels are non-negotiable.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary
suppressPackageStartupMessages({ library(dplyr) })

out_dir <- path_results("resource")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

FDR_SIG <- settings$statistics$fdr_significant
NOMINAL <- 0.01   # exploratory tier threshold

tier_of <- function(q, p) {
  dplyr::case_when(
    !is.na(q) & q < FDR_SIG ~ "confirmatory (FDR<0.05)",
    !is.na(q) & q < settings$statistics$fdr_suggestive_upper ~ "suggestive (FDR 0.05-0.10)",
    p < NOMINAL ~ "exploratory (nominal p, NOT corrected)",
    TRUE ~ "not reported"
  )
}

manifest <- list()

# What is published is the study's content. The bookkeeping columns every result
# table carries (which analysis wrote it, at which commit) are internal and are
# dropped here; method, model and software stay, because they help reuse.
INTERNAL_COLUMNS <- c("analysis_id", "git_commit", "git_clean", "written_utc")
publish_csv <- function(d, out) {
  d <- d[, setdiff(names(d), INTERNAL_COLUMNS), drop = FALSE]
  # An analysis column named like a provenance column (model, cohort, method)
  # leaves two columns of that name in the written file, which every reader then
  # resolves differently: R renames the second, Python keeps the last. The
  # analysis column comes first, so the provenance copy is the one qualified.
  dup <- names(d)[duplicated(names(d))]
  if (length(dup)) {
    for (k in unique(dup)) {
      j <- which(names(d) == k)[-1]
      names(d)[j] <- paste0("provenance_", k)
      message("  NOTE: '", k, "' was both an analysis and a provenance column in ",
              basename(out), "; the provenance copy is published as provenance_", k)
    }
  }
  write.csv(d, out, row.names = FALSE)
}
# The published cohort table: study fields only (self-reported race; no internal
# cohort flags).
publish_patients <- function(out) {
  s <- read_samples()
  publish_csv(data.frame(sample_id = s$sample_id, age = s$age, self_reported_race = s$self_reported_race,
                         gleason = paste0(s$gleason_primary, "+", s$gleason_secondary),
                         grade_group = s$grade_group, pathologic_t_stage = s$pathologic_t_stage,
                         pathologic_n_stage = s$pathologic_n_stage,
                         study_role = ifelse(s$analysis_gleason7_all_races, "grade comparison", "atlas only")),
              out)
}

#' Export one result table with an explicit tier column.
export <- function(file, pcol, qcol, label, unit) {
  f <- path_tables(file)
  if (!file.exists(f)) return(invisible(NULL))
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (!all(c(pcol, qcol) %in% names(d))) return(invisible(NULL))
  d$tier <- tier_of(d[[qcol]], d[[pcol]])
  keep <- d[d$tier != "not reported", , drop = FALSE]
  if (!nrow(keep)) return(invisible(NULL))
  out <- file.path(out_dir, file)
  publish_csv(keep, out)
  n_expected_fp <- round(NOMINAL * nrow(d))
  manifest[[length(manifest) + 1L]] <<- data.frame(
    table = file, description = label, statistical_unit = unit,
    n_features_tested = nrow(d), n_rows_exported = nrow(keep),
    n_confirmatory = sum(keep$tier == "confirmatory (FDR<0.05)"),
    n_suggestive   = sum(grepl("^suggestive", keep$tier)),
    n_exploratory  = sum(grepl("^exploratory", keep$tier)),
    expected_false_positives_in_exploratory_tier = n_expected_fp,
    exact_null_median_at_nominal = null_for(file)$exact_null_median,
    exact_null_q95_at_nominal = null_for(file)$exact_null_q95,
    stringsAsFactors = FALSE)
  invisible(out)
}

# The background each table's nominal tier should be read against: nominal hits
# for every division of the ten men (R/25).
perm_nom <- read.csv(path_tables("permutation_statistics.csv"), stringsAsFactors = FALSE) |>
  filter(set == "primary", statistic == "n_nominal_p01", !is.na(value)) |>
  group_by(modality, cell_type) |>
  summarise(exact_null_median = median(value), exact_null_q95 = quantile(value, 0.95),
            .groups = "drop")
null_for <- function(file) {
  mod <- if (grepl("^da_", file)) "ATAC" else if (grepl("^de_", file)) "RNA" else "motif"
  ct <- sub("[.]csv$", "", sub("^(da|de)_pseudobulk_|^chromvar_motif_activity_", "", file))
  r <- perm_nom[perm_nom$modality == mod & perm_nom$cell_type == ct, ]
  if (nrow(r) == 1) r else data.frame(exact_null_median = NA_real_, exact_null_q95 = NA_real_)
}

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
cts <- status$cell_type_reviewed[status$inference_status == "inferential"]

for (ct in cts) {
  export(paste0("da_pseudobulk_", ct, ".csv"), "PValue", "FDR",
         paste0("Differential chromatin accessibility, ", ct), "patient (5 vs 5)")
  export(paste0("de_pseudobulk_", ct, ".csv"), "PValue", "FDR",
         paste0("Differential expression, ", ct,
                " - SEE README, the RNA contrast is confounded"), "patient (5 vs 5)")
  export(paste0("chromvar_motif_activity_", ct, ".csv"), "P.Value", "FDR",
         paste0("TF motif activity (chromVAR), ", ct), "patient (5 vs 5)")
}

mf <- bind_rows(manifest)
if (nrow(mf)) write.csv(mf, file.path(out_dir, "TABLE_MANIFEST.csv"), row.names = FALSE)

# The registry is updated in place as each step writes its tables, but a row
# is never removed by that mechanism, so tables from renamed or retired scripts
# would linger in it. Keep only rows whose output and script both still exist.
reg_file <- path_metadata("analysis_registry.csv")
reg <- read.csv(reg_file, stringsAsFactors = FALSE)
live <- file.exists(proj_path(reg$output_file)) & file.exists(proj_path(reg$script))
if (any(!live)) {
  message("Registry: dropping ", sum(!live), " rows for outputs or scripts that no longer exist")
  write.csv(reg[live, , drop = FALSE], reg_file, row.names = FALSE)
}

# Copy the descriptive assets that make the atlas reusable. Every one is
# REQUIRED: a missing file stops the build rather than producing a resource that
# is quietly incomplete. (Copies used to be skipped when a file was absent, so
# what the resource contained depended on what happened to have been run.)
assets <- c(
  path_tables(c("analysis_cohorts.csv", "cell_type_annotation.csv",
                "cluster_annotation_evidence.csv", "compartment_inference_status.csv",
                "robust_differential_peaks.csv",
                # how far the comparison can be trusted, and the regions
                "clinical_collinearity.csv", "adjusted_model_concordance.csv",
                "candidate_features_adjusted.csv", "permutation_summary.csv",
                "permutation_statistics.csv", "permutation_partitions.csv",
                "detection_limit_summary.csv", "rna_shift_leave_one_out.csv",
                "candidate_region_patient_values.csv",
                "candidate_region_external_accessibility.csv",
                "candidate_region_chip_annotation.csv")),
  # Malignancy calling (R/14-R/15) and the reanalyses of the shift (R/32-R/33).
  path_investigations(c("malignancy_caller_concordance.csv",
                        "decontamination_comparison.csv", "depth_matched_comparison.csv",
                        "atac_cnv_concordance.csv")),
  # The cohort and the cell-type definitions. Internal records (the provenance
  # registry, the input-file manifest, upstream processing paths) stay in the
  # repository and are not part of the published resource.
  path_metadata("cell_type_dictionary.csv"),
  path_results("tracks", "common_peak_set.bed"))
missing <- assets[!file.exists(assets)]
if (length(missing)) {
  stop("Resource inputs missing:\n  ", paste(.rel_to_root(missing), collapse = "\n  "),
       call. = FALSE)
}
for (a in assets) {
  out <- file.path(out_dir, basename(a))
  if (grepl("[.]csv$", a)) publish_csv(read.csv(a, stringsAsFactors = FALSE, check.names = FALSE), out)
  else stopifnot(file.copy(a, out, overwrite = TRUE))
}
publish_patients(file.path(out_dir, "patients.csv"))
# Anything left from an earlier assembly that is no longer published is removed,
# so the folder holds exactly this list.
expected <- c(basename(assets), "patients.csv", "TABLE_MANIFEST.csv", mf$table)
stale <- setdiff(list.files(out_dir), expected)
if (length(stale)) { message("Resource: removing ", paste(stale, collapse = ", ")); file.remove(file.path(out_dir, stale)) }

message("Resource assembled at ", .rel_to_root(out_dir))
if (nrow(mf)) print(as.data.frame(mf), row.names = FALSE)
