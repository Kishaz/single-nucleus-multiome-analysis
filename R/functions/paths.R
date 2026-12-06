# =============================================================================
# paths.R — project paths and configuration access
#
# Purpose:          Resolve every project path relative to the project root and
#                   expose config/*.yml to all scripts. No script may contain an
#                   absolute path or call setwd().
# Inputs:           config/analysis_settings.yml
# Outputs:          path helpers + the `settings` list
# Statistical unit: n/a
# Key parameters:   none
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
# =============================================================================

# Project root is located by walking up for the sentinel file, so scripts work
# from any working directory and never need setwd().
.find_project_root <- function(start = getwd()) {
  d <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, "_targets.R")) &&
        dir.exists(file.path(d, "config"))) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) {
      stop("Could not locate project root (no _targets.R + config/ found above '",
           start, "').", call. = FALSE)
    }
    d <- parent
  }
}

PROJECT_ROOT <- .find_project_root()

#' Build a path relative to the project root.
proj_path <- function(...) file.path(PROJECT_ROOT, ...)

path_config     <- function(...) proj_path("config", ...)
path_metadata   <- function(...) proj_path("metadata", ...)
path_data       <- function(...) proj_path("data", ...)
path_primary    <- function(...) proj_path("data", "primary", ...)
path_references <- function(...) proj_path("data", "references", ...)
path_validation <- function(...) proj_path("data", "validation", ...)
# Annotation made for this study, not downloaded. data/ is gitignored and is
# rebuilt from the deposits listed in metadata/data_manifest.csv, so anything
# that cannot be downloaded cannot live there: it would be untracked, absent
# from a fresh clone and unpublishable. The per-spot pathology call on the
# Kiviaho sections is ours, and the manuscript's data availability statement
# promises it with the analysis code, so it is tracked here instead.
path_annotations <- function(...) proj_path("annotations", ...)
path_results    <- function(...) proj_path("results", ...)
path_qc         <- function(...) proj_path("results", "qc", ...)
path_tables     <- function(...) proj_path("results", "tables", ...)
path_figures    <- function(...) proj_path("results", "figures", ...)
path_sensitivity<- function(...) proj_path("results", "sensitivity", ...)
# Results of the malignancy, cell-state and shift-reanalysis steps (R/14-R/20,
# R/32-R/33), kept apart from results/tables/ by their subject.
path_investigations <- function(...) proj_path("results", "investigations", ...)
path_logs       <- function(...) proj_path("logs", ...)

#' Path to a sample's CellRanger-ARC outs directory.
path_sample_outs <- function(sample_id) {
  path_primary("multiome_arc", "arc_essentials", paste0(sample_id, "_arc"), "outs")
}
path_sample_h5        <- function(sample_id) file.path(path_sample_outs(sample_id),
                                                       "filtered_feature_bc_matrix.h5")
path_sample_fragments <- function(sample_id) file.path(path_sample_outs(sample_id),
                                                       "atac_fragments.tsv.gz")

# ---- Configuration --------------------------------------------------------
.load_yaml <- function(f) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required to read project configuration.", call. = FALSE)
  }
  if (!file.exists(f)) stop("Configuration file not found: ", f, call. = FALSE)
  yaml::read_yaml(f)
}

settings      <- .load_yaml(path_config("analysis_settings.yml"))

# The global seed. Every stochastic step re-seeds explicitly; this is the default.
PROJECT_SEED <- settings$project$random_seed

#' Read the authoritative sample table.
#'
#' This is the ONLY sanctioned way for a script to learn cohort membership.
#' Constructing a cohort with a literal vector such as c("TU5","TU6","TU9")
#' anywhere downstream is a project rule violation.
read_samples <- function(cohort = NULL) {
  f <- path_metadata("samples.csv")
  if (!file.exists(f)) {
    stop("metadata/samples.csv not found. Run R/01_describe_cohort.R first.",
         call. = FALSE)
  }
  s <- utils::read.csv(f, stringsAsFactors = FALSE, na.strings = c("", "NA"))
  stopifnot(!anyDuplicated(s$sample_id))
  # The covariates live in their own file so that correcting one does not
  # invalidate every step that only needs ids and grade. Callers still see one
  # table; what each STEP depends on is declared in _targets.R.
  fc <- path_metadata("sample_covariates.csv")
  if (file.exists(fc)) {
    cv <- utils::read.csv(fc, stringsAsFactors = FALSE, na.strings = c("", "NA"))
    stopifnot(!anyDuplicated(cv$sample_id), setequal(cv$sample_id, s$sample_id))
    ord <- s$sample_id                       # merge reorders; put it back
    s <- merge(s, cv, by = "sample_id", all.x = TRUE, sort = FALSE)
    s <- s[match(ord, s$sample_id), , drop = FALSE]
    rownames(s) <- NULL
  }
  if (is.null(cohort)) return(s)

  valid <- c("all_patients", "gleason7_all_races", "gleason_3plus4", "gleason_4plus3")
  if (!cohort %in% valid) {
    stop("Unknown cohort '", cohort, "'. Valid cohorts: ",
         paste(valid, collapse = ", "), call. = FALSE)
  }
  out <- switch(cohort,
    all_patients     = s[s$analysis_all_patients, ],
    gleason7_all_races = s[s$analysis_gleason7_all_races, ],
    # The two arms of the comparison.
    gleason_3plus4   = s[s$analysis_gleason7_all_races & s$gleason_group == "gleason_3plus4", ],
    gleason_4plus3   = s[s$analysis_gleason7_all_races & s$gleason_group == "gleason_4plus3", ]
  )
  if (nrow(out) == 0L) stop("Cohort '", cohort, "' resolved to zero patients.", call. = FALSE)
  rownames(out) <- NULL
  out
}

#' Convenience: sample IDs for a cohort.
cohort_ids <- function(cohort) read_samples(cohort)$sample_id
