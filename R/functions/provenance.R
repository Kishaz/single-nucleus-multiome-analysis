# =============================================================================
# provenance.R — every result carries its own audit trail
#
# Purpose:          Write result tables and figures such that any number in the
#                   manuscript can be traced to the script, git commit, cohort,
#                   statistical model and software versions that produced it,
#                   without reverse-engineering a notebook.
# Inputs:           none (sourced by every analysis script)
# Outputs:          write_result_table(), record_figure(),
#                   register_analysis(), assert_patient_level()
# Statistical unit: n/a
# Key parameters:   none
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
# =============================================================================

# ---- Git ------------------------------------------------------------------
git_commit <- function(short = FALSE) {
  args <- if (short) c("rev-parse", "--short", "HEAD") else c("rev-parse", "HEAD")
  out <- suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(PROJECT_ROOT), args), stdout = TRUE, stderr = FALSE),
    error = function(e) NA_character_))
  if (length(out) == 0 || is.na(out[1])) return(NA_character_)
  out[1]
}

git_is_clean <- function() {
  out <- suppressWarnings(tryCatch(
    system2("git", c("-C", shQuote(PROJECT_ROOT), "status", "--porcelain"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) NA_character_))
  if (length(out) == 1 && is.na(out[1])) return(NA)
  length(out) == 0
}

#' Identify the script currently executing, for provenance stamping.
#'
#' A driver that evaluates another script's code must declare whose code it is
#' running, through options(provenance.script = ...). Without that, the
#' Rscript invocation wins and the manifest records the driver: redrawing one
#' figure through R/tools/rebuild_figures.R re-attributed every Figure 4 panel
#' to the driver, which also hid those panels from figures_written_by(), so
#' R/35_build_figures.R no longer recognised its own output to clear.
current_script <- function() {
  declared <- getOption("provenance.script")
  if (!is.null(declared) && is.character(declared) && length(declared) == 1L &&
      !is.na(declared) && nzchar(declared)) return(declared)
  # Rscript invocation
  ca <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", ca, value = TRUE)
  if (length(m)) return(sub("^--file=", "", m[1]))
  # source()d
  sf <- sys.frames()
  for (i in rev(seq_along(sf))) {
    of <- tryCatch(get("ofile", envir = sf[[i]]), error = function(e) NULL)
    if (!is.null(of)) return(as.character(of))
  }
  # knitr / quarto
  if (requireNamespace("knitr", quietly = TRUE)) {
    ki <- knitr::current_input()
    if (!is.null(ki)) return(ki)
  }
  NA_character_
}

# Vectorised: accepts a character vector of paths, returns project-relative paths.
.rel_to_root <- function(p) {
  if (length(p) == 0L) return(character(0))
  root <- normalizePath(PROJECT_ROOT, mustWork = FALSE)
  out <- vapply(p, function(x) {
    if (is.na(x)) return(NA_character_)
    x <- tryCatch(normalizePath(x, mustWork = FALSE), error = function(e) x)
    sub(paste0("^", root, "/?"), "", x)
  }, character(1), USE.NAMES = FALSE)
  out
}

# ---- The analysis registry ------------------------------------------------
# metadata/analysis_registry.csv accumulates one row per registered analysis.
# It is the index that lets a reader go from a manuscript number to the code.

#' Describe an analysis. The returned object is passed to write_result_table().
#'
#' @param analysis_id  Stable identifier, e.g. "DE_epithelial_gleason7".
#' @param cohort       A cohort name understood by read_samples().
#' @param comparison   e.g. "gleason_4plus3 vs gleason_3plus4".
#' @param cell_population e.g. "malignant_epithelial".
#' @param method       e.g. "edgeR quasi-likelihood F-test".
#' @param model        The model formula as a string.
#' @param covariates   Character vector, or NULL for none.
#' @param n_group1,n_group2 Number of PATIENTS per group (not cells).
#' @param inference    "inferential" or "descriptive". Sparse compartments must
#'                     be declared "descriptive".
register_analysis <- function(analysis_id,
                              cohort,
                              comparison       = NA_character_,
                              cell_population  = NA_character_,
                              method           = NA_character_,
                              model            = NA_character_,
                              covariates       = NULL,
                              n_group1         = NA_integer_,
                              n_group2         = NA_integer_,
                              group1_label     = NA_character_,
                              group2_label     = NA_character_,
                              inference        = c("inferential", "descriptive"),
                              notes            = NA_character_) {
  inference <- match.arg(inference)
  structure(list(
    analysis_id      = analysis_id,
    cohort           = cohort,
    comparison       = comparison,
    group1_label     = group1_label,
    group2_label     = group2_label,
    n_patients_group1= n_group1,
    n_patients_group2= n_group2,
    cell_population  = cell_population,
    method           = method,
    model            = model,
    covariates       = if (is.null(covariates)) "none" else paste(covariates, collapse = "+"),
    inference        = inference,
    notes            = notes
  ), class = "analysis_spec")
}

.software_string <- function(pkgs = NULL) {
  base <- paste0("R ", getRversion())
  if (is.null(pkgs)) pkgs <- c("Seurat", "Signac", "edgeR")
  have <- pkgs[vapply(pkgs, function(p) requireNamespace(p, quietly = TRUE), logical(1))]
  if (!length(have)) return(base)
  paste(c(base, vapply(have, function(p)
    paste0(p, " ", as.character(utils::packageVersion(p))), character(1))), collapse = "; ")
}

# Two ways a run must NOT be indexed. Both exist because a run that is not part
# of the project's record was being recorded anyway, twice in one session.
#
#   PIPELINE_DRY_RUN=1   set in the environment for a one-off run of a step you
#                        are testing. Tables and sidecars are still written, so
#                        you can read them; the registry is left alone.
#   output outside root  a table written anywhere but inside the project is not
#                        part of the project, so it is never indexed. This needs
#                        no flag and no remembering, which is the point:
#                        redirecting write_result_table() to a scratch directory
#                        is the usual way to check a step before installing it.
.dry_run <- function() {
  v <- Sys.getenv("PIPELINE_DRY_RUN", "")
  nzchar(v) && !identical(tolower(v), "false") && !identical(v, "0")
}

.append_registry <- function(row) {
  f <- path_metadata("analysis_registry.csv")
  if (file.exists(f)) {
    reg <- utils::read.csv(f, stringsAsFactors = FALSE)
    # An analysis_id + output_file pair is updated in place, not duplicated.
    key <- reg$analysis_id == row$analysis_id & reg$output_file == row$output_file
    reg <- if (any(key)) { reg[!key, , drop = FALSE] } else reg
    common <- union(names(reg), names(row))
    reg[setdiff(common, names(reg))] <- NA
    row[setdiff(common, names(row))] <- NA
    reg <- rbind(reg[common], row[common])
  } else {
    reg <- row
  }
  utils::write.csv(reg, f, row.names = FALSE)
  invisible(f)
}

# ---- Writing results ------------------------------------------------------

#' Write a result table with a full provenance header and registry entry.
#'
#' Produces THREE artefacts:
#'   results/tables/<name>.csv          the data
#'   results/tables/<name>.prov.json    machine-readable provenance sidecar
#'   metadata/analysis_registry.csv     one appended index row, UNLESS the run
#'                                      is a dry run or the table is written
#'                                      outside the project (see .dry_run)
#'
#' @param x     data.frame to write.
#' @param name  File name without extension.
#' @param spec  An analysis_spec from register_analysis().
#' @param dir   Output directory (default results/tables).
#' @param inputs Character vector of input files this result depends on.
# Columns that record WHEN or FROM WHICH COMMIT a file was written. They must
# never be written into a result table. targets hashes the table, so a stamp
# that moves with every commit rebuilds every step downstream of it even when
# no number changed: 46 of the 58 tables the rebuild of 7 October 2026 rewrote
# were identical apart from their commit. The sidecar .prov.json carries them
# instead, in more detail than the columns did, and targets does not track it.
# software_version is deliberately not here. It stays in the table, because
# R/34 publishes it to help reuse, and it moves only when the environment does.
VOLATILE_COLUMNS <- c("git_commit", "git_clean", "written_utc", "hashed_utc",
                      "date_created", "date_set", "decision_date")

write_result_table <- function(x, name, spec, dir = path_tables(), inputs = NULL,
                               software_packages = NULL) {
  stopifnot(is.data.frame(x), inherits(spec, "analysis_spec"))
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  csv <- file.path(dir, paste0(name, ".csv"))
  rel_csv <- .rel_to_root(csv)

  # Provenance columns are attached to EVERY row, so a table remains
  # self-describing even after it is copied out of the project. The commit is
  # not among them: see VOLATILE_COLUMNS above. Everything here is stable for
  # a given analysis, so the table changes only when a result does.
  prov_cols <- data.frame(
    analysis_id       = spec$analysis_id,
    cohort            = spec$cohort,
    comparison        = spec$comparison,
    n_patients_group1 = spec$n_patients_group1,
    n_patients_group2 = spec$n_patients_group2,
    cell_population   = spec$cell_population,
    method            = spec$method,
    model             = spec$model,
    covariates        = spec$covariates,
    inference         = spec$inference,
    software_version  = .software_string(software_packages),
    stringsAsFactors  = FALSE
  )
  out <- cbind(x, prov_cols[rep(1L, nrow(x)), , drop = FALSE])
  rownames(out) <- NULL
  utils::write.csv(out, csv, row.names = FALSE)

  meta <- list(
    analysis_id = spec$analysis_id, cohort = spec$cohort,
    comparison = spec$comparison,
    group1 = list(label = spec$group1_label, n_patients = spec$n_patients_group1),
    group2 = list(label = spec$group2_label, n_patients = spec$n_patients_group2),
    cell_population = spec$cell_population, method = spec$method,
    model = spec$model, covariates = spec$covariates,
    inference = spec$inference, notes = spec$notes,
    n_rows = nrow(x), columns = names(x),
    output_file = .rel_to_root(csv),
    input_files = if (is.null(inputs)) list() else as.list(.rel_to_root(inputs)),
    script = .rel_to_root(current_script()),
    git_commit = git_commit(), git_clean = git_is_clean(),
    software = .software_string(software_packages),
    random_seed = PROJECT_SEED,
    written_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ")
  )
  .write_json(meta, file.path(dir, paste0(name, ".prov.json")))

  # .rel_to_root() leaves a path outside the project absolute, which is the test.
  outside <- startsWith(rel_csv, "/")
  skip <- if (.dry_run()) "PIPELINE_DRY_RUN" else if (outside) "written outside the project" else NA_character_
  if (is.na(skip)) .append_registry(data.frame(
    analysis_id = spec$analysis_id, cohort = spec$cohort,
    comparison = spec$comparison, cell_population = spec$cell_population,
    method = spec$method, model = spec$model, covariates = spec$covariates,
    inference = spec$inference,
    n_patients_group1 = spec$n_patients_group1,
    n_patients_group2 = spec$n_patients_group2,
    n_rows = nrow(x),
    output_file = .rel_to_root(csv),
    script = .rel_to_root(current_script()),
    git_commit = git_commit(short = TRUE),
    software_version = .software_string(software_packages),
    written_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    stringsAsFactors = FALSE))

  message("  [result] ", rel_csv, "  (", nrow(x), " rows, ", spec$inference,
          if (!is.na(skip)) paste0("; NOT indexed: ", skip) else "", ")")
  invisible(csv)
}

#' Record a saved figure in results/figures/FIGURE_MANIFEST.csv: which script
#' and commit made it, and when. Called by save_panel() and save_composite(), so
#' every figure file can be traced without any extra step in the figure code.
record_figure <- function(files) {
  mf <- path_figures("FIGURE_MANIFEST.csv")
  script <- .rel_to_root(current_script())
  # .rel_to_root() leaves a path outside the project absolute, which is the
  # test, the same one write_result_table() applies to a table written outside
  # the tree. The manifest is the only record of which script drew a figure, so
  # a row naming a path that exists on one machine records nothing: seven
  # panels drawn from throwaway scripts in a session scratchpad carried its
  # path for six weeks, and the scripts were deleted long before anyone read
  # the rows. Refuse the save instead, so the figure cannot reach
  # results/figures/ without a script in the repository behind it.
  if (length(script) != 1L || is.na(script) || startsWith(script, "/")) {
    stop("record_figure(): this figure is drawn by ",
         if (length(script) == 1L && !is.na(script)) script else "a script that cannot be identified",
         ", which is outside the project, so nothing in the manifest could point at it.\n",
         "  Draw it from a script in the repository, or write it somewhere other than results/figures/.",
         call. = FALSE)
  }
  row <- data.frame(file = .rel_to_root(files), script = script,
                    git_commit = git_commit(), git_clean = git_is_clean(),
                    written_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"))
  old <- if (file.exists(mf)) utils::read.csv(mf, stringsAsFactors = FALSE) else row[0, ]
  out <- rbind(old[!old$file %in% row$file, , drop = FALSE], row)
  utils::write.csv(out[order(out$file), ], mf, row.names = FALSE)
  invisible(files)
}

#' The figure files the manifest attributes to one script, as absolute paths.
#'
#' A figure script clears its own old output before redrawing, so that a panel
#' from a previous layout does not survive beside the current one. It used to do
#' that by deleting every png and svg in the figure directories, which also
#' deleted the figures built by the R/tools scripts, and by deleting the whole
#' manifest, which also forgot them. The manifest already records who wrote
#' what, so a script can ask for its own files and leave everyone else's alone.
figures_written_by <- function(script = current_script()) {
  mf <- path_figures("FIGURE_MANIFEST.csv")
  if (!file.exists(mf)) return(character(0))
  m <- utils::read.csv(mf, stringsAsFactors = FALSE)
  s <- .rel_to_root(script)
  proj_path(m$file[!is.na(m$script) & m$script == s])
}

#' Drop these files from the manifest, leaving every other row untouched.
forget_figures <- function(files) {
  mf <- path_figures("FIGURE_MANIFEST.csv")
  if (!file.exists(mf) || !length(files)) return(invisible(files))
  m <- utils::read.csv(mf, stringsAsFactors = FALSE)
  keep <- m[!m$file %in% .rel_to_root(files), , drop = FALSE]
  if (nrow(keep)) utils::write.csv(keep[order(keep$file), ], mf, row.names = FALSE)
  else unlink(mf)
  invisible(files)
}

# ---- Guards ---------------------------------------------------------------

#' Refuse to run an inferential test that does not use patients as replicates.
#'
#' `n_units` must be the number of PATIENTS contributing to each group. Called
#' at the top of every differential test.
assert_patient_level <- function(n_group1, n_group2, spec = NULL,
                                 min_per_group = NULL) {
  if (is.null(min_per_group)) {
    min_per_group <- settings$statistics$min_patients_per_group_for_inference
  }
  if (n_group1 < min_per_group || n_group2 < min_per_group) {
    stop("Inference blocked: ", n_group1, " vs ", n_group2,
         " patients, minimum is ", min_per_group, " per group. ",
         "Report this comparison descriptively instead.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Decide whether a cell population is dense enough for formal inference.
#'
#' Returns "inferential" or "descriptive". Sparse compartments (the MNP and
#' T-cell compartments in this cohort) are forced to "descriptive".
classify_inference_mode <- function(cells_per_patient) {
  minc <- settings$statistics$min_cells_per_patient_for_inference
  if (all(cells_per_patient >= minc)) "inferential" else "descriptive"
}

# ---- Minimal JSON writer (no dependency) ----------------------------------
.write_json <- function(x, file) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, pretty = TRUE,
                                null = "null", na = "null"), file)
    return(invisible(file))
  }
  esc <- function(s) gsub('"', '\\\\"', gsub("\\\\", "\\\\\\\\", as.character(s)))
  enc <- function(v, ind) {
    pad <- strrep("  ", ind)
    if (is.null(v) || (length(v) == 1 && is.na(v))) return("null")
    if (is.list(v)) {
      if (!length(v)) return(if (is.null(names(v))) "[]" else "{}")
      if (is.null(names(v))) {
        return(paste0("[\n", paste0(pad, "  ", vapply(v, enc, character(1), ind + 1),
                                    collapse = ",\n"), "\n", pad, "]"))
      }
      return(paste0("{\n", paste0(pad, "  \"", names(v), "\": ",
                                  vapply(v, enc, character(1), ind + 1),
                                  collapse = ",\n"), "\n", pad, "}"))
    }
    if (length(v) > 1) return(enc(as.list(v), ind))
    if (is.logical(v)) return(tolower(as.character(v)))
    if (is.numeric(v)) return(as.character(v))
    paste0("\"", esc(v), "\"")
  }
  writeLines(enc(x, 0), file)
  invisible(file)
}
