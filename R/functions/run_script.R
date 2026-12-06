# =============================================================================
# run_script.R — run a numbered analysis script from inside the targets graph
#
# Purpose:          Let {targets} orchestrate the existing standalone scripts
#                   without rewriting them as functions.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-10
#
# WHY THE SCRIPTS ARE NOT REWRITTEN AS FUNCTIONS
#   Each numbered script is a readable, self-contained account of one analytical
#   step, and can still be run on its own for debugging or for a partial rerun.
#   Turning them into functions would buy targets a little elegance and cost the
#   reader that clarity. Instead each script is wrapped as a target whose value
#   is the FILE it produces, so targets tracks the file's hash and rebuilds
#   whatever depends on it when it changes.
#
# TWO THINGS THIS HELPER HAS TO HANDLE
#   1. Each script runs in its own R process, so a script that calls quit()
#      because its per-sample cache is incomplete stops only itself. The exit
#      status is checked and the target fails rather than being silently skipped.
#   2. Several scripts accept sample IDs on the command line for chunked
#      execution. RUNNING_UNDER_TARGETS tells cli_sample_subset() to ignore the
#      command line, so targets' own arguments are never read as sample IDs.
# =============================================================================

#' Run one analysis script in its own R process and return its output paths.
#'
#' @param script  Path to the script, relative to the project root.
#' @param outputs Files the script must produce. Returned so that a
#'                `format = "file"` target tracks them.
#' @param ...     Upstream target values. Ignored, but naming them in the call
#'                is what creates the dependency edge in the graph.
#' @param env     Extra environment variables for the script, as "NAME=value"
#'                (e.g. STATE_SET for the state-discovery investigations).
run_script <- function(script, outputs, ..., env = character()) {
  stopifnot(is.character(script), length(script) == 1L)
  path <- if (file.exists(script)) script else file.path(PROJECT_ROOT, script)
  if (!file.exists(path)) stop("Script not found: ", script, call. = FALSE)

  message("\n", strrep("=", 70), "\n  ", basename(script), "\n", strrep("=", 70))
  t0 <- Sys.time()

  # A SEPARATE R PROCESS PER SCRIPT, DELIBERATELY.
  #
  # targets runs every target in one session, so packages attached by one script
  # stay attached for the next. That is not how these scripts were written or
  # tested: run standalone each gets a clean session. Sharing one caused a real
  # failure here, where the annotation packages loaded for the chromatin quality
  # step masked dplyr::select for the filtering step that followed it.
  #
  # Running each in its own process reproduces standalone behavior exactly,
  # removes a whole class of order-dependent bugs, and returns the memory of a
  # 2 GB object between steps. Nothing is passed in memory between scripts in
  # any case; every step communicates through files.
  # Thread limits are passed at process start, not set from inside R: some BLAS
  # implementations read them once when the library loads and ignore later
  # changes. Determinism depends on this (see R/functions/init.R).
  # The same R that is running this one, not whichever Rscript comes first on
  # PATH: with two R installations the child otherwise loaded the other one's
  # packages and crashed.
  status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(path),
                    env = c("RUNNING_UNDER_TARGETS=1",
                            "OMP_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1",
                            "MKL_NUM_THREADS=1", "VECLIB_MAXIMUM_THREADS=1",
                            "RCPP_PARALLEL_NUM_THREADS=1", env),
                    stdout = "", stderr = "")

  mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  if (!identical(status, 0L)) {
    stop(basename(script), " exited with status ", status, " after ", mins,
         " min. Its per-sample work is cached, so rerunning continues from ",
         "where it stopped.", call. = FALSE)
  }
  message("  done in ", mins, " min")

  missing <- outputs[!file.exists(outputs)]
  if (length(missing)) {
    stop(basename(script), " completed but did not produce: ",
         paste(basename(missing), collapse = ", "), call. = FALSE)
  }
  outputs
}
