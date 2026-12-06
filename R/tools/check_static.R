# =============================================================================
# check_static.R — catch the mistakes a long build would find hours later
#
# Purpose:          Run before any multi-hour build. Fails if any of these holds:
#                     1. a script or helper does not parse
#                     2. the targets graph is invalid
#                     3. a step declares an output its script never names
#                     4. a call to a project helper does not match its signature
#                     5. a script calls a function that nothing defines
#                     6. a script reads an ALL_CAPS constant that nothing
#                        defines, which is what a constant renamed in one place
#                        and not another looks like
#                     7. the figure script types a count into a label (a number
#                        with a thousands separator, or "N of M"), which goes
#                        stale when the analysis changes
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-19
#
# RUNNING IT
#   Rscript R/tools/check_static.R
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
setwd(.r)
suppressPackageStartupMessages(library(ggplot2))
problems <- character()
note <- function(...) problems <<- c(problems, paste0(...))

scripts <- c(list.files("R", "^[0-9].*[.]R$", full.names = TRUE),
             list.files("R/tools", "[.]R$", full.names = TRUE))
helpers_files <- list.files("R/functions", "[.]R$", full.names = TRUE)
# Shared code that deliberately lives OUTSIDE R/functions. Everything in
# R/functions is one targets dependency (`code`), so adding a file there reruns
# the entire pipeline; a helper that only a couple of steps need is kept here and
# sourced by them, and has to be known to this check or its functions read as
# undefined. Each such file is listed explicitly, not globbed, so that adding one
# is a deliberate act.
helpers_files <- c(helpers_files, "R/tools/gene_aliases.R",
                   "R/tools/fig2_common.R",   # names shared by the Figure 2 panels
                   "R/tools/spatial_map_core.R")  # ... and by the spatial panels

# 1. Parse
for (f in c(scripts, helpers_files, "_targets.R")) {
  e <- tryCatch(parse(f, keep.source = FALSE), error = function(e) e)
  if (inherits(e, "error")) note("PARSE  ", f, ": ", conditionMessage(e))
}

# 2. Graph
g <- tryCatch({ targets::tar_validate(); NULL }, error = function(e) conditionMessage(e))
if (!is.null(g)) note("GRAPH  ", g)

# 3. Declared outputs
source("R/functions/paths.R"); source("R/functions/display_items.R")
walk_calls <- function(x, fn) {
  if (is.call(x)) {
    # Plot-math and quoted code are not calls R will make.
    if (is.name(x[[1]]) && as.character(x[[1]]) %in% c("expression", "quote", "bquote")) return()
    fn(x); for (a in as.list(x)[-1]) if (!missing(a)) walk_calls(a, fn)
  }
}
steps <- list()
for (x in parse("_targets.R", keep.source = FALSE)) walk_calls(x, function(cl) {
  if (identical(cl[[1]], as.name("step"))) steps[[length(steps) + 1]] <<- cl
})
# The dependency argument of step() arrives unevaluated, as a c(...) call, so
# it has to be evaluated before it reads as a character vector. Named
# arguments (figure, stats, env) are not dependencies and are dropped - env is
# a character and would otherwise be counted as one.
.step_deps <- function(cl) {
  a <- as.list(cl)[-(1:4)]
  nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
  a <- a[!nzchar(nm)]
  unlist(lapply(a, function(x) {
    v <- tryCatch(eval(x), error = function(e) NULL)
    if (is.character(v)) v else NULL
  }))
}

# Every dependency a step declares must name a target that exists.
# step() passes each one to run_script() as a symbol. run_script never reads
# those arguments, and R does not evaluate an argument nobody uses. So a typo
# is silent. "candidate_regions" was written where the target is "candidates".
# targets built no edge. R/42 then ran before R/28 wrote the file it reads.
# Nothing failed until a clean rebuild.
.step_names <- vapply(steps, function(cl) as.character(cl[[2]]), character(1))
.other_targets <- unlist(regmatches(
  .tgt <- paste(readLines("_targets.R"), collapse = "\n"),
  gregexpr("tar_target(?:_raw)?\\(\\s*\"?([A-Za-z_][A-Za-z0-9_.]*)", .tgt, perl = TRUE)))
.other_targets <- sub('.*\\(\\s*"?', "", .other_targets)
.known <- c(.step_names, .other_targets)
for (cl in steps) {
  for (d in .step_deps(cl))
    if (!d %in% .known)
      note("DEP    step ", as.character(cl[[2]]), " depends on \"", d,
           "\", which names no target")
}

# A step whose script uses a clinical covariate must declare
# "sample_covariates". read_samples() returns the design table joined to the
# covariates, so a script can read age without targets knowing - and would
# then not rebuild when an age is corrected. The split only buys anything if
# this holds.
.COVARIATES <- c("age", "preop_psa", "margin_status", "bcr_status",
                 "followup_days", "tumor_percent_pattern4", "sequencing_run",
                 "library_preparation_date", "processing_date", "dissociation_batch")
.cov_rx <- paste0("(?<![$\\w.])(", paste(.COVARIATES, collapse = "|"), ")(?![\\w.])")
for (cl in steps) {
  nm <- as.character(cl[[2]]); scr <- file.path("R", as.character(cl[[3]]))
  if (nm == "cohort" || !file.exists(scr)) next
  code <- grep("^\\s*#", readLines(scr, warn = FALSE), value = TRUE, invert = TRUE)
  if (!any(grepl(.cov_rx, code, perl = TRUE))) next
  deps <- .step_deps(cl)
  if (!"sample_covariates" %in% deps)
    note("COVAR  step ", nm, " uses a clinical covariate but does not depend",
         " on \"sample_covariates\"")
}

for (cl in steps) {
  outs <- eval(eval(cl[[4]]))
  code <- paste(readLines(file.path("R", cl[[3]])), collapse = "\n")
  reg <- display_items()
  for (o in basename(outs)) {
    stem <- sub("[.](csv[.]gz|csv|rds|bed|png|txt)$", "", o)
    # A figure's file name comes from the registry; the script names its id.
    if (stem %in% reg$file) stem <- paste0('"', reg$id[reg$file == stem], '"')
    if (!grepl(o, code, fixed = TRUE) && !grepl(stem, code, fixed = TRUE))
      note("OUTPUT ", cl[[2]], " declares ", o, " but ", cl[[3]], " never names it")
  }
}

# 4 and 5. Calls
e <- new.env()
suppressPackageStartupMessages(for (f in helpers_files) sys.source(f, envir = e, toplevel.env = e))
helpers <- ls(e, all.names = TRUE)
helper_fns <- helpers[vapply(helpers, function(n) is.function(get(n, e)), logical(1))]
base_pk <- c("base", "stats", "utils", "methods", "graphics", "grDevices", "tools",
             "parallel", "grid", "ggplot2", "dplyr")
exports_of <- function(p) tryCatch(getNamespaceExports(p), error = function(e) character())
deps_of <- function(p) {
  d <- tryCatch(packageDescription(p)$Depends, error = function(e) NULL)
  if (is.null(d) || is.na(d)) return(character())
  x <- trimws(gsub("\\(.*?\\)", "", strsplit(d, ",")[[1]]))
  setdiff(x[x != "R"], "")
}
# Functions that reach a script's search path indirectly (a package attached by
# a package it attaches, beyond what Depends: reveals). Each has run in a
# completed build.
INDIRECT_OK <- c("seqlevelsStyle",   # GenomeInfoDb/Seqinfo, via GenomicRanges
                 # build_fig2_locus.R does not define the track helpers; it
                 # parses R/35_build_figures.R and evaluates their definitions,
                 # so one copy of the coverage code serves both. A scan of the
                 # source cannot see that, and the script stops itself with a
                 # stopifnot() if R/35 ever stops defining them.
                 "locus_panel")

# For check 5b. Inside these, a bare name is a COLUMN, not a variable the script
# reads: dplyr, tidyr and ggplot2 mask the data frame over the environment, so
# filter(FDR < 0.05) names a column and must not be read as an undefined
# constant. A formula does the same through its data argument.
MASKING <- c("~", "aes", "aes_string", "vars", "with", "within", "subset",
             "transform", "mutate", "transmute", "filter", "summarise",
             "summarize", "group_by", "arrange", "select", "rename", "relocate",
             "distinct", "count", "add_count", "pull", "reframe", "across",
             "if_any", "if_all", "case_when", "slice_min", "slice_max",
             "group_split", "nest", "unnest", "separate", "unite", "drop_na",
             "fill", "replace_na", "complete", "pivot_longer", "pivot_wider",
             "starts_with", "ends_with", "contains", "matches", "all_of",
             "any_of", "where", "desc", "reorder", "tibble", "tribble")
# Names that are base variables or literals rather than anything a script defines.
CONST_OK <- c("T", "F", "NA", "NULL", "TRUE", "FALSE", "Inf", "NaN")

for (f in scripts) {
  txt <- paste(readLines(f), collapse = "\n")
  pk <- unique(c(base_pk, unlist(regmatches(txt, gregexpr("(?<=library\\()[A-Za-z0-9.]+", txt, perl = TRUE)))))
  for (k in 1:3) pk <- unique(c(pk, unlist(lapply(pk, deps_of))))
  known <- unique(c(helpers, unlist(lapply(pk, exports_of))))
  defined <- character(); called <- list()
  for (x in parse(f, keep.source = FALSE)) walk_calls(x, function(cl) {
    h <- cl[[1]]
    if (is.name(h) && as.character(h) %in% c("<-", "=", "<<-") && is.name(cl[[2]]))
      defined <<- c(defined, as.character(cl[[2]]))
    if (is.name(h) && as.character(h) == "function")
      defined <<- c(defined, names(cl[[2]]))
    if (is.name(h)) called[[length(called) + 1]] <<- cl
  })
  for (cl in called) {
    fn <- as.character(cl[[1]])
    if (fn %in% helper_fns && !fn %in% defined) {
      m <- tryCatch(match.call(get(fn, e), cl), error = function(err) err)
      if (inherits(m, "error"))
        note("CALL   ", basename(f), ": ", deparse(cl)[1], " -> ", conditionMessage(m))
    }
  }
  names_called <- unique(vapply(called, function(cl) as.character(cl[[1]]), character(1)))
  unk <- setdiff(names_called, c(known, defined, INDIRECT_OK,
                                 "function", "if", "for", "while", "repeat"))
  unk <- unk[grepl("^[A-Za-z.]", unk)]
  if (length(unk)) note("UNDEF  ", basename(f), ": ", paste(unk, collapse = ", "))

  # 5b. Constants a script READS that nothing defines
  # Check 5 covers names a script calls; this covers names it reads. The bug it
  # exists for: a constant renamed in one place and not another. A threshold
  # gained a prefix in one helper, and the one reference left
  # behind sat inside a paste0() that only runs when the step writes its table,
  # so it survived this check, survived a standalone run of the script, and
  # stopped a rebuild hours of work later.
  #
  # SCOPE, deliberately narrow. Only ALL_CAPS names are checked, which is this
  # project's convention for a constant, and inside a masking context (above) a
  # name must also contain an underscore to be reported. Columns here are short
  # acronyms (FDR, NES, PFI, UMAP1, ADIRF); constants carry an underscore
  # (PT_BASE, OKABE_ITO). A lowercase variable is not checked
  # at all: separating a typo from a masked column needs the data frame, which
  # this cannot see, and a check that cried wolf would stop being read.
  seen <- list()
  gather <- function(x, masked) {
    if (is.name(x)) {
      n <- as.character(x)
      if (nzchar(n)) seen[[length(seen) + 1L]] <<- list(n = n, masked = masked)
      return(invisible())
    }
    if (!is.call(x)) return(invisible())
    h <- x[[1]]
    # dplyr::across(...) heads a call with `::`, not with a name, so the verb
    # has to be read out of it or the masking below is missed.
    hn <- if (is.name(h)) as.character(h)
          else if (is.call(h) && is.name(h[[1]]) &&
                   as.character(h[[1]]) %in% c("::", ":::") && is.name(h[[3]]))
            as.character(h[[3]])
          else ""
    # Quoted code is not evaluated; a namespace operand is not a lookup; a
    # package name is not a variable; the right of $ or @ is a field name.
    if (hn %in% c("quote", "bquote", "expression", "::", ":::",
                  "library", "require", "requireNamespace", "loadNamespace"))
      return(invisible())
    if (hn %in% c("$", "@")) return(gather(x[[2]], masked))
    inner <- masked || hn %in% MASKING
    if (!is.name(h)) gather(h, masked)          # a call head that is a name is check 5's
    # The element is passed straight through: an empty argument, as in d[, 1],
    # parses to the empty symbol, and binding that to a variable first would
    # make it read as a missing argument.
    l <- as.list(x)
    for (i in seq_along(l)[-1])
      if (!identical(l[[i]], quote(expr = ))) gather(l[[i]], inner)
    invisible()
  }
  for (x in parse(f, keep.source = FALSE)) gather(x, FALSE)
  caps <- Filter(function(s) nchar(s$n) > 1L && grepl("^[A-Z][A-Z0-9_.]*$", s$n), seen)
  unread <- character()
  for (n in unique(vapply(caps, function(s) s$n, character(1)))) {
    if (n %in% c(known, defined, CONST_OK)) next
    hits <- Filter(function(s) s$n == n, caps)
    # Seen only where a data frame is masked, and not shaped like a constant:
    # it is a column, so say nothing.
    if (all(vapply(hits, function(s) s$masked, logical(1))) && !grepl("_", n)) next
    unread <- c(unread, n)
  }
  if (length(unread))
    note("CONST  ", basename(f), ": reads but nothing defines: ",
         paste(unread, collapse = ", "))
}

# 6. Typed counts in figure labels
fig <- readLines("R/35_build_figures.R")
typed <- grep('"[^"]*([0-9]{1,3}(,[0-9]{3})+|[0-9]+ of [0-9])[^"]*"', fig)
typed <- typed[!grepl("^\\s*#", fig[typed])]
for (i in typed) note("TYPED  35_build_figures.R:", i, ": ", trimws(fig[i]))

# 8. Grade colours only for grade
# Teal and ochre mean 3+4 and 4+3 in every figure; used for anything else (a
# cell type, a scale, a model) they read as grade. Allowed only where the grade
# palette is defined or built: the Okabe-Ito entries themselves, pal_gleason(),
# and DIVERGE_GRADE (a scale whose ends are the two grades). A line marked
# "grade hue by choice" is a decision recorded where it was made (the original
# cell-type palette, kept on purpose), not an oversight.
grade_ref <- '(OKABE_ITO\\[\\[?"(orange|bluish_green)"|#E69F00|#009E73)'
for (f in c("R/35_build_figures.R", "R/functions/theme_publication.R")) {
  lines <- readLines(f)
  hit <- grep(grade_ref, lines, ignore.case = TRUE)
  ok <- grepl("^\\s*(orange|bluish_green)\\s*=|gleason_(3|4)plus|DIVERGE_GRADE\\s*<-|grade hue by choice",
              lines[hit])
  for (i in hit[!ok]) note("GRADE  ", basename(f), ":", i, ": a grade colour used for something else: ",
                            trimws(lines[i]))
}

# 7. Cache fingerprints keyed on the settings sections read, not the whole file
# A producer the scan cannot read falls back to hashing all of the settings, and
# then any settings edit wipes its cache again (as immune_substates wiped R/07's).
source("R/functions/data_access.R")
shared <- readLines("R/functions/data_access.R")
shared_producers <- sub('.*proj_path\\("R", "([^"]+)"\\).*', "R/\\1",
                        grep('script = proj_path\\("R", "', shared, value = TRUE))
producers <- c(Filter(function(f) any(grepl("fingerprinted_cache(", readLines(f), fixed = TRUE)),
                      setdiff(scripts, "R/tools/check_static.R")), shared_producers)
for (f in unique(producers)) {
  if (!file.exists(f)) { note("CACHE  ", f, ": named as a cache producer but missing"); next }
  # The same helper set cache_fingerprint() scans, so this tests what the code
  # does rather than a wider set it stopped looking at.
  if (anyNA(settings_sections_read(c(f, helpers_loaded_by(f)))))
    note("CACHE  ", basename(f), ": settings used in a way the section scan cannot read; ",
         "so its fingerprint falls back to the whole settings file and any ",
         "settings edit moves it")
}

# 8. Cache directories left behind by a fingerprint that moved
# fingerprinted_cache() keeps these rather than deleting them, so they are safe
# but they accumulate. Reported, not a failure: only the person running this
# knows whether the disk matters or an old cache is worth keeping to go back to.
cache_bases <- c(file.path("results", "qc", c("_atac_cache", "_doublet_cache", "_decontx_cache")),
                 file.path("results", "_archr"),
                 file.path("results", "_objects",
                           c("_featurematrix_cache", "_chromvar_cache", "_permutation_cache")),
                 file.path("results", "investigations", "_malignancy_cache"))
extra <- character()
for (b in cache_bases[dir.exists(cache_bases)]) {
  fps <- list.dirs(b, recursive = FALSE)
  if (length(fps) > 1L)
    extra <- c(extra, sprintf("  %s: %d fingerprints (%s)", b, length(fps),
                              paste(basename(fps), collapse = ", ")))
}
if (length(extra)) {
  cat("Caches under more than one fingerprint. The run uses one; the rest are ",
      "kept in case a change is reverted, and can be deleted by hand:\n",
      paste(extra, collapse = "\n"), "\n", sep = "")
}

# 9. A settings use hidden from the scan must be named by its step
# settings_sections_read() skips a line marked "settings-scan: ignore", so the
# section it reads becomes invisible and settings_<step> stops depending on it.
# The step has to name it instead, through settings_keys or through STATE_SET
# in env. Marked and not named, the step would keep its result after the
# settings that produced it changed - the one failure this scan cannot survive,
# because every other mistake it makes only rebuilds too much.
.sections <- names(yaml::yaml.load_file(path_config("analysis_settings.yml")))
for (cl in steps) {
  scr <- file.path("R", as.character(cl[[3]]))
  if (!file.exists(scr)) next
  src <- readLines(scr, warn = FALSE)
  marked <- grep("settings-scan: ignore", src, fixed = TRUE)
  marked <- marked[grepl("settings", src[marked], fixed = TRUE)]
  if (!length(marked)) next
  a <- as.list(cl)
  nm <- names(a); if (is.null(nm)) nm <- rep("", length(a))
  declared <- character()
  if ("settings_keys" %in% nm)
    declared <- c(declared, tryCatch(eval(a[[which(nm == "settings_keys")]]),
                                     error = function(e) character()))
  if ("env" %in% nm) {
    ev <- tryCatch(eval(a[[which(nm == "env")]]), error = function(e) character())
    declared <- c(declared, sub("^STATE_SET=", "", grep("^STATE_SET=", ev, value = TRUE)))
  }
  if (!length(declared))
    note("SCAN   step ", as.character(cl[[2]]), ": ", basename(scr),
         " hides a settings use from the scan, but the step names no section")
  for (k in setdiff(declared, .sections))
    note("SCAN   step ", as.character(cl[[2]]), ": declares settings section \"", k,
         "\", which the settings file does not have")
}

# 10. Every settings section is read by the code, or is declared a record
# These sections record a decision rather than drive one: which doublet callers
# and motif database were used, the evidence framework the paper argues in,
# whether the signature is frozen, and what was recovered from the data files.
# Nothing reads them, so editing one reruns nothing, which is right - the record
# changed, not the analysis. They are listed so that the opposite case is loud:
# a section added in the belief that the code reads it, when it does not.
.RECORDED <- c("doublets", "evidence_levels", "exploratory_tools", "motifs",
               "regulatory_network", "signature_freeze", "signature_scoring",
               "upstream")
.all_code <- c(scripts, helpers_files)
.read <- unique(unlist(lapply(.all_code, function(f) {
  k <- settings_sections_read(f); if (anyNA(k)) NULL else k
})))
for (k in setdiff(.sections, c(.read, .RECORDED)))
  note("SET    settings section \"", k, "\" is read by no script or helper. ",
       "Nothing rebuilds when it changes: have the code read it, or add it to ",
       ".RECORDED in this file as a decision the settings only record")
for (k in intersect(.read, .RECORDED))
  note("SET    settings section \"", k, "\" is listed in .RECORDED but the code ",
       "reads it now. Take it off that list, so the check above keeps working")

if (length(problems)) {
  cat(problems, sep = "\n")
  cat("\n", length(problems), " problem(s). Fix before a long build.\n", sep = "")
  quit(status = 1)
}
cat("Static checks passed:", length(scripts), "scripts,", length(steps), "pipeline steps.\n")
