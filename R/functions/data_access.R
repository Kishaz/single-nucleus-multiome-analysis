# =============================================================================
# data_access.R — loading primary data with QC decisions already applied
#
# Purpose:          One implementation of "give me sample X's matrices for the
#                   nuclei that passed QC", so no two scripts can retain
#                   different cells.
# Inputs:           data/primary/multiome_arc/..., results/qc/qc_filter_decisions.csv.gz
# Outputs:          qc_pass_barcodes(), load_sample_counts()
# Statistical unit: n/a
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
# =============================================================================

.qc_decisions_cache <- new.env(parent = emptyenv())

#' Barcodes passing QC for one sample (or all samples).
qc_pass_barcodes <- function(sample_id = NULL) {
  f <- path_qc("qc_filter_decisions.csv.gz")
  if (!file.exists(f)) {
    stop("QC decisions not found. Run R/06_apply_quality_filters.R first.", call. = FALSE)
  }
  if (is.null(.qc_decisions_cache$d)) {
    .qc_decisions_cache$d <- utils::read.csv(f, stringsAsFactors = FALSE)
  }
  d <- .qc_decisions_cache$d
  d <- d[d$pass_qc %in% c(TRUE, "TRUE"), c("sample_id", "barcode")]
  if (is.null(sample_id)) return(d)
  out <- d$barcode[d$sample_id == sample_id]
  if (!length(out)) stop("No QC-passing barcodes for ", sample_id, call. = FALSE)
  out
}

#' Load one sample's RNA and ATAC count matrices, restricted to QC-passing nuclei.
#'
#' @param sample_id  e.g. "TU7"
#' @param apply_qc   restrict to QC-passing barcodes (default TRUE)
#' @param standard_chr_only  drop peaks on non-standard contigs (default TRUE)
#' @return list(rna, peaks, barcodes)
load_sample_counts <- function(sample_id, apply_qc = TRUE, standard_chr_only = TRUE) {
  x <- Seurat::Read10X_h5(path_sample_h5(sample_id))
  stopifnot(is.list(x), all(c("Gene Expression", "Peaks") %in% names(x)))
  rna <- x[["Gene Expression"]]
  pks <- x[["Peaks"]]

  # The ARC reference contains a few duplicated gene symbols; keep the first.
  if (anyDuplicated(rownames(rna))) rna <- rna[!duplicated(rownames(rna)), , drop = FALSE]

  if (standard_chr_only) {
    std <- paste0("chr", c(1:22, "X", "Y"))
    pks <- pks[sub(":.*$", "", rownames(pks)) %in% std, , drop = FALSE]
  }
  if (apply_qc) {
    keep <- intersect(colnames(rna), qc_pass_barcodes(sample_id))
    rna <- rna[, keep, drop = FALSE]
    pks <- pks[, keep, drop = FALSE]
  }
  stopifnot(identical(colnames(rna), colnames(pks)))
  list(rna = rna, peaks = pks, barcodes = colnames(rna))
}

#' Per-sample cache helper shared by the resumable scripts.
with_sample_cache <- function(cache_dir, sample_id, expr) {
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  f <- file.path(cache_dir, paste0(sample_id, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  val <- force(expr)
  saveRDS(val, f)
  val
}

#' Restrict a run to the sample IDs given on the command line, if any.
#'
#' Under {targets} there are no such arguments, and targets' own arguments must
#' not be mistaken for sample IDs, so the command line is ignored entirely.
cli_sample_subset <- function(all_ids) {
  if (nzchar(Sys.getenv("RUNNING_UNDER_TARGETS"))) return(all_ids)
  cli <- commandArgs(trailingOnly = TRUE)
  cli <- cli[!grepl("^--", cli)]
  if (!length(cli)) return(all_ids)
  stopifnot(all(cli %in% all_ids))
  cli
}

#' Gene-level ranges for peak annotation.
#'
#' The annotation attached to the ChromatinAssay by GetGRangesFromEnsDb() is
#' EXON-level: its `type` column contains exon/utr/cds/gap and never "gene".
#' Filtering it on type == "gene" silently yields an empty GRanges, which makes
#' every nearest() call return NA. Gene ranges are therefore built directly from
#' the EnsDb, on UCSC seqlevels to match the peak coordinates.
gene_ranges_hg38 <- function() {
  if (!is.null(.qc_decisions_cache$genes)) return(.qc_decisions_cache$genes)
  suppressPackageStartupMessages({
    requireNamespace("ensembldb", quietly = TRUE)
    requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)
    requireNamespace("GenomeInfoDb", quietly = TRUE)
  })
  g <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86)
  GenomeInfoDb::seqlevelsStyle(g) <- "UCSC"
  std <- paste0("chr", c(1:22, "X", "Y"))
  g <- g[as.character(GenomicRanges::seqnames(g)) %in% std]
  GenomeInfoDb::seqlevels(g) <- std
  if (!"gene_name" %in% names(GenomicRanges::mcols(g))) {
    GenomicRanges::mcols(g)$gene_name <- GenomicRanges::mcols(g)$symbol
  }
  nm <- GenomicRanges::mcols(g)$gene_name
  GenomicRanges::mcols(g)$gene_name <- ifelse(is.na(nm) | nm == "",
                                              GenomicRanges::mcols(g)$gene_id, nm)
  .qc_decisions_cache$genes <- g
  g
}

#' A cache directory that knows what it was built from.
#'
#' Several steps cache per-sample work so an interrupted run can resume. A cache
#' keyed only by sample is dangerous: if an upstream input changes, the cache is
#' silently reused against the new input. This happened in principle for the
#' count matrices, which were keyed by sample rather than by the peak set they
#' were counted against.
#'
#' The directory name includes a fingerprint of the upstream files, so a changed
#' input gets a fresh cache automatically and a stale one can never be read.
#'
#' The fingerprint also covers the code that fills the cache: the calling script
#' and the settings it reads are always added, here rather than at each call.
#' Keyed on inputs alone, a changed computation was answered from a cache built
#' by the old code (R/05's FRiP fix would have been silently ignored), and every
#' caller had to remember to list its own script. `script` is the script whose
#' code fills the cache; it defaults to the one running and is given explicitly
#' only where a cache is shared (decontx_cache_dir()).
#'
#' Only the settings SECTIONS the code reads enter the fingerprint. Hashing the
#' whole settings file meant any edit - an unrelated new block included - wiped
#' every cache on its next use (adding immune_substates deleted R/07's DecontX
#' counts). The sections are read from the code itself, the producing script
#' plus the shared helpers in R/functions, so no list has to be kept in step by
#' hand: a list that missed a section would silently reuse a stale cache, which
#' is worse than wiping it. Any use of `settings` the scan cannot interpret
#' falls back to hashing the whole file. `settings_keys` adds sections by hand
#' for a producer that reads settings some other way; helper sections are
#' always included.
fingerprinted_cache <- function(base, inputs = character(), script = current_script(),
                                settings_keys = NULL) {
  d <- file.path(base, cache_fingerprint(inputs, script, settings_keys))
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  # Caches under another fingerprint are kept, not deleted. The directory name
  # IS the fingerprint, so a stale cache is never read: it sits under a name
  # this run does not look at. Deleting it threw the work away instead, so a
  # fingerprint that moved for a reason that did not change the result cost a
  # full recompute - once 7 h 44 m of malignancy calling. They are named here
  # so they can be removed by hand when the disk matters.
  kept <- setdiff(list.dirs(base, recursive = FALSE), d)
  if (length(kept)) {
    message("  cache: keeping ", length(kept), " directory from another ",
            "fingerprint (", paste(basename(kept), collapse = ", "),
            "); delete by hand if the disk matters")
  }
  d
}

#' The helper files a script loads, for the cache fingerprint.
#'
#' Follows source() calls from the script and from the helpers it reaches, so
#' a script that sources init.R gets the four helpers init.R sources. Only a
#' helper the script loads can change what the script computes, so only those
#' belong in its fingerprint. Scanning every file in R/functions meant a
#' settings section added to an unrelated helper moved the fingerprint and the
#' good cache went with it.
#'
#' The scan reads string literals rather than resolving paths, because the
#' calls build them from a root variable that exists only at run time
#' (source(file.path(.r, "R", "functions", "init.R"))). A helper named but not
#' sourced is included, which only widens the fingerprint. Missing one would
#' narrow it, and a cache reused after a real change is the error worth
#' avoiding.
helpers_loaded_by <- function(script) {
  pool <- list.files(proj_path("R", "functions"), pattern = "\\.R$", full.names = TRUE)
  seen <- character()
  pending <- script
  while (length(pending)) {
    f <- pending[[1L]]
    pending <- pending[-1L]
    if (!file.exists(f)) next
    tok <- utils::getParseData(parse(f, keep.source = TRUE))
    lits <- basename(gsub("^[\"']|[\"']$", "", tok$text[tok$token == "STR_CONST"]))
    new <- setdiff(pool[basename(pool) %in% lits], seen)
    seen <- c(seen, new)
    pending <- c(pending, new)
  }
  sort(unique(seen))
}

#' The 12-character fingerprint behind fingerprinted_cache(), without touching
#' any directory (so it can be checked on its own).
cache_fingerprint <- function(inputs = character(), script = current_script(),
                              settings_keys = NULL) {
  if (length(script) != 1L || is.na(script) || !file.exists(script)) {
    stop("fingerprinted_cache(): cannot identify the script filling the cache, ",
         "so its code cannot be fingerprinted. Run the script with Rscript, ",
         "or pass `script =`.", call. = FALSE)
  }
  files <- unique(normalizePath(c(script, inputs), mustWork = FALSE))
  stopifnot(all(file.exists(files)))
  # R code is keyed on its parsed form, so comments, layout and file names never
  # invalidate a cache; only a change to what the code does. Data by content.
  code_digest <- function(f) {
    if (!grepl("\\.R$", f)) return(digest::digest(file = f, algo = "md5"))
    code <- unlist(lapply(parse(f, keep.source = FALSE), deparse, width.cutoff = 500L))
    digest::digest(paste(code, collapse = "\n"), algo = "md5", serialize = FALSE)
  }
  settings_part <- settings_dependency(script, settings_keys)$digest
  substr(digest::digest(
    paste(c(vapply(files, code_digest, character(1)), settings_part), collapse = "|"),
    algo = "md5", serialize = FALSE), 1, 12)
}

#' The settings a script depends on: the sections it and the helpers it loads
#' read, and a digest of just those sections' contents.
#'
#' One definition, used by two layers that must agree. cache_fingerprint() uses
#' it to decide whether a cache is still valid, and _targets.R uses it to decide
#' whether a step reruns. When they disagreed, the pipeline rebuilt a step whose
#' cache it then reused, or kept a step whose cache it had thrown away.
#'
#' `keys` is NA when the scan cannot read some use of `settings` - a computed
#' key, or the whole list passed on. The whole file is then the answer, so the
#' step rebuilds on any settings edit. Over-rebuilding is the safe direction;
#' missing a section would reuse a result the settings no longer justify.
#' `settings_keys` adds sections by hand for a producer that reads them some
#' other way.
settings_dependency <- function(script, settings_keys = NULL) {
  keys <- settings_sections_read(c(script, helpers_loaded_by(script)))
  if (anyNA(keys)) {
    return(list(keys = NA_character_,
                digest = digest::digest(file = path_config("analysis_settings.yml"),
                                        algo = "md5")))
  }
  keys <- sort(unique(c(keys, settings_keys)))
  chosen <- setNames(lapply(keys, function(k) settings[[k]]), keys)  # settings-scan: ignore
  list(keys = keys,
       digest = digest::digest(yaml::as.yaml(chosen), algo = "md5", serialize = FALSE))
}

#' The top-level settings sections a set of R files reads, from their parse
#' trees: `settings$section` and `settings[["section"]]`. NA when any use of
#' `settings` is something else (a computed key, passing the whole list on),
#' so the caller can fall back to the whole file. A line ending in the comment
#' `settings-scan: ignore` is skipped; only the fingerprint code itself, which
#' indexes settings by the keys this scan found, needs it.
settings_sections_read <- function(files) {
  out <- character()
  for (f in files) {
    tok <- utils::getParseData(parse(f, keep.source = TRUE))
    tok <- tok[tok$terminal, ]
    tok <- tok[order(tok$line1, tok$col1), ]
    skip <- tok$line1[tok$token == "COMMENT" & grepl("settings-scan: ignore", tok$text, fixed = TRUE)]
    for (i in which(tok$token == "SYMBOL" & tok$text == "settings" & !tok$line1 %in% skip)) {
      nxt <- tok$token[i + 1L]
      if (identical(nxt, "LEFT_ASSIGN")) next                  # where it is loaded
      key <- if (identical(nxt, "'$'") && tok$token[i + 2L] %in% c("SYMBOL", "STR_CONST")) {
        tok$text[i + 2L]
      } else if (identical(nxt, "LBB") && identical(tok$token[i + 2L], "STR_CONST") &&
                 identical(tok$token[i + 3L], "']'")) {
        tok$text[i + 2L]
      } else NA_character_
      if (is.na(key)) return(NA_character_)
      out <- c(out, gsub("^[\"'`]|[\"'`]$", "", key))
    }
  }
  unique(out)
}

#' The DecontX cache directory, in one place.
#'
#' Written by R/07 and read by R/32. When caches became fingerprinted, R/07
#' moved its output into a hash-named subdirectory while R/32 kept reading the
#' old flat path, and the rebuild stopped with "cannot open the connection".
#' Both now obtain the directory here, so they cannot disagree again. The code
#' fingerprinted is always R/07's, whichever script asks: keyed on the caller,
#' R/32 would get a different directory and delete R/07's cache.
decontx_cache_dir <- function() {
  fingerprinted_cache(path_qc("_decontx_cache"), path_qc("qc_filter_decisions.csv.gz"),
                      script = proj_path("R", "07_check_rna_contamination.R"))
}
