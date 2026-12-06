# =============================================================================
# gene_aliases.R — match our gene symbols to the names an external dataset uses
#
# Purpose:          External cohorts are named in the nomenclature of the year
#                   they were deposited. Matching on the current symbol alone
#                   silently drops genes that are present under an old name, and
#                   a dropped gene looks identical to a gene that was tested and
#                   found null. This resolves our symbols against each dataset's
#                   own vocabulary using HGNC's previous and alias symbols.
# Sourced by:       R/28 (TCGA expression) and R/39 (external expression cohorts)
# Input:            data/validation/hgnc/hgnc_complete_set.txt
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHAT THIS FIXES, CONCRETELY
#   ADIRF was C10orf116 until 2015. The TCGA HiSeq matrix and the GSE54460
#   RNA-seq table both carry C10orf116 and neither carries ADIRF, so a match on
#   the modern symbol alone tests six genes where seven are available.
#
# THE ORDER OF PREFERENCE IS DELIBERATE
#   current symbol, then previous symbol, then alias. An alias may be shared by
#   more than one gene (aliases are not unique), so an alias match is only taken
#   when it is unambiguous, and every match records HOW it was made. A match that
#   needed an alias is not the same evidence as an exact one, and the table says
#   which it was rather than leaving the reader to assume.
# =============================================================================

#' Load HGNC's symbol table once.
load_hgnc <- function(path = path_validation("hgnc", "hgnc_complete_set.txt")) {
  h <- read.delim(path, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
  h <- h[h$status == "Approved", c("symbol", "prev_symbol", "alias_symbol",
                                   "locus_group", "entrez_id")]
  h
}

#' Every name a gene has gone by, long form: one row per (symbol, name, kind).
#' `kind` is "current", "previous" or "alias".
hgnc_name_table <- function(hgnc) {
  expand <- function(field, kind) {
    v <- hgnc[[field]]
    keep <- !is.na(v) & nzchar(v)
    if (!any(keep)) return(NULL)
    parts <- strsplit(v[keep], "|", fixed = TRUE)
    data.frame(symbol = rep(hgnc$symbol[keep], lengths(parts)),
               name = trimws(unlist(parts)), kind = kind, stringsAsFactors = FALSE)
  }
  out <- rbind(
    data.frame(symbol = hgnc$symbol, name = hgnc$symbol, kind = "current",
               stringsAsFactors = FALSE),
    expand("prev_symbol", "previous"),
    expand("alias_symbol", "alias"))
  out <- out[nzchar(out$name), ]

  # A NAME THAT IS SOMEONE ELSE'S CURRENT SYMBOL IS NOT USABLE AS AN ALIAS.
  #
  # HGNC lists EMILIN3 among MMRN2's names and NTNG1 among NTNG2's, but EMILIN3
  # and NTNG1 are approved symbols of their own genes. Matching on them would
  # measure the wrong gene and report it under ours - silently, and with a
  # plausible number. Only names that no longer belong to any approved gene, or
  # that belong to this one, survive.
  approved <- unique(hgnc$symbol)
  out[!(out$name %in% approved & out$name != out$symbol), ]
}

#' Resolve wanted symbols against the names a dataset actually uses.
#'
#' @param wanted    current-nomenclature symbols we want to test
#' @param available the dataset's own row names / symbols
#' @param names_tbl output of hgnc_name_table()
#' @return data.frame(gene, matched_name, match_type, n_candidates)
#'         match_type is "current", "previous", "alias" or "none"; a gene that
#'         cannot be matched is returned with NA so that it is reported as
#'         untested rather than disappearing.
resolve_symbols <- function(wanted, available, names_tbl) {
  available <- unique(available[!is.na(available) & nzchar(available)])
  do.call(rbind, lapply(wanted, function(g) {
    hit <- function(kind) {
      cand <- names_tbl$name[names_tbl$symbol == g & names_tbl$kind == kind]
      intersect(cand, available)
    }
    for (kind in c("current", "previous", "alias")) {
      m <- hit(kind)
      if (length(m) == 1L) {
        # An alias can belong to several genes; only accept it when this gene is
        # the only approved gene that claims it.
        owners <- unique(names_tbl$symbol[names_tbl$name == m])
        if (kind == "alias" && length(owners) > 1L) next
        return(data.frame(gene = g, matched_name = m, match_type = kind,
                          n_candidates = 1L, stringsAsFactors = FALSE))
      }
      if (length(m) > 1L) {
        # Ambiguous within one kind: report it rather than pick one.
        return(data.frame(gene = g, matched_name = NA_character_,
                          match_type = paste0(kind, " (ambiguous)"),
                          n_candidates = length(m), stringsAsFactors = FALSE))
      }
    }
    data.frame(gene = g, matched_name = NA_character_, match_type = "none",
               n_candidates = 0L, stringsAsFactors = FALSE)
  }))
}
