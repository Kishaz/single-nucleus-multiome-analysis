# =============================================================================
# display_items.R — the manuscript's figures and tables, in one ordered list
#
# Purpose:          config/display_items.csv lists every figure and table of the
#                   paper under a stable id (fig:, tab:, sfig:, stab:). Its row
#                   order within each kind IS the numbering, which follows the
#                   order in which the text first cites each item. Code, file
#                   names, table exports and the draft refer to the id; the
#                   number is derived here, so renumbering is reordering one list.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-19
# =============================================================================

.DISPLAY_KINDS <- c(figure = "Figure", table = "Table",
                    supplementary_figure = "Supplementary Figure",
                    supplementary_table = "Supplementary Table")

#' The registry, with each item's number, label and file stem.
display_items <- function() {
  d <- utils::read.csv(path_config("display_items.csv"), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(d$id), all(d$kind %in% names(.DISPLAY_KINDS)),
            all(grepl("^(fig|tab|sfig|stab):[a-z0-9_]+$", d$id)),
            all(sub(":.*", "", d$id) == c(figure = "fig", table = "tab", supplementary_figure = "sfig",
                                          supplementary_table = "stab")[d$kind]))
  d$number <- stats::ave(seq_len(nrow(d)), d$kind, FUN = seq_along)
  # How the number reads in prose: AACR puts an S on supplementary items
  # ("Supplementary Table S3"), so the S is derived here rather than typed.
  # d$number stays the bare integer, which is what file stems are built from.
  d$ref <- paste0(ifelse(grepl("^supplementary", d$kind), "S", ""), d$number)
  d$label <- paste(.DISPLAY_KINDS[d$kind], d$ref)
  # File stems: Figure1_atlas, FigureS7_immune_states, Table1_cohort, TableS2_...
  d$file <- paste0(ifelse(grepl("figure", d$kind), "Figure", "Table"),
                   ifelse(grepl("^supplementary", d$kind), "S", ""), d$number, "_", d$slug)
  # Panel prefixes: F2 for Figure 2, S7 for Supplementary Figure 7.
  d$panel_prefix <- ifelse(d$kind == "figure", paste0("F", d$number),
                           ifelse(d$kind == "supplementary_figure", paste0("S", d$number), NA))
  d
}

.display_row <- function(id) {
  d <- display_items()
  if (!id %in% d$id) stop("No display item '", id, "' in config/display_items.csv", call. = FALSE)
  d[d$id == id, ]
}
display_number <- function(id) .display_row(id)$number
display_label  <- function(id) .display_row(id)$label
#' The file stem of a figure or table, e.g. "FigureS7_immune_states".
display_file   <- function(id) .display_row(id)$file
#' A panel's file stem: the item's prefix, the panel letter, and a name,
#' e.g. panel_file("sfig:immune_states", "a", "maps") is "S7a_maps".
panel_file <- function(id, letter, name) {
  r <- .display_row(id)
  stopifnot(!is.na(r$panel_prefix))
  paste0(r$panel_prefix, letter, "_", name)
}

#' Resolve display-item tokens in text: "{sfig:immune_states}" becomes its
#' number. The draft cites figures and tables only through these tokens, so its
#' numbers always follow the registry. An unknown id is an error.
resolve_display_tokens <- function(text) {
  d <- display_items()
  rx <- "\\{((fig|tab|sfig|stab):[a-z0-9_]+)\\}"
  used <- unique(sub(rx, "\\1", unlist(regmatches(text, gregexpr(rx, text)))))
  unknown <- setdiff(used, d$id)
  if (length(unknown)) stop("Unknown display item(s) in text: ", paste(unknown, collapse = ", "), call. = FALSE)
  for (id in used) text <- gsub(paste0("{", id, "}"), d$ref[d$id == id], text, fixed = TRUE)
  text
}
