# =============================================================================
# rebuild_figures.R — redraw chosen figures without rebuilding the rest
# =============================================================================
# During figure review a change to one panel should not redraw every figure.
# This runs the shared setup of R/35_build_figures.R and then only the
# requested figure sections, taken from that same script, so the panels come
# from one source of truth. Other figures, and the manifest rows for them, are
# left as they are.
#
# Figures are named by their id in config/display_items.csv, or by their
# current label:
#   Rscript R/tools/rebuild_figures.R fig:immune_states sfig:tissue_states
#   Rscript R/tools/rebuild_figures.R 2 S7
#
# PREVIEW_DIR=<dir> draws the requested figures into <dir> instead, touching no
# project output (the review step before a change is applied). It uses the same
# device and resolution as the build, so what the preview shows is what ships;
# PREVIEW_DPI=<n> lowers it when only a rough look is wanted.
#
# A full tar_make() remains the build of record: it redraws everything from a
# clean folder.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
setwd(.r)
source(file.path(.r, "R", "functions", "paths.R"))
source(file.path(.r, "R", "functions", "display_items.R"))
wanted <- commandArgs(trailingOnly = TRUE)
if (!length(wanted)) stop("Name the figures to redraw, e.g. Rscript R/tools/rebuild_figures.R 2 S7")

# Labels to ids: "2" is Figure 2, "S7" Supplementary Figure 7.
d <- display_items()
ids <- vapply(wanted, function(w) {
  if (w %in% d$id) return(w)
  k <- if (grepl("^S[0-9]+$", w)) "supplementary_figure" else if (grepl("^[0-9]+$", w)) "figure" else ""
  hit <- d$id[d$kind == k & d$number == suppressWarnings(as.integer(sub("^S", "", w)))]
  if (length(hit) != 1) stop("No figure named ", w, " (use an id from config/display_items.csv, or 2, S7)")
  hit
}, character(1))

src <- readLines(file.path(.r, "R", "35_build_figures.R"), encoding = "UTF-8")
# Figures drawn in part 2, after the lead region's genome track: the
# candidate-regions composite, the other loci, and the tracks by patient. The
# candidate genes in TCGA are drawn inside the candidate-regions section.
TRACKS <- c("fig:candidate_regions", "sfig:other_loci_tracks", "sfig:tracks_per_patient")
IN_CANDIDATES <- "sfig:candidate_genes_external"
# The state markers are drawn inside the cell-state section, so asking for them
# runs that section. It used to route to fig:immune_states, an id retired when
# the figure was renumbered, and asking for the markers then failed with "No
# section for: fig:immune_states" rather than redrawing anything.
IN_IMMUNE <- "sfig:immune_state_markers"
IN_IMMUNE_SECTION <- "sfig:cell_states"
main_ids <- unique(c(ids[startsWith(ids, "fig:")],
                     if (any(ids %in% c(TRACKS, IN_CANDIDATES))) "fig:candidate_regions",
                     NULL))
sup_ids <- setdiff(ids[startsWith(ids, "sfig:")], c(TRACKS, IN_CANDIDATES, IN_IMMUNE))
if (any(ids %in% IN_IMMUNE)) sup_ids <- unique(c(sup_ids, IN_IMMUNE_SECTION))

# Part 1: sections from "# FIGURE <id> —" to the next, and "# TABLES" (matched
# to the end of its line, so a redraw cannot run on into it).
hdr <- grep("^# (FIGURE fig:[a-z_]+ |TABLES *$)", src)
stopifnot(any(grepl("TABLES", src[hdr])))
part2 <- grep("^# PART 2 OF 3", src)
starts <- hdr - 1
ends <- c(starts[-1] - 1, part2 - 2)
sec_id <- sub("^# FIGURE (fig:[a-z_]+) .*", "\\1", src[hdr])
# A main figure may be drawn in part 3 beside the supplementary ones: the
# promoted cell-state figure shares one helper with the tissue-state figure and
# stays with it. Those are run by the part 3 block below, not required here.
part3_ids <- sub("^# (---- )?((s?fig):[a-z0-9_]+).*", "\\2",
                 src[grep("^# (---- )?s?fig:[a-z0-9_]+( \u2014|[.]) ", src)])
main_in_p3 <- intersect(main_ids, part3_ids)
main_ids <- setdiff(main_ids, part3_ids)
missing <- setdiff(main_ids, sec_id)
if (length(missing)) stop("No section for: ", paste(missing, collapse = ", "))

options(figures.partial = TRUE)
# The sections below are R/35_build_figures.R's code, so the manifest must
# attribute the figures to it, not to this driver. Without this a redraw
# rewrote the script column of every panel it touched, and the figure script
# then no longer found its own output through figures_written_by().
options(provenance.script = file.path(.r, "R", "35_build_figures.R"))
env <- new.env(parent = globalenv())
run <- function(lines, label) {
  message("-- ", label)
  eval(parse(text = lines, keep.source = FALSE, encoding = "UTF-8"), envir = env)
}
# Previews render at the build resolution by default: layout follows text
# metrics, so a preview at another dpi can disagree with what ships.
PREVIEW_DPI <- as.numeric(Sys.getenv("PREVIEW_DPI", "600"))
preview <- function() {
  if (!nzchar(Sys.getenv("PREVIEW_DIR"))) return(invisible())
  dir.create(Sys.getenv("PREVIEW_DIR"), recursive = TRUE, showWarnings = FALSE)
  # Same device as the real save: ragg and the default png device measure text
  # differently, and layout follows the metrics, so a preview drawn through the
  # other device can show a clip the build will not have, or hide one it will.
  # Same point-dropping check as the build, so a preview cannot look finished
  # while the build it stands in for would fail.
  to_preview <- function(p, name, w, h) ggsave_checked(file.path(Sys.getenv("PREVIEW_DIR"), paste0(name, ".png")),
                                                       p, width = w, height = h, units = "mm", dpi = PREVIEW_DPI,
                                                       bg = "white", device = ragg::agg_png)
  # Panels are drawn too, into a panels/ subfolder: a standalone panel is a
  # deliverable in its own right and has to be reviewable before a change lands.
  assign("save_panel", function(p, name, width_mm = 90, height_mm = 60,
                                dir = NULL, dpi = 600, standalone = NULL) {
    d <- file.path(Sys.getenv("PREVIEW_DIR"), "panels")
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    keep_rng()          # as the real save_panel does, or the preview diverges
    q <- apply_standalone(p, standalone)
    ggsave_checked(file.path(d, paste0(name, ".png")), q, width = width_mm,
                    height = height_mm, units = "mm", dpi = PREVIEW_DPI, bg = "white",
                    device = ragg::agg_png)
    invisible(p)
  }, envir = env)
  # Nor any result table (the track loci, the registry rows): a preview writes nothing.
  assign("write_result_table", function(...) invisible(NULL), envir = env)
  # Including a table written with base write.csv rather than through
  # write_result_table: stubbing only the latter let a preview overwrite
  # results/tables/figure4_evidence_summary.csv, which is tracked output.
  assign("write.csv", function(...) invisible(NULL), envir = env)
  assign("save_composite", function(p, name, width_mm = 180, height_mm = 150, ...)
    to_preview(p, name, width_mm, height_mm), envir = env)
  assign("save_sup", function(p, name, w = 180, h = 130) to_preview(p, name, w, h), envir = env)
}
run(src[seq_len(starts[1] - 1)], "setup")
preview()
for (i in which(sec_id %in% main_ids)) run(src[starts[i]:ends[i]], display_label(sec_id[i]))

p2 <- grep("^# PART 2 OF 3", src); pp <- grep("^# ---- Split by patient", src)
p3 <- grep("^# PART 3 OF 3", src)
stopifnot(length(p2) == 1, length(pp) == 1, length(p3) == 1, p2 < pp, pp < p3)
if ("fig:candidate_regions" %in% main_ids) {
  run(src[(p2 - 1):(pp - 1)], "genome tracks, and the candidate-regions composite")
  if ("sfig:tracks_per_patient" %in% ids) run(src[pp:(p3 - 2)], display_label("sfig:tracks_per_patient"))
}

# Part 3: its set-up, then each requested section ("# <id> —" inside a rule, or
# "# ---- <id>."), each running to the next section or to the closing
# register_analysis() of part 3.
# sup_ids, not intersect(ids, sup_ids): a section reached by routing, such as
# the cell-state section that draws the state markers, is not itself requested.
p3_wanted <- unique(c(sup_ids, main_in_p3))
if (length(p3_wanted)) {
  close3 <- grep('analysis_id = "FIGURES_supplementary"', src) - 1
  shdr <- grep("^# (---- )?s?fig:[a-z0-9_]+( —|[.]) ", src)
  shdr <- shdr[shdr > p3]
  sid <- sub("^# (---- )?(s?fig:[a-z0-9_]+).*", "\\2", src[shdr])
  sstart <- ifelse(grepl("^# =+", src[shdr - 1]), shdr - 1, shdr)
  send <- c(sstart[-1] - 1, close3 - 1)
  missing <- setdiff(p3_wanted, sid)
  if (length(missing)) stop("No section for: ", paste(missing, collapse = ", "))
  run(src[(p3 - 1):(sstart[1] - 1)], "supplementary setup")
  preview()
  for (i in which(sid %in% p3_wanted)) run(src[sstart[i]:send[i]], display_label(sid[i]))
}
message("Redrew ", paste(vapply(ids, display_label, ""), collapse = ", "),
        if (nzchar(Sys.getenv("PREVIEW_DIR"))) paste0(" into ", Sys.getenv("PREVIEW_DIR")) else
          "; nothing else was touched.")
