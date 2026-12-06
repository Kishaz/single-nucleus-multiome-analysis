# =============================================================================
# 58_build_spatial_figure.R — fig:spatial, assembled from its panels
#
# Purpose:          Compose the tissue figure from two staging builders:
#                   ADIRF measured in situ across one annotated prostate, and
#                   ADIRF measured in tumour against matched benign epithelium
#                   of the same man. The panel scripts are the source of truth
#                   and are NOT edited: this script reads each one, swaps its
#                   save_panel() calls for a capture, and keeps the ggplot
#                   objects. Changing the figure is a change to LAYOUT here,
#                   never to a panel.
# Inputs:           R/tools/build_spatial_cohorts.R    -> a, b (two cohorts)
#                   R/tools/build_spatial_neighbors.R  -> c  (10q23 neighbours)
# Outputs:          results/figures/manuscript/<display_file("fig:spatial")>.{png,svg}
#                   results/figures/panels/<panel_file("fig:spatial", ...)>
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# The figure's number is NEVER written here. Its file name and its panels' file
# names come from the registry through display_file() and panel_file(), so
# renumbering is a reorder of config/display_items.csv and nothing here
# changes. The same reason the candidate-region figure moved from 5 to 3 to 2
# without a code edit.
#
# WHY THE PANELS STILL LIVE IN R/tools/
#   Each is a figure a person iterates on: run alone, looked at, run again.
#   build_spatial_map.R carried the note "STAGING, NOT YET A DISPLAY ITEM -
#   this belongs in R/35 once the figure is registered". It is registered now,
#   and this is that home: a pipeline step that reads the builders rather than
#   restating them, so every panel still has one definition.
#
# SIZE, AND WHY IT IS NOT THE CANDIDATE-REGION FIGURE'S
#   Both panels are authored at FINAL page size, like the figures R/35
#   draws, not at twice the page with BOOST like the candidate-region panels.
#   So the composite is saved with save_composite(), which does NOT apply
#   scale_panel_type(): putting these through save_panel() would scale type
#   that is already final by 7/9 and print it small.
#
# ASPECT IS SAFE
#   Both panels use coord_fixed, so a slot wider than a panel was authored
#   for letterboxes it - the images are centred, not stretched. That matters
#   here more than in any other figure: these ARE spatial measurements, and a
#   stretched tissue section is a false picture of a prostate.
#
# LAYOUT
#   One column, two rows:
#     a   ADIRF per spot across three annotated sections of one prostate
#     b   every gene along 10q23 against benign spots of the same section
#   (b) exists to close the two objections (a) invites: that the whole arm
#   goes with it, which would make the loss copy number, and that tumour spots
#   simply hold less epithelium. Neither holds, and the panel shows it.
#   The GeoMx tumour-against-benign comparison was drawn here too and was
#   removed: this paper's weight rests on 3+4 against 4+3, that cohort tests
#   the contrast and does not support it, and a panel making a different claim
#   beside a thesis it cannot speak to invites the question rather than
#   answering it. The analysis is kept in the working
#   repository and is not published, because GeoMx is in neither the
#   manuscript nor the supplementary methods.
#   The AOI map of the epithelial and stromal areas of four further men was
#   drawn here too and was dropped: this figure makes one claim, that ADIRF is
#   lost in tumour tissue, and the epithelium-against-stroma comparison is a
#   different question that was taking a third of the height to ask.
#   ROWS below is the thing to change when a panel is cramped; the row heights
#   are millimetres and a is letterboxed rather than stretched, so giving it
#   less height costs white space at its sides and nothing else.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
# kiv_measure_tiles() and kiv_check_tiles(), used at the bottom to verify the
# cohorts panel. Read into an environment of its own and only those two names
# taken: the core carries its own PT_ sizes, and sourced here they would
# overwrite theme_publication's in the global environment, which is exactly
# what the panel-builder check below exists to catch.
.core <- new.env(parent = globalenv())
sys.source(file.path(.r, "R", "tools", "spatial_map_core.R"), envir = .core)
kiv_measure_tiles <- .core$kiv_measure_tiles
kiv_check_tiles   <- .core$kiv_check_tiles
kiv_tile_pitch    <- .core$kiv_tile_pitch
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

PANELS <- new.env(parent = emptyenv())
capture_panel <- function(p, name, ...) { assign(name, p, envir = PANELS); invisible(p) }

#' Run a panel builder with its save_panel() calls captured instead of written.
#' The builder's own source is never modified; the swap happens on the parsed
#' text, inside a function whose environment is a private child of globalenv,
#' so nothing a builder writes leaks back into this one. The body runs inside a
#' function rather than as a bare eval(envir = e) so that environment() means
#' the builder's own frame - see the note in R/56, where a bare eval cost an
#' afternoon.
take <- function(script) {
  src <- paste(readLines(file.path(.r, script), warn = FALSE), collapse = "\n")
  src <- gsub("save_panel(", "capture_panel(", src, fixed = TRUE)
  e <- new.env(parent = globalenv())
  assign("capture_panel", capture_panel, envir = e)
  body <- parse(text = paste0("{\n", src, "\n}"))[[1]]
  fn <- eval(call("function", NULL, body), envir = e)
  message("  reading ", basename(script), " ...")
  fn()
  invisible(NULL)
}

PT_GLOBALS <- c("PT_BASE", "PT_ANNOT", "PT_AXIS_TEXT", "PT_AXIS_TITLE")
pt_before  <- mget(PT_GLOBALS, envir = globalenv())
for (s in c("R/tools/build_spatial_cohorts.R", "R/tools/build_spatial_neighbors.R")) {
  take(s)
  stopifnot("a panel builder left the PT_ globals changed" =
              identical(pt_before, mget(PT_GLOBALS, envir = globalenv())))
  setwd(.r)                               # builders set their own working dir
}

# The builders are staging tools and name their output for what it is, not for
# where it ends up. That mapping is made once, here: builder name -> the panel
# letter and name this figure gives it. The registry supplies the prefix.
FIG_ID <- "fig:spatial"
# The Visium panel is the H&E variant, not the spots-only one: it is the
# three-column layout (histology, annotation, expression) that
# build_spatial_map.R's PANEL_W is computed for, and it shows the tissue the
# spots were measured on.
# third element is the name the builder CAPTURED under. build_spatial_map.R is
# a staging tool and names its output for what it is; build_spatial_neighbors.R
# already saves under the registry name, so that one is resolved through
# panel_file() rather than typed, or a renumbering would break the lookup.
# build_spatial_cohorts.R already saves under the registry name, so both
# entries are resolved through panel_file() rather than typed, and a
# renumbering cannot break the lookup.
MAP <- list(c("ab", "spatial_cohorts", panel_file(FIG_ID, "ab", "spatial_cohorts")),
            c("c",  "neighbours",      panel_file(FIG_ID, "c",  "neighbours")))

missing <- vapply(MAP, function(m) m[3], character(1))
missing <- missing[!missing %in% ls(PANELS)]
stopifnot("a panel builder did not produce its panel" = length(missing) == 0)

# Both are patchworks, so each is wrapped to count as ONE
# element: plot_annotation(tag_levels = "a") tags every sub-plot it can see,
# and unwrapped these would be lettered a to about t. Already-wrapped objects
# are left alone - wrapping a wrap and theming the outer one drew a blank grey
# box in the candidate-region figure.
# The size each panel is written at on its own: the same millimetres its
# builder asked for, so a panel looked at alone is the panel the figure got.
PANEL_MM <- list(ab = c(FIG_W_DOUBLE, 96), c = c(FIG_W_DOUBLE, 92))

one_element <- function(p) if (inherits(p, "wrapped_patch")) p else wrap_elements(full = p)

panels <- lapply(MAP, function(m) {
  p <- get(m[3], envir = PANELS)
  # written out individually too, under the registry's name, so the panel can
  # be looked at on its own
  save_panel(p, panel_file(FIG_ID, m[1], m[2]), width_mm = PANEL_MM[[m[1]]][1],
             height_mm = PANEL_MM[[m[1]]][2])
  one_element(p)
})

# ---- LAYOUT -----------------------------------------------------------------
# Placement lives here and nowhere else.
#
# ROWS[1] IS NOT A FREE CHOICE. The cohorts panel is a grid of square tiles
# whose rows take whatever height is left after its titles and its key band,
# which are fixed-size grobs. Give the panel a row that is too tall and the
# tiles stay square but the gaps between them open up horizontally; too short
# and they shrink. The height that makes the tiles square therefore depends on
# the canvas, and cannot be known before the figure is drawn.
#
# So the figure is saved, measured, and saved again at the corrected height.
# Then it is measured once more and the run FAILS if the tiles are still not
# square, equal and evenly spaced. See kiv_measure_tiles() in
# R/tools/spatial_map_core.R for why the numbers handed to patchwork cannot be
# trusted on their own. Three versions of this panel looked finished and were
# wrong, with tiles 20.1 mm then 17.6 mm square inside 25.8 mm columns.
ROWS  <- c(96, 92)                # a and b | c, millimetres
FIG_W <- FIG_W_DOUBLE

# The cohorts panel carries its own a and b, so tag_panels is told to leave it
# alone ("") and to letter the neighbours panel c. tag_levels = "a" over both
# would have lettered the cohorts block a and the neighbours b, over the top of
# the a and b already inside the block.
compose <- function(rows)
  tag_panels(Reduce(`/`, panels) + plot_layout(heights = rows),
             list(c("", "c"))) &
    theme(plot.tag = element_text(size = PT_PANEL_TAG, face = "bold",
                                  colour = INK, family = PUB_FONT),
          plot.tag.position = c(0.013, 0.987),
          plot.margin = margin(1, 1, 1, 1))

fig_png <- file.path(path_figures("manuscript"), paste0(display_file(FIG_ID), ".png"))
write_fig <- function(rows)
  save_composite(compose(rows), display_file(FIG_ID), FIG_W, sum(rows),
                 dir = path_figures("manuscript"),
                 max_width_mm = 200, max_height_mm = 340)

# Pass one, to find out what the engine actually did. The measurement bands are
# fractions of the whole figure: the cohorts panel occupies the top
# ROWS[1]/sum(ROWS) of it, so the columns are read across the middle of its
# second tile row and the rows down its left-hand strip column.
write_fig(ROWS)
# The cohorts panel occupies the top ROWS[1]/sum(ROWS) of the figure, so the
# measurement is cropped to that region. Columns are read across the middle of
# it and rows down its first TILE column - not down the strip, which carries
# the section labels and no tiles.
look <- function(rows) kiv_measure_tiles(
  fig_png, FIG_W, region = c(0, rows[1] / sum(rows)),
  band_rows = c(0.45, 0.60), band_cols = c(0.10, 0.20))
pitch <- kiv_tile_pitch(look(ROWS))
ROWS[1] <- round(ROWS[1] + 3 * (pitch[["col"]] - pitch[["row"]]), 1)
message(sprintf("  cohorts panel: column pitch %.2f mm, row pitch %.2f mm -> %.1f mm",
                pitch[["col"]], pitch[["row"]], ROWS[1]))

write_fig(ROWS)
m <- look(ROWS)
message(sprintf("  tiles %.2f-%.2f mm wide, %.2f-%.2f mm tall; gaps %.2f-%.2f mm",
                min(m$w), max(m$w), min(m$h), max(m$h),
                min(c(m$hg, m$vg)), max(c(m$hg, m$vg))))
bad <- kiv_check_tiles(m, n_cols = 6, n_rows = 3)
if (length(bad))
  stop("fig:spatial was written but the cohorts panel's geometry is wrong:\n  ",
       paste(bad, collapse = "\n  "), call. = FALSE)
message("  geometry OK: tiles square, equal and evenly spaced")

# The same drawing over all six annotated sections. Panel (b) above is
# restricted to the three the maps show so the points can be counted against
# them; the other three carry the same pattern and are shown here rather than
# left out, so the restriction cannot look like a choice of which sections to
# report. Captured by take() along with the panel, and written here because
# this is the step that owns the spatial outputs.
SUP_ID <- "sfig:spatial_neighbours"
.sup <- panel_file(SUP_ID, "", "neighbours_all_sections")
stopifnot("the all-sections panel was not produced" = .sup %in% ls(PANELS))
save_panel(get(.sup, envir = PANELS), .sup, width_mm = FIG_W_DOUBLE, height_mm = 100)
save_composite(get(.sup, envir = PANELS), display_file(SUP_ID), FIG_W_DOUBLE, 100,
               dir = path_figures("supplementary"))
