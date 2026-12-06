# =============================================================================
# 56_build_candidate_region_figure.R — Figure 5, assembled from its panels
#
# Purpose:          Compose Figure 2 from the six panel builders. The panel
#                   scripts are the source of truth and are NOT edited: this
#                   script reads each one, swaps its save_panel() calls for a
#                   capture, and keeps the ggplot objects. Changing the figure
#                   is therefore a change to LAYOUT here, never to a panel.
# Inputs:           R/tools/build_fig2_volcano.R     -> a
#                   R/tools/build_fig2_selection.R   -> b
#                   R/tools/build_fig2_locus.R       -> c
#                   R/tools/build_fig2_expression.R  -> d
#                   R/tools/build_fig2_copynumber.R  -> e
#                   R/tools/build_fig2_regulatory.R  -> f
# Outputs:          results/figures/manuscript/<display_file("fig:candidate_regions")>.{png,svg}
#                   results/figures/panels/F5a_volcano … F5f_regulatory
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# THIS IS THE PIPELINE STEP THAT WRITES FIGURE 5. R/35 used to draw
# fig:candidate_regions from five panels of its own plus the lead region's
# track; that section was removed when this figure replaced it, and R/35 now
# keeps only the lead region's identity, which it needs in order to leave that
# locus out of the supplementary other-loci tracks.
#
# The six panels take their file names from the registry through panel_file(),
# so renumbering the figure is a reorder of config/display_items.csv and
# nothing here changes.
#
# WHY THE PANELS STILL LIVE IN R/tools/
#   Each one is a figure a person iterates on: it is run alone, looked at, and
#   run again. Keeping them as scripts that save one panel each is what makes
#   that possible, and this script reads them rather than restating them, so
#   there is still one definition of every panel.
#
# SIZE
#   313 x 390 mm, about twice a journal page, and reduced to the page at
#   submission. That is deliberate and is why every panel is authored with
#   BOOST (FIG2_BOOST, in R/tools/fig2_common.R). It differs from the figures
#   R/35 still draws, which are authored at final size.
#
#   THE WIDTH IS SET BY THE SHAPE OF THE PAGE, not chosen. A figure is placed
#   at whichever of the two page limits it meets first, and the other limit is
#   then slack the figure paid for in type size. At 340 mm wide the width bound
#   first: the figure printed 165 x 189 mm inside a box 165 x 206 mm, and the
#   17 mm of unused height cost about a twelfth of the type. Matching the
#   figure's proportion to the box's reaches both bounds together, which is the
#   gentlest reduction the page allows.
#
#   The box is 6.5 x 8.1 in, not the 6.5 x 8.4 in of PAGE.portrait: image() is
#   called from build_docx.js with figH less the 0.3 in the legend heading
#   takes. 390 mm of height in 6.5:8.1 is 313 mm of width. Change ROWS, or that
#   heading allowance, and recompute: FIG_W = sum(ROWS) * 6.5/8.1.
#
# WHY CAPTURE RATHER THAN RE-BUILD
#   Re-building the panels here would be a second copy of every panel's code,
#   which is how umap_corner came to exist twice in Figure 1. Reading the
#   builders keeps one definition: edit a panel in its own script and this
#   figure follows. Panel c loads multiome_final.rds, so this script is slow
#   for the same reason build_fig2_locus.R is.
#
# LAYOUT
#   Two columns, three rows:
#     row 1   a | b     discovery, then why ADIRF was selected
#     row 2   c | d     the locus itself, then what the change does there
#     row 3   e | f     what it is not, then what kind of element it is
#   The two columns are NOT the same width in every row. Each row sets its own
#   pair (ROW1_W, ROW2_W, ROW3_W below), because the panels want different
#   things: the locus browser and the two genome tracks read better wide, while
#   the eight-point scatter in d and the five-row matrix in f do not improve
#   with width and only push their neighbour narrower. Row heights cannot
#   honour both panels in a row at once and are set to the taller of each pair
#   with a little slack.
# WRAPPING c AND e
#   Both are stacks of several plots, and plot_annotation(tag_levels = "a")
#   tags every sub-plot it can see, so each has to count as ONE element.
#   They get there differently and must NOT be treated alike:
#     c  locus_panel() already returns wrap_elements(full = stack). It is used
#        as it comes, exactly as R/35 uses it. Wrapping it again and setting a
#        theme on the outer wrapper drew it as a blank grey box.
#     e  is a bare patchwork, so it is wrapped here. wrap_elements() hides a
#        panel from save_panel's scale_panel_type(), so it is scaled BEFORE
#        wrapping, or it would print at its authored size while every other
#        panel is scaled by 7/9.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

PANELS <- new.env(parent = emptyenv())
capture_panel <- function(p, name, ...) { assign(name, p, envir = PANELS); invisible(p) }

#' Run a panel builder with its save_panel() calls captured instead of written.
#' The builder's own source is never modified; the swap happens on the parsed
#' text, inside a function whose environment is a private child of globalenv,
#' so nothing a builder writes leaks back into this one.
#'
#' The body runs inside a function rather than as a bare eval(envir = e) so
#' that environment() means the builder's own frame. build_fig2_locus.R borrows
#' locus_panel() from R/35 and evaluates it into environment(); under a bare
#' eval that is globalenv, where the builder's `sel` does not exist, and the
#' panel fails with "object 'sel' not found".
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
# build_fig2_locus.R has to raise the PT_ globals in globalenv to reach
# theme_publication(), and puts them back itself. If it ever stops putting them
# back, every builder after it computes its sizes from a raised PT_BASE and
# prints at twice the boost - a thing that is very hard to see and easy to
# publish, so it is checked rather than trusted.
PT_GLOBALS <- c("PT_BASE", "PT_ANNOT", "PT_AXIS_TEXT", "PT_AXIS_TITLE")
pt_before  <- mget(PT_GLOBALS, envir = globalenv())
for (s in c("R/tools/build_fig2_volcano.R", "R/tools/build_fig2_selection.R",
            "R/tools/build_fig2_locus.R", "R/tools/build_fig2_expression.R",
            "R/tools/build_fig2_copynumber.R", "R/tools/build_fig2_regulatory.R")) {
  take(s)
  stopifnot("a panel builder left the PT_ globals raised" =
              identical(pt_before, mget(PT_GLOBALS, envir = globalenv())))
}
setwd(.r)                                   # builders set their own working dir

# The panels are addressed by their REGISTRY names, built here the same way the
# builders build them, so a renumbering cannot leave this script looking for a
# panel under a name nothing writes any more.
FIG_ID <- "fig:candidate_regions"
need <- vapply(list(c("a", "volcano"), c("b", "selection"), c("c", "locus"),
                    c("d", "expression"), c("e", "copynumber"), c("f", "regulatory")),
               function(x) panel_file(FIG_ID, x[1], x[2]), character(1))
missing <- setdiff(need, ls(PANELS))
stopifnot("a panel builder did not produce its panel" = length(missing) == 0)
cat("captured:", paste(need, collapse = ", "), "\n")

a <- get(need[1], envir = PANELS)   # a  where the six regions came from
b <- get(need[2], envir = PANELS)   # b  why ADIRF was selected
d <- get(need[4], envir = PANELS)   # d  accessibility vs expression
f <- get(need[6], envir = PANELS)   # f  what kind of element it is
# c arrives already wrapped: locus_panel() ends in wrap_elements(full = stack)
# so that its coverage, gene and peak tracks count as ONE tag. Wrapping it a
# second time and setting a theme on the wrapper rendered it as a blank grey
# box. It is used exactly as R/35 uses it - as it comes.
cc <- get(need[3], envir = PANELS)
# e is a bare patchwork (copy number over accessibility), so it does need both
ee <- wrap_elements(full = scale_panel_type(get(need[5], envir = PANELS)))
# a wrap_elements() result is class "wrapped_patch", NOT "patchwork"
stopifnot("panel c is no longer pre-wrapped; it now needs wrap_elements() here" =
            inherits(cc, "wrapped_patch"))

# ---- LAYOUT -----------------------------------------------------------------
# Placement lives here and nowhere else. Each row carries its OWN pair of
# column widths, so one panel can be given room without disturbing the others:
# these are the numbers to change when a panel is cramped. They are relative,
# so a row always fills the figure width whatever they are set to.
# Row 1 is a | spacer | b, so its widths are THREE numbers, not two.
#
# Every panel is given a 1 pt margin below, so two neighbours sit flush and
# only their own labels hold them apart. a ends in a four-item key that runs
# the width of its column and b opens with its tag and a rotated axis title,
# which left 7 mm between them on the page. Narrowing a's column alone makes
# that worse, not better: a's key is centred in its column and moves in by half
# of what is taken, while b's whole column moves in by all of it.
#
# A spacer column is the one way to take width from a and give it to the gap
# rather than to b. patchwork does not give a spacer a tag letter (checked),
# so the panels are still a-f. b keeps the width it had; a gives up 12.5 mm of
# drawing and that is exactly the gap. The volcano can afford it: it is eight
# labelled points and a grey cloud, and its type is set in points, so none of
# this changes a letter of it.
ROW1_W <- c(0.92, 0.08, 1.00)   # a | gap | b
ROW2_W <- c(1.30, 1.00)   # c | d   the locus needs the width, the scatter does not,
                          #         but d's axis title "Chromatin accessibility
                          #         (log2 CPM)" sets a floor on how narrow d can be:
                          #         at 1.40 on this canvas it ran off the page.
ROW3_W <- c(1.20, 1.00)   # e | f   f needs width for its one-line key
ROWS   <- c(136, 130, 124)       # row 1 | row 2 | row 3
FIG_W  <- round(sum(ROWS) * 6.5 / 8.1)   # the page's own proportion; see SIZE
FIG_WH <- c(FIG_W, sum(ROWS))

row1 <- (a | plot_spacer() | b) + plot_layout(widths = ROW1_W)
row2 <- (cc | d) + plot_layout(widths = ROW2_W)
row3 <- (ee | f) + plot_layout(widths = ROW3_W)
# OUTER MARGIN, AND WHY plot_annotation() COMES LAST.
#
# The 1 pt below is each PANEL's margin, which is what holds two neighbours
# apart. It left the FIGURE flush with its canvas - a quarter of a millimetre
# of white at the top on the page - and the edge was reached more than once:
# panel f's tiles on the right, panel d's axis title before row 2 was resplit.
#
# The margin wanted here is the patchwork's own, not another millimetre on
# every panel, which would open the gaps between them as well. `&` sets a
# theme on every subplot AND on the patchwork itself, so written in the usual
# order it overwrites the annotation theme and the figure comes out flush
# again - it was built that way once and measured unchanged. The `&` is
# therefore closed off inside the parentheses first, and plot_annotation()
# applies afterwards to the patchwork alone. 4 mm here is about 2 mm printed.
fig <- (row1 / row2 / row3 +
  plot_layout(heights = ROWS) &
  theme(plot.tag = element_text(size = PT_PANEL_TAG * 1.464 / PANEL_TYPE_SCALE, face = "bold",
                                colour = INK, family = PUB_FONT),
        plot.tag.position = c(0.013, 0.987),   # 0.005 clipped the tag's own stroke
        plot.margin = margin(1, 1, 1, 1))) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.margin = margin(4, 4, 4, 4, "mm")))

# save_panel, not save_composite: the composite needs scale_panel_type(), which
# only save_panel applies, and the limits are raised because this figure is
# authored at twice the page and reduced (see SIZE above).
save_panel(fig, display_file(FIG_ID), width_mm = FIG_WH[1], height_mm = FIG_WH[2],
           dir = path_figures("manuscript"),
           max_width_mm = 510, max_height_mm = 510)
