# =============================================================================
# 57_build_atlas_figure.R — Figure 1, assembled from its panels
#
# Purpose:          Compose Figure 1 from the four panel builders. The panel
#                   scripts are the source of truth and are NOT edited: this
#                   script reads each one, swaps its save_panel() calls for a
#                   capture, and keeps the ggplot objects. Changing the figure
#                   is therefore a change to LAYOUT here, never to a panel.
# Inputs:           R/tools/build_cohort_wheel.R      -> a
#                   R/tools/build_fig1_markers.R      -> b
#                   R/tools/build_fig1b_atlas.R       -> c (umap), d (bars)
# Outputs:          results/figures/manuscript/<display_file("fig:design")>.{png,svg}
#                   results/figures/panels/F1a_cohort … F1h_endothelium
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# WHY CAPTURE RATHER THAN RE-BUILD
#   Re-building the panels here would be a second copy of every panel's code,
#   which is how umap_corner came to exist twice. Reading the builders keeps
#   one definition: edit a panel in its own script and this figure follows.
#
# LAYOUT
#   Panel a cannot share a row. Its cards are sized in canvas units while its
#   type is in points, so narrowing the panel shrinks the boxes and not the
#   text: at 88 mm the labels run off the canvas. Measured minimum is ~160 mm
#   at 10 pt, against panel b's ~116 mm, so a|b does not fit a 180 mm row.
#   a therefore takes row 1, and b sits beside c over d in row 2.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

PANELS <- new.env(parent = emptyenv())
capture_panel <- function(p, name, ...) { assign(name, p, envir = PANELS); invisible(p) }

#' Run a panel builder with its save_panel() calls captured instead of written.
#' The builder's own source is never modified; the swap happens on the parsed
#' text, in a child environment, so nothing leaks back into this one.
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
take("R/tools/build_cohort_wheel.R")
take("R/tools/build_fig1_markers.R")
take("R/tools/build_fig1b_atlas.R")
take("R/tools/build_fig1_states.R")
setwd(.r)                                   # builders set their own working dir

# Addressed by their REGISTRY names, built the same way the builders build them,
# so a renumbering cannot leave this script looking for a panel under a name
# nothing writes any more.
FIG_ID <- "fig:design"
need <- vapply(list(c("a", "cohort"), c("b", "markers"), c("c", "composition"),
                    c("d", "cell_types"), c("e", "tcell"), c("f", "myeloid"),
                    c("g", "fibroblast"), c("h", "endothelium")),
               function(x) panel_file(FIG_ID, x[1], x[2]), character(1))
missing <- setdiff(need, ls(PANELS))
stopifnot("a panel builder did not produce its panel" = length(missing) == 0)
cat("captured:", paste(need, collapse = ", "), "\n")

a <- get(need[1], envir = PANELS)   # a  study design and cohorts
b <- get(need[2], envir = PANELS)   # b  markers, expression vs chromatin
cmp <- get(need[3], envir = PANELS) # c  composition by grade
um <- get(need[4], envir = PANELS)   # d  cell-type map
# e-h: one panel per compartment, each a state map beside its grade comparison
# wrap_elements() hides a panel from save_panel's scale_panel_type(), so these
# four would print at their authored size while every other panel is scaled by
# 7/9. They are scaled here, before wrapping, so the whole figure matches.
st <- lapply(need[5:8],
             function(n) wrap_elements(full = scale_panel_type(get(n, envir = PANELS))))

# Row 1: a across the width. Row 2: b, with c over d beside it.
# Row 1 a | b, row 2 c | d, as directed. Panel a cannot go below ~160 mm (its
# cards are canvas units, its type is points), and b cannot go below ~116 mm,
# so the ROW is 285 mm: wider than a two-column page. That is the cost of this
# arrangement, not a choice of layout.
# ---- LAYOUT -----------------------------------------------------------------
# Placement lives here and nowhere else.
#   row 1   a | (b over c)
#   row 2   d | e
# Everything but A_MM and the two mm pins below is relative.
# THE WIDTH IS SET BY THE SHAPE OF THE PAGE, AND WHAT THAT COSTS
#   A figure is placed at whichever of the two page limits it meets first -
#   6.5 x 8.1 in, in image() in manuscript/tools/build_docx.js, the 8.4 of
#   PAGE.portrait less the 0.3 the legend heading takes. At 410 x 406 the width
#   met it first: the figure printed 165 x 164 mm inside a box 165 x 206, the
#   42 mm of unused height was paid for in type, and a 10 pt label reached the
#   reader at 6.0 pt. 406 mm of height in the box's 6.5:8.1 proportion is 326
#   of width, so both limits are reached together, the figure prints 165 x 206,
#   and the same label arrives at 7.5 pt.
#
#   WHAT IT COSTS, and it is not free. The printed width does not change - it
#   cannot, it is the page - so every panel lays out in fewer drawn millimetres
#   while its type stays the same number of points. Redrawing at 200 x 300 was
#   tried once and reverted for exactly this reason: panel a's cards collided,
#   the UMAP labels piled on each other and the state maps disappeared under
#   their own legends.
#
#   HOW FAR IT CAN GO, which is not all the way. Row 2 sets the limit. The four
#   state maps need a fixed PRINTED width for their keys - "CD8 tissue-resident
#   memory T", "Matrix fibroblasts (COMP+)" - and whatever they take, c and d
#   get the rest of the same 165 mm. So c and d are squeezed by exactly the
#   type increase with nothing to absorb it, and panel d's eight repelled UMAP
#   labels are the first thing to break. At 326 mm, a 26% increase, they piled
#   into the corner over the axis arrows. 370 mm is a 11% increase, which row 2
#   does hold.
#
#   THE HEIGHT IS THEN FREE. A figure is reduced on whichever limit it meets
#   first, so once the width is chosen the height costs nothing up to the point
#   where it binds too. Height taken this way is extra room at the SAME type
#   size, which is what the keys and the UMAP labels want, and it is what fills
#   the page. Change FIG_W and the height follows; ROWS has to be scaled to
#   fill it by hand.
#
#   THIS FIGURE'S BOX IS 6.5 x 7.8 in, NOT the 6.5 x 8.1 of the others. image()
#   is called from build_docx.js with figH less the heading above the figure,
#   and the first display item on a page carries a larger heading: 0.6 in
#   against 0.3. Figure 1 is that first item. Built to 8.1 it came out 159 x
#   198 instead of 165 x 198, losing 4% of the width for nothing, because the
#   height bound first.
#
# A_MM pins panel a in MILLIMETRES rather than as a share of the row: its cards
# are canvas units while its type is points, so it clips below ~180 mm, and a
# share silently changes whenever any other panel is resized. It is at that
# floor now - the narrower canvas has to come out of b, because a cannot give.
A_MM    <- 180                      # panel a, pinned, and at its floor
CU_H    <- grid::unit(c(83, 1), c("mm", "null"))     # c over d, in row 2; scaled with ROWS
ROW2_W  <- grid::unit(c(1, 167), c("null", "mm"))    # (c over d) | e-h
                                    # Was 178. Holding the PRINTED width it had is the
                                    # wrong target now the type is larger: at the width
                                    # that matched, the longest keys clipped. 167 gives
                                    # the four maps 4% more printed width than they had,
                                    # which their keys ask for, out of c and d.
# ROW HEIGHTS. The extra height the taller canvas brought is NOT split between
# the rows in proportion. Row 1 holds panel b, sixteen rows of dots, and height
# given to it only stretches the gaps between them: scaled in proportion it
# printed 84 mm wide by 94 tall and read as a column rather than a chart, with
# 21 mm of white under panel a beside it. Row 2 takes the extra instead, which
# is where it was wanted - the UMAP's labels and the four state keys are what
# needed room. Row 1 is below the height it had before, because the space panel
# b does want goes into the gap between its two facets rather than into the
# rows: see panel.spacing.y in R/tools/build_fig1_markers.R.
ROWS    <- c(176, 260)              # row 1 | row 2
FIG_W   <- 370                      # see above; 326 is the page's shape, row 2 will not hold it
FIG_WH  <- c(FIG_W, round(FIG_W * 7.8 / 6.5))   # 7.8, not 8.1; see above

row1  <- (a | b) +
  plot_layout(widths = grid::unit(c(A_MM, 1), c("mm", "null")))
# The four state panels are laid out with spacer columns, not flush. Every
# panel carries the same 1 pt margin as the rest of the figure, so e sat
# against f and g against h with nothing between them, while the two ROWS were
# held apart by the padding under the keys - about 19 mm against nothing. A
# spacer does not take a tag letter, so the panels are still e to h.
# The two rows of state panels are given equal heights EXPLICITLY. Left to
# patchwork they came out 8.3 mm apart, because the key in g runs to six states
# where the others run to two or three and the row grew to hold it. Each map is
# square and takes whatever height its block leaves, so the whole of the g-h row
# drew smaller maps than the e-f row - e matched f exactly and g matched h, so
# it was the rows that differed, not the panels. The padding under each short
# key equalises panels WITHIN a row; this equalises the rows.
strow <- function(p1, p2) (p1 | plot_spacer() | p2) + plot_layout(widths = c(1, 0.07, 1))
states <- strow(st[[1]], st[[2]]) / strow(st[[3]], st[[4]]) +
  plot_layout(heights = c(1, 1))
row2  <- ((cmp / um + plot_layout(heights = CU_H)) | states) +
  plot_layout(widths = ROW2_W)
fig <- row1 / row2 +
  plot_layout(heights = ROWS) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = PT_PANEL_TAG * 1.464 / PANEL_TYPE_SCALE, face = "bold",
                                colour = INK, family = PUB_FONT),
        plot.tag.position = c(0.013, 0.987),   # 0.005 clipped the tag's own stroke
        plot.margin = margin(1, 1, 1, 1))

# WHY THE TYPE IS NOT SIMPLY SCALED UP INSTEAD.
# Panel a declares its card widths in canvas units while its type is in points,
# so enlarging the type overflows boxes that do not grow with it, and patchwork
# fails with "the viewport may be too small". Growing the panel by the same
# factor cancels the enlargement exactly, because the panel is then reduced
# again into A_MM. Panel a's printed type is set by the millimetres of PAGE it
# occupies, A_MM times the reduction, and by nothing else. The canvas above is
# the only knob that reaches every panel at once.
# save_panel, not save_composite: only save_panel applies scale_panel_type(),
# and the limits are raised because this figure is authored at about twice the
# page and reduced, as Figure 3 is.
save_panel(fig, display_file(FIG_ID), width_mm = FIG_WH[1], height_mm = FIG_WH[2],
           dir = path_figures("manuscript"),
           max_width_mm = 510, max_height_mm = 510)
