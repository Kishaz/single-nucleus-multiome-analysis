# =============================================================================
# theme_publication.R — one visual system for every figure in the manuscript
#
# Purpose:          A single theme, palette and save helper, so every panel in
#                   the paper looks like it came from the same hand.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# THE FONT-SHRINKING PROBLEM, AND HOW THIS SOLVES IT
#   Text in a figure only becomes illegible when the figure is SCALED after it
#   is drawn: author at 300 mm, drop it into a 90 mm column, and 7 pt becomes
#   2 pt. The fix is not a bigger font, it is to never scale.
#
#   Every panel here is therefore drawn at the exact width it will be printed
#   at - 90 mm for a single column, 180 mm for a double - with absolute point
#   sizes. Placed at 100% into a manuscript or a slide, 7 pt stays 7 pt. Nothing
#   is resized, so nothing shrinks.
#
# SPECIFICATIONS (Nature research figure guide, verified 2026-09)
#   Sans-serif throughout, Helvetica. Body text 5-7 pt; nothing below 5 pt.
#   Panel labels 8 pt bold, upright, lowercase a, b, c.
#   Single column 90 mm, double column 180 mm, maximum height 170 mm (one
#   approved exception, Figure 2 at 210 mm, passed explicitly to save_composite).
#
# COLOUR
#   Okabe-Ito, the palette Nature Methods recommends: each colour stays
#   distinguishable under protanopia, deuteranopia and tritanopia, and the
#   colours differ in luminance as well as hue, so a figure still reads when
#   printed in greyscale.
#
#   The two-group contrast is TEAL against OCHRE rather than the conventional
#   red/blue. Red/green is unusable for colour-blind readers, and red/blue is
#   both overused and carries an unintended good/bad valence.
#
# THE ONLY SOURCE OF APPEARANCE
#   Every plot in the project - manuscript figures and the diagnostic PDFs the
#   analysis steps write beside their tables - takes its theme, colours and
#   labels from this file. (config/plot_settings.yml and plotting.R, an older
#   parallel system that still carried a red/blue palette, were removed.)
#
#   RULE: nothing here may change a number in a results table. This file is
#   appearance only. That is what lets _targets.R rebuild only the figures when
#   it changes, instead of re-running the whole analysis.
#
# NO TITLES OR SUBTITLES
#   Panels carry no ggtitle or subtitle. Everything a reader needs is in the
#   axis labels, the legend and the manuscript caption. A title inside a panel
#   duplicates the caption and steals vertical space from the data.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---- Dimensions (mm) -------------------------------------------------------
FIG_W_SINGLE <- 90
FIG_W_DOUBLE <- 180
FIG_H_MAX    <- 170
MM_TO_IN     <- 1 / 25.4

# ---- Type ------------------------------------------------------------------
# ONE KNOB. Every text size derives from PT_BASE, so legibility is adjusted in
# a single place rather than panel by panel.
#
# Nature's written guidance is 5-7 pt for body text, which assumes a dense
# figure read at full page size. At 9 pt the figures are markedly easier to read
# on screen, in a talk and in print, at the cost of slightly less room for data.
# Drop PT_BASE back to 6 if a journal enforces the 7 pt ceiling; nothing else
# needs to change.
PUB_FONT       <- "Helvetica"
# Every size below derives from this one, so the whole set scales together.
# Raised from 9 to 10 for legibility: a figure is read at print size, and the
# journals this targets set 5-7 pt minimums, so 10 pt tick labels leave room to
# be reduced and still be read. A figure drawn larger than the page is scaled
# DOWN to fit and its type shrinks with it, so a figure wanting bigger type
# needs to fit the page first - see max_width_mm in save_composite().
PT_BASE        <- 10                   # tick labels
PT_AXIS_TEXT   <- PT_BASE
PT_AXIS_TITLE  <- PT_BASE + 1          # axis titles
PT_LEGEND      <- PT_BASE
PT_ANNOT       <- PT_BASE - 1          # in-panel annotation; never below 5
PT_PANEL_TAG   <- PT_BASE + 2          # bold lowercase a, b, c
# A scale bar label annotates the image rather than the figure, and is
# conventionally set smaller than the figure's own text. It is the one string
# allowed below PT_ANNOT, and only because nothing a reader must read to follow
# a figure is written at this size. Shared so the GeoMx cores figure and the
# ADIRF map cannot drift apart on it.
PT_SCALE_BAR   <- PT_BASE - 2.5        # scale bar labels only
INK            <- "black"       # text and axes are black, not grey
RULE           <- "grey25"

#' The manuscript theme. No titles, black text, minimal furniture.
theme_publication <- function(base_size = PT_AXIS_TEXT, grid = c("none", "y", "x", "both")) {
  grid <- match.arg(grid)
  th <- theme_bw(base_size = base_size, base_family = PUB_FONT) +
    theme(
      text             = element_text(colour = INK, family = PUB_FONT),
      axis.text        = element_text(size = PT_AXIS_TEXT, colour = INK),
      axis.title       = element_text(size = PT_AXIS_TITLE, colour = INK),
      axis.ticks       = element_line(linewidth = 0.25, colour = RULE),
      axis.ticks.length= unit(1.2, "mm"),
      axis.line        = element_line(linewidth = 0.3, colour = RULE),
      panel.border     = element_blank(),
      panel.background = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      plot.background  = element_rect(fill = "white", colour = NA),
      plot.title       = element_blank(),      # titles live in the caption
      plot.subtitle    = element_blank(),
      plot.margin      = margin(2, 2, 2, 2, "mm"),
      legend.text      = element_text(size = PT_LEGEND, colour = INK),
      legend.title     = element_text(size = PT_LEGEND, colour = INK),
      legend.key       = element_blank(),
      legend.key.size  = unit(3.2, "mm"),
      legend.background= element_blank(),
      legend.margin    = margin(0, 0, 0, 0),
      strip.background = element_blank(),
      strip.text       = element_text(size = PT_AXIS_TEXT, colour = INK)
    )
  if (grid %in% c("y", "both")) {
    th <- th + theme(panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey90"))
  }
  if (grid %in% c("x", "both")) {
    th <- th + theme(panel.grid.major.x = element_line(linewidth = 0.2, colour = "grey90"))
  }
  th
}

# ---- Palettes --------------------------------------------------------------
# Okabe-Ito (Wong 2011, Nature Methods 8:441), the reference colour-blind-safe set.
OKABE_ITO <- c(
  orange       = "#E69F00",
  sky_blue     = "#56B4E9",
  bluish_green = "#009E73",
  yellow       = "#F0E442",
  blue         = "#0072B2",
  vermillion   = "#D55E00",
  purple       = "#CC79A7",
  black        = "#000000"
)

#' Two-group Gleason contrast: plum against ochre.
#'
#' The plum is not from Okabe-Ito: it was chosen by searching the plum range for
#' the colour furthest from everything already in use, under normal,
#' deuteranopic, protanopic and tritanopic vision at once. Against ochre, the
#' colour it is always read beside, it separates at dE 46.7 (the previous teal:
#' 17.9). It sits deeper and less saturated than the plum family of the cell
#' types, which keeps grade and cell identity apart.
pal_gleason <- function() c(
  gleason_3plus4 = "#522F51",
  gleason_4plus3 = unname(OKABE_ITO["orange"]),
  gleason_4plus5 = "#8C8C8C"
)

#' The same palette keyed by the grade as it is printed, with its key labels.
# Both live here, once: the third pattern is in the atlas but not in the
# comparison, and every figure that shows it has to say so in the same words.
# Written twice, the palette and its labels drift apart and the mismatch is
# silent, so they are written once and read from here.
GL3 <- setNames(unname(pal_gleason()[c("gleason_3plus4", "gleason_4plus3",
                                       "gleason_4plus5")]),
                c("3+4", "4+3", "4+5"))
GLAB5 <- c(`3+4` = "3+4", `4+3` = "4+3", `4+5` = "4+5 (atlas only)")
stopifnot(identical(names(GL3), names(GLAB5)))

#' Per-nucleus malignancy calls (R/14 only).
pal_malignancy <- function() c(
  malignant_supported    = unname(OKABE_ITO["vermillion"]),
  nonmalignant_supported = unname(OKABE_ITO["blue"]),
  malignancy_uncertain   = "#BBBBBB"
)

#' Cell types.
#'
#' Green, orange, vermillion and mid grey are reserved: they mean Gleason 3+4,
#' Gleason 4+3, a threshold and the atlas-only 4+5 tumor. A cell type must
#' therefore not take any of them, and must not take a nearby shade either - a
#' paler green still invites the reader to carry "green" across from the atlas
#' to the grade comparison, which is the association being removed.
#'
#' Chosen by search rather than by hand, maximising the weakest contrast between
#' two types that TOUCH in the composition bars (they stack in the order below,
#' so neighbors here are adjacent areas on the page), under normal,
#' deuteranopic, protanopic and tritanopic vision at once. The result: no two
#' touching types closer than dE 23.6, no two types at all closer than 15.9, and
#' nothing within dE 32 of a reserved colour. Nothing lighter than L* 78, so a
#' single nucleus still holds its colour against white.
pal_cell_type <- function() c(
  luminal_epithelial_KLK3 = "#7A5195",  # plum, the manuscript's own family
  luminal_epithelial_KLK4 = "#9E7BB5",
  basal_epithelial        = "#999933",
  club_epithelial         = "#CC6677",
  hillock_epithelial      = "#A6761D",
  fibroblast              = "#661100",
  endothelial             = "#56B4E9",
  myeloid                 = "#8C510A",
  t_cell                  = "#CC79A7",
  nk_cell                 = "#B3446C",
  b_cell                  = "#542788",
  mast_cell               = "#4D4D4D"
)

#' Grade groups of OTHER people's pathology, as annotated in the spatial
#' cohorts. Deliberately not pal_gleason(), which is this study's own 3+4
#' against 4+3: these are someone else's grade groups on someone else's tissue.
#'
#' ONE DEFINITION, because fig:spatial draws them in three panels at once. Panel
#' c kept its own copy and GG2 was orange there while panels a and b, redrawn on
#' 2026-11-11 with GG3 inserted between GG2 and GG4, had made it yellow. Two
#' panels of one figure said different things with one colour, and nothing
#' failed: both rendered. Any panel showing an external grade group reads its
#' colour from here.
#'
#' The ramp runs low to high: benign is the neutral ground and grade darkens
#' away from it, through the Okabe-Ito sequence.
pal_grade_group <- function() c(
  Benign = "#BDBDBD",
  GG1    = unname(OKABE_ITO["sky_blue"]),
  GG2    = unname(OKABE_ITO["yellow"]),
  # GG3 IS 4+3, and orange is what 4+3 means everywhere else in this paper, so
  # the colour gains no second meaning here. GG2 does NOT take this study's 3+4
  # plum: an annotation overlay is drawn ON tissue and plum is not legible over
  # H&E, so GG2 takes yellow, which means nothing else.
  GG3    = unname(OKABE_ITO["orange"]),   # grade hue by choice
  GG4    = unname(OKABE_ITO["vermillion"])
)
#' Key labels for the above: the grade group with the pattern sum it stands for,
#' because a reader who grades in patterns should not have to translate.
lab_grade_group <- function() c(
  Benign = "Benign", GG1 = "GG1 (3+3)", GG2 = "GG2 (3+4)",
  GG3 = "GG3 (4+3)", GG4 = "GG4 (4+4)"
)

#' The marker dot plots' expression ramp.
#'
#' Every dot plot of marker expression - the atlas panel and the cell-state
#' panels - reads on the same ramp, so a filled dot means the same thing
#' wherever the reader meets one. The ramp is grey to ink: it must carry no
#' grade direction, and plum now means Gleason 3+4.
EXPR_RAMP <- c(low = "grey90", high = "#3F3F3F")
scale_expr_fill   <- function(...) ggplot2::scale_fill_gradient(low = EXPR_RAMP[["low"]],
                                                                high = EXPR_RAMP[["high"]], ...)
scale_expr_colour <- function(...) ggplot2::scale_colour_gradient(low = EXPR_RAMP[["low"]],
                                                                  high = EXPR_RAMP[["high"]], ...)

#' Single accent and neutral, for panels that need emphasis without category.
ACCENT  <- unname(OKABE_ITO["vermillion"])   # reference lines, thresholds
NEUTRAL <- "grey72"                          # unremarkable data
MUTED   <- "grey45"

scale_fill_gleason   <- function(..., labels = pretty_label) {
  scale_fill_manual(values = pal_gleason(), labels = labels, ...)
}
scale_colour_gleason <- function(..., labels = pretty_label) {
  scale_colour_manual(values = pal_gleason(), labels = labels, ...)
}
scale_fill_ct_pub        <- function(...) scale_fill_manual(values = pal_cell_type(), ...)
scale_colour_ct_pub      <- function(...) scale_colour_manual(values = pal_cell_type(), ...)

#' Readable labels from internal identifiers.
#'
#' Gleason groups are ALWAYS rendered "3+4" and "4+3". The internal
#' gleason_3plus4 / 4plus3 spelling exists only because "+" is awkward in a
#' column name, and must never reach a reader.
pretty_label <- function(x) {
  x <- as.character(x)
  # Gleason first, before underscores are touched, so both forms are caught.
  x <- gsub("gleason_?3plus4", "Gleason 3+4", x, ignore.case = TRUE)
  x <- gsub("gleason_?4plus3", "Gleason 4+3", x, ignore.case = TRUE)
  x <- gsub("gleason_?4plus5", "Gleason 4+5", x, ignore.case = TRUE)
  x <- gsub("(?<![A-Za-z])3plus4(?![A-Za-z])", "3+4", x, perl = TRUE)
  x <- gsub("(?<![A-Za-z])4plus3(?![A-Za-z])", "4+3", x, perl = TRUE)
  x <- gsub("(?<![A-Za-z])4plus5(?![A-Za-z])", "4+5", x, perl = TRUE)

  map <- c(
    luminal_epithelial_KLK3 = "Luminal (KLK3)",
    luminal_epithelial_KLK4 = "Luminal (KLK4)",
    basal_epithelial = "Basal", club_epithelial = "Club",
    hillock_epithelial = "Hillock", fibroblast = "Fibroblast",
    endothelial = "Endothelial", myeloid = "Myeloid",
    t_cell = "T cell", b_cell = "B cell", nk_cell = "NK cell",
    mast_cell = "Mast cell", sperm = "Sperm"
  )
  hit <- x %in% names(map)
  x[hit] <- unname(map[x[hit]])

  # Anything left: underscores to spaces, sentence case on the first word.
  x[!hit] <- gsub("_", " ", x[!hit])
  x
}

# ---- Saving ----------------------------------------------------------------
# Clipping guard. A panel or figure whose ink reaches the canvas edge has had a
# label cut off, and that has shipped before: the composite hides it, because an
# over-wide legend simply overhangs into the neighboring cell, while the same
# object saved on its own runs off the page. Rather than re-inspect 60 panels by
# eye after every change, each save reads its own PNG back and any ink in the
# outermost pixel row or column is recorded; report_clipping() then fails the
# figure step with the whole list, so one pass names every offender.
.clipped <- new.env(parent = emptyenv())
.clipped$hits <- list()

.edge_ink <- function(file) {
  a <- png::readPNG(file)
  g <- if (length(dim(a)) == 3) {
    if (dim(a)[3] >= 3) 0.299 * a[, , 1] + 0.587 * a[, , 2] + 0.114 * a[, , 3] else a[, , 1]
  } else a
  ink <- g < 200 / 255
  c(left = sum(ink[, 1]), right = sum(ink[, ncol(ink)]),
    top = sum(ink[1, ]), bottom = sum(ink[nrow(ink), ]))
}

check_clipping <- function(file, name) {
  e <- .edge_ink(file)
  if (!any(e > 0)) return(invisible(FALSE))
  where <- paste0(names(e)[e > 0], " (", e[e > 0], " px)", collapse = ", ")
  .clipped$hits[[name]] <- where
  warning("clipped: ", name, " — ink on the ", where, call. = FALSE, immediate. = TRUE)
  invisible(TRUE)
}

#' Fail the figure step if anything was saved with a label cut off.
report_clipping <- function() {
  h <- .clipped$hits
  if (!length(h)) return(invisible(TRUE))
  stop("\n", length(h), " figure(s) have ink running off the canvas:\n",
       paste0("  - ", names(h), ": ", unlist(h), collapse = "\n"),
       "\nWiden the canvas, wrap the legend, or shorten the label.", call. = FALSE)
}

# Standalone panels are typeset one step smaller than the composites. The paper
# sets PT_BASE = 9 so that a panel reduced into a 180 mm figure still reads; a
# panel used on its own is not reduced, so the same 9/10 pt leaves the text
# outweighing the data and pushes long labels off the canvas. The sizes are
# SCALED rather than re-declared: several legends are element_markdown() so that
# gene names stay italic, and assigning element_text() over them would silently
# drop the markup. Composites never pass through here.
PANEL_TYPE_SCALE <- 7 / 9

scale_type <- function(th, f = PANEL_TYPE_SCALE) {
  for (nm in names(th)) {
    el <- th[[nm]]
    if (inherits(el, "element") && is.numeric(el$size) && length(el$size) == 1)
      th[[nm]]$size <- el$size * f
  }
  th
}

# In-panel labels are layer parameters (size = PT_ANNOT / .pt), not theme
# elements, so the theme pass above cannot see them; on the UMAPs the arrow
# labels are the only text there is. Only text-drawing geoms are touched —
# `size` on a point or line geom is the marker, not the type.
# ONLY the theme is retypeset, never the layers. In-panel text (geom_text,
# ggrepel, annotate) carries its size as a layer parameter, and a layer is a
# ggproto object with REFERENCE semantics: writing to p$layers[[i]] writes
# through to every plot holding that layer, so retypesetting a panel that way
# silently retypeset the twelve composites built from the same objects. Scaling
# the theme alone clears every clip in the set, so the layers are left alone and
# in-panel annotation keeps the size it was authored at.

#' Restore the RNG when the CALLING function returns.
#'
#' Called for its side effect, from the frame whose randomness is to be undone.
keep_rng <- function(env = parent.frame()) {
  if (!exists(".Random.seed", .GlobalEnv, inherits = FALSE)) return(invisible())
  seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  do.call(on.exit, list(quote(assign(".Random.seed", seed, envir = globalenv())),
                        add = TRUE), envir = env)
  assign("seed", seed, envir = env)
  invisible()
}

#' Build the standalone copy of a panel: apply its deltas, then retypeset.
#'
#' The deltas go on FIRST so that a size written in one is in the same PT_ units
#' as the rest of the script and is scaled with everything else; a delta applied
#' after the scaling would have to carry the factor itself, which is the sort of
#' detail that goes wrong quietly. A bare theme()/guides() is added as-is and
#' several are passed as a plain list() — the exact-class test matters, because
#' as.list() on a guides object takes it apart into pieces ggplot cannot add
#' back. Deltas reach every sub-plot of a patchwork through `&`, not `+`, which
#' would land on the last plot only.
apply_standalone <- function(p, standalone = NULL) {
  if (!is.null(standalone)) {
    deltas <- if (identical(class(standalone), "list")) standalone else list(standalone)
    for (delta in deltas) {
      # A function rather than a ggplot object, for the cases a delta cannot
      # express: composing a key beneath a track whose colours are set directly
      # and so have no legend to switch on.
      if (is.function(delta)) { p <- delta(p); next }
      p <- if (inherits(p, "patchwork")) p & delta else p + delta
    }
  }
  scale_panel_type(p)
}

#' Retypeset a panel one step smaller for its standalone export.
#'
#' A patchwork keeps only the LAST plot in the usual $theme/$layers slots and
#' hides its siblings in $patches$plots, so scaling the object alone shrinks one
#' sub-plot and leaves the rest at full size. patchwork then measures the
#' collected legend against one size and draws it at another, and the result
#' runs off the canvas. Recursing is what keeps a multi-plot panel consistent.
scale_panel_type <- function(p, f = PANEL_TYPE_SCALE) {
  if (inherits(p, "patchwork") && length(p$patches$plots))
    p$patches$plots <- lapply(p$patches$plots, scale_panel_type, f = f)
  if (!is.null(p$theme)) p$theme <- scale_type(p$theme, f)
  p
}

#' Save one panel at its FINAL printed size, as PNG (600 dpi) and SVG.
#'
#' Because the panel is authored at the size it will be printed, placing it at
#' 100% means no rescaling and therefore no font shrinkage.
#'
#' `standalone` is a ggplot delta (a theme, guides(), labs()...) applied ONLY to
#' this lone export, never to the copy that goes into the composite. A panel
#' authored to sit in a 180 mm figure often carries a legend laid out for that
#' width; on its own it has no neighbor to overhang into, so it needs its own
#' layout. Keeping the delta here means the composite is left exactly as it was.
#'
#' Drawing a panel must leave NOTHING behind for the figures drawn after it.
#' ggrepel decides its label positions at draw time and draws on the global RNG
#' to do it, so rendering the standalone copy — same data, different text
#' metrics, therefore a different number of draws — moved the repelled labels in
#' the composite that followed. The seed is saved and restored around the two
#' writes, which keeps a panel's export invisible to every later figure.
#' Drawing that silently drops points is an error, not a warning.
#'
#' A manual scale keyed by a label, or an offset looked up by label text, returns
#' NA the moment that label is renamed in one place and not the other. ggplot2
#' then removes those rows with a warning and draws a panel that looks finished
#' while its key still advertises the missing marks. That happened once to the
#' three model estimates of the candidate-regions panel and was caught by eye, so
#' it fails the build here instead. A panel that means to leave data off the page
#' should say so with a coord_cartesian() limit, which does not warn.
#' A manual scale that does not cover its data is an error too.
#'
#' ggsave_checked() catches the aesthetics whose absence removes the mark -
#' position and shape. Fill and colour are quieter: an unmatched level is not
#' dropped and is not NA, it is painted with the scale's na.value, so a renamed
#' label becomes a grey point that looks like a category of its own and the key
#' still lists the name nothing matched. The scale's own limits cannot reveal
#' it, because scale_*_manual() takes its limits from the values it was given,
#' so the data's levels are what this compares them against.
check_manual_scales <- function(p, name) {
  if (!inherits(p, "ggplot")) return(invisible())
  b <- try(ggplot2::ggplot_build(p), silent = TRUE)
  if (inherits(b, "try-error")) return(invisible())
  pl <- b$plot
  for (sc in pl$scales$scales) {
    if (!isTRUE(sc$is_discrete()) || is.null(sc$na.value)) next
    # Only scales that carry a limits constraint can silently drop a level: a
    # named scale_*_manual() stores one as a function that intersects the data
    # with names(values). A position scale is skipped either way - it drops the
    # row rather than recolouring it, which ggsave_checked() already catches,
    # and an untrained one reports c(0, 1) as its limits.
    if (inherits(sc, "ScaleDiscretePosition")) next
    if (is.null(sc$limits) || inherits(sc$limits, "waiver")) next
    covered <- as.character(stats::na.omit(sc$get_limits()))
    if (!length(covered)) next
    for (ly in pl$layers) {
      mapped <- c(as.list(pl$mapping), as.list(ly$mapping))[sc$aesthetics]
      mapped <- mapped[!vapply(mapped, is.null, logical(1))]
      if (!length(mapped)) next
      dat <- if (inherits(ly$data, "waiver")) pl$data else ly$data
      if (!is.data.frame(dat)) next
      for (q in mapped) {
        v <- try(rlang::eval_tidy(q, dat), silent = TRUE)
        if (inherits(v, "try-error") || is.null(v)) next
        # An expression that yields anything other than a plain column - a list
        # column, a matrix, a stat's own computed value - has no discrete levels
        # to compare against.
        if (!is.factor(v) && !is.atomic(v)) next
        lev <- setdiff(as.character(stats::na.omit(unique(v))), covered)
        if (length(lev))
          stop(name, ": the ", paste(sc$aesthetics, collapse = "/"),
               " scale has no value for ", paste(sprintf("'%s'", lev), collapse = ", "),
               " - that mark takes the scale's na.value and the key still lists",
               " the name nothing matched", call. = FALSE)
      }
    }
  }
  invisible()
}

ggsave_checked <- function(...) {
  withCallingHandlers(
    ggplot2::ggsave(...),
    warning = function(w) {
      if (grepl("Removed \\d+ row|missing values|non-finite", conditionMessage(w), perl = TRUE))
        stop("points were dropped while drawing: ", conditionMessage(w), call. = FALSE)
    })
}


#' Make a saved SVG editable by hand.
#'
#' svglite writes one <text> per word, each with a textLength that pins its
#' width, so a figure opened in Inkscape has every word as a separate object and
#' an edited string is squeezed back to the width of the old one. gridtext, which
#' draws every ggtext rich-text label, renders the whole label several times over,
#' leaving identical copies stacked exactly on each other. R/tools/svg_join_text.py
#' joins the words of a label into one text object, keeps a <tspan> only where the
#' style changes, drops the fixed widths, and removes the stacked copies.
#'
#' Called from save_panel() and save_composite() straight after the SVG is
#' written, so no figure can be saved unjoined. It touches only the SVG; the PNG
#' is the authoritative render and is left alone. Removing textLength means the
#' SVG's spacing is set by the viewer's font metrics rather than pinned to R's,
#' which is what lets edited text reflow.
join_svg_text <- function(path) {
  tool <- proj_path("R", "tools", "svg_join_text.py")
  if (!file.exists(tool))
    stop("svg_join_text.py is missing; every figure SVG must be joined", call. = FALSE)
  out <- suppressWarnings(
    system2("python3", c(shQuote(tool), shQuote(path)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status")
  if (!is.null(st) && st != 0)
    stop("svg_join_text.py failed on ", basename(path), ": ",
         paste(out, collapse = " "), call. = FALSE)
  invisible(path)
}

# max_width_mm raises the width limit for one named panel, exactly as the
# argument of the same name does in save_composite(): a panel belonging to a
# figure that is printed on a turned page is drawn at that figure's width, not
# at the double-column limit of an upright one.
# max_height_mm raises the page limit for one named panel, exactly as the
# argument of the same name does in save_composite(). Note what it buys: 170 mm
# is a full page, so a taller panel is scaled DOWN to fit and its text lands
# smaller than it was drawn. Height past FIG_H_MAX is worth taking only when the
# extra space goes to the drawing rather than to type, and a panel that needs it
# says why where it is saved.
save_panel <- function(p, name, width_mm = FIG_W_SINGLE, height_mm = 60,
                       dir = NULL, dpi = 600, standalone = NULL,
                       max_width_mm = FIG_W_DOUBLE, max_height_mm = FIG_H_MAX) {
  if (is.null(dir)) dir <- path_figures("panels")
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  stopifnot(height_mm <= max_height_mm, width_mm <= max_width_mm)
  keep_rng()
  check_manual_scales(p, name)
  q <- apply_standalone(p, standalone)
  w <- width_mm * MM_TO_IN; h <- height_mm * MM_TO_IN
  ggsave_checked(file.path(dir, paste0(name, ".png")), q, width = w, height = h,
         dpi = dpi, bg = "white", device = ragg::agg_png, units = "in")
  ggsave_checked(file.path(dir, paste0(name, ".svg")), q, width = w, height = h,
         device = svglite::svglite, bg = "white", units = "in")
  join_svg_text(file.path(dir, paste0(name, ".svg")))
  check_clipping(file.path(dir, paste0(name, ".png")), name)
  record_figure(file.path(dir, paste0(name, c(".png", ".svg"))))
  message("    panel: ", name, "  (", width_mm, " x ", height_mm, " mm)")
  invisible(p)
}

#' Save an assembled composite figure, same two formats and rules.
# max_height_mm raises the page limit for one named figure only; a figure
# that needs it says why where it is saved.
save_composite <- function(p, name, width_mm = FIG_W_DOUBLE, height_mm = 150,
                           dir = NULL, dpi = 600, max_height_mm = FIG_H_MAX,
                           max_width_mm = FIG_W_DOUBLE) {
  if (is.null(dir)) dir <- path_figures("manuscript")
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # max_width_mm, like max_height_mm, raises the limit for one named figure.
  # Note what it buys: 180 mm is a full double column, so a wider figure is
  # scaled DOWN to the page and its text lands smaller than it was drawn. Width
  # past 180 mm is worth taking only when the extra space goes to the drawing
  # rather than to type.
  stopifnot(height_mm <= max_height_mm, width_mm <= max_width_mm)
  w <- width_mm * MM_TO_IN; h <- height_mm * MM_TO_IN
  ggsave_checked(file.path(dir, paste0(name, ".png")), p, width = w, height = h,
         dpi = dpi, bg = "white", device = ragg::agg_png, units = "in")
  ggsave_checked(file.path(dir, paste0(name, ".svg")), p, width = w, height = h,
         device = svglite::svglite, bg = "white", units = "in")
  join_svg_text(file.path(dir, paste0(name, ".svg")))
  check_clipping(file.path(dir, paste0(name, ".png")), name)
  record_figure(file.path(dir, paste0(name, c(".png", ".svg"))))
  message("  FIGURE: ", name, "  (", width_mm, " x ", height_mm, " mm)")
  invisible(p)
}

#' Panel tags: 8 pt bold lowercase, per specification.
#' `tags` replaces the automatic a, b, c... when a wrapped row carries its own
#' tags (its entry is then ""), e.g. list(c("", "c", "d", "e")).
tag_panels <- function(p, tags = "a") {
  p + patchwork::plot_annotation(tag_levels = tags) &
    theme(plot.tag = element_text(size = PT_PANEL_TAG, face = "bold",
                                  family = PUB_FONT, colour = INK, hjust = 0, vjust = 1))
}

#' Fail loudly if any cell type present in the data lacks a fixed colour.
#'
#' A cell type must keep one colour across every figure. That rule breaks
#' silently when a label is renamed in metadata/cell_type_dictionary.csv without
#' updating the palette: ggplot renders the unmatched level grey rather than
#' erroring. It happened once with luminal_epithelial_KLK3, greying out 66% of
#' the atlas, so the check runs before any cell-type-coloured figure.
check_cell_type_palette <- function(cell_types) {
  pal <- names(pal_cell_type())
  missing <- setdiff(unique(stats::na.omit(as.character(cell_types))), pal)
  if (length(missing)) {
    stop("No colour defined for cell type(s): ", paste(missing, collapse = ", "),
         "\n  Add them to pal_cell_type() in R/functions/theme_publication.R, ",
         "using the exact labels in metadata/cell_type_dictionary.csv.", call. = FALSE)
  }
  invisible(TRUE)
}

#' A panel that states a null result in words.
#'
#' "Nothing survived" is a finding, not a failure. When a step has no rows to
#' draw - no peak robust to leave-one-out, say - the figure still has to exist,
#' and it has to say so plainly rather than show an empty axis.
empty_panel <- function(message) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = message, size = PT_BASE / .pt,
             family = PUB_FONT, colour = INK, lineheight = 1.1) +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", colour = NA))
}

# ---- Diagnostic QC plots -----------------------------------------------------
# Written by the QC steps beside their tables. Same theme as the manuscript.

#' Per-sample QC violin, always showing the number of nuclei per sample.
# `title` is accepted so a call can say what the panel is, but the theme never
# draws it (no titles, by design); the file name identifies the plot.
qc_violin <- function(df, metric, log10 = FALSE, ylab = metric, threshold = NULL,
                      title = NULL) {
  # Label position is on the data scale, not -Inf, so n still renders on log10.
  y_lab <- min(df[[metric]][df[[metric]] > 0], na.rm = TRUE)
  n_lab <- df |>
    dplyr::count(sample_id) |>
    dplyr::mutate(lab = format(n, big.mark = ","), y = y_lab)
  p <- ggplot(df, aes(x = sample_id, y = .data[[metric]])) +
    geom_violin(scale = "width", linewidth = 0.2, fill = "grey85", colour = "grey40") +
    geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.2, fill = "white") +
    geom_text(data = n_lab, aes(x = sample_id, y = y, label = lab),
              inherit.aes = FALSE, vjust = 1.4, size = PT_ANNOT / .pt, colour = INK) +
    labs(x = NULL, y = ylab, title = title) +
    theme_publication() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (log10) p <- p + scale_y_log10()
  if (!is.null(threshold)) {
    p <- p + geom_hline(yintercept = threshold, linetype = "dashed",
                        linewidth = 0.3, colour = OKABE_ITO[["vermillion"]])
  }
  p
}

#' Joint RNA-ATAC scatter used to spot modality discordance.
qc_scatter <- function(df, x, y, xlab = x, ylab = y, title = NULL) {
  ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(size = 0.4, alpha = 0.25, stroke = 0, colour = "grey25") +
    scale_x_log10() + scale_y_log10() +
    facet_wrap(~ sample_id, ncol = 4) +
    labs(x = xlab, y = ylab, title = title) +
    theme_publication()
}

# ---- shared figure helpers --------------------------------------------------
# Moved here from R/35_build_figures.R on 2026-10-26 so that every script
# drawing a UMAP or a cell-type label uses ONE definition. The note on
# umap_corner records that it was written twice before and the two copies
# drifted; a third copy in R/tools was the occasion for moving it.
CT <- pal_cell_type()
short_ct <- function(x) sub(" [(]KLK3[)]", "", pretty_label(x))
pretty_md <- function(x) sub("[(]KLK3[)]", "(*KLK3*)", pretty_label(x))

#' UMAP 2, because the embedding has no meaningful scale and stretching it
#' misrepresents distances - and short arrows meeting at the lower-left corner in
#' place of axis lines, because there are no units to mark. Each label is
#' anchored AT the corner and runs outward along its own axis, so the two cannot
#' cross at any panel size.
#'
#' Written once. It was written twice before, in the atlas map and in the
#' compartment maps, which is how they came to differ.
umap_corner <- function(x, y, inset = 0.12, len = 0.12, pad = 0.04, size = PT_ANNOT) {
  half <- 0.51 * max(diff(range(x)), diff(range(y)))
  lx <- mean(range(x)) + c(-half, half); ly <- mean(range(y)) + c(-half, half)
  sp <- 2 * half; alen <- len * sp
  a0 <- c(lx[1] + inset * sp, ly[1] + inset * sp)
  axes <- data.frame(x = a0[1], y = a0[2], xend = a0[1] + c(alen, 0),
                     yend = a0[2] + c(0, alen))
  list(
    geom_segment(data = axes, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
                 colour = INK, linewidth = 0.4, lineend = "butt", linejoin = "mitre",
                 arrow = grid::arrow(length = unit(1.4, "mm"), type = "closed")),
    annotate("text", x = a0[1], y = a0[2] - pad * sp, label = "UMAP 1",
             size = size / .pt, family = PUB_FONT, colour = INK, hjust = 0, vjust = 1),
    annotate("text", x = a0[1] - pad * sp, y = a0[2], label = "UMAP 2",
             size = size / .pt, family = PUB_FONT, colour = INK,
             angle = 90, hjust = 0, vjust = 0),
    coord_equal(xlim = lx, ylim = ly, expand = FALSE, clip = "off"),
    labs(x = NULL, y = NULL),
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.line = element_blank())
  )
}
