#!/usr/bin/env Rscript
# =============================================================================
# spatial_map_core.R - the one copy of the spatial-map drawing code
#
# Purpose:          Draw a Visium section as H&E, pathology annotation and gene
#                   expression, in microns, with a scale bar. Nothing here runs
#                   on load and nothing reads commandArgs: callers pass what
#                   they need and get values back.
# Used by:          R/tools/build_spatial_cohorts.R   (the figure)
#                   internal/kiviaho/build_kiviaho_spatial_map.R (cohort browser)
#                   internal/kiviaho/build_kiviaho_figure.R      (draft figure)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-11-11
#
# WHY THIS FILE EXISTS. Several things draw the same map, and the figure a
# reader sees has to be the same drawing as the sheet we check it against.
# Copied code would create a class of bug rather than a bug: the colour of a
# class, the spot size, the scale-bar length or the colour limits could drift
# between them silently, because every copy would still render. There is one
# copy, and every caller sources it.
# =============================================================================
#
# Nothing here runs on load and nothing here reads commandArgs. Callers pass
# what they need and get values back.
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(ggtext); library(scales); library(png)
})

PUB_FONT <- "Helvetica"; INK <- "#1A1A1A"
PT_BASE <- 10; PT_AXIS_TITLE <- PT_BASE + 1; PT_LEGEND <- PT_BASE
PT_SCALE_BAR <- PT_BASE - 2.5
PT_TAG <- PT_BASE + 2

# The type sizes above are set for a 53.2 mm tile, which is what you get with
# three image columns across 183 mm. A figure that puts more tiles across the
# page needs smaller type or the labels swamp the pictures, and the ONE
# supported way to ask for that is this function: it rescales every PT_ value
# together, so the relationships between strip, title, key and scale bar are
# preserved instead of being re-guessed per figure.
#
# The floor is 5.5 pt, which is about as small as Helvetica stays legible at
# 600 dpi in print. Asking for less is a sign the figure wants fewer tiles, not
# smaller type, so it stops rather than quietly setting 4 pt.
kiv_set_type <- function(scale) {
  stopifnot(is.numeric(scale), length(scale) == 1, scale > 0)
  v <- c(PT_BASE = 10, PT_AXIS_TITLE = 11, PT_LEGEND = 10,
         PT_SCALE_BAR = 7.5, PT_TAG = 12) * scale
  if (min(v) < 5.5)
    stop(sprintf("type scale %.2f puts the smallest label at %.1f pt; 5.5 pt is the floor",
                 scale, min(v)), call. = FALSE)
  for (nm in names(v)) assign(nm, unname(v[nm]), envir = parent.env(environment()))
  cat(sprintf("type scaled x%.2f: base %.1f, title %.1f, legend %.1f, bar %.1f, tag %.1f pt\n",
              scale, v[["PT_BASE"]], v[["PT_AXIS_TITLE"]], v[["PT_LEGEND"]],
              v[["PT_SCALE_BAR"]], v[["PT_TAG"]]))
  invisible(v)
}

# Padding drawn INSIDE each tile's slot, in millimetres, on all four sides. The
# gap a reader sees between two tiles is twice this and nothing else, so long as
# the slot is square: that is what makes the spacing even. Callers that change
# the slot's aspect get uneven gaps no padding can fix.
TILE_PAD_MM <- 0.35
OKABE_ITO <- c(orange = "#E69F00", sky_blue = "#56B4E9", bluish_green = "#009E73",
               yellow = "#F0E442", blue = "#0072B2", vermillion = "#D55E00",
               purple = "#CC79A7", black = "#000000")
# Same ramp and same measure as the Erickson panel, so the two are comparable.
ADIRF_RAMP <- c("grey96", "#C9E8DD", "#009E73", "#00503A")

# Benign is the neutral ground and always grey; grade darkens away from it.
#
# Severity order, not alphabetical: the key must read low to high, and the order
# here is what fixes the colour of each class. Round 2 reports in ERICKSON's
# vocabulary (GG1..GG5, Vessel, Chronic inflammation, Transition_State,
# Exclude); round 1's pattern names are kept after them so the earlier
# annotations still draw with the same colours they had.
#
# This list is not cosmetic. The assignment is
#   ord <- c(intersect(CANON, present), setdiff(present, CANON))
# so a class NOT named here falls into the setdiff, whose order is whatever
# order the class happens to appear in the data. Two panels of the same cohort
# would then give the same class two different colours. Every class that can be
# drawn must therefore be listed.
CANON <- c("Benign", "Stroma", "Vessel", "Chronic inflammation",
           "Transition_State", "Exclude",
           "GG1", "GG2", "GG3", "GG4", "GG4 Cribriform", "GG5",
           # round 1
           "Atrophy", "PIN", "Inflammation", "Not assessable",
           "Pattern 3", "Pattern 4", "Pattern 5", "Cribriform present")
NEUTRAL <- c(Benign = "#BDBDBD", Stroma = "#D9D9D9", Vessel = "#E3E3E3",
             "Chronic inflammation" = "#ABABAB", Transition_State = "#CFCFCF",
             Exclude = "#EFEFEF",
             # round 1
             Atrophy = "#CFCFCF", PIN = "#E3E3E3", Inflammation = "#ABABAB",
             "Not assessable" = "#EFEFEF")
TUMOUR_RAMP <- unname(OKABE_ITO[c("sky_blue", "yellow", "orange", "vermillion",
                                  "black", "purple", "blue", "bluish_green")])

# Which classes are tumour epithelium, for every contrast in this project.
# GG2 and GG3 are mixtures of patterns and so carry no single pattern, but they
# are unambiguously TUMOUR, which is the contrast this figure makes.
KIV_TUMOUR <- c("GG1", "GG2", "GG3", "GG4", "GG4 Cribriform", "GG5",
                "Pattern 3", "Pattern 4", "Pattern 5")

# SPOT matches the Erickson panel, R/tools/build_spatial_map.R, which also uses
# 1.05 for its with-H&E build. That is the same PHYSICAL size on the page in
# both: ggplot point size is in mm and is unaffected by the only difference in
# how the two are saved - Erickson goes through save_panel(), whose
# scale_panel_type() rescales theme TEXT and never a geom size.
#
# Magnification is not quite identical and cannot be, because each tile is sized
# to its own section. Erickson shows 5373-5377 um across a 52.3 mm tile
# (102.7 um/mm); this shows 5500-5900 um across a 53.2 mm tile (103-111 um/mm),
# so against tissue these dots run up to 8% larger. Matching the drawn dot is
# the right choice for two figures read side by side; matching against tissue
# would need a different point size per section.
SPOT <- 1.05
STRIP_W <- 0.44

# Numeric order: sort() puts TRNA_12 before TRNA_6.
kiv_numord <- function(v) v[order(as.integer(sub("^[A-Za-z]+_", "", v)))]

kiv_classes <- function(ann) {
  present <- unique(ann$class)
  ord <- c(intersect(CANON, present), setdiff(present, CANON))
  tum <- setdiff(ord, names(NEUTRAL))
  gcol <- c(NEUTRAL[intersect(names(NEUTRAL), ord)],
            stats::setNames(TUMOUR_RAMP[seq_along(tum)], tum))
  if (anyNA(gcol)) stop("more tumour classes than colours; extend TUMOUR_RAMP")
  list(ord = ord, gcol = gcol)
}

# spots_dir holds <section>_spots.csv. The staged copy under
# data/validation/kiviaho2024_GSE278936/spots and the handover bundle's
# ANALYSIS_ONLY/spots are the same files; the caller says which.
kiv_read_one <- function(spots_dir, sec, ann, ord) {
  sp <- utils::read.csv(file.path(spots_dir, paste0(sec, "_spots.csv")),
                        stringsAsFactors = FALSE)
  sp <- sp[sp$in_tissue == 1 & sp$total_umi >= 500, ]
  a <- ann[ann$section == sec, c("barcode", "class")]
  d <- merge(sp, a, by = "barcode", all.x = TRUE)
  d$section <- sec
  d$adirf <- log2(d$adirf_per10k + 1)        # the Erickson measure, not raw cp10k
  # Plot in MICRONS, not image pixels. The sections were scanned at different
  # scale factors (3.4 to 7.5 um/px), so pixel coordinates would draw the same
  # tissue at different magnifications and give every row a different tile
  # size. A Visium spot is 55 um, which is what fixes the conversion.
  umpx <- 55 / d$spot_diameter_hires_px[1]
  d$umpx <- umpx
  d$x <- d$x_hires_px * umpx
  d$y <- -d$y_hires_px * umpx
  d$class <- factor(d$class, levels = ord)
  d
}

# Every tile the same size, with the tissue filling it. Each section gets its
# OWN square window, sized to its own spot extent: coord_fixed with no limits
# sizes a panel from its data range and no two rows match, while one shared
# window leaves the smaller sections sitting in empty tiles.
#
# The consequence is that magnification differs between rows, by up to about
# 2.7x across these 21 sections. That is why every tile carries a scale bar;
# without one the figure would silently imply a common scale.
kiv_windows <- function(D) {
  ext <- do.call(rbind, lapply(split(D, D$section), function(d) {
    half <- max(diff(range(d$x)), diff(range(d$y))) / 2 * 1.04
    data.frame(section = d$section[1],
               cx = (max(d$x) + min(d$x)) / 2, cy = (max(d$y) + min(d$y)) / 2,
               half = half)
  }))
  stats::setNames(split(ext, ext$section), ext$section)
}

# THE H&E UNDERLAY, AND WHY IT IS RESOLVED UP FRONT RATHER THAN PER TILE
#
# The blinded code used to be read from the spot tables. It is not there any
# more: that column was a stale copy of an earlier 21-slide blinding, wrong on
# 20 of 21 rows, and was deleted on 2026-11-10 (see the header of
# blinding_key.csv, which says not to reintroduce it). blinding_key.csv is the
# one authoritative map and is read here.
#
# What made that deletion dangerous was not the missing column. `D$blinded_code`
# on a frame without it is NULL, so the old code looked for "_HE.png", did not
# find it, and returned NULL; the raster layer then returned NULL, and NULL is a
# legal ggplot layer. Every tile drew without its tissue and nothing said so.
# The figure was wrong and silent, which is worse than broken.
#
# So the lookup is not a function that may fail at draw time. Every section's
# image is resolved and loaded here, and anything unresolved is an error naming
# the sections. A tile without its tissue can no longer be produced.
# images_dir holds one PNG per section. Two naming schemes exist and both are
# supported through `code`: the staged copy names the files for the sections
# (TRNA_14_HE.png), the handover bundle names them for the blinded codes the
# pathologist saw (S06_HE.png). Pass the mapping for the second.
kiv_he <- function(images_dir, secs, code = stats::setNames(secs, secs)) {
  bad <- character()
  he <- stats::setNames(lapply(secs, function(sec) {
    cc <- code[[sec]]
    if (is.null(cc) || is.na(cc) || !nzchar(cc)) {
      bad <<- c(bad, paste0(sec, ": no image name")); return(NULL)
    }
    f <- file.path(images_dir, paste0(cc, "_HE.png"))
    if (!file.exists(f)) {
      bad <<- c(bad, paste0(sec, " (", cc, "): ", basename(f), " not found")); return(NULL)
    }
    png::readPNG(f)
  }), secs)
  if (length(bad))
    stop("no H&E underlay for ", length(bad), " section(s):\n  ",
         paste(bad, collapse = "\n  "),
         "\nThese used to be drawn as empty tiles without comment.", call. = FALSE)
  attr(he, "code") <- code[secs]
  he
}

kiv_base_map <- function(d, win) {
  e <- win[[d$section[1]]]
  ggplot(d, aes(x, y)) +
    coord_fixed(xlim = c(e$cx - e$half, e$cx + e$half),
                ylim = c(e$cy - e$half, e$cy + e$half), expand = FALSE) +
    theme_void(base_family = PUB_FONT) +
    theme(plot.margin = margin(TILE_PAD_MM, TILE_PAD_MM, TILE_PAD_MM, TILE_PAD_MM,
                               unit = "mm"))
}

# A 1 mm bar in the lower left of each tile. Microns are the plotting unit, so
# the bar is 1000 units wide whatever the section's own magnification.
kiv_scalebar <- function(d, win) {
  e <- win[[d$section[1]]]
  x0 <- e$cx - e$half + 0.06 * 2 * e$half
  y0 <- e$cy - e$half + 0.07 * 2 * e$half
  list(annotate("segment", x = x0, xend = x0 + 1000, y = y0, yend = y0,
                colour = INK, linewidth = 0.45),
       annotate("text", x = x0 + 500, y = y0 + 0.035 * 2 * e$half, label = "1 mm",
                size = PT_SCALE_BAR / .pt, colour = INK, family = PUB_FONT, vjust = 0))
}

kiv_tissue <- function(he, sec, d) {
  # he[[sec]] cannot be NULL: every underlay was resolved and loaded in kiv_he,
  # and anything missing stopped the run there. No guard here, because a guard
  # would re-create the silent empty tile it is meant to protect against.
  img <- he[[sec]]
  u <- d$umpx[1]
  annotation_raster(img, xmin = 0, xmax = dim(img)[2] * u,
                    ymin = -dim(img)[1] * u, ymax = 0)
}

kiv_coltitle <- function(s) ggplot() + theme_void(base_family = PUB_FONT) +
  labs(title = s) +
  theme(plot.title = ggtext::element_markdown(size = PT_AXIS_TITLE, colour = INK,
                                              hjust = 0.5, family = PUB_FONT))

kiv_strip <- function(sec, sub = "") {
  lab <- paste0("**", sec, "**")
  # An optional second line, for example the grade annotated in that section.
  # Richtext with clip = "off", so a label taller or wider than the strip is
  # drawn in full rather than sheared; break it with <br> yourself, because the
  # strip is narrow and nothing here wraps for you.
  if (nzchar(sub)) lab <- paste0(lab, "<br>", sub)
  ggplot() + theme_void(base_family = PUB_FONT) +
    ggtext::geom_richtext(aes(0, 0, label = lab), size = PT_BASE / .pt,
                          family = PUB_FONT, text.colour = INK, lineheight = 1.15,
                          fill = NA, label.colour = NA) +
    coord_cartesian(clip = "off")
}

# One row of the map: strip | H&E | annotation | expression.
#
# The annotation column used to be a second copy of the H&E with nothing drawn
# on it. That was correct for the WORKSHEET, which is a blank sheet for the
# pathologist to mark by hand, and wrong for the figure, where the column is
# titled "Pathologist annotation" and so promises the classes it never drew. A
# panel whose title describes content the code does not produce is the worst
# kind of wrong: it looks finished. The worksheet keeps the blank column.
kiv_row <- function(sec, D, win, he, gcol, lim, worksheet = FALSE) {
  d <- D[D$section == sec, ]
  h <- kiv_base_map(d, win) + kiv_tissue(he, sec, d) + geom_blank() + kiv_scalebar(d, win)
  a <- kiv_base_map(d, win) + kiv_tissue(he, sec, d) +
    geom_point(data = d[!is.na(d$class), ], aes(colour = class),
               size = SPOT, stroke = 0, alpha = 0.85) +
    scale_colour_manual(values = gcol, drop = FALSE, guide = "none")
  b <- kiv_base_map(d, win) + kiv_tissue(he, sec, d) +
    geom_point(aes(colour = adirf), size = SPOT, stroke = 0, alpha = 0.88) +
    scale_colour_gradientn(colours = ADIRF_RAMP, limits = lim, oob = scales::squish,
                           guide = "none")
  blank <- kiv_base_map(d, win) + kiv_tissue(he, sec, d) + geom_blank()
  if (worksheet) kiv_strip(sec) + h + blank + plot_layout(widths = c(STRIP_W, 1, 1))
  else kiv_strip(sec) + h + a + b + plot_layout(widths = c(STRIP_W, 1, 1, 1))
}

# The expression colourbar.
kiv_key_exp <- function(lim) {
  ggplot(data.frame(x = 1, v = lim), aes(x, 1, colour = v)) +
    geom_point(alpha = 0) +
    scale_colour_gradientn(colours = ADIRF_RAMP, limits = lim, oob = scales::squish,
                           name = "log2(counts per 10,000 + 1)") +
    theme_void(base_family = PUB_FONT) +
    theme(legend.position = "bottom", legend.justification = "right",
          legend.title = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
          legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
          legend.key.height = unit(2.4, "mm"), legend.key.width = unit(9, "mm")) +
    guides(colour = guide_colourbar(title.position = "top", ticks = FALSE))
}

# The class key. The annotation column had none: its colours were printed to the
# console instead, which is not a legend. gcol is already in CANON order, i.e.
# neutral classes then grade ascending, so the key reads low to high.
#
# geom_point(alpha = 0) with override.aes(alpha = 1) is the same trick used for
# the strip: it builds a legend without drawing a stray point into the panel.
kiv_key_class <- function(gcol) {
  ggplot(data.frame(x = 1, g = factor(names(gcol), levels = names(gcol))),
         aes(x, 1, colour = g)) +
    geom_point(alpha = 0) +
    scale_colour_manual(values = gcol, name = NULL, drop = FALSE) +
    theme_void(base_family = PUB_FONT) +
    theme(legend.position = "bottom", legend.justification = "left",
          legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
          legend.key.size = unit(3.2, "mm"), legend.spacing.x = unit(0.5, "mm")) +
    guides(colour = guide_legend(nrow = 1,
                                 override.aes = list(alpha = 1, size = 2.8)))
}

# THE KEY BAND, AND WHY ITS WIDTHS ARE NOT THE BODY'S WIDTHS
#
# The band used to reuse the body's four slots, c(STRIP_W, 2, 1): an empty slot
# under the strip, the class key under the two image columns, the colourbar
# under the third. That gives the colourbar 53 mm, and its TITLE,
# "log2(counts per 10,000 + 1)", is wider than that. A right-justified legend
# whose title overruns its slot overhangs to the LEFT, so the colourbar was
# drawn on top of the last word of the class key and "GG4 Cribriform" came out
# as "GG4 Cribrifo". Nothing warned: patchwork does not clip a guide to its
# slot, it just overlaps the neighbour.
#
# So the band is two slots of its own, sized to what each legend needs rather
# than to the columns above it. The class key starts at the left edge of the
# figure (under the strip column, which is empty here) and the colourbar ends at
# the right edge, which is the arrangement the Erickson panel uses.
kiv_keys <- function(gcol, lim)
  kiv_key_class(gcol) + kiv_key_exp(lim) +
    plot_layout(widths = c(STRIP_W + 1.6, 1.4))

# MEASURING THE TILES OF A FIGURE THAT HAS ALREADY BEEN WRITTEN
#
# The layout engine decides the final sizes, not the script that asks for them,
# and it does not report what it decided. Two things in particular cannot be
# predicted from the numbers passed in:
#
#   * `heights` sizes each row's PANEL. Titles and legends are added OUTSIDE
#     the panel, so a row holding a title is as tall as its panel plus that
#     title, and the panel of a title row is empty space.
#   * A strip column comes out wider than the millimetres it is given, so the
#     real column pitch is not the width divided by the number of columns.
#
# Both are silent: the figure renders, and it is only wrong when measured. This
# finds the tiles as runs of non-white pixels and returns their sizes and the
# gaps between them, in millimetres of the page, so a caller can correct the
# height it asked for and then CHECK that the correction worked.
#
# band_* are fractions of the image: the horizontal band to look across for
# columns, and the vertical band to look down for rows (a strip column is the
# usual place to look down, because it has a tile beside it on every row).
kiv_measure_tiles <- function(file, width_mm, region = c(0, 1),
                              band_rows = c(0.45, 0.60),
                              band_cols = c(0.10, 0.20)) {
  img <- png::readPNG(file)
  h_all <- dim(img)[1]
  # `region` crops to the part of the figure that holds the tiles, as fractions
  # of its height. A composite has other panels below, and their marks would
  # otherwise be counted as tile rows.
  keep <- seq(max(1, round(region[1] * h_all) + 1), min(h_all, round(region[2] * h_all)))
  img <- img[keep, , , drop = FALSE]
  w_px <- dim(img)[2]; h_px <- dim(img)[1]; mm <- w_px / width_mm
  white <- apply(img[, , 1:3, drop = FALSE], c(1, 2), function(p) all(p > 0.992))
  runs <- function(v) {
    r <- rle(v); e <- cumsum(r$lengths); st <- e - r$lengths + 1
    data.frame(start = st[r$values], len = r$lengths[r$values])
  }
  # band_rows: the horizontal band to look ACROSS for columns, within the
  # region. band_cols: the vertical band to look DOWN for rows, as fractions of
  # the width - put it over a tile column, not over the strip, which holds text
  # and no tiles.
  rr <- seq(max(1, round(band_rows[1] * h_px)), min(h_px, round(band_rows[2] * h_px)))
  cc <- seq(max(1, round(band_cols[1] * w_px)), min(w_px, round(band_cols[2] * w_px)))
  cols <- runs(colMeans(!white[rr, , drop = FALSE]) > 0.5)
  rows <- runs(rowMeans(!white[, cc, drop = FALSE]) > 0.5)
  gap <- function(r) if (nrow(r) < 2) numeric(0) else
    (r$start[-1] - (r$start[-nrow(r)] + r$len[-nrow(r)])) / mm
  hg <- gap(cols)
  # The widest horizontal gap is the seam between two blocks, which is a strip
  # column and not a tile gap, so it is dropped when there is more than one.
  list(w = cols$len / mm, h = rows$len / mm,
       hg = if (length(hg) > 1) sort(hg)[seq_len(length(hg) - 1)] else hg,
       vg = gap(rows))
}

#' The pitch of the tile grid, or a clear error. A measurement that found fewer
#' than two tiles in a direction returns no gaps, and the median of nothing is
#' NA, which then propagates silently into a height and only fails three calls
#' later inside save_composite.
kiv_tile_pitch <- function(m) {
  if (length(m$w) < 2 || length(m$h) < 2 || !length(m$hg) || !length(m$vg))
    stop("the tile grid was not found: ", length(m$w), " tiles across and ",
         length(m$h), " down. Check the measurement bands against the figure.",
         call. = FALSE)
  c(col = stats::median(m$w) + stats::median(m$hg),
    row = stats::median(m$h) + stats::median(m$vg))
}

# Fail if the tiles are not square, not all the same size, or not evenly spaced.
# Every earlier version of the combined figure looked finished and was wrong:
# tiles 20.1 mm then 17.6 mm square inside 25.8 mm columns, with vertical gaps
# of 0.9 mm against horizontal gaps of 6 to 7.5 mm.
kiv_check_tiles <- function(m, n_cols, n_rows, tol = 0.3) {
  bad <- character()
  if (length(m$w) != n_cols)
    bad <- c(bad, sprintf("found %d tiles across, not %d", length(m$w), n_cols))
  if (length(m$h) != n_rows)
    bad <- c(bad, sprintf("found %d tile rows, not %d", length(m$h), n_rows))
  if (length(m$w) && diff(range(m$w)) > tol)
    bad <- c(bad, sprintf("tiles differ in width by %.2f mm", diff(range(m$w))))
  if (length(m$h) && diff(range(m$h)) > tol)
    bad <- c(bad, sprintf("tile rows differ in height by %.2f mm", diff(range(m$h))))
  if (length(m$w) && length(m$h) &&
      abs(stats::median(m$w) - stats::median(m$h)) > tol)
    bad <- c(bad, sprintf("tiles are not square: %.2f wide against %.2f tall",
                          stats::median(m$w), stats::median(m$h)))
  g <- c(m$hg, m$vg)
  if (length(g) && diff(range(g)) > tol)
    bad <- c(bad, sprintf("tile gaps run %.2f to %.2f mm", min(g), max(g)))
  bad
}
