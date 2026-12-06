# =============================================================================
# build_spatial_map.R — ADIRF across pathologist-annotated tissue
#
# Purpose:          The spatial result of R/46 drawn on the sections it came
#                   from: every spot at its own coordinate, in two versions,
#                   with the registered H&E beneath the spots and without it.
# Inputs:           data/validation/erickson2022_svw96g68dv/<section>/
#                     filtered_feature_bc_matrix.h5, tissue_positions_list.csv,
#                     scalefactors_json.json, <section>_Final_Consensus_Annotations.csv,
#                     <section>_tissue_hires_image.png
# Outputs:          results/figures/panels/spatial_adirf_tissue.{png,svg}
#                   results/figures/panels/spatial_adirf_spots.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-15
#
# STAGING, NOT YET A DISPLAY ITEM
#   This belongs in R/35_build_figures.R once the figure is registered in
#   config/display_items.csv and cited in the draft. It cannot be registered
#   while the draft is frozen: check_display_items.R requires every registered
#   item to be cited in the text, and every file in results/figures/manuscript
#   to be in the registry. So it writes to the panels directory, which neither
#   rule covers, and save_panel() records it in FIGURE_MANIFEST.csv meanwhile.
#
# LAYOUT
#   Spots are placed in the hires image's own pixel frame: full-resolution
#   coordinates times tissue_hires_scalef, both from the deposit, so nothing is
#   aligned by hand. Row heights are each section's own height-to-width ratio
#   plus the gutter, which keeps every tile at the same magnification and the
#   gaps between them equal. The column titles have their own row: inside the
#   first row of tiles, coord_fixed splits the unused title space above AND
#   below the tile and the gap under row 1 comes out 4.1 mm against 1.7 mm.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))  # the palette and save_panel
suppressPackageStartupMessages({
  library(ggplot2); library(Matrix); library(hdf5r); library(patchwork); library(dplyr)
  library(ggtext); library(jsonlite); library(png)
})

DATA <- path_validation("erickson2022_svw96g68dv")
MIN_UMI <- 500L
LABEL_MAP <- c(Benign = "Benign", GG1 = "GG1", GG2 = "GG2",
               GG4 = "GG4", `GG4 Cribriform` = "GG4")
LABS <- c("Benign", "GG1", "GG2", "GG4")
# Benign is the neutral ground; grade darkens from it. Deliberately not the
# Gleason palette of the atlas: these are someone else's grade groups.
GCOL <- c(Benign = "#BDBDBD",
          GG1 = unname(OKABE_ITO["sky_blue"]),
          GG2 = unname(OKABE_ITO["orange"]),
          GG4 = unname(OKABE_ITO["vermillion"]))
# Sections chosen for what each one can show on its own tissue.
# One line per grade, so every strip label is exactly two lines: the section
# name and what is annotated in it. "GG2\nand GG4" made H1_4 a three-line
# label, which overflowed the strip and printed with its top sheared off.
# H1_4 carries two annotations, stacked rather than run together: the strip
# is narrow and "GG2 and GG4" set on one line is the widest label here.
# The strip draws richtext, so <br> is the line break and clipping is off,
# which is what stopped the earlier three-line version being sheared.
SECTIONS <- c(H1_2 = "GG1", H1_4 = "GG2<br>&<br>GG4", H2_5 = "GG4")
# A poster wants one section, not three. --sections keeps the named ones and
# the figure is saved under a name that says which, so the three-section
# version the manuscript uses is never overwritten by a one-section cut.
.sel <- commandArgs(trailingOnly = TRUE)
.sel <- .sel[.sel != "--sections"]
if (length(.sel)) {
  stopifnot("unknown section" = all(.sel %in% names(SECTIONS)))
  SECTIONS <- SECTIONS[.sel]
}
SUFFIX <- if (length(SECTIONS) < 3L) paste0("_", paste(names(SECTIONS), collapse = "_")) else ""

read_one <- function(sec) {
  f <- hdf5r::H5File$new(file.path(DATA, sec, "filtered_feature_bc_matrix.h5"), "r")
  on.exit(f$close_all())
  m <- f[["matrix"]]
  counts <- Matrix::sparseMatrix(i = m[["indices"]]$read() + 1L, p = m[["indptr"]]$read(),
                                 x = as.numeric(m[["data"]]$read()), dims = m[["shape"]]$read(),
                                 dimnames = list(m[["features"]][["name"]]$read(),
                                                 m[["barcodes"]]$read()), index1 = TRUE)
  umi <- Matrix::colSums(counts)
  ann <- read.csv(file.path(DATA, sec, paste0(sec, "_Final_Consensus_Annotations.csv")),
                  stringsAsFactors = FALSE)
  pos <- read.csv(file.path(DATA, sec, "tissue_positions_list.csv"), header = FALSE,
                  col.names = c("barcode", "in_tissue", "row", "col", "py", "px"),
                  stringsAsFactors = FALSE)
  d <- data.frame(barcode = colnames(counts), umi = umi,
                  adirf = log2(as.numeric(counts["ADIRF", ]) / pmax(umi, 1) * 1e4 + 1),
                  stringsAsFactors = FALSE)
  d$label <- unname(LABEL_MAP[ann$Final_Annotations[match(d$barcode, ann$Barcode)]])
  sf <- jsonlite::fromJSON(file.path(DATA, sec, "scalefactors_json.json"))$tissue_hires_scalef
  pos$px <- pos$px * sf; pos$py <- pos$py * sf   # full-res pixels -> hires image pixels
  d <- dplyr::inner_join(d, pos[, c("barcode", "px", "py")], by = "barcode")
  d <- d[d$umi >= MIN_UMI & !is.na(d$label), ]
  d$label <- factor(d$label, levels = LABS)
  d$section <- sec
  HE[[sec]] <<- png::readPNG(file.path(DATA, sec, paste0(sec, "_tissue_hires_image.png")))
  d
}
HE <- list()
D <- dplyr::bind_rows(lapply(names(SECTIONS), read_one))
# y runs down the image, so it is flipped to read the way the section is cut
D$y <- -D$py
# ADIRF marks luminal epithelium, so the ramp runs in the atlas luminal green.
# Four stops rather than two: a two-stop ramp spends most of its range pale and
# the tissue reads flat.
ADIRF_RAMP <- c("grey96", "#C9E8DD", "#009E73", "#00503A")
BEN_MID <- stats::median(D$adirf[D$label == "Benign"])
LIM <- unname(stats::quantile(D$adirf, c(0.02, 0.98)))
cat("spots plotted:", nrow(D), "| benign median", round(BEN_MID, 2),
    "| scale", paste(round(LIM, 2), collapse = " to "), "\n")
print(table(D$section, D$label))

build <- function(with_he) {
# The strip has to hold the widest label, "GG2 and GG4", at body size. At
# 0.34 it did not, and because the label is drawn with clipping off so it
# cannot be sheared vertically, the overflow left the figure instead.
STRIP_W <- if (with_he) 0.44 else 0.45
GUTTER <- 2.0        # mm around each tile
MARGIN_PX <- 30
extent <- function(sec, d) {
  im <- HE[[sec]]; H <- dim(im)[1]; W <- dim(im)[2]; m <- MARGIN_PX
  list(x0 = max(1, floor(min(d$px) - m)), x1 = min(W, ceiling(max(d$px) + m)),
       y0 = max(1, floor(min(-d$y) - m)), y1 = min(H, ceiling(max(-d$y) + m)))
}
tissue <- function(sec, d) {
  if (!with_he) return(NULL)
  im <- HE[[sec]]
  e <- extent(sec, d); x0 <- e$x0; x1 <- e$x1; y0 <- e$y0; y1 <- e$y1
  annotation_raster(im[y0:y1, x0:x1, , drop = FALSE],
                    xmin = x0, xmax = x1, ymin = -y1, ymax = -y0, interpolate = TRUE)
}
base_map <- function(d) {
  ggplot(d, aes(px, y)) +
    coord_fixed(expand = FALSE, clip = "off") +
    theme_void(base_family = PUB_FONT) +
    theme(plot.title = ggtext::element_markdown(size = PT_AXIS_TITLE, colour = INK,
                                    hjust = 0.5, family = PUB_FONT,
                                    margin = margin(b = 1.5, unit = "mm")),
          legend.position = "none",
          plot.margin = margin(GUTTER, GUTTER, GUTTER, GUTTER, "mm"))
}
SPOT <- if (with_he) 1.05 else 1.6

# A narrow strip carrying the section name, so the column titles can say what
# the two maps are rather than having to name the section as well.
# ONE text object, not two. The section name and its grade used to be drawn as
# separate annotations at y = 0.56 and y = 0.38, which are fractions of the
# strip's own height: fine in this panel at its authored size, and overlapping
# the moment the panel is given a shorter row, as it is inside the tissue
# figure, where "H1_2" printed on top of "GG1". Set as one label the gap is a
# lineheight and holds at any panel height. It is also what the editable-SVG
# rule asks for - a label that is one object a person can select and retype.
strip <- function(sec) {
  ggplot() + xlim(0, 1) + ylim(0, 1) +
    annotate("richtext", x = 1, y = 0.5, hjust = 1, vjust = 0.5,
             label = sprintf("**%s**<br>%s", sec,
                             gsub("\n", "<br>", SECTIONS[[sec]])),
             size = PT_BASE / .pt, family = PUB_FONT, text.colour = INK,
             lineheight = 1.15, fill = NA, label.colour = NA,
             label.padding = unit(c(0, 0, 0, 0), "mm")) +
    # clip = "off": the label is two lines centred in a strip whose height is
    # whatever the row gets. Inside a composite that row is shorter than it is
    # here, and with clipping on the lines were printed with their tops sheared
    # off. Letting the label overflow its own panel costs nothing - the strip is
    # empty either way - and keeps it readable at any row height.
    coord_cartesian(clip = "off") +
    theme_void() + theme(plot.margin = margin(0, 1.5, 0, 0, "mm"))
}

blank <- function() patchwork::wrap_elements(grid::textGrob(""))
coltitle <- function(lab) ggplot() + xlim(0, 1) + ylim(0, 1) +
  annotate("richtext", x = 0.5, y = 0.5, label = lab, family = PUB_FONT,
           size = PT_AXIS_TITLE / .pt, colour = INK,
           fill = NA, label.colour = NA, label.padding = unit(c(0,0,0,0), "mm")) +
  theme_void() + theme(plot.margin = margin(0, 0, 0, 0, "mm"))
titles <- if (with_he)
  blank() + coltitle("H&E") + coltitle("Pathologist annotation") +
    coltitle("*ADIRF* expression") + plot_layout(widths = c(STRIP_W, 1, 1, 1))
else
  blank() + coltitle("Pathologist annotation") + coltitle("*ADIRF* expression") +
    plot_layout(widths = c(STRIP_W, 1, 1))

row_of <- function(sec) {
  d <- D[D$section == sec, ]
  a <- base_map(d) + tissue(sec, d) +
    geom_point(aes(colour = label), size = SPOT, stroke = 0, alpha = 0.78) +
    scale_colour_manual(values = GCOL, drop = FALSE)
  b <- base_map(d) + tissue(sec, d) +
    geom_point(aes(colour = adirf), size = SPOT, stroke = 0, alpha = 0.88) +
    scale_colour_gradientn(colours = ADIRF_RAMP, limits = LIM, oob = scales::squish)
  if (with_he) {
    h <- base_map(d) + tissue(sec, d) + geom_blank()
    strip(sec) + h + a + b + plot_layout(widths = c(STRIP_W, 1, 1, 1))
  } else strip(sec) + a + b + plot_layout(widths = c(STRIP_W, 1, 1))
}

key_lab <- ggplot(data.frame(l = factor(LABS, LABS), x = seq_along(LABS)),
                  aes(x, 1, colour = l)) +
  geom_point(size = 2) +
  scale_colour_manual(values = GCOL, name = NULL,
                      labels = c("Benign", "GG1 (3+3)", "GG2 (3+4)", "GG4 (4+4)")) +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom",
        # left, not centre: each key sits in the slot under the column it
        # describes, and centred in that slot the two keys started at
        # different offsets and read as floating free of the maps above.
        legend.justification = "left",
        legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
        legend.margin = margin(0, 0, 0, 0), legend.key.width = unit(3.6, "mm"),
        legend.spacing.x = unit(0.5, "mm")) +
  # One row, as asked: four entries read along a line faster than in a 2 x 2
  # block, and the key row has the width for it once the grade key is given
  # the larger share of it below.
  guides(colour = guide_legend(nrow = 1, byrow = TRUE,
                               override.aes = list(size = 2.4)))
key_exp <- ggplot(data.frame(x = 1, v = LIM), aes(x, 1, colour = v)) +
  geom_point() +
  scale_colour_gradientn(colours = ADIRF_RAMP, limits = LIM, oob = scales::squish,
                         name = "log2(counts per 10,000 + 1)") +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom",
        # right, where the grade key is left: the two then sit on the outer
        # edges of the map grid and the key row spans it, instead of both
        # crowding the left and leaving 31 mm of the width empty.
        legend.justification = "right",
        legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
        legend.title = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
        legend.margin = margin(0, 0, 0, 0, "mm"),
        legend.key.height = unit(2.2, "mm"), legend.key.width = unit(7, "mm")) +
  guides(colour = guide_colourbar(title.position = "top", title.hjust = 0))

grab <- function(p) patchwork::wrap_elements(
  full = cowplot::get_plot_component(p, "guide-box-bottom", return_all = TRUE))
# Two keys, half the map width each, both starting at the left of their half.
# They used to sit in the one-column slots under the columns they describe,
# which left the H&E slot empty and pushed the row right; moving them left
# instead bunched both into two thirds and left the last third empty. Splitting
# the map width evenly is what makes the row read as one band under the grid:
# the grade colours and the expression ramp key all three pictures of a
# section, not one column each.
keys <- if (with_he)
  blank() + grab(key_lab) + grab(key_exp) +
    plot_layout(widths = c(STRIP_W, 1.9, 1.1))
else
  blank() + grab(key_lab) + grab(key_exp) +
    plot_layout(widths = c(STRIP_W, 1, 1))

ASPECT <- vapply(names(SECTIONS), function(s) {
  e <- extent(s, D[D$section == s, ]); (e$y1 - e$y0) / (e$x1 - e$x0)
}, numeric(1))
PANEL_W <- (FIG_W_DOUBLE - STRIP_W / (3 + STRIP_W) * FIG_W_DOUBLE) / 3   # mm, one tile
GUT_H   <- 2 * GUTTER / PANEL_W                               # gutter, in aspect units
TITLE_H <- 0.11     # the column titles, as a share of a panel's width
# The share of a tile's width given to the two keys beneath the maps. The
# spots version used 0.50 and its keys never filled it: about a third of the
# panel printed blank, which inside the tissue figure read as a gap between
# this panel and the next. The keys are the same two legends in both versions,
# so they are given the same share in both.
KEYS_H  <- 0.30
# The heights have to match the slots they are given to. `rows` is a NESTED
# patchwork of one row per section, so the outer layout has three slots -
# titles, rows, keys - not 2 + one per section. Passing
# c(TITLE_H, ASPECT + GUT_H, KEYS_H) there gave five numbers for three slots:
# patchwork took the first three, so the keys row was handed a map row's share
# and drew its two small legends in it. That is where the empty lower half of
# this panel came from - about 82 mm of white in a 170 mm panel. The section
# heights belong to the nested layout, and the outer one gets their total.
rows <- Reduce(`/`, lapply(names(SECTIONS), row_of)) +
  plot_layout(heights = unname(ASPECT) + GUT_H)
g <- (titles / rows / keys) +
  plot_layout(heights = c(TITLE_H, sum(unname(ASPECT) + GUT_H), KEYS_H)) &
  theme(plot.background = element_blank())

  g
}

for (with_he in c(TRUE, FALSE)) {
  nm <- paste0(if (with_he) "spatial_adirf_tissue" else "spatial_adirf_spots", SUFFIX)
  save_panel(build(with_he), nm,
             width_mm  = if (with_he) FIG_W_DOUBLE else 112,
             height_mm = FIG_H_MAX * length(SECTIONS) / 3)
}
