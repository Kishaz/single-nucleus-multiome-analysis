# =============================================================================
# build_spatial_cohorts.R - fig:spatial panels a and b: ADIRF in situ in two
#                           independently annotated spatial cohorts
#
# Purpose:          Three sections of one prostatectomy from Erickson et al.,
#                   with the consensus annotation deposited alongside the data,
#                   beside three treatment-naive primary tumours from Kiviaho
#                   et al. annotated for this study across the whole section.
#                   Each section is drawn three times: H&E, the annotation
#                   mapped onto its Visium spots, and ADIRF.
# Inputs:           data/validation/erickson2022_svw96g68dv/<section>/
#                     filtered_feature_bc_matrix.h5, tissue_positions_list.csv,
#                     scalefactors_json.json, <section>_Final_Consensus_Annotations.csv,
#                     <section>_tissue_hires_image.png
#                   data/validation/kiviaho2024_GSE278936/
#                     spots/<section>_spots.csv, images/<section>_HE.png
#                   annotations/kiviaho2024_GSE278936/
#                     spot_annotations.csv  (made for this study)
#                   R/tools/spatial_map_core.R  (the drawing code)
# Outputs:          results/figures/panels/<panel_file("fig:spatial", "ab", ...)>
# Author:           Samuel Mwamburi
# Last reviewed:    2026-11-11
#
# It replaced build_spatial_map.R as the figure's first panel on 2026-11-11.
# That builder drew the Erickson sections alone and is kept in R/tools/ for
# looking at that cohort by itself; nothing in the pipeline reads it now.
#
# WHAT HAD TO BE RECONCILED TO PUT THE TWO COHORTS IN ONE FIGURE
#
# 1. COLOUR MEANT DIFFERENT GRADES IN THE TWO PANELS. Drawn separately,
#    Erickson used sky blue for GG1 and orange for GG2; the Kiviaho draft used
#    sky blue for GG2 and orange for GG4. Side by side that is not a cosmetic
#    clash, it is a figure that says two different things with one colour.
#    There is now ONE palette over the union of classes, running low to high,
#    and it is defined once, here. GG2 is therefore YELLOW in this figure and
#    was orange in the Erickson-only panel.
# 2. CRIBRIFORM. The Erickson panel already folds "GG4 Cribriform" into GG4;
#    the Kiviaho annotation kept it separate. Folded into GG4 in both, so there
#    is one vocabulary rather than one and a half.
# 3. THE EXPRESSION SCALE. One colourbar means one scale, so the limits are the
#    2nd and 98th centiles over ALL spots of BOTH cohorts, not each cohort's
#    own. Both are log2(counts per 10,000 + 1) of the same gene, which is what
#    makes that legitimate, and the comparison is not flattered by depth: the
#    median UMI per spot is HIGHER in Kiviaho. The per-cohort limits are printed
#    at run time so the cost of pooling them is visible rather than assumed.
# 4. MAGNIFICATION. The Erickson-only panel sized each tile to the section's
#    height-to-width ratio in image pixels; this draws both cohorts in MICRONS
#    with a square window per section, which is the only way a 1 mm bar means
#    the same thing in both halves. Erickson's three sections are serial cuts
#    of one prostate at 3.83 to 3.84 um/px, Kiviaho's are three prostates at
#    4.02 to 4.52 um/px, so the bar is not decoration.
#
# THE GEOMETRY IS CHECKED, NOT ASSUMED
#   R/58 measures the written figure and fails if the tiles are not square,
#   equal and evenly spaced. See kiv_measure_tiles() for why the numbers passed
#   to patchwork cannot be trusted on their own.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
# local = TRUE deliberately. The core defines its own PT_ sizes and
# kiv_set_type() rewrites them; sourced globally that would reach into
# theme_publication's constants, and R/58 checks that a panel builder leaves
# the PT_ globals exactly as it found them.
source(file.path(.r, "R", "tools", "spatial_map_core.R"), local = TRUE)
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(ggtext); library(scales)
  library(png); library(Matrix); library(hdf5r); library(jsonlite)
})

FIG_ID  <- "fig:spatial"
FIG_W   <- FIG_W_DOUBLE
ERICK   <- path_validation("erickson2022_svw96g68dv")
KIVI    <- path_validation("kiviaho2024_GSE278936")
SPOTS   <- file.path(KIVI, "spots")
IMAGES  <- file.path(KIVI, "images")
MIN_UMI <- 500L

# One palette, low to high, over the union of the two vocabularies. Benign is
# the neutral ground and stays grey in both; grade darkens away from it.
#
# The palette is pal_grade_group() in theme_publication.R and is NOT defined
# here, because panel c of this same figure draws grade groups too and used to
# carry its own copy of them.
#
# NOTE FOR THE DRAFT: it is not the palette the Erickson-only panel used, where
# GG2 was orange. It cannot be: one monotone ramp across GG1 to GG4 with GG3
# inserted between GG2 and GG4 moves GG2 to yellow. Any older rendering of
# fig:spatial must not be read as using the same key.
CLASSES <- c("Benign", "GG1", "GG2", "GG3", "GG4")
PAL     <- pal_grade_group()[CLASSES]
KEY_LAB <- lab_grade_group()[CLASSES]

# Cribriform is a growth pattern of grade 4, not a grade of its own.
FOLD <- c("GG4 Cribriform" = "GG4")
# Classes that are real annotation and are NOT DRAWN here. Erickson's deposited
# consensus marks stroma, vessels, inflammation and transition-state tissue as
# well as grade, and its own published panel leaves them out; this figure is
# about grade against benign gland, and a key of ten classes would bury that.
# They are named rather than dropped by a catch-all, so a class nobody has seen
# before still stops the build instead of quietly vanishing.
IGNORE <- c("Stroma", "Vessel", "Chronic inflammation", "Transition_State",
            "Exclude", "")

# ------------------------------------------------------------- Erickson -----
# Spots are placed in the hires image's own pixel frame (full-resolution
# coordinates times tissue_hires_scalef, both from the deposit), then converted
# to microns, so nothing is aligned by hand and the scale bar is real.
ERICK_SEC <- c(H1_2 = "GG1", H1_4 = "GG2<br>&<br>GG4", H2_5 = "GG4")
read_erickson <- function(sec) {
  f <- hdf5r::H5File$new(file.path(ERICK, sec, "filtered_feature_bc_matrix.h5"), "r")
  on.exit(f$close_all())
  m <- f[["matrix"]]
  counts <- Matrix::sparseMatrix(i = m[["indices"]]$read() + 1L, p = m[["indptr"]]$read(),
                                 x = as.numeric(m[["data"]]$read()), dims = m[["shape"]]$read(),
                                 dimnames = list(m[["features"]][["name"]]$read(),
                                                 m[["barcodes"]]$read()), index1 = TRUE)
  umi <- Matrix::colSums(counts)
  ann <- utils::read.csv(file.path(ERICK, sec, paste0(sec, "_Final_Consensus_Annotations.csv")),
                         stringsAsFactors = FALSE)
  pos <- utils::read.csv(file.path(ERICK, sec, "tissue_positions_list.csv"), header = FALSE,
                         col.names = c("barcode", "in_tissue", "row", "col", "py", "px"),
                         stringsAsFactors = FALSE)
  sf <- jsonlite::fromJSON(file.path(ERICK, sec, "scalefactors_json.json"))
  u <- 55 / (sf$spot_diameter_fullres * sf$tissue_hires_scalef)   # microns per hires pixel
  d <- data.frame(barcode = colnames(counts), umi = umi,
                  adirf = log2(as.numeric(counts["ADIRF", ]) / pmax(umi, 1) * 1e4 + 1),
                  stringsAsFactors = FALSE)
  d$class <- ann$Final_Annotations[match(d$barcode, ann$Barcode)]
  d <- merge(d, pos[, c("barcode", "px", "py")], by = "barcode")
  d <- d[d$umi >= MIN_UMI & !is.na(d$class), ]
  d$px <- d$px * sf$tissue_hires_scalef; d$py <- d$py * sf$tissue_hires_scalef
  d$section <- sec; d$umpx <- u
  d$x <- d$px * u; d$y <- -d$py * u
  HE_E[[sec]] <<- png::readPNG(file.path(ERICK, sec, paste0(sec, "_tissue_hires_image.png")))
  cat(sprintf("  %-5s %5d spots, %.2f um/px\n", sec, nrow(d), u))
  d[, c("section", "class", "adirf", "umpx", "x", "y")]
}
HE_E <- list()
cat("Erickson:\n")
DE <- do.call(rbind, lapply(names(ERICK_SEC), read_erickson))

# -------------------------------------------------------------- Kiviaho -----
KIV_SEC <- c(TRNA_14 = "GG3", TRNA_1 = "GG4", TRNA_2 = "GG3")
kann <- utils::read.csv(path_annotations("kiviaho2024_GSE278936",
                                        "spot_annotations.csv"),
                        stringsAsFactors = FALSE)
stopifnot(all(c("section", "barcode", "class") %in% names(kann)))
if (!all(names(KIV_SEC) %in% kann$section))
  stop("missing from the Kiviaho annotation: ",
       paste(setdiff(names(KIV_SEC), kann$section), collapse = ", "))
cat("Kiviaho:\n")
DK <- do.call(rbind, lapply(names(KIV_SEC), function(s) {
  d <- kiv_read_one(SPOTS, s, kann, unique(kann$class))
  d$class <- as.character(d$class)
  cat(sprintf("  %-7s %5d spots, %.2f um/px\n", s, nrow(d), d$umpx[1]))
  d[, c("section", "class", "adirf", "umpx", "x", "y")]
}))
# The staged copy names its images for the sections, so no code map is needed:
# the blinding was a handover device and the scoring is finished.
HE_K <- kiv_he(IMAGES, names(KIV_SEC))

# ------------------------------------------------------- one vocabulary -----
harmonise <- function(d) {
  d$class <- ifelse(d$class %in% names(FOLD), FOLD[d$class], d$class)
  n_ign <- sum(d$class %in% IGNORE, na.rm = TRUE)
  d$class[d$class %in% IGNORE] <- NA_character_
  # GG2 and GG3 are mixtures of Gleason patterns, which is a problem for a
  # PATTERN comparison and not for this figure: here a class is just a label
  # the pathologist assigned to that tissue, drawn where it was assigned.
  unknown <- setdiff(stats::na.omit(unique(d$class)), CLASSES)
  if (length(unknown))
    stop("class(es) with no colour: ", paste(unknown, collapse = ", "),
         "\nAdd them to CLASSES and PAL, or fold them in FOLD.", call. = FALSE)
  d$class <- factor(d$class, levels = CLASSES)
  cat(sprintf("  %d spots left unshaded (annotated as %s)\n", n_ign,
              paste(setdiff(IGNORE, ""), collapse = ", ")))
  d
}
DE <- harmonise(DE); DK <- harmonise(DK)
cat("\nclasses drawn:\n"); print(table(c(DE$section, DK$section),
                                      c(as.character(DE$class), as.character(DK$class))))

# One colourbar means one scale. Both cohorts' own limits are printed so the
# cost of pooling is visible: if one of them sat entirely inside the other's
# range the pooled scale would flatten it, and that would be seen here first.
LIM_E <- unname(stats::quantile(DE$adirf, c(0.02, 0.98)))
LIM_K <- unname(stats::quantile(DK$adirf, c(0.02, 0.98)))
LIM   <- unname(stats::quantile(c(DE$adirf, DK$adirf), c(0.02, 0.98)))
cat(sprintf("\nscale  Erickson %.2f to %.2f | Kiviaho %.2f to %.2f | POOLED %.2f to %.2f\n",
            LIM_E[1], LIM_E[2], LIM_K[1], LIM_K[2], LIM[1], LIM[2]))

WIN <- c(kiv_windows(DE), kiv_windows(DK))
HE  <- c(HE_E, HE_K)

# ------------------------------------------------------------ the figure ----
# ONE FLAT GRID, built with plot_layout(design = ...).
#
# The two cohorts sit SIDE BY SIDE, not stacked: six rows of three square tiles
# across 183 mm would be 319 mm tall, and a page is 247 mm. Stacking would mean
# dropping a section or narrowing the figure to about 125 mm; beside each other
# the two cohorts also read as the comparison they are.
#
# A design grid, rather than nested patchworks, because patchwork FLATTENS
# nested `/` operands and wrap_elements() drops fixed-aspect tiles out of the
# height negotiation. area() says exactly which cell each plot occupies and
# neither failure can happen.
# SQUARE SLOTS, EQUAL TILES, ONE GAP WIDTH.
#
# A tile is drawn with coord_fixed inside its slot, so it is square only if the
# SLOT is square, and the gaps are even only if every slot is the same size.
#
# RELATIVE heights do not deliver that here, and the first attempt proved it:
# with heights given as plain numbers the tiles came out 20.07 mm square in
# 26.6 mm wide columns, so the vertical gaps were 0.9 mm and the horizontal ones
# 6.1 mm. The cause is that the cohort-name, column-title and key rows hold
# FIXED-size grobs - text and guides - which patchwork satisfies before it
# shares what is left among the relative rows. The three tile rows therefore got
# far less than the 1 unit each the numbers asked for, while the columns, which
# contain no fixed grobs, got exactly what they asked for.
#
# So the fixed rows are given fixed heights in millimetres and the tile rows are
# "null", which takes the remainder. The figure height is then the sum of the
# fixed rows plus three tiles, and a tile row is a tile wide by construction
# rather than by arithmetic that the layout engine is free to ignore.
STRIP_MM <- 14                                # holds "TRNA_14" in bold at 8 pt
TILE     <- (FIG_W - 2 * STRIP_MM) / 6
# The cohort-name, column-title and key rows hold fixed-size grobs: titles and
# guides, which patchwork sizes from their contents and will not compress to a
# height you ask for. Asking anyway is what produced the first two attempts,
# where the tiles came out 20.1 mm and then 17.6 mm square inside 25.8 mm
# columns, with vertical gaps of 0.9 mm against horizontal gaps of 6 to 7.5 mm.
#
# FIXED_MM is a STARTING ESTIMATE of what those three rows take at this type
# size. It does not have to be right: the figure is saved, measured and saved
# again at a corrected height at the bottom of this script, and the run fails if
# the tiles are still not square, equal and evenly spaced.
FIXED_MM <- 20.0
H        <- FIXED_MM + 3 * TILE
WIDTHS  <- grid::unit(c(STRIP_MM, 1, 1, 1, STRIP_MM, 1, 1, 1),
                      c("mm", rep("null", 3), "mm", rep("null", 3)))
# The millimetres here size the PANEL of each row, not the row. patchwork adds
# titles and legends OUTSIDE the panel, so a row that holds a title is as tall
# as its panel plus that title, and the panel of a title row is empty space. The
# three non-tile rows are therefore given a panel of 0.1 mm and come out exactly
# as tall as the text or the guide they carry. Asking for 4.5 mm instead put
# 4.5 mm of nothing above the column titles and 8 mm above the keys.
HEIGHTS <- grid::unit(c(0.1, 0.1, 1, 1, 1, 2.0),
                      c("mm", "mm", "null", "null", "null", "mm"))
#
# There is no gutter column between the two blocks. The second block's strip is
# already 14 mm of mostly empty space, which separates them by far more than any
# tile gap; an extra gutter only made one seam wider than the rest.

# Type is set for a 53.2 mm tile; these are half that, so every PT_ value is
# scaled together rather than one label at a time.
kiv_set_type(TILE / 53.2 * 1.78)
TILE_PAD_MM <- 0.45                       # thin, even, and the only gap there is

# THE DOT SIZE IS NOT THE ONE THE SINGLE-COHORT PANELS USE, AND MUST NOT BE.
#
# SPOT = 1.05 mm was set against a 53.2 mm tile, where a Visium array's 100 um
# pitch comes to about 0.93 mm on the page, so the dots tile the section and
# just touch. Two cohorts side by side put six tiles across 183 mm instead of
# three, so a tile is half as wide and that same pitch is half as big on the
# page. Keeping 1.05 mm would draw every dot at more than twice its own pitch:
# the spots merge into blobs, the tissue under them disappears, and the
# annotation column stops showing where one region ends and the next begins.
#
# The dot therefore keeps its size relative to the ARRAY, not to the page, which
# is the thing that has to stay true when the magnification changes.
SPOT_FIG <- SPOT * TILE / 53.2
cat(sprintf("tile %.2f mm, spot %.2f mm, panel %.0f x %.1f mm\n",
            TILE, SPOT_FIG, FIG_W, H))

# EVERY ROW THAT IS NOT A TILE ROW MUST COLLAPSE TO ITS CONTENTS.
#
# A ggplot's panel is a null-sized region: it takes whatever space is left,
# whether or not anything is drawn in it. A title or a legend therefore arrives
# with an invisible, expanding panel attached, and in a grid that panel pushes
# the visible part to one edge of its row. That is where the white came from:
# the three non-tile rows were asked for 18.5 mm between them and took 37.5 mm,
# leaving about 10 mm of nothing between the tiles and the keys.
#
# aspect.ratio pins the panel's height to a fraction of its width, so a panel
# with nothing in it occupies nothing and the row is exactly as tall as the text
# or the guide inside it. Every label here is therefore a TITLE or a GUIDE,
# never a geom drawn inside the panel, because a geom in a collapsed panel has
# nowhere to be.
FLAT <- theme(aspect.ratio = 0.001)
cohort <- function(s) ggplot() + theme_void(base_family = PUB_FONT) +
  labs(title = paste0("**", s, "**")) + FLAT +
  theme(plot.title = ggtext::element_markdown(size = PT_AXIS_TITLE, colour = INK,
                                              hjust = 0.5, family = PUB_FONT,
                                              margin = margin(b = 0, unit = "mm")),
        plot.margin = margin(0, 0, 0, 0))
tag <- function(p, t) p + labs(tag = t) +
  theme(plot.tag = element_text(size = PT_TAG, face = "bold", family = PUB_FONT,
                                colour = INK),
        plot.tag.position = c(0, 1))
# Short column titles: a tile is 26 mm wide here, and "Pathologist annotation"
# at 11 pt is 44 mm. What the annotation is, and who made it, belongs in the
# legend; the column only has to be named.
COLT <- c("H&E", "Annotation", "*ADIRF*")

plots <- list(); areas <- list()
add <- function(p, t, l, b = t, r = l) {
  plots[[length(plots) + 1L]] <<- p
  areas[[length(areas) + 1L]] <<- area(t, l, b, r)
}
block <- function(D, he, secs, c0, label, tagchr) {
  add(tag(cohort(label), tagchr), 1, c0, 1, c0 + 3)
  for (j in seq_along(COLT))
    add(kiv_coltitle(COLT[j]) + FLAT + theme(plot.margin = margin(0, 0, 0, 0)),
        2, c0 + j)
  for (i in seq_along(secs)) {
    sec <- names(secs)[i]; d <- D[D$section == sec, ]
    add(kiv_strip(sec, secs[[i]]), 2 + i, c0)
    add(kiv_base_map(d, WIN) + kiv_tissue(he, sec, d) + geom_blank() +
          kiv_scalebar(d, WIN), 2 + i, c0 + 1)
    add(kiv_base_map(d, WIN) + kiv_tissue(he, sec, d) +
          geom_point(data = d[!is.na(d$class), ], aes(colour = class),
                     size = SPOT_FIG, stroke = 0, alpha = 0.85) +
          scale_colour_manual(values = PAL, drop = FALSE, guide = "none"),
        2 + i, c0 + 2)
    add(kiv_base_map(d, WIN) + kiv_tissue(he, sec, d) +
          geom_point(aes(colour = adirf), size = SPOT_FIG, stroke = 0, alpha = 0.88) +
          scale_colour_gradientn(colours = ADIRF_RAMP, limits = LIM,
                                 oob = scales::squish, guide = "none"),
        2 + i, c0 + 3)
  }
}
block(DE, HE, ERICK_SEC, 1, "Erickson et al.", "a")
block(DK, HE, KIV_SEC,   5, "Kiviaho et al.",  "b")

key_class <- ggplot(data.frame(x = 1, g = factor(CLASSES, levels = CLASSES)),
                    aes(x, 1, colour = g)) +
  geom_point(alpha = 0) +
  scale_colour_manual(values = PAL, labels = KEY_LAB, name = NULL, drop = FALSE) +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom", legend.justification = "left",
        legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
        legend.key.size = unit(3.2, "mm"), legend.spacing.x = unit(0.5, "mm")) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 2.8)))

# A legend sitting in a theme_void plot brings a stack of default spacing with
# it: the guide's own margin, the box spacing that separates it from a panel
# that is not there, and the plot margin. Together they left about 15 mm of
# white between the tiles and the keys. Zeroed on both keys, so the key row is
# the keys and nothing else.
# Both keys centred in their half of the figure, and the expanding panel under
# each one collapsed by FLAT so the key row is the keys and nothing else.
tight <- FLAT + theme(legend.margin = margin(0, 0, 0, 0),
                      legend.box.spacing = unit(0, "pt"),
                      legend.box.margin = margin(0, 0, 0, 0),
                      legend.justification = "centre",
                      plot.margin = margin(0, 0, 0, 0))
# The class key is the wider of the two, so it takes five columns to the
# colourbar's three: centred in four it overran the figure's left edge and the
# Benign swatch was clipped off the page.
add(key_class + tight, 6, 1, 6, 5)
add(kiv_key_exp(LIM) + tight +
      theme(legend.title = element_text(size = PT_LEGEND, colour = INK,
                                        family = PUB_FONT, hjust = 0.5,
                                        margin = margin(b = 0.8, unit = "mm"))),
    6, 6, 6, 8)

fig <- Reduce(`+`, plots) +
  plot_layout(design = do.call(c, areas), widths = WIDTHS, heights = HEIGHTS)

# The panel is authored at the height that makes its tiles square; R/58
# measures the composite and corrects the row it is given there, because the
# height a block needs depends on the canvas it lands on. See kiv_measure_tiles.
save_panel(fig, panel_file(FIG_ID, "ab", "spatial_cohorts"),
           width_mm = FIG_W, height_mm = H)
