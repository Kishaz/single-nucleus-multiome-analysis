# =============================================================================
# build_figure7_addon.R — the locus is closed rather than deleted, and closes
#                         in tissue
#
# Purpose:          One figure for the two results that are not yet in the
#                   manuscript: the element is not inside the PTEN-region
#                   deletions that three of the five 4+3 tumors carry, and in
#                   an independent prostate it empties where a pathologist
#                   drew pattern 4.
# Inputs:           results/tables/candidate_region_copy_profile_10q23.csv
#                   results/tables/da_copy_number_confounding_10q23.csv
#                   results/tables/spatial_10q23_neighbors.csv
#                   data/validation/erickson2022_svw96g68dv/<section>/
# Outputs:          results/figures/panels/figure7_addon.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-15
#
# STAGING, NOT YET A DISPLAY ITEM
#   Intended as Figure 7. It cannot be registered while the draft is frozen:
#   check_display_items.R requires every registered item to be cited in the
#   text and every file in results/figures/manuscript to be registered, so it
#   would fail whichever half were done first. It writes to the panels
#   directory, which neither rule covers. Move it into R/35_build_figures.R
#   with a registry row and a legend when the reviews are back.
#
# WHY THE TWO HALVES ARE ONE FIGURE
#   They answer the same question from opposite directions. The copy-number
#   panels say the loss is not a deletion in our own nuclei; the tissue panels
#   say it happens where pattern 4 is, in someone else's prostate. Apart, each
#   is a control. Together they are the argument that the locus is regulated.
#   It also puts our own ten patients in the first panels, so a figure whose
#   later panels are one patient does not open on n = 1.
#
# PANELS
#   a  copy number across 10q23, 50-kb bins, each 4+3 and 3+4 tumor
#   b  every peak of 10q23: its log fold change against the copy difference
#      beneath it, with the element off the line
#   c  the genes of 10q23 in order, in the spatial data, against benign glands
#   d  three annotated sections: the pathologists' grade and ADIRF, by spot
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(patchwork); library(ggtext)
  library(Matrix); library(hdf5r); library(jsonlite)
})

ELEMENT_MB <- 86.971
PTEN_MB    <- c(87.863, 87.972)
GL <- GL3[c("3+4", "4+3")]

# ---- a. copy number across 10q23 -------------------------------------------
prof <- read.csv(path_tables("candidate_region_copy_profile_10q23.csv"),
                 stringsAsFactors = FALSE) |>
  dplyr::filter(gleason_group %in% c("3+4", "4+3"))
pa <- ggplot(prof, aes(bin_mid_mb, log2_vs_cohort_median,
                       group = sample_id, colour = gleason_group)) +
  annotate("rect", xmin = PTEN_MB[1], xmax = PTEN_MB[2], ymin = -Inf, ymax = Inf,
           fill = "grey88", colour = NA) +
  annotate("text", x = mean(PTEN_MB), y = 0.85, label = "PTEN", size = PT_ANNOT/.pt,
           family = PUB_FONT, colour = INK, fontface = 3) +
  geom_vline(xintercept = ELEMENT_MB, linetype = "dashed", linewidth = 0.3, colour = INK) +
  annotate("richtext", x = ELEMENT_MB - 0.12, y = 0.85, label = "*ADIRF* element", hjust = 1,
           size = PT_ANNOT/.pt, family = PUB_FONT, colour = INK,
           fill = NA, label.colour = NA, label.padding = unit(c(0,0,0,0), "mm")) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_line(linewidth = 0.45, alpha = 0.9) +
  scale_colour_manual(values = GL, name = NULL) +
  coord_cartesian(ylim = c(-3.6, 1.0)) +
  labs(x = NULL, y = "DNA copy proxy\n(log2 vs cohort)") +
  theme_publication() +
  theme(legend.position = c(0.10, 0.20), legend.background = element_blank(),
        legend.key.height = unit(3.2, "mm"),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

# ---- b. what is left after the copies are taken out ------------------------
# The scatter of log fold change against copy difference made the reader hold
# two log2 axes and infer that distance from a line was the quantity of
# interest. The residual IS that quantity, so it is plotted directly, on the
# same coordinates as a: copies above, what copies do not explain below.
cf <- read.csv(path_tables("da_copy_number_confounding_10q23.csv"), stringsAsFactors = FALSE)
el <- cf[cf$peak == "chr10-86971048-86971548", ]
slope <- stats::coef(stats::lm(logFC ~ copy_log2_4plus3_minus_3plus4, data = cf))[2]
pb <- ggplot(cf, aes(mid_mb, logfc_residual)) +
  annotate("rect", xmin = PTEN_MB[1], xmax = PTEN_MB[2], ymin = -Inf, ymax = Inf,
           fill = "grey88", colour = NA) +
  geom_vline(xintercept = ELEMENT_MB, linetype = "dashed", linewidth = 0.3, colour = INK) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_point(colour = "grey35", size = 1.05, stroke = 0, alpha = 0.9) +
  geom_point(data = el, colour = unname(GL3["4+3"]), size = 2.3) +
  annotate("richtext", x = ELEMENT_MB - 0.16, y = el$logfc_residual + 0.10,
           label = "the *ADIRF* element,<br>2.55 log2 below", hjust = 1, vjust = 0,
           size = PT_ANNOT/.pt, family = PUB_FONT, colour = INK, lineheight = 1.15,
           fill = NA, label.colour = NA, label.padding = unit(c(0,0,0,0), "mm")) +
  coord_cartesian(xlim = c(84, 92)) +
  labs(x = "Chromosome 10 (Mb)",
       y = "Accessibility beyond\ncopy number (log2)") +
  theme_publication()

# ---- c. the neighbors, in the spatial data --------------------------------
GCOL_C <- c(GG1 = unname(OKABE_ITO["sky_blue"]), GG2 = unname(OKABE_ITO["orange"]),
            GG4 = unname(OKABE_ITO["vermillion"]))
nb <- read.csv(path_tables("spatial_10q23_neighbors.csv"), stringsAsFactors = FALSE) |>
  dplyr::filter(role == "10q23") |>
  dplyr::mutate(gene = factor(paste0("*", gene, "*"),
                              levels = unique(paste0("*", gene[order(gene_order)], "*"))),
                where = paste0(section, " ", label))
pc <- ggplot(nb, aes(gene, log2_ratio_to_benign_unshrunk, group = where)) +
  geom_hline(yintercept = 0, linewidth = 0.45, colour = "grey55") +
  annotate("text", x = Inf, y = 0.40, label = "benign glands", hjust = 1.05,
           size = PT_ANNOT/.pt, family = PUB_FONT, colour = INK) +
  geom_line(aes(colour = label, linetype = label), linewidth = 0.75, alpha = 0.9,
            lineend = "round", linejoin = "round") +
  geom_point(aes(colour = label), size = 1.2, stroke = 0) +
  scale_colour_manual(values = GCOL_C, name = NULL) +
  scale_linetype_manual(values = c(GG1 = "dotted", GG2 = "longdash", GG4 = "solid"),
                        name = NULL) +
  labs(x = NULL, y = "Expression vs benign\nglands (log2)") +
  theme_publication() +
  theme(axis.text.x = ggtext::element_markdown(size = PT_ANNOT),
        legend.position = "top", legend.direction = "horizontal",
        legend.justification = "right", legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.5, "mm"),
        legend.key.height = unit(3.0, "mm"), legend.key.width = unit(7, "mm"))

# ---- d. the sections -------------------------------------------------------
DATA <- path_validation("erickson2022_svw96g68dv")
LABEL_MAP <- c(Benign = "Benign", GG1 = "GG1", GG2 = "GG2",
               GG4 = "GG4", `GG4 Cribriform` = "GG4")
LABS <- c("Benign", "GG1", "GG2", "GG4")
GCOL <- c(Benign = "#BDBDBD", GG1 = unname(OKABE_ITO["sky_blue"]),
          GG2 = unname(OKABE_ITO["orange"]), GG4 = unname(OKABE_ITO["vermillion"]))
RAMP <- c("grey96", "#C9E8DD", "#009E73", "#00503A")
SECTIONS <- c(H1_2 = "GG1", H1_4 = "GG2, GG4", H2_5 = "GG4")

read_one <- function(sec) {
  f <- hdf5r::H5File$new(file.path(DATA, sec, "filtered_feature_bc_matrix.h5"), "r")
  on.exit(f$close_all()); m <- f[["matrix"]]
  cts <- Matrix::sparseMatrix(i = m[["indices"]]$read() + 1L, p = m[["indptr"]]$read(),
                              x = as.numeric(m[["data"]]$read()), dims = m[["shape"]]$read(),
                              dimnames = list(m[["features"]][["name"]]$read(),
                                              m[["barcodes"]]$read()), index1 = TRUE)
  umi <- Matrix::colSums(cts)
  ann <- read.csv(file.path(DATA, sec, paste0(sec, "_Final_Consensus_Annotations.csv")))
  sf  <- jsonlite::fromJSON(file.path(DATA, sec, "scalefactors_json.json"))$tissue_hires_scalef
  pos <- read.csv(file.path(DATA, sec, "tissue_positions_list.csv"), header = FALSE,
                  col.names = c("barcode","in_tissue","row","col","py","px"))
  d <- data.frame(barcode = colnames(cts), umi = umi,
                  adirf = log2(as.numeric(cts["ADIRF", ]) / pmax(umi, 1) * 1e4 + 1),
                  stringsAsFactors = FALSE)
  d$label <- unname(LABEL_MAP[ann$Final_Annotations[match(d$barcode, ann$Barcode)]])
  d <- dplyr::inner_join(d, transform(pos, px = px * sf, py = py * sf)[, c("barcode","px","py")],
                         by = "barcode")
  d <- d[d$umi >= 500 & !is.na(d$label), ]
  d$label <- factor(d$label, levels = LABS); d$section <- sec; d$y <- -d$py
  d
}
D <- dplyr::bind_rows(lapply(names(SECTIONS), read_one))
LIM <- unname(stats::quantile(D$adirf, c(0.02, 0.98)))
SPOT <- 0.85

mini <- function(d, colour_by) {
  p <- ggplot(d, aes(px, y)) + coord_fixed(expand = FALSE, clip = "off") +
    theme_void(base_family = PUB_FONT) +
    theme(legend.position = "none", plot.margin = margin(0.6, 0.6, 0.6, 0.6, "mm"),
          plot.title = element_text(size = PT_ANNOT, colour = INK, hjust = 0.5,
                                    family = PUB_FONT, margin = margin(b = 0.8, unit = "mm")))
  if (colour_by == "label")
    p + geom_point(aes(colour = label), size = SPOT, stroke = 0) +
      scale_colour_manual(values = GCOL, drop = FALSE)
  else
    p + geom_point(aes(colour = adirf), size = SPOT, stroke = 0) +
      scale_colour_gradientn(colours = RAMP, limits = LIM, oob = scales::squish)
}
pair <- function(sec) {
  d <- D[D$section == sec, ]
  (mini(d, "label") + labs(title = paste0(sec, "  ", SECTIONS[[sec]]))) +
    (mini(d, "adirf") + labs(title = " ")) + plot_layout(ncol = 2)
}
pd <- (pair("H1_2") | pair("H1_4") | pair("H2_5")) &
  theme(plot.margin = margin(0.6, 0.6, 0.6, 0.6, "mm"))

# keys for d, drawn once beneath it
grab <- function(p) patchwork::wrap_elements(
  full = cowplot::get_plot_component(p, "guide-box-bottom", return_all = TRUE))
k1 <- ggplot(data.frame(l = factor(LABS, LABS), x = seq_along(LABS)), aes(x, 1, colour = l)) +
  geom_point(size = 2) +
  scale_colour_manual(values = GCOL, name = NULL,
                      labels = c("Benign", "GG1 (3+3)", "GG2 (3+4)", "GG4 (4+4)")) +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2)))
k2 <- ggplot(data.frame(x = 1, v = LIM), aes(x, 1, colour = v)) + geom_point() +
  scale_colour_gradientn(colours = RAMP, limits = LIM,
                         name = expression(italic("ADIRF")*", log"[2]*"(CP10K + 1)")) +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT, vjust = 1),
        legend.text = element_text(size = PT_LEGEND, colour = INK, family = PUB_FONT),
        legend.key.height = unit(2.2, "mm"), legend.key.width = unit(8, "mm")) +
  guides(colour = guide_colourbar(title.position = "top", title.hjust = 0.5))
keys <- grab(k1) | grab(k2)

g <- pa / pb / pc / patchwork::wrap_elements(pd) / patchwork::wrap_elements(keys) +
  plot_layout(heights = c(0.58, 0.58, 0.70, 0.84, 0.17)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "d", ""))) &
  theme(plot.tag = element_text(size = PT_PANEL_TAG, face = "bold", family = PUB_FONT,
                                colour = INK))

save_panel(g, "figure7_addon", width_mm = FIG_W_DOUBLE, height_mm = FIG_H_MAX)
