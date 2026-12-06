# =============================================================================
# build_fig1_markers.R — expression and chromatin agree, cell type by cell type
#
# Purpose:          The marker evidence turned on its side: cell types run down
#                   the y axis in the colours they carry on the UMAP, so a
#                   reader moves from a cluster on the map to its row here
#                   without a lookup. Expression and chromatin sit side by side
#                   because agreement between them is what justifies calling an
#                   annotation a multiome annotation.
# Inputs:           results/_objects/multiome_final.rds (RNA and GENEACT assays)
# Outputs:          results/figures/panels/fig1_markers.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# STAGING, NOT YET A DISPLAY ITEM.
#
# Markers are the same set R/35 uses. CD74 and LST1 are absent from the
# gene-activity matrix, which would leave myeloid with no chromatin evidence,
# so CSF1R and CD68 stand for that compartment in both modalities.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
FIG_ID <- "fig:design"   # the merged Figure 1: design, atlas and populations
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(Seurat); library(ggtext) })
BOOST <- 1.65
TYPE  <- BOOST / PANEL_TYPE_SCALE      # print at the PT_ values, as the other panels do
PT_B  <- PT_BASE  * TYPE
PT_A  <- PT_ANNOT * TYPE

MARKERS <- c(KLK3 = "Luminal", NKX3_1 = "Luminal", KRT5 = "Basal", KRT14 = "Basal",
             TP63 = "Basal", PIGR = "Club", SCGB1A1 = "Club", COL1A1 = "Fibroblast",
             COL1A2 = "Fibroblast", PECAM1 = "Endothelial", VWF = "Endothelial",
             CD3D = "T cell", CD3E = "T cell", CSF1R = "Myeloid", CD68 = "Myeloid",
             CD79A = "B cell", MS4A1 = "B cell")
marker_genes <- sub("_", "-", names(MARKERS))

CACHE <- file.path(tempdir(), "fig1_marker_dots.rds")
if (file.exists(CACHE)) { dots <- readRDS(CACHE) } else {
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
marker_dots <- function(assay, present_in) {
  m  <- GetAssayData(obj, assay = assay, layer = "data")
  g  <- intersect(marker_genes, rownames(m))
  ct <- obj$cell_type_reviewed
  bind_rows(lapply(g, function(gene) {
    v <- m[gene, ]
    data.frame(gene = gene, cell_type = names(tapply(v, ct, mean)),
               mean_value = as.numeric(tapply(v, ct, mean)),
               pct_detected = 100 * as.numeric(tapply(v > 0, ct, mean)),
               modality = present_in, stringsAsFactors = FALSE) })) |>
    group_by(gene) |> mutate(scaled = as.numeric(scale(mean_value))) |> ungroup()
}
dots <- bind_rows(marker_dots("RNA", "Expression"),
                  marker_dots("GENEACT", "Chromatin"))
rm(obj); invisible(gc(verbose = FALSE)); saveRDS(dots, CACHE) }

# Cell types run TOP to bottom in atlas order, so the y limits are reversed and
# the colour vector is reversed with them: element_text() recycles its colours
# along the scale's limits, bottom first.
lv  <- intersect(names(CT), unique(as.character(dots$cell_type)))
dots <- dots |>
  mutate(cell_type = factor(cell_type, levels = lv),
         gene      = factor(gene, levels = marker_genes),
         modality  = factor(modality, c("Expression", "Chromatin")))
cat(sprintf("markers drawn: %d genes x %d cell types x 2 modalities\n",
            length(unique(dots$gene)), length(unique(dots$cell_type))))

p <- ggplot(dots, aes(gene, cell_type)) +
  geom_point(aes(size = pct_detected, colour = scaled)) +
  facet_wrap(~ modality, ncol = 1, strip.position = "right") +
  scale_expr_colour(name = "Scaled mean") +
  scale_size_continuous(range = c(0.9, 8.2), name = "Detected (%)",
                        limits = c(0, 100), breaks = c(25, 50, 75, 100)) +
  scale_y_discrete(limits = rev(lv), labels = function(x) short_ct(x)) +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(axis.text.x = element_text(size = PT_A, angle = 90, hjust = 1,
                                   vjust = 0.5, face = "italic", colour = INK),
        # each cell type in the colour it carries on the UMAP
        axis.text.y = element_text(size = PT_B, colour = unname(CT[rev(lv)]),
                                   face = "bold"),
        # angle = 90, not -90: the two strip labels read up the right-hand edge,
        # the way a y-axis title does, rather than down it.
        strip.text.y.right = element_text(size = PT_B, colour = INK, face = "bold",
                                          angle = 90),
        legend.position = "right", legend.box = "vertical",
        legend.direction = "vertical", legend.title.position = "left",
        # 7 mm, not 2.5: this is the gap BETWEEN the two keys, the dot sizes
        # and the colour bar, and at 2.5 they read as one key with a stray
        # title in the middle of it.
        legend.box.just = "left", legend.spacing.y = unit(7, "mm"),
        legend.text = element_text(size = PT_A, colour = INK),
        legend.title = element_text(size = PT_A, colour = INK, angle = 90, hjust = 0.5),
        legend.key.height = unit(5.5, "mm"), legend.key.width = unit(2.6, "mm"),
        legend.margin = margin(l = 0), legend.box.spacing = unit(1, "mm"),
        legend.key.spacing.y = unit(0.4, "mm"),
        # 5 mm, not 1.6: Expression and Chromatin are two measurements of the
        # same cell types, not sixteen rows of one thing, and at 1.6 the two
        # blocks ran together. The gap is where panel b's height should go.
        panel.spacing.y = unit(5, "mm"),
        plot.margin = margin(1, 1, 1, 1))
# 210 mm, not 112: at 112 the seventeen rotated gene names sat 5 px apart
# in 14.85 px type and ran straight through one another. The composite
# gives this panel far more width, so Figure 1 read correctly while the
# panel on its own was illegible. Figure 1 captures the ggplot and lays
# it out itself, so this width changes only the standalone file.
save_panel(p, panel_file(FIG_ID, "b", "markers"), max_width_mm = 260, width_mm = 210, height_mm = 124)
