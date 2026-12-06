# =============================================================================
# build_fig1b_atlas.R — Figure 1b: the atlas and what it is made of
#
# Purpose:          The cell types the atlas resolves, and how much of each
#                   patient they account for. The bars are faceted by cell type
#                   and coloured by grade, so "composition is comparable
#                   between the grades" is something the reader sees rather
#                   than something the text asserts.
# Inputs:           results/_objects/multiome_final.rds   (UMAP embedding)
#                   results/tables/cell_type_annotation.csv
# Outputs:          results/figures/panels/fig1b_atlas.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# STAGING, NOT YET A DISPLAY ITEM — same position as build_cohort_wheel.R.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
FIG_ID <- "fig:design"   # the merged Figure 1: design, atlas and populations
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork)
                                 library(Seurat); library(ggtext); library(ggrepel) })
BOOST  <- 1.65
TYPE   <- BOOST / PANEL_TYPE_SCALE          # print at the PT_ values themselves
PT_B   <- PT_BASE       * TYPE
PT_A   <- PT_ANNOT      * TYPE
PT_AT  <- PT_AXIS_TITLE * TYPE
tbl <- function(f, dir = path_tables) read.csv(dir(f), stringsAsFactors = FALSE)

# ---- a. the map -------------------------------------------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
emb <- Embeddings(obj, "umap_align")
md  <- data.frame(UMAP1 = emb[, 1], UMAP2 = emb[, 2],
                  cell_type = obj$cell_type_reviewed, stringsAsFactors = FALSE)
rm(obj); invisible(gc(verbose = FALSE))
set.seed(PROJECT_SEED); md <- md[sample(nrow(md)), ]
cat(sprintf("nuclei on the map: %s across %d cell types\n",
            format(nrow(md), big.mark = ","), length(unique(md$cell_type))))

lab <- md |> group_by(cell_type) |>
  summarise(UMAP1 = median(UMAP1), UMAP2 = median(UMAP2), .groups = "drop") |>
  mutate(txt = short_ct(cell_type))
# The label was drawn at the cluster's median, so it sat ON the cluster and hid
# the nuclei it names. geom_label_repel only repels labels from each other, not
# from the point cloud, and a 0.6 mm box padding barely moved them. Each label
# is therefore pushed radially OUTWARD from the centre of the embedding, far
# enough to clear its own cluster, and min.segment.length = 0 draws the leader
# back to the cluster it belongs to.
.ctr <- c(median(md$UMAP1), median(md$UMAP2))
.rng <- c(diff(range(md$UMAP1)), diff(range(md$UMAP2)))
# The push is sized to EACH cluster, not fixed: one distance for all of them
# cleared the small clusters and left Luminal, which is far larger than the
# rest, with its label still on top of its own nuclei. Half-extent is taken
# between the 5th and 95th centiles so a few stray nuclei do not set it.
.ext <- md |> group_by(cell_type) |>
  summarise(.rx = diff(stats::quantile(UMAP1, c(0.05, 0.95))) / 2,
            .ry = diff(stats::quantile(UMAP2, c(0.05, 0.95))) / 2, .groups = "drop")
lab <- lab |> left_join(.ext, by = "cell_type") |>
  mutate(.dx = UMAP1 - .ctr[1], .dy = UMAP2 - .ctr[2],
         .m  = pmax(sqrt(.dx^2 + .dy^2), 1e-6),
         .nx = .dx / .m * (.rng[1] * 0.07 + .rx * 0.95),
         .ny = .dy / .m * (.rng[2] * 0.07 + .ry * 0.95))
p_umap <- ggplot(md, aes(UMAP1, UMAP2, colour = cell_type)) +
  geom_point(size = 1.05, alpha = 0.95, stroke = 0) +
  geom_label_repel(data = lab, aes(label = txt, colour = cell_type),
                   size = PT_BASE * BOOST / .pt, family = PUB_FONT, fontface = "bold",
                   fill = alpha("white", 0.78), label.size = 0,
                   nudge_x = lab$.nx, nudge_y = lab$.ny,
                   label.padding = unit(0.8, "mm"), box.padding = unit(1.6, "mm"),
                   point.padding = unit(1.2, "mm"), force = 6,
                   min.segment.length = 0, segment.size = 0.3, segment.colour = "grey45",
                   seed = PROJECT_SEED, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = CT, labels = pretty_md,
                      breaks = intersect(names(CT), unique(md$cell_type))) +
  # Room at the rim for the nudged labels: without it the lower clusters' labels
  # were pushed off the panel and landed on the UMAP 1 axis title.
  scale_x_continuous(expand = ggplot2::expansion(mult = 0.11)) +
  scale_y_continuous(expand = ggplot2::expansion(mult = c(0.14, 0.08))) +
  labs(colour = NULL) + theme_publication() + umap_corner(md$UMAP1, md$UMAP2, size = PT_ANNOT * BOOST) +
  theme(legend.position = "none",
        # matches the hand-adjusted layout: the square map is centred in its
        # cell, so a bottom margin lifts it by half that amount (11.1 mm)
        plot.margin = margin(1, 1, 22.2 * 2.845, 1))

# ---- b. what each patient is made of, one facet per cell type ---------------
comp <- tbl("cell_type_annotation.csv") |>
  mutate(cell_type = factor(cell_type_reviewed, levels = names(CT)),
         grade = factor(sub("^Gleason ", "", pretty_label(gleason_group)),
                        levels = c("3+4", "4+3", "4+5")))
ord <- comp |> distinct(sample_id, grade) |> arrange(grade, sample_id)
comp$sample_id <- factor(comp$sample_id, levels = ord$sample_id)
GPAL <- setNames(c(unname(pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]), "grey65"),
                 c("Gleason 3+4", "Gleason 4+3", "Gleason 4+5"))
p_bars <- ggplot(comp, aes(sample_id, 100 * fraction, fill = cell_type)) +
  geom_col(width = 0.8) +
  facet_grid(cols = vars(grade), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = CT, labels = pretty_md, name = NULL,
                    guide = guide_legend(ncol = 1, override.aes = list(size = 2.8))) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 25, 50, 75, 100)) +
  labs(x = NULL, y = "Nuclei (%)") +
  theme_publication() +
  theme(axis.text.x = element_text(size = PT_A, colour = INK, angle = 90,
                                   hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = PT_A, colour = INK),
        axis.title.y = element_text(size = PT_AT, colour = INK,
                                    margin = margin(r = 1)),
        strip.text = element_text(size = PT_B, colour = INK, face = "bold"),
        # the 4+5 facet is one patient wide, so the strip is narrower than the
        # label and "4+5" was being trimmed; let it spill over the panel edge
        strip.clip = "off",
        panel.spacing.x = unit(2, "mm"),
        # The key must grow with the type. At a fixed 3.6 mm the boosted
        # labels were set 13.7 pt apart in 14.6 pt type, so cap height and
        # descender of neighbouring entries very nearly touched. Deriving the
        # row from PT_B keeps the spacing right whatever BOOST becomes.
        legend.position = "right",
        legend.key.width  = unit(3.6, "mm"),
        # PT_B is the pre-scale size; the key has to match the size the text
        # is PRINTED at, which is PT_B * PANEL_TYPE_SCALE. Sizing it from the
        # unscaled PT_B made every row ~30% too tall and pushed "B cell" off
        # the bottom of the panel.
        legend.key.height = unit(PT_B * PANEL_TYPE_SCALE * 0.3528, "mm"),
        legend.key.spacing.y = unit(PT_B * PANEL_TYPE_SCALE * 0.3528 * 0.25, "mm"),
        legend.text = element_markdown(size = PT_B, colour = INK),
        legend.margin = margin(l = 0))

# also emitted singly, so Figure 1 can carry them as its own panels c and d
save_panel(p_umap, panel_file(FIG_ID, "d", "cell_types"), width_mm = 170, height_mm = 185,
           max_width_mm = 240, max_height_mm = 240)
save_panel(p_bars, panel_file(FIG_ID, "c", "composition"), width_mm = 144, height_mm = 76)

fig <- (p_umap | p_bars) +
  plot_layout(widths = c(1.1, 1.4), guides = "collect") &
  theme(legend.position = "right")
save_panel(fig, "fig1b_atlas", width_mm = FIG_W_DOUBLE, height_mm = 74)
