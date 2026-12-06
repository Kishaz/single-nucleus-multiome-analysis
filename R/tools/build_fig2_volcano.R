# =============================================================================
# build_fig2_volcano.R — Figure 2a: where the six regions came from
#
# Purpose:          The whole differential-accessibility test in one picture.
#                   195,941 peaks tested across seven compartments; six pass
#                   FDR < 0.05. Showing the cloud is what makes "sparse" a
#                   result rather than an assertion, and it is where every
#                   later panel of this figure starts.
# Inputs:           results/tables/da_pseudobulk_<cell type>.csv
#                   results/tables/candidate_region_grade_separation.csv
# Outputs:          results/figures/panels/fig2a_volcano.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (a). Its file name comes from the registry
# via panel_file(), so the figure can be renumbered by reordering
# config/display_items.csv and nothing here has to change.

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "tools", "fig2_common.R"))
FIG_ID <- "fig:candidate_regions"   # this figure replaces R/35's Figure 5
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggrepel) })
BOOST <- FIG2_BOOST   # set in fig2_common.R, for all six panels at once
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE       * TYPE
PT_A  <- PT_ANNOT      * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE

CTS <- c("luminal_epithelial_KLK3", "basal_epithelial", "club_epithelial",
         "endothelial", "fibroblast", "myeloid", "t_cell")
da <- bind_rows(lapply(CTS, function(ct) {
  f <- path_tables(paste0("da_pseudobulk_", ct, ".csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, stringsAsFactors = FALSE) |>
    select(peak, logFC, PValue, FDR) |> mutate(cell_type = ct)
}))
stopifnot(nrow(da) > 1e5)
sep <- read.csv(path_tables("candidate_region_grade_separation.csv"), stringsAsFactors = FALSE)
# the chr10 region is the ADIRF locus; see fig2_common.R for why the
# tables call it ADIRF-AS1 and the panels do not
da$gene <- peak_gene_label(da$peak, sep$expression_gene[match(da$peak, sep$peak)])
da$sig  <- da$FDR < 0.05
hit <- da[da$sig, ]
stopifnot("the six regions are not six" = nrow(hit) == 6)
message("    ", format(nrow(da), big.mark = ","), " peaks, ", nrow(hit), " at FDR < 0.05")

hit$ct_lab <- short_ct(hit$cell_type)
# the FDR 0.05 line, drawn where it actually falls on this axis
cut_y <- -log10(0.05)

ON_RULE   <- 0.15      # a point this close to the cut counts as on the rule
RULE_PUSH <- 0.42      # how far below the rule its label starts, in -log10 FDR

p <- ggplot(da, aes(logFC, -log10(FDR))) +
  ggrastr::rasterise(
    geom_point(data = ~ dplyr::filter(.x, !sig), colour = "grey62", size = 0.9,
               alpha = 0.5, stroke = 0), dpi = 600) +
  geom_hline(yintercept = cut_y, linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  # white stroke and larger, matching the other panels: PER1 and KLF6 sit
  # almost on top of each other and a dark ring merged them. The grey cloud
  # above keeps no stroke at all - at 195,941 points a ring each would be a
  # second, brighter cloud, and those points are a backdrop, not readings.
  geom_point(data = hit, aes(fill = ct_lab), shape = 21, size = 5.4,
             colour = "white", stroke = 1.0) +
  # ggrepel repels a label from points and from other labels, but it cannot
  # see the threshold rule, and KLF6's own point sits on it: the dashes ran
  # through the word. A point within ON_RULE of the cut has its label pushed
  # below the line to start with, and repel settles it from there. The push is
  # computed from the geometry rather than from a list of gene names, because
  # an offset keyed by label text silently becomes NA the day a gene is
  # renamed in one place and not the other.
  geom_text_repel(data = hit, aes(label = gene), fontface = "italic",
                  nudge_y = ifelse(abs(-log10(hit$FDR) - cut_y) < ON_RULE, -RULE_PUSH, 0),
                  size = PT_A * PANEL_TYPE_SCALE / .pt, family = PUB_FONT, colour = INK,
                  min.segment.length = 0, segment.colour = MUTED, segment.size = 0.35,
                  box.padding = 0.55, point.padding = 0.35, seed = PROJECT_SEED,
                  max.overlaps = Inf) +
  scale_fill_manual(values = setNames(unname(pal_cell_type()[hit$cell_type]), hit$ct_lab),
                    name = NULL, breaks = unique(hit$ct_lab)) +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.10))) +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
  # Subscript by plotmath, not the character U+2082: Helvetica has no glyph for
  # it and the substitute the renderer finds has an open tail instead of a base
  # bar, so the "2" printed looking cut in half. join_svg_text() merges the runs
  # plotmath emits, so the label still edits as one sentence.
  # The direction line under the axis is gone: "4+3 vs 3+4" already says which
  # way the axis runs, and spelling it out again was redundant.
  labs(x = expression("Chromatin accessibility, 4+3 vs 3+4 (log"[2] * ")"),
       y = expression("\u2212log"[10] ~ "FDR")) +
  theme_publication() +
  theme(axis.text = element_text(size = PT_A, colour = INK),
        axis.title = element_text(size = PT_AT, colour = INK),
        legend.position = "top", legend.text = element_text(size = PT_A, colour = INK),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(size = 4.4, stroke = 0.7)))

save_panel(p, panel_file(FIG_ID, "a", "volcano"), width_mm = 140, height_mm = 124,
           max_width_mm = 200, max_height_mm = 200)
