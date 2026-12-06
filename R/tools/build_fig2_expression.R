# =============================================================================
# build_fig2_expression.R — Figure 2d: the chromatin change reaches the RNA
#
# Purpose:          Per-patient accessibility at the ADIRF region against
#                   per-patient expression at the locus. Ten patients, five
#                   per grade. The 3+4 men sit high on both axes and the 4+3
#                   men low on both: the regional chromatin difference of
#                   panels b and c is carried through to transcript.
# Inputs:           results/tables/candidate_region_patient_values.csv
# Outputs:          results/figures/panels/fig2d_expression.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (d). Its file name comes from the registry
# via panel_file(), so the figure can be renumbered by reordering
# config/display_items.csv and nothing here has to change.

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "tools", "fig2_common.R"))
FIG_ID <- "fig:candidate_regions"   # this figure replaces R/35's Figure 5
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })
BOOST <- FIG2_BOOST   # set in fig2_common.R, for all six panels at once
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE       * TYPE
PT_A  <- PT_ANNOT      * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE

d <- read.csv(path_tables("candidate_region_patient_values.csv"), stringsAsFactors = FALSE) |>
  filter(peak == HERO_PEAK) |>
  mutate(grade = factor(sub("^Gleason ", "", pretty_label(grade)), levels = c("3+4", "4+3")))
stopifnot("expected ten patients" = nrow(d) == 10,
          # the guard for the note above: if this table's expression column
          # ever stops being the antisense, the caption's claim changes too
          "the expression column is no longer ADIRF-AS1" =
            all(d$expression_gene == adirf_label("antisense")))

rho <- cor(d$log2_cpm, d$expression_log2_cpm, method = "spearman")
message("    Spearman rho = ", round(rho, 3), "  (plotted: ", unique(d$expression_gene),
        ", labelled: ", HERO_GENE, ")")

p <- ggplot(d, aes(log2_cpm, expression_log2_cpm)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = INK, linetype = "dotted", linewidth = 0.6) +
  # white stroke, not black: four of the ten points sit close enough to
  # touch, and a white ring separates them where a dark one merged them
  # into a blob. Larger too, so they survive the figure being reduced.
  geom_point(aes(fill = grade), shape = 21, size = 5.4, colour = "white", stroke = 1.0) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.5,
           label = sprintf("Spearman ρ = %.2f", rho),
           size = PT_A * PANEL_TYPE_SCALE / .pt, family = PUB_FONT, colour = INK) +
  scale_fill_manual(values = setNames(unname(pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]),
                                      c("3+4", "4+3")), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.10))) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.16))) +
  # The subscript is drawn by plotmath, not by the character U+2082: Helvetica
  # has no glyph for it, the substitute the renderer finds has an open tail
  # instead of a base bar, and the "2" came out looking cut in half. bquote()
  # uses the font's own digit, reduced and lowered. join_svg_text() in
  # save_panel() merges the runs plotmath emits back into one text object, so
  # the label still edits as a sentence in Inkscape.
  labs(x = bquote(.(HERO_GENE) ~ "region accessibility (log"[2] * " CPM)"),
       y = bquote(.(HERO_GENE) ~ "expression (log"[2] * " CPM)")) +
  theme_publication() +
  theme(axis.text = element_text(size = PT_A, colour = INK),
        axis.title = element_text(size = PT_AT, colour = INK),
        legend.position = "top", legend.text = element_text(size = PT_A, colour = INK),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) +
  guides(fill = guide_legend(override.aes = list(size = 4.4, stroke = 0.7)))

save_panel(p, panel_file(FIG_ID, "d", "expression"), width_mm = 124, height_mm = 112,
           max_width_mm = 200, max_height_mm = 200)
