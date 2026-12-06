# =============================================================================
# build_fig2_selection.R — Figure 2b: why ADIRF, out of the six
#
# Purpose:          Panel a says six regions passed FDR < 0.05. This panel
#                   says why one of them carries the paper, by showing the
#                   measurement itself: every patient's accessibility at each
#                   region, split by grade. ADIRF separates the grades by far
#                   the widest margin - five 3+4 men above 4.2, five 4+3 men
#                   below 2.6, a gap of 1.75 log2 wider than either group's
#                   own spread. LNPEP separates too but by 0.07 log2; the
#                   other four interleave. Nothing has to be asserted here;
#                   the reader sees it.
#
#   TERMS: the six are REGIONS (differentially accessible peaks, median 501
#   bp). Five sit in promoters and NTNG2 in a gene body, so "promoter" would
#   be wrong as the collective term. "The ADIRF locus" names the neighbourhood
#   around the chr10 region and is used for that one only, as the draft
#   defines it: "We refer to this region as the ADIRF locus."
# Inputs:           results/tables/candidate_region_patient_values.csv
# Outputs:          results/figures/panels/fig2b_selection.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (b). Its file name comes from the registry
# via panel_file(), so the figure can be renumbered by reordering
# config/display_items.csv and nothing here has to change.

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "tools", "fig2_common.R"))
FIG_ID <- "fig:candidate_regions"   # this figure replaces R/35's Figure 5
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggtext) })
BOOST <- FIG2_BOOST   # set in fig2_common.R, for all six panels at once
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE       * TYPE
PT_A  <- PT_ANNOT      * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE

d <- read.csv(path_tables("candidate_region_patient_values.csv"), stringsAsFactors = FALSE) |>
  mutate(gene  = peak_gene_label(peak, sub(";.*", "", gene)),
         ct    = short_ct(cell_type),
         grade = factor(sub("^Gleason ", "", pretty_label(grade)), levels = c("3+4", "4+3")))
stopifnot("ADIRF is not among the regions" = any(d$gene == HERO_GENE),
          "expected ten patients per region" = all(table(d$gene) == 10))

# Order by the SIZE OF THE GAP between the two grades, in log2 units: the
# distance between the groups if they do not overlap, negative if they do.
# Measured either way round, because a region may separate in either
# direction. An earlier version divided the gap by the region's own spread,
# which ranked LNPEP first - it separates too, but by 0.07 log2 against
# ADIRF's 1.75 - and buried the region the panel exists to justify.
gap <- d |> group_by(gene) |>
  summarise(up = min(log2_cpm[grade == "3+4"]) - max(log2_cpm[grade == "4+3"]),
            dn = min(log2_cpm[grade == "4+3"]) - max(log2_cpm[grade == "3+4"]),
            sep = pmax(up, dn), .groups = "drop") |>
  arrange(desc(sep))
d$gene <- factor(d$gene, levels = gap$gene)
d$hero <- d$gene == HERO_GENE
# gene over compartment: on one line "LNPEP . Endothelial" was wider than
# its facet and the strip was trimmed
strip <- setNames(sprintf("*%s*<br>%s", gap$gene,
                          d$ct[match(gap$gene, d$gene)]), gap$gene)

p <- ggplot(d, aes(grade, log2_cpm)) +
  # the group mean first, so the patients sit on top of it
  # fatten controls the crossbar's middle line; at 0 the mean was invisible
  stat_summary(fun = mean, geom = "crossbar", width = 0.56, linewidth = 0.45,
               colour = MUTED, fatten = 1.8) +
  # white stroke and larger, as in the other panels: patients at similar
  # values touch inside a facet this narrow, and a white ring keeps ten
  # readings countable when the figure is reduced
  geom_point(aes(fill = grade), shape = 21, size = 4.3, colour = "white", stroke = 0.9,
             position = position_jitter(width = 0.13, height = 0, seed = PROJECT_SEED)) +
  facet_wrap(~ gene, ncol = 3, scales = "free_y",
             labeller = labeller(gene = strip)) +
  scale_fill_manual(values = setNames(unname(pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]),
                                      c("3+4", "4+3")), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.12)),
                     breaks = scales::pretty_breaks(n = 3)) +
  # Subscript by plotmath, not the character U+2082: Helvetica has no glyph for
  # it and the substitute the renderer finds has an open tail instead of a base
  # bar, so the "2" printed looking cut in half. join_svg_text() merges the runs
  # plotmath emits, so the label still edits as one sentence.
  labs(x = NULL, y = expression("Chromatin accessibility (log"[2] * " CPM)")) +
  theme_publication() +
  theme(axis.text = element_text(size = PT_A, colour = INK),
        axis.title.y = element_text(size = PT_AT, colour = INK),
        strip.text = element_markdown(size = PT_A, colour = INK, lineheight = 1.1),
        panel.spacing.x = unit(3.5, "mm"), panel.spacing.y = unit(3.5, "mm"))

save_panel(p, panel_file(FIG_ID, "b", "selection"), width_mm = 168, height_mm = 124,
           max_width_mm = 220, max_height_mm = 200)
