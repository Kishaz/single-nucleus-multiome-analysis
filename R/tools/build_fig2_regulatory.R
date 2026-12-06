# =============================================================================
# build_fig2_regulatory.R — Figure 2f: what kind of element the region is
#
# Purpose:          The ADIRF region is not just a place where accessibility
#                   differs; it is an active, androgen-receptor-bound prostate
#                   regulatory element. Public prostate ChIP tracks are scored
#                   against their own reference regions, so the panel says
#                   where each region sits in each mark's distribution.
# Inputs:           results/tables/candidate_region_chip_annotation.csv
#                   results/tables/robust_differential_peaks.csv
# Outputs:          results/figures/panels/fig2f_regulatory.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (f). Its file name comes from the registry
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

CONTEXT <- "promoter"                                  # the one reference set
MARK    <- c(H3K27AC = "H3K27ac", AR = "AR")           # the two explainable marks
# the column head says what the mark means, so the panel does not depend on a
# reader knowing that H3K27ac stands for active chromatin
GLOSS   <- c(H3K27AC = "Active chromatin", AR = "Androgen receptor")

rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
raw <- read.csv(path_tables("candidate_region_chip_annotation.csv"), stringsAsFactors = FALSE)

d <- raw |>
  filter(context == CONTEXT, mark %in% names(MARK)) |>
  mutate(gene = peak_gene_label(peak, sub(";.*", "", rob$assigned_gene[match(peak, rob$peak)])),
         hero = gene == HERO_GENE,
         pct  = median_percentile_vs_reference)

# the matrix is only readable if every cell shares one reference set and every
# region carries both marks
stopifnot("ADIRF is not a promoter region in the ChIP annotation" = any(d$hero),
          "more than one reference context survived the filter"   = n_distinct(d$context) == 1L,
          "a region is missing one of the two marks" =
            all(table(d$gene, d$mark) == 1L),
          "the hero region's percentiles moved" =
            all(abs(sort(d$pct[d$hero]) - c(89.5, 89.8)) < 0.05))

# hero first, then by how active the region is
ord <- d |> filter(mark == "H3K27AC") |> arrange(!hero, desc(pct)) |> pull(gene)
d$gene <- factor(d$gene, levels = rev(ord))
# the column says how many tracks its median is taken over: a median of 18 and
# a median of 32 should not be compared silently
ntr <- d |> distinct(mark, n_tracks)
d$mark <- factor(d$mark, levels = names(MARK),
                 labels = sprintf("%s\n%s\n(%d tracks)", MARK[names(MARK)],
                                  GLOSS[names(MARK)],
                                  ntr$n_tracks[match(names(MARK), ntr$mark)]))
# gene labels: every gene italic, the hero also bold and in the accent it
# carries elsewhere in the figure
ylab <- setNames(ifelse(rev(ord) == HERO_GENE,
                        sprintf("<span style='color:%s'>***%s***</span>", ACCENT, rev(ord)),
                        sprintf("*%s*", rev(ord))), rev(ord))

p <- ggplot(d, aes(mark, gene)) +
  geom_tile(aes(fill = pct), colour = "white", linewidth = 1.2) +
  geom_text(aes(label = sprintf("%.0f", pct), colour = pct > 55),
            size = PT_A * PANEL_TYPE_SCALE / .pt, family = PUB_FONT) +
  scale_fill_gradient(low = "grey92", high = "#3F3F3F", limits = c(0, 100),
                      # One line, as asked, and therefore short: the key sits
                      # in a column about 137 mm wide in the composite, and
                      # "Percentile against reference promoters" on one line
                      # overhangs it. What the percentile is measured against
                      # is said by the caption and by the column heads.
                      name = "Percentile",
                      breaks = c(0, 50, 100)) +
  scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "white"), guide = "none") +
  scale_y_discrete(labels = ylab) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(axis.text.y = element_markdown(size = PT_B, colour = INK),
        # the column heads carry the panel, so they go up to body size
        axis.text.x.top = element_text(size = PT_B, colour = INK, lineheight = 1.15),
        axis.ticks = element_blank(), panel.border = element_blank(),
        panel.grid = element_blank(),
        legend.position = "bottom", legend.key.height = unit(3.2, "mm"),
        legend.key.width = unit(12, "mm"),
        # The title goes ABOVE the bar, not beside it. Beside it, the
        # bar's first break label (0) sits half its own width left of the
        # bar's left end, which is exactly where the title ends, and the
        # two run together as the type grows - a gap on the title only
        # moves both of them.
        legend.title.position = "top",
        legend.title = element_text(size = PT_A, colour = INK, hjust = 0.5),
        legend.text = element_text(size = PT_A, colour = INK),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "mm"),
        plot.margin = margin(2, 3, 2, 2, "mm"))

save_panel(p, panel_file(FIG_ID, "f", "regulatory"), width_mm = 140, height_mm = 104,
           max_width_mm = 200, max_height_mm = 200)
