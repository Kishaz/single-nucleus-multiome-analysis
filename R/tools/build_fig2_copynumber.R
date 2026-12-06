# =============================================================================
# build_fig2_copynumber.R — Figure 2e: the ADIRF loss is not the 10q23 deletion
#
# Purpose:          ADIRF sits 0.9 Mb from PTEN, so the first question anyone
#                   asks of panels b-d is whether the accessibility loss in
#                   4+3 is simply a 10q23 deletion. This panel answers it on
#                   one genomic axis: the copy-number profile of the same men
#                   above, the accessibility of every peak below. The deletion
#                   is a broad shallow trough at 87-89 Mb; ADIRF is a spike at
#                   86.97 Mb, outside it, where copy number is flat.
# Inputs:           results/tables/candidate_region_copy_profile_10q23.csv
#                   results/tables/da_copy_number_confounding_10q23.csv
# Outputs:          results/figures/panels/fig2e_copynumber.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (e). Its file name comes from the registry
# via panel_file(), so the figure can be renumbered by reordering
# config/display_items.csv and nothing here has to change.

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "data_access.R"))
source(file.path(.r, "R", "tools", "fig2_common.R"))
FIG_ID <- "fig:candidate_regions"   # this figure replaces R/35's Figure 5
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork)
                                 library(ggtext); library(GenomicRanges) })
BOOST <- FIG2_BOOST   # set in fig2_common.R, for all six panels at once
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE       * TYPE
PT_A  <- PT_ANNOT      * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE

# PTEN's OWN coordinates, not a window containing it. The first version drew
# R/45's binning window "87.5-88.0 Mb (PTEN)" and labelled it PTEN: five times
# the width of the gene, offset to its left, and it ended just before the
# trough's deepest bin, so the label looked misplaced against the data.
# gene_ranges_hg38() reads the same EnsDb the peak annotation was built from.
.pten <- local({
  g <- gene_ranges_hg38()
  g <- g[which(GenomicRanges::mcols(g)$gene_name == "PTEN")]
  stopifnot("PTEN is not in the annotation" = length(g) >= 1)
  c(min(GenomicRanges::start(g)), max(GenomicRanges::end(g))) / 1e6
})
PTEN_MB  <- .pten
# the region's midpoint, read from its own coordinates rather than typed
ADIRF_MB <- mean(as.numeric(strsplit(HERO_PEAK, "-")[[1]][2:3])) / 1e6

cn <- read.csv(path_tables("candidate_region_copy_profile_10q23.csv"), stringsAsFactors = FALSE) |>
  filter(gleason_group %in% c("3+4", "4+3")) |>
  group_by(gleason_group, bin_mid_mb) |>
  summarise(log2 = median(log2_vs_cohort_median), .groups = "drop") |>
  mutate(grade = factor(gleason_group, levels = c("3+4", "4+3")))

da <- read.csv(path_tables("da_copy_number_confounding_10q23.csv"), stringsAsFactors = FALSE)

# The two shaded bands are the DELETION ITSELF, read off the 4+3 copy profile
# as contiguous runs, not R/45's 87-89 Mb binning window. That window is four
# times the width of the loss and its left edge falls 29 kb from ADIRF, so the
# region appeared to sit against the deletion and could be read as marginally
# deleted. Measured from the data, the loss begins 0.95 Mb to ADIRF's right.
# Each band is the contiguous run of bins AROUND THE DEEPEST BIN that are
# below a depth, so the two nest properly instead of one starting where the
# other does. Taking every bin below a threshold anywhere in the window does
# not nest: isolated dips megabases away drag the edges out.
prof <- cn[cn$grade == "4+3", ]
prof <- prof[order(prof$bin_mid_mb), ]
deepest <- which.min(prof$log2)
run <- function(th) {
  ok <- prof$log2 < th
  stopifnot("the deepest bin is not below this depth" = ok[deepest])
  i <- deepest; while (i > 1 && ok[i - 1]) i <- i - 1
  j <- deepest; while (j < nrow(prof) && ok[j + 1]) j <- j + 1
  c(prof$bin_mid_mb[i], prof$bin_mid_mb[j])
}
# The light band is the whole copy-DEPRESSED stretch around the loss, the
# contiguous run that stays below -0.08; the dark band is the loss itself,
# below -1.0. Two depths rather than one, so the pale band carries the
# shoulders and sits roughly evenly on either side of the dark core (0.30 Mb
# left, 0.40 Mb right) instead of hugging its left edge.
#
# The left boundary is real and steep, not a choice of threshold: copy sits at
# -0.10 to -0.14 all the way to 87.825 and then drops to -0.48, -0.86, -1.87.
# Nothing moves that edge much further left, and nothing should - there is no
# copy loss out towards ADIRF to shade.
loss <- run(-0.08)     # the copy-depressed stretch, shoulder to shoulder
core <- run(-1.0)      # the deletion itself
stopifnot("the bands do not nest" = core[1] >= loss[1] && core[2] <= loss[2])
del  <- loss           # what the panel's guards below refer to
stopifnot("the deletion window is not where R/45 put it" =
            del[1] > 86.9 && del[2] < 89.6,
          "PTEN should overlap the deletion" =
            PTEN_MB[1] < loss[2] && PTEN_MB[2] > loss[1],
          "ADIRF should sit clear of the deletion" = ADIRF_MB < loss[1] - 0.2)
da$hero <- abs(da$mid_mb - ADIRF_MB) < 0.002 & da$FDR < 0.05
stopifnot("the ADIRF peak is not in this scan" = sum(da$hero) == 1,
          "the ADIRF peak should sit OUTSIDE the deletion window" =
            !any(da$in_deletion_window[da$hero]))
XLIM <- range(da$mid_mb)

GCOL <- setNames(unname(pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]), c("3+4", "4+3"))

# PTEN is a gene, so it is marked where it is rather than shaded as a band: it
# straddles the deletion's left edge and a band would say otherwise.
#
# Both tracks carry a label ON that line - *PTEN* at the foot of the copy
# number track, "deletion" at the head of the accessibility track - so a rule
# drawn from -Inf to Inf ran straight through both words. The line is drawn as
# a grob in npc instead, which is the only way to stop it short of a label
# without knowing each track's data limits, since neither sets its own y
# scale. `keep` is the share of the panel height the rule spans, from the
# bottom. Moving the labels was the alternative and a worse one: "deletion" is
# wider in data units than the band it names, so anywhere it clears the rule it
# no longer sits over the band.
pten_rule <- function(keep) annotation_custom(
  grid::linesGrob(x = grid::unit(c(0.5, 0.5), "npc"), y = grid::unit(keep, "npc"),
                  gp = grid::gpar(col = INK, lwd = 0.5 * .pt)),
  xmin = mean(PTEN_MB), xmax = mean(PTEN_MB), ymin = -Inf, ymax = Inf)

band <- function(keep = c(0, 1)) list(
  annotate("rect", xmin = loss[1], xmax = loss[2], ymin = -Inf, ymax = Inf,
           fill = "grey88", colour = NA),
  annotate("rect", xmin = core[1], xmax = core[2], ymin = -Inf, ymax = Inf,
           fill = "grey74", colour = NA),
  pten_rule(keep),
  # read the two tracks down this line: copy number flat, accessibility gone
  annotate("segment", x = ADIRF_MB, xend = ADIRF_MB, y = -Inf, yend = Inf,
           colour = ACCENT, linetype = "dotted", linewidth = 0.6))

p_cn <- ggplot(cn, aes(bin_mid_mb, log2, colour = grade)) +
  band(keep = c(0.22, 1)) +        # *PTEN* sits in the bottom 22%
  geom_hline(yintercept = 0, linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = GCOL, name = NULL) +
  coord_cartesian(xlim = XLIM, expand = FALSE) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
  # PTEN names the darker band, in the track with room for it.
  #
  # The label is knocked out in white because it sits where the 4+3 trace
  # reaches the floor of the deletion - the gene is at the deletion, which is
  # the whole point of marking it there, so the word and the line cannot help
  # meeting. The box hides a few millimetres of ONE trace at its minimum, where
  # the reading is that it has bottomed out rather than any particular value,
  # and both shoulders of the dip stay visible on either side. The padding is
  # sideways only: taller and the box reaches the axis line below.
  annotate("richtext", x = mean(PTEN_MB), y = -Inf, label = "*PTEN*", vjust = -0.35,
           size = PT_A * PANEL_TYPE_SCALE / .pt, family = PUB_FONT, text.colour = INK,
           fill = "white", label.colour = NA,
           label.padding = unit(c(0, 0.5, 0, 0.5), "mm")) +
  # Subscript by plotmath, not the character U+2082: Helvetica has no glyph for
  # it and the substitute the renderer finds has an open tail instead of a base
  # bar, so the "2" printed looking cut in half. join_svg_text() merges the runs
  # plotmath emits, so the label still edits as one sentence.
  labs(x = NULL, y = expression(atop("DNA copy", "(log"[2] * ")"))) +
  theme_publication() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = PT_A, colour = INK),
        axis.title.y = element_text(size = PT_AT, colour = INK),
        # the grade key is the only thing naming the two traces, so it is set
        # in body type rather than annotation type, and its key lines are drawn
        # heavier than the traces: a 0.8 line in an 8 mm key reads as a dash
        legend.position = "top", legend.text = element_text(size = PT_B, colour = INK),
        legend.key.width = unit(8, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.8)))

p_da <- ggplot(da, aes(mid_mb, logFC)) +
  band(keep = c(0, 0.86)) +        # "deletion" sits in the top 14%
  geom_hline(yintercept = 0, linetype = "dashed", colour = MUTED, linewidth = 0.4) +
  # black, not grey: the two shaded bands are grey, and a grey point beside
  # them reads as part of the shading rather than as a measured region
  geom_point(data = ~ dplyr::filter(.x, !hero), colour = INK, size = 1.5,
             alpha = 0.75, stroke = 0) +
  geom_point(data = ~ dplyr::filter(.x, hero), shape = 21, size = 5.4,
             fill = ACCENT, colour = "white", stroke = 1.0) +
  # the dark band says what it is, so the two greys need no key
  annotate("text", x = mean(core), y = Inf, label = "deletion", vjust = 1.4,
           size = PT_A * PANEL_TYPE_SCALE / .pt, family = PUB_FONT, colour = INK) +
  annotate("richtext", x = ADIRF_MB, y = da$logFC[da$hero], label = sprintf("*%s*", HERO_GENE),
           hjust = 1.12, vjust = 0.4, size = PT_A * PANEL_TYPE_SCALE / .pt,
           family = PUB_FONT, text.colour = INK, fill = NA, label.colour = NA,
           label.padding = unit(rep(0, 4), "pt")) +
  coord_cartesian(xlim = XLIM, expand = FALSE,
                  ylim = c(min(da$logFC) - 0.45, max(da$logFC) + 0.25)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4)) +
  labs(x = "chr10 position (Mb)",
       y = expression(atop("Luminal accessibility", "4+3 vs 3+4 (log"[2] * ")"))) +
  theme_publication() +
  theme(axis.text = element_text(size = PT_A, colour = INK),
        axis.title = element_text(size = PT_AT, colour = INK))

p <- (p_cn / p_da) + plot_layout(heights = c(0.72, 1))
save_panel(p, panel_file(FIG_ID, "e", "copynumber"), width_mm = 150, height_mm = 116,
           max_width_mm = 200, max_height_mm = 200)
