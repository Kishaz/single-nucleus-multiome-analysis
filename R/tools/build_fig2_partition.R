# =============================================================================
# build_fig2_partition.R — Figure 2a: what the grade split does to each modality
#
# Purpose:          The patient-partition result. Every balanced division of
#                   the ten patients (126 of them) is scored, and the real
#                   grade split is shown against that null, one facet per
#                   modality. The left half is the result; the right half is
#                   the reason it cannot be read at face value.
# Inputs:           results/tables/program_block_null.csv
#                   results/tables/rna_shift_axis_associations.csv
# Outputs:          results/figures/panels/fig2a_partition.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# STAGING, NOT YET A DISPLAY ITEM.
#
# WHY THE RIGHT HALF IS HERE
#   Shown alone, the left half says the opposite of this figure's title: the
#   grade split is an outlier for RNA (luminal proliferation, programs chosen
#   by rule) and is unremarkable for ATAC in every block. A reader who only
#   looks at the picture would conclude the grade difference is
#   transcriptional. The right half is the control that settles it: the same
#   luminal RNA axis tracks mitochondrial fraction, stage and library depth
#   MORE strongly than it tracks grade, and within grade the depth metrics
#   dominate outright. The transcriptome shift is real and is not clean, which
#   is why the rest of the figure is about chromatin.
# No P-values are printed on the panel; they are in the supplementary table.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
BOOST <- 1.65
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE       * TYPE
PT_A  <- PT_ANNOT      * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE
tbl <- function(f) read.csv(path_tables(f), stringsAsFactors = FALSE)

# ---- left: the real split against every other balanced split ---------------
# wrapped, not shortened: set on one line these names took so much of the
# panel that the two facets' tick labels ran into each other
BLOCK <- c(luminal_proliferation             = "Luminal\nproliferation",
           luminal_androgen_response         = "Luminal androgen\nresponse",
           programmes_chosen_by_rule         = "Programs chosen\nby rule",
           inflammation_and_immune_signaling = "Inflammation and\nimmune signaling")
nul <- tbl("program_block_null.csv") |>
  filter(block %in% names(BLOCK)) |>
  mutate(block    = factor(BLOCK[block], levels = rev(BLOCK)),
         modality = factor(modality, levels = c("RNA", "ATAC")),
         what     = ifelse(is_grade_split, "Gleason 3+4 vs 4+3", "Other balanced splits"))
WHAT <- c("Gleason 3+4 vs 4+3", "Other balanced splits")
nul$what <- factor(nul$what, levels = WHAT)

p_null <- ggplot(nul, aes(abs_difference, block)) +
  geom_point(data = ~ filter(.x, !is_grade_split),
             aes(shape = what, colour = what, fill = what), size = 0.85, alpha = 0.45,
             position = position_jitter(height = 0.2, width = 0, seed = PROJECT_SEED)) +
  geom_point(data = ~ filter(.x, is_grade_split),
             aes(shape = what, colour = what, fill = what), size = 3.1, stroke = 0.4) +
  facet_wrap(~ modality, ncol = 2) +
  scale_shape_manual(values = c(23, 16), name = NULL, drop = FALSE) +
  scale_fill_manual(values = c(ACCENT, NEUTRAL), name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(INK, NEUTRAL), name = NULL, drop = FALSE) +
  # three breaks: at this type size the default density collided facet to facet
  scale_x_continuous(expand = expansion(mult = c(0.04, 0.07)),
                     breaks = scales::pretty_breaks(n = 2)) +
  labs(x = "Absolute difference in\nmean program score", y = NULL) +
  theme_publication() +
  theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0.8, "mm"),
        legend.text = element_text(size = PT_A, colour = INK),
        axis.text.y = element_text(size = PT_A, colour = INK, lineheight = 0.95),
        axis.text.x = element_text(size = PT_A, colour = INK),
        axis.title.x = element_text(size = PT_AT, colour = INK),
        strip.text = element_text(size = PT_B, colour = INK, face = "bold"),
        panel.spacing.x = unit(4, "mm")) +
  guides(shape = guide_legend(override.aes = list(size = c(3.1, 1.6), alpha = 1)))

# ---- right: what that same RNA axis is actually ordered by ------------------
VAR <- c(percent_mitochondrial = "Mitochondrial fraction", stage_T3 = "Stage T3",
         nCount_RNA = "Library size", nFeature_RNA = "Genes detected",
         decontx_contamination = "Ambient contamination", grade_4plus3 = "Gleason 4+3",
         TSS_enrichment = "TSS enrichment", fraction_in_peaks = "Fraction in peaks",
         total_fragments = "ATAC fragments", age = "Age",
         nucleosome_signal = "Nucleosome signal")
ax <- tbl("rna_shift_axis_associations.csv") |>
  filter(modality == "RNA", cell_type == "luminal_epithelial_KLK3", axis == "pc1",
         variable %in% names(VAR)) |>
  mutate(is_grade = variable == "grade_4plus3")
# strongest correlate at the top, so where grade falls is the point of the bar
ax$lab <- factor(VAR[ax$variable], levels = VAR[ax$variable][order(abs(ax$spearman_rho))])

p_axis <- ggplot(ax, aes(abs(spearman_rho), lab, fill = is_grade)) +
  geom_col(width = 0.68) +
  scale_fill_manual(values = c(`FALSE` = NEUTRAL, `TRUE` = ACCENT), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06)), limits = c(0, NA),
                     breaks = scales::pretty_breaks(n = 3)) +
  # no panel title: it ran 206 px wider than the panel and was trimmed. What
  # this half shows belongs in the caption, not squeezed over the bars.
  # spelled out, not "|rho|": in Helvetica a rho reads as a p, and a
  # "|p|" on an axis will be taken for a P-value
  labs(x = "|Correlation| with\nluminal RNA PC1", y = NULL) +
  theme_publication() +
  theme(axis.text.y = element_text(size = PT_A, colour = INK),
        axis.text.x = element_text(size = PT_A, colour = INK),
        axis.title.x = element_text(size = PT_AT, colour = INK),
        panel.grid.major.y = element_blank())

p <- (p_null | p_axis) + plot_layout(widths = c(1.45, 1))
save_panel(p, "fig2a_partition", width_mm = 220, height_mm = 104,
           max_width_mm = 240, max_height_mm = 160)
