# =============================================================================
# 35_build_figures.R
#
# Purpose:          Every manuscript and supplementary figure, including the
#                   genome-browser tracks. Draws finalised tables; computes no
#                   statistics. The manuscript tables are R/36's.
# Structure:        3 parts, run in order. Each part is self-contained
#                   and re-seeds the random number generator, so it behaves
#                   exactly as it did when it was a separate script; parts hand
#                   results to one another through files, never in memory.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-11
# =============================================================================


# #############################################################################
# PART 1 OF 3: main figures
# #############################################################################

# =============================================================================
# Main figures
#
# Purpose:          Build every manuscript panel INDIVIDUALLY at its final
#                   printed size, then assemble composites from those panels.
# Inputs:           results/tables/*, results/qc/*, results/sensitivity/*,
#                   results/investigations/*
#                   results/_objects/multiome_final.rds  (UMAP coordinates only)
# Outputs:          results/figures/panels/<panel>.{png,svg}     individual
#                   results/figures/manuscript/Figure*.{png,svg}  composites
# Statistical unit: inherited from the tables read; none computed here
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-19
#
# THIS SCRIPT COMPUTES NO STATISTICS, AND TYPES NO NUMBERS. Every value drawn or
# printed is read from a provenance-tracked table; only precomputed UMAP
# coordinates come from the object. R/tools/check_static.R rejects numbers
# typed into panel labels.
#
# THE FIGURES
#   The atlas; what differs between the grades (composition, cell states, the
#   exact null, adjustment, the regions by patient); the candidate regions;
#   the transcriptional shift. The supplementary figures follow the Methods.
#
# PANELS BEFORE COMPOSITES; NO TITLES OR SUBTITLES.
# See R/functions/theme_publication.R for type, colour and sizing rules.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(ggrepel); library(Seurat)
})

panel_dir <- path_figures("panels")
# Start from a clean slate for THIS script's figures: otherwise a panel from an
# earlier layout survives beside the current ones, and the manifest describes
# both. R/tools/rebuild_figures.R sets figures.partial to redraw single figures
# during review; it must leave every other figure in place.
#
# Only this script's own output is cleared, read from the manifest. It used to
# delete every png and svg in these three directories and then the manifest
# itself, which also deleted the figures built by R/tools/build_figure7_addon.R
# and R/tools/build_spatial_map.R and forgot that they had ever existed. Those
# files are not reproducible from this script, so a figure rebuild silently
# destroyed Figure 7 and the spatial panels and left no record of them; it did,
# on 2026-10-19. A figure this script does not write is none of its business.
for (d in c(panel_dir, path_figures("manuscript"), path_figures("supplementary"))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
if (!isTRUE(getOption("figures.partial"))) {
  mine <- figures_written_by()
  unlink(mine)
  forget_figures(mine)
}

GL <- pal_gleason()
check_cell_type_palette(
  read.csv(path_tables("cell_type_annotation.csv"), stringsAsFactors = FALSE)$cell_type_reviewed)

tbl <- function(f, dir = path_tables) read.csv(dir(f), stringsAsFactors = FALSE)
all_s   <- read_samples()
samples <- read_samples(PRIMARY_COHORT)
n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
HALF <- 88

# Patients ordered by grade, then age: the order used in every per-patient panel,
# so the age gradient between the grades is visible wherever patients appear.
grade_rank <- c(gleason_3plus4 = 1, gleason_4plus3 = 2, gleason_4plus5 = 3)
lvl <- all_s$sample_id[order(grade_rank[all_s$gleason_group], all_s$age)]
# The luminal label carries a marker gene, and a gene symbol is italic wherever
# it appears. Rendered by ggtext, so the element using it must be markdown.

# A diverging scale that is not red/blue: ochre - white - plum.
# A scale that means "towards 3+4" must run to the 3+4 colour, so it is built
# from the grade palette itself rather than from named colours, and cannot drift
# from it.
DIVERGE_GRADE <- c(unname(GL[["gleason_4plus3"]]), "white", unname(GL[["gleason_3plus4"]]))
# Quantities with no grade meaning - programme scores, correlations - must not
# borrow the grade colours. Teal, which grade no longer uses, carries them all:
# plum and ochre mean a grade direction wherever they appear, and nothing else
# does. One definition, because three copies of this ramp had drifted apart.
# The ends share a lightness (CIE L* 45), so -1 reads as strongly as +1.
DIVERGE_NEUTRAL <- c("#007C53", "white", "#6A6A6A")
NEUTRAL_RAMP <- colorRampPalette(DIVERGE_NEUTRAL, space = "Lab")(11)

# The no-effect reference - zero difference, 50 per cent balance, a ratio of one
# - is the same black dashed line in every panel. Thresholds keep the orange
# accent, so the two meanings never look alike.
no_effect_v <- function(at = 0) geom_vline(xintercept = at, linetype = "dashed", colour = INK,
                                            linewidth = 0.35)
no_effect_h <- function(at = 0) geom_hline(yintercept = at, linetype = "dashed", colour = INK,
                                            linewidth = 0.35)

# Gene symbols are italic wherever they appear; the cell type beside one stays
# roman. Rendered by ggtext's element_markdown(). The separator is an en space:
# gridtext drops the HTML non-breaking-space entity.
EN <- "\u2002"
#' A UMAP drawn the way every UMAP in this paper is drawn.
#'
#' A square window tight to the embedding - one unit of UMAP 1 is one unit of

gene_md <- function(gene, rest = NULL, sep = EN) {
  g <- paste0("*", gene, "*")
  if (is.null(rest)) g else paste0(g, sep, rest)
}
md_y <- function() theme(axis.text.y = ggtext::element_markdown())

# One way to name the comparison on every axis, and positive always means
# higher in 4+3: ratios read "<measure>, log2 fold change (4+3 vs 3+4)",
# differences "\u0394 <measure> (4+3 \u2212 3+4)", enrichment "NES (4+3 vs 3+4)".
# fc_expr() is a one-line plotmath title; fc_title() is markdown, for titles
# that wrap (use with md_x()); break_contrast puts the contrast on line two.
fc_expr <- function(measure, contrast = "4+3 vs 3+4")
  bquote(.(measure) * ", log"[2] * " fold change (" * .(contrast) * ")")
fc_title <- function(measure, contrast = "4+3 vs 3+4", note = NULL, break_contrast = FALSE)
  paste0(measure, ", log<sub>2</sub> fold change", if (break_contrast) "<br>" else " ",
         "(", contrast, ")", if (!is.null(note)) paste0(if (break_contrast) ", " else "<br>", note))
md_x <- function() theme(axis.title.x = ggtext::element_markdown(lineheight = 1.15))
NES_TITLE <- "NES (4+3 vs 3+4)"

# What the diamond and the grey points mean, in the words both nulls use.
# The name the Results use for this null, so a reader meets one term.
NULL_KEY <- c("Observed (3+4 vs 4+3)", "Exhaustive patient-partition null")

# The candidate regions patient by patient, drawn by Figure 2e and by the
# supplementary regions-by-patient figure from one definition.
# The three with the smallest FDR - an objective rule, not the three that
# validated best (Figure 2e); all six are in the regions-by-patient figure.
STRONGEST <- 3L
rob_tbl <- tbl("robust_differential_peaks.csv")
rob_order <- rob_tbl |> arrange(FDR_full) |> slice_head(n = STRONGEST) |> pull(peak)
# Regions in the order of Table 2 (strongest first), named as in S15, and the
# two organ-confined (pT2) tumors marked, since stage travels with grade here.
pvals <- tbl("candidate_region_patient_values.csv") |>
  left_join(rob_tbl[, c("peak", "FDR_full", "logFC_full", "genomic_context")], by = "peak") |>
  mutate(facet = paste0("*", sub(";.*", "", gene), "*<br>", short_ct(cell_type), ", ", genomic_context),
         stage_lab = ifelse(grepl("^T2", stage), "pT2", "pT3"))
region_order <- pvals |> distinct(peak, facet, FDR_full) |>
  mutate(rank = match(peak, arrange(rob_tbl, FDR_full)$peak)) |> arrange(rank) |> pull(facet)
pvals$facet <- factor(pvals$facet, levels = region_order)
stopifnot(!anyNA(pvals$facet), !anyNA(pvals$stage_lab))

#' A box for the five men of each grade, every man drawn on it, and the
#' significance the analysis actually produced.
#'
#' The box summarises; the points are the evidence. Five observations cannot
#' support a violin, and the bracket carries the FDR of the edgeR
#' quasi-likelihood model across the whole tested peak set - the test the
#' finding rests on - rather than a two-sample test re-run on these ten values,
#' which at five against five could not fall below p = 0.008 however far apart
#' the groups were.
region_boxes <- function(d) {
  # The bracket is the model FDR, read from the table, never a test re-run on
  # the ten points drawn here: those ten are what the model was fitted to, so
  # testing them again would report the selection rather than evidence for it.
  .fdr <- function(q) ifelse(q < 0.001, sprintf("%.1e", q), sprintf("%.3f", q))
  ann <- d |> group_by(facet) |>
    summarise(q = FDR_full[1], top = max(log2_cpm), bot = min(log2_cpm), .groups = "drop") |>
    mutate(rng = top - bot, y = top + 0.13 * rng, ytext = top + 0.20 * rng,
           lab = paste0("FDR ", .fdr(q)))
  ggplot(d, aes(pretty_label(grade), log2_cpm)) +
    geom_boxplot(aes(fill = grade), width = 0.55, linewidth = 0.3, colour = INK,
                 outlier.shape = NA, alpha = 0.35) +
    geom_point(aes(colour = grade, shape = stage_lab), size = 1.7, stroke = 0.7,
               position = position_jitter(width = 0.11, height = 0, seed = PROJECT_SEED)) +
    geom_segment(data = ann, aes(x = 1, xend = 2, y = y, yend = y), inherit.aes = FALSE,
                 linewidth = 0.3, colour = INK) +
    geom_text(data = ann, aes(x = 1.5, y = ytext, label = lab), inherit.aes = FALSE,
              family = PUB_FONT, size = (PT_ANNOT - 1.5) / .pt, colour = INK) +
    scale_fill_manual(values = GL, guide = "none") +
    scale_colour_manual(values = GL, guide = "none") +
    scale_shape_manual(values = c(pT2 = 1, pT3 = 16), name = NULL,
                       labels = c(pT2 = "pT2 (organ-confined)", pT3 = "pT3 (extraprostatic)")) +
    guides(shape = guide_legend(override.aes = list(colour = INK, size = 2))) +
    # Room for the bracket, with the finer breaks kept: the wider range would
    # otherwise coarsen the axis of the panel with the largest spread.
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5),
                       expand = expansion(mult = c(0.08, 0.20))) +
    # The two grades sit further apart than the default, so their labels clear
    # each other in a narrow facet.
    scale_x_discrete(labels = function(x) sub("Gleason ", "", x),
                     expand = expansion(add = 0.45)) +
    labs(x = NULL, y = expression("Accessibility, log"[2] * " CPM")) +
    theme_publication() +
    # A gene name can be wider than a facet in the composite; let it overhang
    # its strip rather than be cut off.
    theme(strip.text = ggtext::element_markdown(size = PT_ANNOT, lineheight = 1.1),
          strip.clip = "off", panel.spacing.x = unit(2.5, "mm"),
          axis.text.x = element_text(size = PT_ANNOT),
          legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = PT_ANNOT))
}
# =============================================================================
# sfig:nuclei_per_patient — Nuclei per patient and cell type
# =============================================================================
# THE ATLAS FIGURE IS NO LONGER DRAWN HERE. Its cell-type map, marker evidence
# and composition bars were redrawn as panels b, c and d of the merged Figure 1,
# which R/57_build_atlas_figure.R assembles from R/tools/build_fig1*.R. What has
# no place in that figure is the per-patient nuclei matrix, which says which
# patient-by-cell-type cells carried enough nuclei to be tested at all. It is
# evidence a reader may want and is kept here, as a supplementary figure of its
# own.
message("\n", display_label("sfig:nuclei_per_patient"), " ...")

comp <- tbl("cell_type_annotation.csv") |>
  mutate(sample_id = factor(sample_id, levels = lvl),
         cell_type_reviewed = factor(cell_type_reviewed, levels = names(CT)))

min_cells <- settings$statistics$min_cells_per_patient_for_inference
rep_tbl <- comp |>
  select(sample_id, cell_type_reviewed, n) |>
  mutate(cell_type_reviewed = droplevels(cell_type_reviewed)) |>
  complete(sample_id, cell_type_reviewed, fill = list(n = 0)) |>
  mutate(enough = n >= min_cells)
p1d <- ggplot(rep_tbl, aes(sample_id, cell_type_reviewed)) +
  geom_tile(aes(fill = log10(n + 1)), colour = "white", linewidth = 0.4) +
  # White on the darkest tiles; below the per-patient minimum stays in the accent.
  # The asterisk, not the colour, is what marks a cell as not tested: the accent
  # alone is a colour-only encoding and is lost in greyscale.
  geom_text(aes(label = ifelse(enough, as.character(n), paste0(n, "*")),
                colour = ifelse(!enough, "low", ifelse(n >= 1000, "dark", "ok"))),
            size = PT_ANNOT / .pt, family = PUB_FONT) +
  # Both the fill and the accent carry meaning, so both are keyed. The fill is
  # log-scaled, so the key is labeled in nuclei rather than in logarithms.
  scale_fill_gradient(low = "grey97", high = "#6A6A6A", name = "Nuclei (log scale)",
                      breaks = log10(c(10, 100, 1000) + 1), labels = c("10", "100", "1k")) +
  scale_colour_manual(values = c(ok = INK, dark = "white", low = ACCENT), name = NULL,
                      # Wrapped: beside the fill key on one line this runs off
                      # the right edge at the house type size.
                      breaks = "low",
                      labels = sprintf("Under %d nuclei:\nnot tested", min_cells)) +
  scale_y_discrete(labels = pretty_md, limits = rev) +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = ggtext::element_markdown(size = PT_AXIS_TEXT),
        legend.position = "bottom", legend.box = "horizontal",
        legend.key.width = unit(3, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.text = element_text(size = PT_ANNOT), legend.title = element_text(size = PT_ANNOT),
        legend.box.spacing = unit(1, "mm")) +
  guides(fill = guide_colourbar(title.position = "top", barwidth = unit(24, "mm"), order = 1),
         colour = guide_legend(override.aes = list(label = "*", size = 2.8), order = 2))
# A one-panel figure, so the panel IS the figure, and both are written - the
# way every other single-panel supplementary figure here writes them (see
# sfig:promoter_baseline). Saving only the panel and
# redirecting it into the supplementary folder left the figure itself never
# written, and put a panel name (S4_nuclei_per_patient) where the registry
# expects a figure name (display_file("sfig:nuclei_per_patient")). save_sup() is the usual
# wrapper for the second line, but it is not defined until much further down.
# FULL WIDTH, NOT HALF. Eleven columns of four-digit counts in 88 mm left no
# room for the house type, so this panel used to set its own at 5.6 pt - and
# because a supplementary figure is placed at its own size, 5.6 pt is what the
# reader got, the smallest type in the paper by two points. The figure has a
# page to itself like every other one, so it takes the page's width and the
# counts are set at PT_ANNOT like everything else.
save_panel(p1d, panel_file("sfig:nuclei_per_patient", "", "nuclei_per_patient"),
           FIG_W_DOUBLE, 110)
save_composite(p1d, display_file("sfig:nuclei_per_patient"), FIG_W_DOUBLE, 110,
               dir = path_figures("supplementary"))

# =============================================================================
# FIGURE sfig:partition_null — panel a, the exhaustive patient-partition null
# Panel a is built here, beside the composition panels it controls. Panel b and
# the composite are further down, where the second tier of the same null is
# drawn, so p2c stays in scope until then.
# =============================================================================
message("\n", display_label("sfig:partition_null"), " panel a ...")

# b. Within the compartments, the states found in the data (Supplementary
# Figures 14 and 18): each robust state's difference in its share of its own
# compartment, with the exact 95% interval.

# Every division of the same ten men, with the grade division marked. A count is
# only interpretable against the counts the cohort produces by chance.
perm_sum <- tbl("permutation_summary.csv") |> filter(set == "primary")
perm_all <- tbl("permutation_statistics.csv") |>
  filter(set == "primary", statistic == "n_fdr05", !is.na(value)) |>
  left_join(tbl("permutation_partitions.csv")[, c("split", "is_grade_split")], by = "split") |>
  mutate(modality = factor(modality, c("RNA", "ATAC", "motif"),
                           c("Genes", "Regions", "Motifs")),
         cell_type = factor(cell_type, levels = rev(names(CT))),
         # What each point is, in words, so the key explains the panel. The
         # diamond is not a summary of the grey points: it is the one division
         # that is the comparison the paper is about.
         what = factor(ifelse(is_grade_split, NULL_KEY[1], NULL_KEY[2]), levels = NULL_KEY))
# The empirical p-values live in Supplementary Table 5, not on the panel.
p2c <- ggplot(perm_all, aes(value, cell_type)) +
  geom_point(data = ~ dplyr::filter(.x, !is_grade_split),
             aes(shape = what, fill = what, colour = what), size = 0.6, alpha = 0.5,
             position = position_jitter(height = 0.2, width = 0.08, seed = PROJECT_SEED)) +
  geom_point(data = ~ dplyr::filter(.x, is_grade_split),
             aes(shape = what, fill = what, colour = what), size = 2.2, stroke = 0.3) +
  # Panel width follows the range, so the three facets share one scale bar even
  # though each has its own axis. Given equal widths, a count of 20 regions and
  # a count of 250 genes sat at the same place on the page.
  facet_grid(~ modality, scales = "free_x", space = "free_x") +
  scale_shape_manual(values = c(23, 16), name = NULL, drop = FALSE) +
  scale_fill_manual(values = c(INK, NEUTRAL), name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(INK, NEUTRAL), name = NULL, drop = FALSE) +
  # Spaced so small counts do not pile their labels on top of one another.
  scale_x_sqrt(expand = expansion(mult = c(0.05, 0.08)), breaks = c(0, 5, 25, 100, 300)) +
  # The observed count in figures where it is not zero. The axis is square-root
  # scaled so that a count of 250 and a count of 3 can share it, which leaves
  # the small counts unreadable by position: the text says six regions, and this
  # is where the reader counts them (3 basal, 1 club, 1 endothelial, 1 luminal).
  geom_text(data = ~ dplyr::filter(.x, is_grade_split, value > 0),
            aes(label = value), hjust = -0.55, vjust = -0.25,
            size = (PT_ANNOT - 1) / .pt, colour = INK, family = PUB_FONT) +
  scale_y_discrete(labels = short_ct) +
  labs(x = "Features significant at FDR < 0.05 (square-root scale)", y = NULL) +
  theme_publication() +
  theme(legend.position = "top") +
  guides(shape = guide_legend(override.aes = list(size = c(2.2, 1.4), alpha = 1)))
save_panel(p2c, panel_file("sfig:partition_null", "a", "discoveries_against_null"), FIG_W_DOUBLE, 60)

# The detection-limit heatmap that was panel b is Supplementary Figure 11 in
# full (recall curves and limits per cell type); b now shows the cell states.

# The synthesis panel, as a workflow: four measurements, what each showed, what
# each implies, converging on one conclusion.
#
# The region counts and their directions are read from the pipeline's table at
# draw time, so the panel cannot drift from the result it summarises.
# Drawn in vector with grid primitives; no dependency the build does not have.
# NOT CALLED. This was panel c of the programme figure that has been retired (see
# config/display_items.csv); it is kept because it is the only drawing of the
# study's argument end to end, and it may be wanted as a main-text element.
synthesis_panel <- function() {
  PLUM  <- unname(pal_gleason()["gleason_3plus4"])
  OCHRE <- unname(pal_gleason()["gleason_4plus3"])
  PALE  <- "#F5F0F5"; EDGE <- INK; LW <- 0.4

  reg  <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
  n34  <- sum(reg$logFC_full < 0); n43 <- sum(reg$logFC_full > 0)
  stopifnot(n34 + n43 == nrow(reg), nrow(reg) == 6)
  word <- c("one", "two", "three", "four", "five", "six")

  # A null result here is a bound, not an absence: the panel reports the largest
  # effect actually observed and the power to have seen more, so "no difference"
  # is never claimed where "none we could detect" is what the data support.
  cmp   <- read.csv(path_tables("composition_propeller.csv"), stringsAsFactors = FALSE)
  c_max <- max(abs(100 * cmp$diff_proportion), na.rm = TRUE)
  c_fdr <- min(cmp$FDR, na.rm = TRUE)
  pw    <- read.csv(path_tables("composition_trend_power.csv"), stringsAsFactors = FALSE)
  p_max <- max(pw$power_at_current_n, na.rm = TRUE)
  st <- do.call(rbind, lapply(c("immune_substate", "tissue_state"), function(f) {
    g <- read.csv(path_investigations(paste0(f, "_grade_tests.csv")), stringsAsFactors = FALSE)
    r <- read.csv(path_investigations(paste0(f, "_robustness_summary.csv")), stringsAsFactors = FALSE)
    g <- merge(g, r[, c("cell_type", "state", "robust")], by = c("cell_type", "state"))
    g[g$robust %in% TRUE, c("difference_4plus3_minus_3plus4", "empirical_p")]
  }))
  s_max <- max(abs(100 * st$difference_4plus3_minus_3plus4), na.rm = TRUE)
  s_p   <- min(st$empirical_p, na.rm = TRUE)
  stopifnot(nrow(st) == 14)

  # ---- geometry -------------------------------------------------------------
  S1 <- c(1, 17); S2 <- c(21, 43); S3 <- c(49, 76); TM <- c(80, 99)
  JX <- 46                                  # the bracket joining rows one and two
  Y  <- c(8.45, 6.90, 5.35, 3.80); HB <- 0.62
  YM <- mean(Y[1:2])                      # where the first two rows merge
  # Half-height of a box spanning rows one and two. Derived rather than typed, so
  # it still matches the single-row boxes if the row spacing changes.
  HM <- (Y[1] - Y[2]) / 2 + HB

  rr <- function(x, y0, y1, fill, col, lwd = LW)
    annotation_custom(grid::roundrectGrob(r = unit(1.1, "mm"),
      gp = grid::gpar(fill = fill, col = col, lwd = lwd)),
      xmin = x[1], xmax = x[2], ymin = y0, ymax = y1)
  lab <- function(x, y, txt, col = INK, sz = PT_BASE, face = "plain")
    ggtext::geom_richtext(data = data.frame(x = mean(x), y = y), aes(x, y), label = txt,
      hjust = 0.5, size = sz / .pt, family = PUB_FONT, colour = col, fontface = face,
      lineheight = 1.2, fill = NA, label.color = NA,
      label.padding = unit(rep(0, 4), "pt"))
  # A plain connector and an arrow are separate calls: passing arrow = NULL to
  # annotate() drops the segment instead of drawing it headless.
  line <- function(x0, x1, y0, y1 = y0)
    annotate("segment", x = x0, xend = x1, y = y0, yend = y1,
             colour = INK, linewidth = LW)
  arw <- function(x0, x1, y0, y1 = y0)
    annotate("segment", x = x0, xend = x1, y = y0, yend = y1,
             colour = INK, linewidth = LW,
             arrow = grid::arrow(length = unit(1.4, "mm"), type = "closed"))

  stage1 <- c("Cell composition", "Cell populations", "Gene expression",
              "Chromatin<br>accessibility")
  stage2 <- c(sprintf("Largest difference<br>%.1f pp, FDR \u2265 %.2f", c_max, c_fdr),
              sprintf("Largest difference<br>%.1f pp, P \u2265 %.2f", s_max, s_p),
              "Broad pathway shift",
              "Six regions,<br>one cell type each")
  s3_mid <- sprintf("No significant difference<br>(power \u2264 %.2f)", p_max)
  s3_rna <- "Not grade-specific;<br>present in random<br>patient partitions"
  # The box used to open with "Mixed directions:", so the count came mid-sentence
  # and stayed lower case. It starts the sentence now.
  s3_atac <- paste0(toupper(substring(word[n34], 1, 1)), substring(word[n34], 2),
                    " open in 3+4,<br>", word[n43],
                    " in 4+3;<br>*ADIRF* locus strongest")

  ggplot() +
    # stage 1
    lapply(seq_along(Y), function(i) rr(S1, Y[i] - HB, Y[i] + HB, "white", EDGE)) +
    lapply(seq_along(Y), function(i) lab(S1, Y[i], stage1[i])) +
    # stage 2
    lapply(seq_along(Y), function(i) rr(S2, Y[i] - HB, Y[i] + HB, "white", EDGE)) +
    lapply(seq_along(Y), function(i) lab(S2, Y[i], stage2[i])) +
    lapply(seq_along(Y), function(i) arw(S1[2] + 0.6, S2[1] - 0.6, Y[i])) +
    # stage 3: rows one and two merge, so their connector is an elbow
    rr(S3, YM - HM, YM + HM, "grey97", EDGE) + lab(S3, YM, s3_mid) +
    rr(S3, Y[3] - HB, Y[3] + HB, "grey97", EDGE) + lab(S3, Y[3], s3_rna) +
    rr(S3, Y[4] - HB, Y[4] + HB, PALE, EDGE) + lab(S3, Y[4], s3_atac) +
    line(S2[2] + 0.6, JX, Y[1]) +
    line(S2[2] + 0.6, JX, Y[2]) +
    line(JX, JX, Y[2], Y[1]) +
    arw(JX, S3[1] - 0.6, YM) +
    arw(S2[2] + 0.6, S3[1] - 0.6, Y[3]) +
    arw(S2[2] + 0.6, S3[1] - 0.6, Y[4]) +
    # the three readings converge on one conclusion
    rr(TM, Y[4] - HB, YM + HM, PALE, EDGE) +
    lab(TM, mean(c(Y[4] - HB, YM + HM)),
        "What separates<br>3+4 from 4+3 is<br>regulatory, sparse<br>and cell-type<br>specific") +
    arw(S3[2] + 0.6, TM[1] - 0.6, YM) +
    arw(S3[2] + 0.6, TM[1] - 0.6, Y[3]) +
    arw(S3[2] + 0.6, TM[1] - 0.6, Y[4]) +
    coord_cartesian(xlim = c(0, 100), ylim = c(3.1, 9.2), expand = FALSE, clip = "off") +
    theme_void(base_family = PUB_FONT) +
    theme(plot.margin = margin(t = 3.5, r = 1, b = 0.5, l = 6, "mm"))
}


# What remains in the supplement is the per-cell-type null: the same question
# asked of the differential and ranked results. It is a control on the result,
# not the result. The figure itself is written where panel b is built, further
# down: the two tiers of the same null are one figure, and p2c stays in scope
# until then.


# =============================================================================
# FIGURE fig:candidate_regions — The candidate regions
# =============================================================================
# THIS FIGURE IS NO LONGER DRAWN HERE. It was redrawn as six new panels, and
# those live in R/tools/build_fig2_*.R and are assembled by
# R/56_build_candidate_region_figure.R, which is the pipeline step that now
# writes Figure 5. What R/35 still owes that figure is nothing; what it still
# needs from this section is the identity of the lead region, because the
# supplementary track figure is "the OTHER loci" and has to know which one to
# leave out.
#
# Removed with the figure: the evidence matrix (a), the estimates across models
# (b), the independent cohorts (c), the ChIP annotation (d) and the
# accessibility-expression scatter (e), together with the composite that
# assembled them and the lead region's track (f). Their replacements are the
# volcano, the per-patient selection plot, the locus browser, the expression
# correlation, the copy-number control and the regulatory matrix.
rob4 <- tbl("robust_differential_peaks.csv") |>
  mutate(gene_short = sub(";.*", "", assigned_gene))
# The lead region: the strongest robust effect. Supplementary Figure 20 ranks
# its genes by it, and part 2 leaves its locus out of the other-loci tracks.
top4 <- rob4$peak[which.max(abs(rob4$logFC_full))]

# Every gene at a candidate region in TCGA expression, with HES1, is Supplementary
# Figure 20; in Figure 4 it is the last column of (a). Genes follow their region's
# row, the region's own gene first; HES1, which has no region, goes last.
# Where TCGA lacks the gene, R/28 measures a stand-in under the matrix's own
# symbol; the row is named for the gene actually measured. C10orf116 is the old
# symbol of ADIRF, the sense partner of ADIRF-AS1.
TCGA_SYMBOL_NOW <- c(C10orf116 = "ADIRF")
# The prespecified test (one-sided, in the direction seen here, FDR across the
# genes) decides each row's state, as in Figure 4a; its quantity, the TCGA
# difference between the grades, is the filled/open point. The age- and
# stage-adjusted coefficient, with its 95% interval, sits beneath it, so an
# opposite shift that a one-sided test cannot flag (LNPEP) is still visible.
# Concordance is carried by the point's state; the predicted direction is in
# the legend text, keeping the plot itself plain.
S20_STATE <- c("Concordant, FDR < 0.05", "Concordant", "Discordant")
tx <- tbl("candidate_gene_tcga_expression.csv") |>
  filter(tested_in_tcga) |>
  mutate(measured = ifelse(symbol_substituted, TCGA_SYMBOL_NOW[hiseq_symbol], gene),
         label = gene_md(measured, short_ct(cell_type)),
         region_rank = match(peak, rob4$peak[order(rob4$logFC_full)]),
         region_rank = ifelse(is.na(region_rank), Inf, region_rank),
         state = factor(ifelse(!same_direction, S20_STATE[3],
                               ifelse(fdr_prespecified < 0.05, S20_STATE[1], S20_STATE[2])), levels = S20_STATE))
stopifnot(length(unique(tx$n_3plus4)) == 1, length(unique(tx$n_4plus3)) == 1,
          !anyNA(tx$measured), !anyNA(tx$state),
          !anyNA(tx$age_stage_adjusted_ci_low))
tx$label <- factor(tx$label, levels = rev(tx$label[order(tx$region_rank, !(tx$gene %in% rob4$gene_short))]))
ADJ_KEY <- "Adjusted for age and stage (95% interval)"
s20 <- ggplot(tx, aes(y = label)) +
  no_effect_v(0) +
  geom_errorbar(aes(xmin = age_stage_adjusted_ci_low, xmax = age_stage_adjusted_ci_high),
                orientation = "y", width = 0, linewidth = 0.4, colour = NEUTRAL,
                position = position_nudge(y = -0.2)) +
  geom_point(aes(x = age_stage_adjusted_coefficient, fill = ADJ_KEY), shape = 23, size = 1.8,
             colour = MUTED, stroke = 0.3, position = position_nudge(y = -0.2)) +
  geom_point(aes(x = difference_4plus3_minus_3plus4, shape = state), size = 2.1, colour = INK,
             stroke = 0.5, position = position_nudge(y = 0.12)) +
  scale_shape_manual(values = setNames(c(16, 1, 4), S20_STATE), name = "TCGA difference, tested",
                     drop = FALSE) +
  scale_fill_manual(values = setNames("grey70", ADJ_KEY), name = NULL) +
  labs(x = fc_title("Expression", note = sprintf("TCGA, %d patients graded 4+3 against %d graded 3+4",
                                                 tx$n_4plus3[1], tx$n_3plus4[1])), y = NULL) +
  theme_publication() +
  theme(legend.position = "right", legend.title = element_text(size = PT_ANNOT),
        legend.text = element_text(size = PT_ANNOT)) +
  guides(shape = guide_legend(order = 1), fill = guide_legend(order = 2, override.aes = list(size = 2.2)))
s20 <- s20 + md_y() + md_x()

# (b) The same genes in the two cohorts that record the Gleason patterns
# separately, and record self-reported race with them (R/39). The scales are
# the cohorts' own - an array's log intensity and RNA-seq log2 FPKM are not the
# same unit - so each cohort keeps its own axis and the panels are read as
# direction and consistency, not as one effect size.
S20B_STRATA <- c("All patients", "African American", "White")
ext20 <- tbl("candidate_gene_external_expression.csv") |>
  filter(stratum != "race interaction") |>
  mutate(cohort_short = sub(" [(].*", "", external_cohort),
         stratum = factor(c("all men" = "All patients", "African American" = "African American",
                            "White" = "White", "White (Non-Hispanic)" = "White")[stratum],
                          levels = S20B_STRATA),
         gene_lab = factor(paste0("*", gene, "*"),
                           levels = rev(sort(unique(paste0("*", gene, "*"))))),
         significant = !is.na(fdr_within_stratum) & fdr_within_stratum < 0.05)
stopifnot(!anyNA(ext20$stratum), nrow(ext20) > 0)
s20b <- ggplot(ext20, aes(difference_4plus3_minus_3plus4, gene_lab)) +
  no_effect_v(0) +
  geom_point(aes(shape = stratum, fill = significant), size = 2, colour = INK, stroke = 0.4,
             position = position_dodge(width = 0.8)) +
  facet_wrap(~ cohort_short, scales = "free_x", nrow = 1) +
  scale_shape_manual(values = c(21, 24, 22), name = NULL, drop = FALSE) +
  scale_fill_manual(values = c(`TRUE` = INK, `FALSE` = "white"),
                    labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "not significant"), name = NULL) +
  labs(x = "Difference in expression, 4+3 − 3+4 (each cohort's own scale)", y = NULL) +
  theme_publication() +
  theme(legend.position = "right", legend.text = element_text(size = PT_ANNOT),
        strip.text = element_text(size = PT_ANNOT)) +
  guides(shape = guide_legend(order = 1, override.aes = list(fill = "white")),
         fill = guide_legend(order = 2, override.aes = list(shape = 21)))
s20b <- s20b + md_y()

# A figure on its own, so it takes the width its key and title need.
save_panel(s20, panel_file("sfig:candidate_genes_external", "a", "candidate_genes_tcga"),
           FIG_W_DOUBLE, 80, dir = path_figures("panels"))
save_panel(s20b, panel_file("sfig:candidate_genes_external", "b", "candidate_genes_rayford_long"),
           FIG_W_DOUBLE, 82, dir = path_figures("panels"))
save_composite(tag_panels(wrap_elements(full = s20) / wrap_elements(full = s20b) +
                          plot_layout(heights = c(80, 82))),
               display_file("sfig:candidate_genes_external"), FIG_W_DOUBLE, 166,
               dir = path_figures("supplementary"))

# Part 2 needs the lead region, and nothing else from the figure above: the
# five panels it used to carry are drawn by R/56 now.
TOP_PEAK <- top4

# =============================================================================
# TABLES
# =============================================================================
# The manuscript's tables are written by R/36 (and Table 1's content by R/01).

spec <- register_analysis(
  analysis_id = "FIGURES_manuscript", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "all",
  method = "Panels built individually at final print size, then composited",
  model = "none", inference = "descriptive",
  notes = paste0("Okabe-Ito colour-blind-safe palette; Helvetica; no titles or ",
                 "subtitles; PNG 600 dpi and SVG; authored at final size."))
write_result_table(
  transmute(filter(display_items(), kind == "figure"), id, figure = label, file),
  "manuscript_figure_index", spec, software_packages = c("ggplot2", "patchwork", "svglite"))

message("\nPanels: ", .rel_to_root(panel_dir))
message("Figures: ", .rel_to_root(path_figures("manuscript")))


# #############################################################################
# PART 2 OF 3: genome-browser tracks
# #############################################################################

# =============================================================================
# Genome-browser tracks
#
# Purpose:          Genome-browser tracks for the strongest differential peaks,
#                   drawn under the manuscript visual system, both aggregated by
#                   Gleason group and split by patient.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/robust_differential_peaks.csv
#                   results/tracks/common_peak_set.rds
# Outputs:          results/figures/panels/<panel_file("fig:candidate_regions", "f",
#                     "track_<gene>")>.{png,svg}
#                   results/figures/manuscript/<display_file("fig:candidate_regions")>.{png,svg}
#                     (assembled here, with the panels built in part 1)
#                   results/figures/supplementary/<display_file("sfig:other_loci_tracks")>.{png,svg}
#                   results/figures/supplementary/<display_file("sfig:tracks_per_patient")>.{png,svg}
# The numbers are never written here: they come from config/display_items.csv,
#                   so a reorder of that file leaves this header correct.
# Statistical unit: none computed; coverage is displayed. Statistics come from
#                   results/tables/da_pseudobulk_<celltype>.csv
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# WHY COVERAGE IS COMPUTED HERE RATHER THAN WITH CoveragePlot()
#   Signac's CoveragePlot returns a nested patchwork with its own type, colours
#   and layout, which cannot be brought onto the manuscript theme by styling the
#   returned object. Coverage is therefore read directly from the tabix-indexed
#   fragment files and drawn from scratch, which also makes the normalization
#   explicit rather than implicit.
#
# NORMALIZATION
#   Fragments overlapping each bin are counted per group, then divided by the
#   TOTAL fragments of the nuclei in that group and expressed per million. Two
#   groups with different numbers of nuclei, or different sequencing depth, are
#   therefore directly comparable - which is the whole point of the panel.
#
# PER-PATIENT TRACKS ARE MANDATORY
#   An aggregated track can be carried by one patient, and this cohort is
#   imbalanced enough for that to be a real risk. Every locus shown aggregated
#   is also shown split by patient.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(GenomicRanges)
  library(IRanges); library(Rsamtools); library(ggplot2); library(patchwork)
  library(ggrepel)
})

FLANK <- 5000     # bp either side of the peak
NBIN  <- 400      # bins across the displayed window

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
DefaultAssay(obj) <- "ATAC"
obj <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)
peaks_all <- readRDS(path_results("tracks", "common_peak_set.rds"))
annot <- Annotation(obj[["ATAC"]])          # exon-level: exactly what a gene model needs

rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE) |>
  arrange(FDR_full)
# Every robust region, strongest first. (A cap of two per cell type once dropped
# the third basal region, NTNG2, which ties the other two on FDR.)
sel <- rob
message("Loci: ", paste(sel$assigned_gene, collapse = ", "))

#' Binned, depth-normalized coverage per group, read from the fragment files.
region_coverage <- function(object, region, group_vec, nbin = NBIN) {
  meta <- object@meta.data
  gv <- group_vec[rownames(meta)]
  keep_cells <- names(gv)[!is.na(gv)]
  # Total fragments per group, for per-million normalization.
  tot <- tapply(meta[keep_cells, "total_fragments"], gv[keep_cells], sum)

  brk <- seq(start(region), end(region), length.out = nbin + 1)
  mid <- (brk[-1] + brk[-length(brk)]) / 2
  acc <- list()

  for (f in Fragments(object[["ATAC"]])) {
    cmap <- GetFragmentData(f, "cells")     # names = object cells, values = file barcodes
    cmap <- cmap[names(cmap) %in% keep_cells]
    if (!length(cmap)) next
    bc2obj <- setNames(names(cmap), unname(cmap))
    recs <- Rsamtools::scanTabix(
      Rsamtools::TabixFile(GetFragmentData(f, "path")), param = region)[[1]]
    if (!length(recs)) next
    sp <- strsplit(recs, "\t", fixed = TRUE)
    bc <- vapply(sp, `[`, character(1), 4L)
    ok <- bc %in% names(bc2obj)
    if (!any(ok)) next
    st <- as.integer(vapply(sp[ok], `[`, character(1), 2L))
    en <- as.integer(vapply(sp[ok], `[`, character(1), 3L))
    g  <- as.character(gv[bc2obj[bc[ok]]])
    # A fragment contributes to every bin it spans.
    b1 <- findInterval(st, brk, all.inside = TRUE)
    b2 <- findInterval(en, brk, all.inside = TRUE)
    for (i in seq_along(b1)) {
      idx <- b1[i]:b2[i]
      key <- g[i]
      if (is.null(acc[[key]])) acc[[key]] <- numeric(nbin)
      acc[[key]][idx] <- acc[[key]][idx] + 1
    }
  }
  if (!length(acc)) return(NULL)
  bind_rows(lapply(names(acc), function(k) {
    data.frame(pos = mid, group = k,
               signal = acc[[k]] / as.numeric(tot[k]) * 1e6,
               stringsAsFactors = FALSE)
  }))
}

#' Gene model track for a region: exon boxes on a thin gene line, one gene per
#' row, named in the left margin like axis labels so that names cannot overlap
#' however closely the genes sit.
gene_track <- function(region) {
  a <- annot[IRanges::overlapsAny(annot, region)]
  if (!length(a)) return(NULL)
  a <- a[a$type %in% c("exon", "cds", "utr")]
  if (!length(a)) return(NULL)
  # A GRanges carrying duplicate names (several transcripts share exon ids)
  # cannot be coerced to a data.frame; the names are not needed here.
  names(a) <- NULL
  ex <- as.data.frame(a)
  if (!nrow(ex)) return(NULL)
  ex$gene <- ex$gene_name
  ex$gene[is.na(ex$gene) | ex$gene == ""] <- ex$gene_id[is.na(ex$gene) | ex$gene == ""]
  spans <- ex |> group_by(gene) |>
    summarise(xmin = min(start), xmax = max(end), .groups = "drop") |>
    arrange(xmin) |> mutate(row = seq_len(n()))
  ex <- ex |> left_join(spans[, c("gene", "row")], by = "gene")
  ggplot() +
    geom_segment(data = spans, aes(x = xmin, xend = xmax, y = row, yend = row),
                 linewidth = 0.25, colour = MUTED) +
    geom_rect(data = ex, aes(xmin = start, xmax = end, ymin = row - 0.3, ymax = row + 0.3),
              fill = MUTED, colour = NA) +
    scale_y_continuous(breaks = spans$row, labels = spans$gene,
                       limits = c(0.5, max(spans$row) + 0.5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(start(region), end(region))) +
    labs(x = NULL, y = NULL) +
    theme_publication() +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
          # The margin is restated because overriding axis.text.y wholesale
          # drops the one theme_bw gives it: without it a gene name butts
          # against the panel and the left end of that gene's own intron line
          # touches its last glyph, for any gene whose span runs off the left
          # of the window. It is a share of the type size rather than a fixed
          # number of points, so it holds wherever the PT_ globals are raised
          # for a larger figure.
          axis.text.y = element_text(face = "italic", size = PT_ANNOT - 1.5,
                                     margin = margin(r = PT_ANNOT * 0.42, unit = "pt")))
}

#' Peak track: the common peak set within the region, differential peak accented.
peak_track <- function(region, focus_peak) {
  pk <- peaks_all[IRanges::overlapsAny(peaks_all, region)]
  if (!length(pk)) return(NULL)
  names(pk) <- NULL
  d <- as.data.frame(pk)
  fp <- StringToGRanges(focus_peak, sep = c("-", "-"))
  d$focus <- IRanges::overlapsAny(pk, fp)
  ggplot(d) +
    geom_rect(aes(xmin = start, xmax = end, ymin = 0, ymax = 1, fill = focus),
              colour = NA) +
    scale_fill_manual(values = c(`FALSE` = "grey78", `TRUE` = ACCENT), guide = "none") +
    coord_cartesian(xlim = c(start(region), end(region))) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = paste0(as.character(seqnames(region)), " position (kb)"), y = NULL) +
    # Whole kilobases, evenly spaced: rounding the default breaks gave 86968,
    # 86970, 86972, 86975.
    scale_x_continuous(breaks = function(l) pretty(l / 1000, n = 4) * 1000,
                       labels = function(v) format(v / 1000, big.mark = ",", trim = TRUE)) +
    theme_publication() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

#' Assemble one locus: coverage on top, gene model and peaks beneath.
locus_panel <- function(i, group_vec, cols, legend = TRUE, header = NULL) {
  ct <- sel$cell_type[i]; pk <- sel$peak[i]
  sub <- obj[, obj$cell_type_reviewed == ct]
  region <- GenomicRanges::resize(StringToGRanges(pk, sep = c("-", "-")),
                                  width = width(StringToGRanges(pk, sep = c("-", "-"))) +
                                    2 * FLANK, fix = "center")
  cov <- region_coverage(sub, region, group_vec)
  if (is.null(cov)) return(NULL)
  # Grades read "3+4" and "4+3", as everywhere else; patient IDs are unchanged.
  short <- function(x) sub("^Gleason ", "", pretty_label(x))
  cov$group <- factor(short(cov$group), levels = short(names(cols)))
  names(cols) <- short(names(cols))

  cov_p <- ggplot(cov, aes(pos, signal, fill = group)) +
    geom_area(position = "identity", alpha = 0.85) +
    facet_wrap(~ group, ncol = 1, strip.position = "right") +
    scale_fill_manual(values = cols, guide = "none") +
    coord_cartesian(xlim = c(start(region), end(region))) +
    # Two axis values per track, so labels of stacked tracks cannot collide.
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)),
                       breaks = function(l) c(0, signif(0.9 * max(l), 1))) +
    # One line: the turned label costs height rather than width, and every
    # panel that uses this helper has the height for it.
    labs(x = NULL, y = "Fragments\nper million", subtitle = header) +
    theme_publication() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
          strip.text.y.right = element_text(angle = 0, hjust = 0, size = PT_BASE - 1),
          plot.subtitle = ggtext::element_markdown(size = PT_ANNOT, hjust = 0,
                                                   margin = margin(0, 0, 2, 0)),
          panel.spacing.y = unit(3, "mm"))

  gt <- gene_track(region); pt <- peak_track(region, pk)
  # Coverage grows with its number of tracks, so the gene and peak tracks keep
  # one size whether two groups or ten men are drawn.
  # Stacking with "/" puts every track's left-hand parts into shared columns.
  # The gene track's names set the width of the tick-label column. That pushed
  # the coverage plot's y-axis title out to the far left, stranded against
  # nothing. free() takes the coverage labels out of that alignment. It frees
  # the labels only. The three panels stay aligned to the pixel, as they must,
  # because they share a genomic x axis.
  parts <- list(patchwork::free(cov_p, type = "label", side = "l"))
  h <- c(max(1, nlevels(droplevels(cov$group)) / 2))
  if (!is.null(gt)) { parts <- c(parts, list(gt)); h <- c(h, 0.55) }
  if (!is.null(pt)) { parts <- c(parts, list(pt)); h <- c(h, 0.08) }
  stack <- Reduce(`/`, parts) + plot_layout(heights = h)
  # wrap_elements makes the three stacked tracks count as ONE panel, so the
  # figure is tagged a, b rather than a, b, c per locus.
  patchwork::wrap_elements(full = stack)
}

# ---- Aggregated by Gleason group -------------------------------------------
message("\nAggregated tracks ...")
gv_group <- setNames(as.character(obj$gleason_group), colnames(obj))
gcols <- pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]

built <- list()
for (i in seq_len(nrow(sel))) {
  # The lead region's track is Figure 5 panel c and is drawn by
  # R/tools/build_fig2_locus.R, so it is skipped here rather than drawn twice:
  # `built` then holds exactly the other loci, which is what S15 shows. They
  # say which cell type and region they show, since they sit without the
  # lead region's context.
  is_lead <- sel$peak[i] == TOP_PEAK
  if (is_lead) next
  hdr <- paste0(short_ct(sel$cell_type[i]), " \u00b7 *",
                                       sub(";.*", "", sel$assigned_gene[i]), "* ", sel$genomic_context[i])
  g <- tryCatch(locus_panel(i, gv_group, gcols, header = hdr),
                error = function(e) { message("  ", sel$assigned_gene[i], " failed: ",
                                              conditionMessage(e)); NULL })
  if (is.null(g)) next
  nm <- gsub("[^A-Za-z0-9]+", "_", sel$assigned_gene[i])
  save_panel(g, panel_file("sfig:other_loci_tracks", "", paste0("track_", nm)),
             FIG_W_SINGLE, 62)
  built[[sel$assigned_gene[i]]] <- g
}

# The lead region is left out of `built` above, so the other loci are simply
# what `built` holds; `lead` is kept because the setdiff below still names it.
lead <- sel$assigned_gene[sel$peak == TOP_PEAK]

# The remaining loci are supplementary; save_sup() is defined further down, so
# the directory is named here directly.
if (length(built) >= 2) {
  # Two per row: at a quarter width each, the gene names in the margin squeeze
  # the tracks and the kilobase labels collide. The key takes the free cell.
  s15 <- built[setdiff(names(built), lead)]
  s15_key_d <- data.frame(y = 4:1, lab = c("3+4", "4+3", "Differential region", "Other accessible regions"),
                          col = c(unname(pal_gleason()["gleason_3plus4"]),
                                  unname(pal_gleason()["gleason_4plus3"]), ACCENT, "grey78"))
  s15_key <- ggplot(s15_key_d) +
    geom_point(aes(1, y, colour = col), shape = 15, size = 3.2) + scale_colour_identity() +
    geom_text(aes(1.12, y, label = lab), hjust = 0, size = PT_ANNOT / .pt, family = PUB_FONT, colour = INK) +
    scale_x_continuous(limits = c(0.9, 3)) + scale_y_continuous(limits = c(-1, 6)) +
    coord_cartesian(clip = "off") + theme_void()
  cells <- c(s15, if (length(s15) %% 2) list(s15_key))
  p_s15 <- wrap_plots(cells, ncol = 2) +
    plot_annotation(tag_levels = list(c(letters[seq_along(s15)], if (length(s15) %% 2) ""))) &
    theme(plot.tag = element_text(size = PT_PANEL_TAG, face = "bold", family = PUB_FONT, colour = INK))
  if (!length(s15) %% 2) p_s15 <- p_s15 / s15_key + plot_layout(heights = c(1, 0.05))
  save_composite(p_s15, display_file("sfig:other_loci_tracks"), FIG_W_DOUBLE,
                 min(FIG_H_MAX, 58 * ceiling(length(s15) / 2)), dir = path_figures("supplementary"))
}

# ---- Split by patient (supplementary) --------------------------------------
message("\nPer-patient tracks ...")
ord <- samples[order(samples$gleason_group, samples$sample_id), ]
gv_pat <- setNames(as.character(obj$sample_id), colnames(obj))
pcols <- setNames(
  ifelse(ord$gleason_group == "gleason_3plus4",
         unname(pal_gleason()["gleason_3plus4"]), unname(pal_gleason()["gleason_4plus3"])),
  ord$sample_id)

# A key for grade and for both kinds of region, beneath the tracks; it takes no
# panel letter. These tracks shade the other accessible regions in grey exactly
# as the tracks in the next figure do, so the key names all four marks rather
# than leaving the grey unexplained.
#
# Drawn as a real legend over invisible points rather than as hand-placed text:
# with four entries of very different lengths, ggplot spaces them and the key
# cannot run off its own panel.
S11_KEY <- c("3+4", "4+3", "Differential region", "Other accessible regions")
s9_key_d <- data.frame(lab = factor(S11_KEY, levels = S11_KEY), x = 1, y = 1)
s9_key <- ggplot(s9_key_d, aes(x, y, colour = lab)) +
  geom_point(shape = 15, size = 3.2, alpha = 0) +
  scale_colour_manual(values = setNames(c(unname(pal_gleason()["gleason_3plus4"]),
                                          unname(pal_gleason()["gleason_4plus3"]),
                                          ACCENT, "grey78"), S11_KEY), name = NULL) +
  theme_void(base_family = PUB_FONT) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = PT_ANNOT, colour = INK),
        legend.key.size = unit(3.2, "mm"), legend.margin = margin(0, 0, 0, 0)) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 3.2)))

pp <- list()
for (i in seq_len(min(2, nrow(sel)))) {
  g <- tryCatch(locus_panel(i, gv_pat, pcols),
                error = function(e) { message("  failed: ", conditionMessage(e)); NULL })
  if (is.null(g)) next
  nm <- gsub("[^A-Za-z0-9]+", "_", sel$assigned_gene[i])
  # The composite carries the key once beneath both tracks; a track lifted out
  # on its own would leave plum, ochre and the two greys unexplained, so it
  # takes its own copy of the same key.
  save_panel(g, panel_file("sfig:tracks_per_patient", "", paste0("track_", nm)), FIG_W_SINGLE, 138,
             standalone = function(p) p / s9_key + plot_layout(heights = c(1, 0.07)))
  pp[[length(pp) + 1L]] <- g
}
if (length(pp) >= 2) {
  # The key row was given more height than one line of text needs, which left a
  # band of white between the position axis and the key.
  save_composite((pp[[1]] | pp[[2]]) / s9_key + plot_layout(heights = c(1, 0.04)) +
                   plot_annotation(tag_levels = list(c("a", "b", ""))) &
                   theme(plot.tag = element_text(size = PT_PANEL_TAG, face = "bold",
                                                 family = PUB_FONT, colour = INK)),
                 display_file("sfig:tracks_per_patient"), FIG_W_DOUBLE, 138,
                 dir = path_figures("supplementary"))
} else if (length(pp) == 1) {
  save_composite(pp[[1]], display_file("sfig:tracks_per_patient"), FIG_W_SINGLE, 140,
                 dir = path_figures("supplementary"))
} else {
  save_composite(empty_panel("No robust differential peak to display"),
                 display_file("sfig:tracks_per_patient"), FIG_W_SINGLE, 40,
                 dir = path_figures("supplementary"))
}

spec <- register_analysis(
  analysis_id = "TRACKS_genome_coverage", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
  n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
  cell_population = "compartment of origin for each peak",
  method = "Coverage read from tabix fragment files, binned and normalized to fragments per million",
  model = "none (display)", inference = "descriptive",
  notes = "Drawn under the manuscript theme rather than with CoveragePlot; every aggregated locus is also shown per patient.")
write_result_table(as.data.frame(sel[, c("cell_type", "peak", "assigned_gene",
                                         "genomic_context", "logFC_full", "FDR_full")]),
                   "genome_track_loci", spec, dir = path_results("tracks"),
                   software_packages = c("Signac", "Rsamtools"))
message("\nDone.")


# #############################################################################
# PART 3 OF 3: supplementary figures
# #############################################################################

# =============================================================================
# Supplementary figures
#
# Purpose:          Supplementary figures, built on the same visual system as
#                   the main figures. These carry the evidence for the decisions
#                   the main text asserts, so a reader can check rather than
#                   trust.
# Inputs:           results/qc/*, results/tables/*, results/sensitivity/*,
#                   results/resource/TABLE_MANIFEST.csv
# Outputs:          results/figures/panels/<panel_prefix>*.{png,svg}   individual
#                   results/figures/supplementary/<display_file(id)>.{png,svg} for every
#                     supplementary figure registered in config/display_items.csv
# Statistical unit: inherited from the tables read; none computed here
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# Same rules as R/35: no titles or subtitles, Helvetica at PT_BASE, Okabe-Ito
# colour, panels written individually at final print size before compositing,
# PNG at 600 dpi and SVG. Gleason groups always read "3+4" and "4+3".
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(ggrepel)
})

sup_dir   <- path_figures("supplementary")
panel_dir <- path_figures("panels")
check_cell_type_palette(
  read.csv(path_tables("cell_type_annotation.csv"), stringsAsFactors = FALSE)$cell_type_reviewed)

all_s   <- read_samples()
samples <- read_samples(PRIMARY_COHORT)
lvl <- paste0("TU", sort(as.integer(sub("TU", "", all_s$sample_id))))
HALF <- 88

# max_h is named rather than passed through `...`: check_static.R reads every
# call against its signature, and a `...` passthrough hides the argument from
# that check. A figure taller than the house ceiling says so at the call.
save_sup <- function(p, name, w = FIG_W_DOUBLE, h = 130, max_h = FIG_H_MAX) {
  save_composite(p, name, w, h, dir = sup_dir, max_height_mm = max_h)
}

# Cell states found in the data (S14, immune; S18, tissue) --------------------------------
# One function draws both state figures, so the immune states (S14) and the
# tissue states (S18) cannot be drawn differently. States were found without
# grade (R/17), kept only if robust to other settings and to leaving out any man
# (R/19), and compared between the grades with exact 95% intervals (R/18), each
# run once per rule set. Everything else about them is in the Supplementary Tables.
UNASSIGNED <- "Unassigned"
# Also defined for Figure 3; repeated so a supplementary redraw alone has it.
GL_SHORT <- setNames(unname(GL[c("gleason_3plus4", "gleason_4plus3")]), c("3+4", "4+3"))

#' @param set       settings block (immune_substates or tissue_states)
#' @param ct_names  compartments to draw, named by cell type, valued by display name
#' @param state_pal colour per robust state, in the order the states are listed;
#'                  NULL colours by the compartment palettes in `ct_pal`
#' @param ct_pal    per compartment, colours taken in order of state size
#' @param heights   heights (mm) of the map, marker and share rows
#' @param n_top     markers shown per state in b
#' @param show_markers  whether the map legend and c add the marker triplet beneath
#'                  each label (the triplets are always b's rows and in the tables)
#' @param map_widths  relative widths of the first map, a gap, and the second map in a;
#'                  NULL sets the two maps side by side with no gap
#' @param legend_title  b's legend titles above their keys ("top") or beside them
#'                  ("left", a shorter legend, so the rows keep their height)
state_figure <- function(set, ct_names, id, state_pal = NULL, ct_pal = NULL,
                         heights, n_top = 4, show_markers = TRUE, map_widths = NULL,
                         legend_title = "top", markers_id = NULL, external = FALSE,
                         main = FALSE, extra = NULL, extra_letter = "e",
                         prefix = NULL, map_legend = TRUE, show_maps = TRUE,
                         fig_width = FIG_W_DOUBLE) {
  # `set` may name more than one settings group. The states of a compartment are
  # defined by whichever group covers it, but a reader meets them as one atlas,
  # so the figure reads every named group and concatenates. Each group keeps its
  # own outputs and its own labels file; nothing downstream needs to know which
  # group a state came from, only which compartment.
  cfgs <- settings[set]  # settings-scan: ignore; declared by step(settings_keys =)
  stopifnot(length(cfgs) >= 1, !anyNA(names(cfgs)))
  cfg <- cfgs[[1]]
  if (is.null(prefix)) prefix <- cfg$output_prefix
  # Panel letters follow the composition, which differs between the promoted
  # main figure (maps, shares, differences, external cohort) and the
  # supplementary form (maps, markers, shares, differences). The markers move to
  # their own supplementary figure when markers_id is given, because the four
  # panels of the promoted figure already fill the height the guard allows.
  # The text introduces the states, then shows they are real, then compares the
  # grades, so the promoted figure's panels run maps, external, shares, diffs.
  # show_maps = FALSE drops the compartment maps. They are panels e-h of
  # Figure 1, drawn from the same states with the same palette, so carrying
  # them here as well printed one figure twice. What is left is what Figure 1
  # does not have: the external cohort, the per-patient shares, the differences
  # with their confidence intervals, and the compartment-level comparison.
  pl <- if (main && !show_maps)
          c(maps = NA, markers = "a", external = "a", shares = "b", diffs = "c")
        else if (main) c(maps = "a", markers = "a", external = "b", shares = "c", diffs = "d")
        else      c(maps = "a", markers = "b", shares = "c", diffs = "d", external = NA)
  if (main && !show_maps) extra_letter <- "d"   # the extra panel moves up with them
  markers_target <- if (is.null(markers_id)) id else markers_id
  inv <- function(x) dplyr::bind_rows(lapply(cfgs, function(cc)
    tbl(paste0(cc$output_prefix, "_", x, ".csv"), path_investigations)))
  robust_st <- inv("robustness_summary") |> filter(robust, cell_type %in% names(ct_names))
  defs <- inv("definitions") |>
    semi_join(robust_st, by = c("cell_type", "state")) |>
    mutate(ct = factor(ct_names[cell_type], levels = ct_names))
  defs <- if (is.null(state_pal)) arrange(defs, ct, desc(n_nuclei)) else
    arrange(defs, ct, match(state, names(state_pal)))
  st_order <- defs$state
  # Labels were given after the states were fixed, from canonical markers (their
  # evidence is in the Supplementary Tables). A state without a supported label
  # is shown by its markers alone.
  labs_tbl <- dplyr::bind_rows(lapply(cfgs, function(cc)
    read.csv(path_config(cc$labels_file), stringsAsFactors = FALSE)))
  stopifnot(all(st_order %in% labs_tbl$state) || all(labs_tbl$state %in% st_order))
  label_of <- setNames(labs_tbl$label[match(st_order, labs_tbl$state)], st_order)
  # Gene symbols inside a label ("C7+", "ACKR1+") in italics.
  label_md <- function(s) gsub("\\b([A-Z][A-Z0-9]+)\\+", "*\\1*+", label_of[s])
  markers_md <- function(s) gsub("([A-Za-z0-9-]+)", "*\\1*", s)
  # The label, with the state's marker triplet beneath it in smaller italics.
  italic_state <- function(s, marker_pt = 7) ifelse(s == UNASSIGNED, s,
    ifelse(is.na(label_of[s]), markers_md(s),
           paste0(label_md(s), "<br><span style='font-size:", marker_pt, "pt'>", markers_md(s), "</span>")))
  label_only <- function(s) unname(ifelse(s == UNASSIGNED, s,
    ifelse(is.na(label_of[s]), markers_md(s), label_md(s))))
  legend_label <- if (show_markers) italic_state else function(s, ...) label_only(s)
  state_col <- if (!is.null(state_pal)) state_pal[st_order] else
    unlist(unname(lapply(names(ct_pal), function(k) {
      s <- defs$state[defs$cell_type == k]
      stopifnot(length(s) <= length(ct_pal[[k]]))
      setNames(ct_pal[[k]][seq_along(s)], s) })))
  stopifnot(!anyNA(state_col), !anyDuplicated(state_col))
  state_col[[UNASSIGNED]] <- "grey85"

  # a. Each compartment's nuclei on its own map.
  um <- inv("assignments") |> filter(cell_type %in% names(ct_names)) |>
    mutate(state = ifelse(state %in% st_order, state, UNASSIGNED),
           ct = factor(ct_names[cell_type], levels = ct_names),
           state = factor(state, levels = c(UNASSIGNED, st_order))) |> arrange(state)
  # Drawn exactly as the atlas map in Figure 1a: a square window tight to the
  # embedding's extent, and short arrows meeting at the lower-left corner in
  # place of axis lines, because a UMAP has no units to mark. Two maps of the
  # same kind in one paper should not be drawn two ways.
  one_map <- function(k) {
    d <- dplyr::filter(um, ct == k)
    lv <- c(intersect(st_order, as.character(d$state)), UNASSIGNED)
    ggplot(d, aes(umap_1, umap_2, colour = state)) +
      geom_point(size = 0.75, stroke = 0) +
      scale_colour_manual(values = state_col, breaks = lv, labels = legend_label(lv, 6.5), name = NULL) +
      # A long compartment name on two lines, so it stays over its own map.
      labs(subtitle = stringr::str_wrap(k, 16)) +
      theme_publication() +
      umap_corner(d$umap_1, d$umap_2, size = PT_ANNOT - 1) +
      theme(plot.subtitle = element_text(size = PT_AXIS_TITLE, hjust = 0.5),
            # Gutters: at margin 1 the four maps ran together as one strip.
            plot.margin = margin(1, 4.5, 1, 4.5),
            legend.position = if (map_legend) "right" else "none",
            legend.text = ggtext::element_markdown(size = PT_ANNOT, lineheight = 1.05),
            legend.key.spacing.y = unit(1.2, "mm"),
            legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm")) +
      guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2)))
  }
  maps <- lapply(unname(ct_names), one_map)
  # map_widths either gives one width per map, or - for two maps - two widths
  # and the spacer between them.
  pa <- if (is.null(map_widths)) {
    Reduce(`|`, maps)
  } else if (length(map_widths) == length(maps)) {
    Reduce(`|`, maps) + plot_layout(widths = map_widths)
  } else {
    stopifnot(length(maps) == 2, length(map_widths) == 3)
    maps[[1]] + plot_spacer() + maps[[2]] + plot_layout(widths = map_widths)
  }
  if (!is.na(pl[["maps"]]))
    save_panel(pa, panel_file(id, pl[["maps"]], paste0(prefix, "_maps")), FIG_W_DOUBLE, heights[1])

  # b. Each state's top markers (unannotated transcripts skipped, as in the names).
  top <- inv("markers") |>
    filter(state %in% st_order, !grepl(cfg$markers$name_skip_pattern, gene)) |>
    group_by(cell_type, state) |> slice_max(logFC, n = n_top, with_ties = FALSE) |> ungroup() |>
    mutate(state = factor(state, levels = st_order)) |> arrange(state, desc(logFC))
  dot <- inv("marker_expression") |>
    filter(state %in% st_order) |>
    semi_join(distinct(top, cell_type, gene), by = c("cell_type", "gene")) |>
    group_by(cell_type, gene) |> mutate(z = as.vector(scale(mean_log_expression))) |> ungroup() |>
    mutate(ct = factor(ct_names[cell_type], levels = ct_names),
           state = factor(state, levels = rev(st_order)),
           gene = factor(gene, levels = unique(top$gene)))
  n_genes <- table(distinct(top, cell_type, gene)$cell_type)[names(ct_names)]
  stopifnot(nrow(dot) == sum(n_genes * table(defs$cell_type)[names(ct_names)]))
  dot_panel <- function(k) {
    dk <- droplevels(dplyr::filter(dot, ct == k))
    # One label size for every compartment. The panel with the most states used
    # to drop to a smaller one because it had the same height as the others;
    # now that its height follows its state count, it has room for the same type.
    lab_size <- PT_AXIS_TEXT
    ggplot(dk, aes(gene, state)) +
      geom_point(aes(size = percent_nuclei_detected, fill = pmax(pmin(z, 1.5), -1.5)),
                 shape = 21, colour = INK, stroke = 0.2) +
      scale_size_area(max_size = 3.2, limits = c(0, 100), breaks = c(10, 30, 60),
                      name = "Nuclei detected (%)") +
      # The atlas marker panel's ramp, so a filled dot reads the same here.
      scale_expr_fill(limits = c(-1.5, 1.5), breaks = c(-1, 0, 1),
                      name = "Mean expression\n(z across populations)") +
      scale_y_discrete(labels = label_only) +      # the markers are this panel's x axis
      scale_x_discrete(labels = function(x) paste0("*", x, "*")) +
      labs(x = NULL, y = NULL, subtitle = k) +
      theme_publication() +
      theme(axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = PT_ANNOT - 1),
            axis.text.y = ggtext::element_markdown(size = lab_size),
            plot.subtitle = element_text(size = PT_ANNOT, hjust = 0.5),
            legend.title = element_text(size = PT_ANNOT - 1), legend.key.height = unit(3, "mm"))
  }
  # Two compartments sit side by side, each as wide as its gene count needs.
  # Four do not: side by side each is left a sliver and its state labels run off
  # the page, so beyond two they stack and each takes the full width.
  panels <- lapply(unname(ct_names), dot_panel)
  # Stacked, each panel gets height for the states it holds. Equal heights put
  # six fibroblast and mural states in the space two T-cell states have, and
  # their row labels ran together. The constant is each panel's own furniture -
  # the rotated gene labels beneath it and the compartment name above - which
  # does not grow with the number of states, so without it the small panels are
  # squeezed instead.
  n_states <- as.vector(table(defs$cell_type)[names(ct_names)])
  stopifnot(length(n_states) == length(panels), !anyNA(n_states))
  pb <- (if (length(panels) <= 2)
           Reduce(`|`, panels) + plot_layout(widths = as.vector(n_genes), guides = "collect")
         else patchwork::wrap_plots(panels, ncol = 1, guides = "collect",
                                    heights = n_states + 2)) &
    # Legends beneath, so the dots have the width their gene labels need.
    theme(legend.position = "bottom", legend.box = "horizontal", legend.title.position = legend_title,
          legend.key.width = unit(6, "mm"), legend.margin = margin(0, 6, 0, 6))
  save_panel(pb, panel_file(markers_target, pl[["markers"]], paste0(prefix, "_markers")),
             FIG_W_DOUBLE, heights[2])

  # c. Each man's share of his compartment's nuclei in each state, by grade.
  sh <- inv("shares_by_patient") |>
    filter(state %in% st_order) |>
    mutate(state = factor(state, levels = rev(st_order)), ct = factor(ct_names[cell_type], levels = ct_names),
           grade = factor(sub("gleason_(.)plus(.)", "\\1+\\2", grade), levels = names(GL_SHORT)))
  pc <- ggplot(sh, aes(100 * share, state, fill = grade, colour = grade)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, alpha = 0.35, linewidth = 0.3,
                 position = position_dodge(0.75, orientation = "y")) +
    # Dodged along y only: a dodge along x pushed the men at a share of 0 off the axis.
    geom_point(size = 0.9, position = position_dodge(0.75, orientation = "y")) +
    facet_grid(ct ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = GL_SHORT, name = NULL) + scale_colour_manual(values = GL_SHORT, name = NULL) +
    scale_y_discrete(labels = if (external) function(x) rep("", length(x)) else legend_label) +
    # A state whose men all sit at a share of 0 had its box cut in half by the
    # axis line; the left expansion gives every box its own edge.
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.03, 0.04))) +
    labs(x = if (external) "Share of the\ncompartment (%)" else "Share of the compartment's\nnuclei (%)",
         y = NULL) +
    # No rules: the panels of a row are drawn in one patchwork row with the same
    # state order and facet spacing, so the rows line up physically and a reader
    # carries a row across on alignment alone.
    theme_publication() +
    theme(axis.text.y = if (external) element_blank() else
            ggtext::element_markdown(size = PT_AXIS_TEXT, lineheight = 1.1),
          strip.text.y = element_blank(),
          legend.position = "top", legend.margin = margin(0, 0, 0, 0))
  save_panel(pc, panel_file(id, pl[["shares"]], paste0(prefix, "_shares")), FIG_W_SINGLE, heights[3])

  # d. The difference in share with its exact 95% interval (P values: Supplementary Tables).
  fd <- inv("grade_tests") |>
    filter(state %in% st_order) |>
    mutate(state = factor(state, levels = rev(st_order)), ct = factor(ct_names[cell_type], levels = ct_names))
  stopifnot(nrow(fd) == length(st_order), !anyNA(fd$ci_low))
  pd <- ggplot(fd, aes(y = state)) +
    no_effect_v(0) +
    geom_segment(aes(x = 100 * ci_low, xend = 100 * ci_high, yend = state), linewidth = 0.4, colour = INK) +
    geom_point(aes(x = 100 * difference_4plus3_minus_3plus4), size = 2, colour = INK) +
    facet_grid(ct ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
    labs(x = if (external) "Δ share, % points\n(4+3 − 3+4)\n95% CI" else
              "Δ share, % points (4+3 − 3+4),\nwith 95% interval", y = NULL) +
    # The row labels live on the first panel of the row. Repeating fourteen
    # state names beside a panel this narrow would cost more width than the
    # labels are worth, and every panel in the row shares one row order.
    theme_publication() +
    # The compartment strips are carried by the last panel of the row, so they
    # are not printed twice down the middle of the figure.
    theme(axis.text.y = element_blank(),
          strip.text.y = element_text(angle = 0, size = PT_AXIS_TITLE))
  # Standalone there is no panel c alongside to read the rows off, and an
  # estimate against an unnamed row says nothing, so the state names come back.
  save_panel(pd, panel_file(id, pl[["diffs"]], paste0(prefix, "_differences")), FIG_W_SINGLE, heights[3],
             standalone = list(scale_y_discrete(labels = label_only),
                               theme(axis.text.y = ggtext::element_markdown(size = PT_ANNOT - 1))))

  # e. Do these states exist in a cohort someone else annotated?
  # Each state's markers are scored across the external cells and the state is
  # asked to separate the published label it should be (R/40). Chance is 0.5.
  pe <- NULL
  if (external) {
    ev <- read.csv(path_investigations("state_external_validation.csv"), stringsAsFactors = FALSE) |>
      filter(state %in% st_order) |>
      mutate(state = factor(state, levels = rev(st_order)), ct = factor(ct_names[cell_type], levels = ct_names))
    stopifnot(nrow(ev) == length(st_order), all(ev$top_label_is_expected))
    n_tum <- unique(ev$n_external_tumors)
    stopifnot(length(n_tum) == 1)
    pe <- ggplot(ev, aes(auc_expected_vs_rest, state)) +
      no_effect_v(0.5) +
      geom_segment(aes(x = 0.5, xend = auc_expected_vs_rest, yend = state),
                   colour = "grey70", linewidth = 0.4) +
      # The colour is the key to the maps in (a), which carry no legend of their
      # own: the same state, the same hue, named once here.
      geom_point(aes(colour = state), size = 2.4) +
      scale_colour_manual(values = state_col, guide = "none") +
      # The published label the state scored highest on, so the reader sees
      # WHICH known cell type it matched, not only that it matched something.
      # Sits just above its own point. A full line higher, as it was when only
      # five states were drawn, now collides with the row above.
      geom_text(aes(label = top_scoring_label), hjust = 1.12, vjust = -0.55,
                size = (PT_ANNOT - 1.5) / .pt, colour = "grey30", family = PUB_FONT) +
      facet_grid(ct ~ ., scales = "free_y", space = "free_y", labeller = label_wrap_gen(14)) +
      scale_x_continuous(limits = c(0.45, 1.06), breaks = c(0.5, 0.75, 1),
                         labels = c("0.5", "0.75", "1")) +
      scale_y_discrete(labels = legend_label) +
      labs(x = paste0("AUC in an independent\ncohort (", n_tum, " patients)"), y = NULL) +
      theme_publication() +
      theme(axis.text.y = ggtext::element_markdown(size = PT_AXIS_TEXT, lineheight = 1.1),
            strip.text.y = element_blank())
    save_panel(pe, panel_file(id, pl[["external"]], paste0(prefix, "_external")),
               FIG_W_SINGLE, heights[length(heights)])
  }

  if (main) {
    # The markers become their own supplementary figure; the promoted figure is
    # the maps over one row of three panels that share the state labels.
    # Not tag_panels(): this is one plot, and tagging it printed a lone "a"
    # with no "b" for a reader to look for. A figure is lettered only when it
    # has more than one panel.
    save_sup(wrap_elements(full = pb), display_file(markers_target), FIG_W_DOUBLE, heights[2])
    # An extra panel, when given, is the compartment-level comparison: the same
    # question as (d) one level up, so it closes the figure rather than opening
    # it, and the letters still run in the order the Results cite them.
    row <- (pe | pc | pd) + plot_layout(widths = c(1.7, 1.05, 1.1))
    body <- if (show_maps) wrap_elements(full = pa) / row else row
    hh <- if (show_maps) heights[-2] else heights[3]
    if (!is.null(extra)) {
      body <- body / wrap_plots(extra, design = c(area(1, 1, 1, 10)))
      hh <- c(hh, 55)
      save_panel(extra, panel_file(id, extra_letter, "composition_effects"), FIG_W_DOUBLE, 55)
    }
    # Fourteen states make the middle row tall; the figure carries the whole
    # microenvironment and is allowed the height it needs, as Figure 4 is.
    # Where it lands follows the ID, not `main`: `main` chooses the panel set
    # (maps, external, shares, diffs), and a supplementary figure may want that
    # same set. Keyed on `main` instead, a demoted figure silently wrote itself
    # into figures/manuscript/.
    save_composite(tag_panels(body + plot_layout(heights = hh)),
                   display_file(id), fig_width, sum(hh),
                   dir = path_figures(if (startsWith(id, "sfig:")) "supplementary" else "manuscript"),
                   max_height_mm = sum(hh), max_width_mm = fig_width)
  } else {
    save_sup(tag_panels(wrap_elements(full = pa) / wrap_elements(full = pb) / (pc | pd) +
                        plot_layout(heights = heights)),
             display_file(id), FIG_W_DOUBLE, FIG_H_MAX)
  }
}

# =============================================================================
# sfig:per_patient_qc — Per-patient quality, both modalities
# =============================================================================
message("\n", display_label("sfig:per_patient_qc"), " ...")
# Every called nucleus, before filtering (the filters are S2), as a box per man:
# medians alone hide whether a man's median describes his nuclei. RNA on the left,
# ATAC on the right, so colour is free to mean grade. The fraction of fragments in
# peaks is not shown: it was computed against each run's own peaks and cannot be
# compared between men (Methods); nucleosome signal is shown instead.
rna_n  <- read.csv(path_qc("rna_per_nucleus.csv.gz"), stringsAsFactors = FALSE)
atac_n <- read.csv(path_qc("atac_per_nucleus.csv.gz"), stringsAsFactors = FALSE)
S1_METRIC <- c(nCount_RNA = "RNA molecules (UMIs) per nucleus",
               total_fragments = "ATAC fragments per nucleus",
               nFeature_RNA = "Genes detected per nucleus",
               TSS_enrichment = "Transcription start site enrichment",
               percent_mitochondrial = "Mitochondrial reads (%)",
               nucleosome_signal = "Nucleosome signal")
S1_LOG <- c("nCount_RNA", "total_fragments", "nFeature_RNA")
# Whiskers at the 5th and 95th percentiles, computed here, so a handful of
# extreme nuclei neither stretch the axes nor vanish silently.
s1_box <- bind_rows(
  rna_n |> select(sample_id, nCount_RNA, nFeature_RNA, percent_mitochondrial) |>
    pivot_longer(-sample_id, names_to = "metric"),
  atac_n |> select(sample_id, total_fragments, TSS_enrichment, nucleosome_signal) |>
    pivot_longer(-sample_id, names_to = "metric")) |>
  filter(is.finite(value)) |>
  group_by(sample_id, metric) |>
  summarise(ymin = quantile(value, 0.05), lower = quantile(value, 0.25),
            middle = median(value), upper = quantile(value, 0.75),
            ymax = quantile(value, 0.95), .groups = "drop")
# Men ordered by grade, then age; the atlas-only 4+5 tumor sits apart.
s1_men <- all_s |> arrange(grade_rank[gleason_group], age) |>
  mutate(grade = sub("Gleason ", "", pretty_label(gleason_group)),
         x = seq_len(n()) + (gleason_group == "gleason_4plus5") * 0.8)
s1_box <- s1_box |> left_join(s1_men[, c("sample_id", "grade", "x")], by = "sample_id") |>
  mutate(metric_lab = factor(S1_METRIC[metric], levels = S1_METRIC))
stopifnot(!anyNA(s1_box$x), nrow(s1_box) == length(S1_METRIC) * nrow(s1_men))
s1_panel <- function(m) {
  p <- ggplot(filter(s1_box, metric == m), aes(x, group = sample_id)) +
    geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax,
                     fill = grade),
                 stat = "identity", width = 0.62, linewidth = 0.3, colour = INK, alpha = 0.55) +
    scale_fill_manual(values = GL3, labels = GLAB5,
                      name = NULL, drop = FALSE) +
    scale_x_continuous(breaks = s1_men$x, labels = s1_men$sample_id, expand = expansion(add = 0.6)) +
    facet_wrap(~ metric_lab) +
    labs(x = NULL, y = NULL) +
    theme_publication() +
    # Angled at the house size rather than shrunk to fit: eleven patient labels
    # across a half-width panel collided even at 6.5 pt, which is the wrong
    # trade - the layout was the problem, not the type.
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = PT_AXIS_TEXT),
          strip.text = element_text(size = PT_ANNOT))
  if (m %in% S1_LOG) p + scale_y_log10(labels = scales::label_comma()) else
    p + scale_y_continuous(labels = scales::label_comma())
}
s1 <- tag_panels(wrap_plots(lapply(names(S1_METRIC), s1_panel), ncol = 2, guides = "collect")) &
  theme(legend.position = "top")
save_panel(s1, panel_file("sfig:per_patient_qc", "", "per_patient_qc"), FIG_W_DOUBLE, 162)
save_sup(s1, display_file("sfig:per_patient_qc"), FIG_W_DOUBLE, 162)

# =============================================================================
# sfig:qc_filtering — QC filtering
# =============================================================================
message("\n", display_label("sfig:qc_filtering"), " ...")
# (a) Each excluded nucleus counted once, as a share of the man's called nuclei,
# split by how many criteria it failed. Stacking the per-criterion counts, as this
# panel once did, counted a nucleus once per criterion and overstated exclusions
# by up to 64 per cent. The per-man thresholds are Supplementary Table 9.
dec <- read.csv(path_qc("qc_filter_decisions.csv.gz"), stringsAsFactors = FALSE)
flow <- read.csv(path_qc("qc_filter_summary.csv"), stringsAsFactors = FALSE)
S2_REASON <- c(rna_counts_low = "Too few RNA molecules", rna_counts_high = "Too many RNA molecules",
               rna_features_low = "Too few genes detected", mito_high = "Too many mitochondrial reads",
               atac_frag_low = "Too few ATAC fragments",
               tss_low = "Low transcription start\nsite enrichment",
               nucleosome_high = "High nucleosome signal")
# Every criterion flag is labeled ("fail_reason" is the text summary, not a flag).
stopifnot(setequal(paste0("fail_", names(S2_REASON)),
                   setdiff(grep("^fail_", names(dec), value = TRUE), "fail_reason")))
s2_men <- all_s |> arrange(grade_rank[gleason_group], age) |>
  mutate(grade = sub("Gleason ", "", pretty_label(gleason_group)),
         x = seq_len(n()) + (gleason_group == "gleason_4plus5") * 0.8)
excl <- dec |> group_by(sample_id) |>
  summarise(n = n(), One = sum(n_failed == 1), Two = sum(n_failed == 2),
            `Three or more` = sum(n_failed >= 3), .groups = "drop") |>
  pivot_longer(c(One, Two, `Three or more`), names_to = "k", values_to = "m") |>
  mutate(pct = 100 * m / n, k = factor(k, c("Three or more", "Two", "One"))) |>
  left_join(s2_men[, c("sample_id", "x")], by = "sample_id")
excl_tot <- excl |> group_by(sample_id) |> summarise(m = sum(m))
stopifnot(all(excl_tot$m == (flow$n_input - flow$n_pass)[match(excl_tot$sample_id, flow$sample_id)]))
s2a <- ggplot(excl, aes(x, pct, fill = k)) +
  geom_col(width = 0.7) +
  # Each man's grade, in the colours of (b)'s key.
  geom_tile(data = s2_men, aes(x = x, y = -0.9), fill = I(GL3[s2_men$grade]),
            width = 0.7, height = 0.9, inherit.aes = FALSE) +
  scale_fill_manual(values = c(One = "grey80", Two = "grey55", `Three or more` = "grey25"),
                    breaks = c("One", "Two", "Three or more"), name = "Criteria failed") +
  scale_x_continuous(breaks = s2_men$x, labels = s2_men$sample_id, expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = seq(0, 100, 5), expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "Nuclei excluded (% of called)") +
  theme_publication() +
  theme(axis.text.x = element_text(size = PT_ANNOT - 1), legend.position = "right",
        legend.title = element_text(size = PT_ANNOT)) +
  guides(fill = guide_legend(ncol = 1))
save_panel(s2a, panel_file("sfig:qc_filtering", "a", "nuclei_excluded"), FIG_W_DOUBLE, 62)

# (b) Which criteria did the work: the share of each man's excluded nuclei that
# failed each one (a nucleus can fail more than one).
s2_inv <- dec |> filter(!pass_qc) |> group_by(sample_id) |>
  summarise(across(all_of(paste0("fail_", names(S2_REASON))), ~ 100 * mean(.x)), .groups = "drop") |>
  pivot_longer(-sample_id, names_to = "reason", values_to = "pct") |>
  mutate(reason = factor(S2_REASON[sub("^fail_", "", reason)], levels = rev(S2_REASON))) |>
  left_join(s2_men[, c("sample_id", "grade")], by = "sample_id")
s2b <- ggplot(s2_inv, aes(pct, reason, colour = grade)) +
  geom_point(size = 1.6, alpha = 0.85,
             position = position_jitter(height = 0.18, width = 0, seed = PROJECT_SEED)) +
  scale_colour_manual(values = GL3, labels = GLAB5, name = NULL) +
  # A nucleus can fail more than one criterion, so these shares need not reach
  # 100 and the axis is not held there: at the full width the points sat in the
  # left half of the panel, and a man at 0 had his point cut by the axis line.
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.04, 0.05))) +
  labs(x = "Excluded nuclei failing the criterion (%)", y = NULL) +
  theme_publication() +
  theme(legend.position = "right", axis.text.y = element_text(lineheight = 0.9)) +
  guides(colour = guide_legend(ncol = 1))
save_panel(s2b, panel_file("sfig:qc_filtering", "b", "criteria"), FIG_W_DOUBLE, 66)
# (a) is freed from (b)'s wide labels, so it is not pushed to the right.
save_sup(tag_panels(free(s2a) / s2b + plot_layout(heights = c(1, 1.1))),
         display_file("sfig:qc_filtering"), FIG_W_DOUBLE, 130)

# =============================================================================
# sfig:ambient_doublets — Ambient RNA and doublets
# =============================================================================
message("\n", display_label("sfig:ambient_doublets"), " ...")
# Men ordered by grade then age, the atlas-only 4+5 tumor apart, and lined up
# down the figure: every panel shares one x range. One panel per row, so the
# patient labels sit horizontally.
s3_men <- all_s |> arrange(grade_rank[gleason_group], age) |>
  mutate(grade = sub("Gleason ", "", pretty_label(gleason_group)),
         x = seq_len(n()) + (gleason_group == "gleason_4plus5") * 0.8)
s3_x <- scale_x_continuous(breaks = s3_men$x, labels = s3_men$sample_id,
                           limits = range(s3_men$x) + c(-0.6, 0.6), expand = c(0, 0))
s3_small <- theme(axis.text.x = element_text(size = PT_ANNOT - 1))
AMB_THR <- settings$ambient_rna$contamination_concern_threshold

# (a) Ambient RNA per nucleus. Medians alone hid that a fifth to nearly half of
# each man's nuclei exceed the per-nucleus threshold; (b) says how many.
amb <- read.csv(path_qc("decontx_per_nucleus.csv.gz"), stringsAsFactors = FALSE)
amb_box <- amb |> group_by(sample_id) |>
  summarise(ymin = quantile(decontx_contamination, .05), lower = quantile(decontx_contamination, .25),
            middle = median(decontx_contamination), upper = quantile(decontx_contamination, .75),
            ymax = quantile(decontx_contamination, .95),
            above = 100 * mean(decontx_contamination > AMB_THR), .groups = "drop") |>
  left_join(s3_men[, c("sample_id", "grade", "x")], by = "sample_id")
amb_sum <- read.csv(path_qc("decontx_summary_by_sample.csv"), stringsAsFactors = FALSE)
stopifnot(!anyNA(amb_box$x), nrow(amb_box) == nrow(s3_men),
          all(abs(amb_box$middle - amb_sum$median_contamination[match(amb_box$sample_id, amb_sum$sample_id)]) < 1e-9))
s3a <- ggplot(amb_box, aes(x, group = sample_id)) +
  # A threshold, not a no-effect line: the accent colour, as for every threshold.
  geom_hline(yintercept = AMB_THR, linetype = "dashed", colour = ACCENT, linewidth = 0.4) +
  annotate("text", x = mean(tail(sort(s3_men$x), 2)), y = AMB_THR, label = "Threshold",
           vjust = -0.5, size = (PT_ANNOT - 1) / .pt, family = PUB_FONT, colour = INK) +
  geom_boxplot(aes(ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax,
                   fill = grade),
               stat = "identity", width = 0.62, linewidth = 0.3, colour = INK, alpha = 0.55) +
  scale_fill_manual(values = GL3, labels = GLAB5,
                    name = NULL) +
  s3_x + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Ambient RNA per nucleus\n(fraction, DecontX)") +
  theme_publication() + s3_small
save_panel(s3a, panel_file("sfig:ambient_doublets", "a", "ambient_per_nucleus"), FIG_W_DOUBLE, 50)

s3b <- ggplot(amb_box, aes(x, above, fill = grade)) +
  geom_col(width = 0.62, colour = INK, linewidth = 0.3, alpha = 0.55) +
  scale_fill_manual(values = GL3, guide = "none") +
  s3_x + scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Nuclei above the\nthreshold (%)") +
  theme_publication() + s3_small
# The grade key is suppressed above because (a) carries it for the whole figure;
# standalone the three fills would be unexplained, so it comes back.
save_panel(s3b, panel_file("sfig:ambient_doublets", "b", "above_threshold"), FIG_W_DOUBLE, 48,
           standalone = list(scale_fill_manual(values = GL3, name = NULL,
                                               labels = GLAB5),
                             theme(legend.position = "bottom")))

# (c) Doublet calls as a share of each man's nuclei, not counts: the men
# contributed very different numbers of nuclei.
dbl <- read.csv(path_qc("doublet_summary_by_sample.csv"), stringsAsFactors = FALSE)
stopifnot(all(abs(dbl$pct_removed - 100 * dbl$n_doublet_supported / dbl$n_nuclei) < 0.01))
dbl_sh <- dbl |>
  transmute(sample_id, Removed = 100 * n_doublet_supported / n_nuclei,
            `Uncertain, retained` = 100 * n_doublet_uncertain / n_nuclei) |>
  pivot_longer(-sample_id, names_to = "call", values_to = "pct") |>
  mutate(call = factor(call, c("Uncertain, retained", "Removed"))) |>
  left_join(s3_men[, c("sample_id", "x")], by = "sample_id")
s3c <- ggplot(dbl_sh, aes(x, pct, fill = call)) +
  geom_col(width = 0.62) +
  geom_tile(data = s3_men, aes(x = x, y = -0.35), fill = I(GL3[s3_men$grade]),
            width = 0.62, height = 0.35, inherit.aes = FALSE) +
  scale_fill_manual(values = c(Removed = "grey30", `Uncertain, retained` = "grey75"),
                    breaks = c("Removed", "Uncertain, retained"), name = "Doublet call") +
  s3_x + scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "Nuclei (%)") +
  theme_publication() + s3_small +
  theme(legend.title = element_text(size = PT_ANNOT)) + guides(fill = guide_legend(ncol = 1))
save_panel(s3c, panel_file("sfig:ambient_doublets", "c", "doublet_calls"), FIG_W_DOUBLE, 40)

# (d) Agreement of the two modalities' doublet calls, on the full scale.
s3d <- ggplot(dbl |> left_join(s3_men[, c("sample_id", "grade", "x")], by = "sample_id"),
              aes(x, modality_agreement, colour = grade)) +
  geom_point(size = 2) +
  scale_colour_manual(values = GL3, guide = "none") +
  s3_x + scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "RNA and ATAC\ncalls agree (%)") +
  theme_publication() + s3_small
save_panel(s3d, panel_file("sfig:ambient_doublets", "d", "modality_agreement"), FIG_W_DOUBLE, 48,
           standalone = list(scale_colour_manual(values = GL3, name = NULL,
                                                 labels = GLAB5),
                             theme(legend.position = "bottom"),
                             guides(colour = guide_legend(override.aes = list(size = 2)))))
save_sup(tag_panels(s3a / s3b / s3c / s3d +
                      plot_layout(guides = "collect", heights = c(1.3, 1, 1, 1))) &
           theme(legend.position = "right"),
         display_file("sfig:ambient_doublets"), FIG_W_DOUBLE, 165)

# =============================================================================
# sfig:embedding_choice — Embedding choice
# =============================================================================
message("\n", display_label("sfig:embedding_choice"), " ...")
# Why clustering and annotation used the patient-aligned embedding: uncorrected,
# each man forms his own island (a); aligned, men mix within cell types (b); the
# same in numbers (c); and the one ATAC LSI component excluded for tracking
# sequencing depth (d). No test uses the aligned embedding.
s6_obj <- readRDS(path_results("_objects", "multiome_final.rds"))
stopifnot(all(c("umap_unadj", "umap_align") %in% SeuratObject::Reductions(s6_obj)))
um_of <- function(red, label) {
  e <- SeuratObject::Embeddings(s6_obj, red)[, 1:2]
  data.frame(u1 = e[, 1], u2 = e[, 2], sample_id = s6_obj$sample_id, emb = label)
}
um <- bind_rows(um_of("umap_unadj", "Uncorrected"), um_of("umap_align", "Aligned by patient (Harmony)")) |>
  mutate(emb = factor(emb, c("Uncorrected", "Aligned by patient (Harmony)")),
         sample_id = factor(sample_id, levels = paste0("TU", sort(as.integer(sub("TU", "", unique(sample_id)))))))
# Eleven patients: a qualitative palette without the two grade colours.
PAT <- setNames(c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77",
                  "#CC6677", "#882255", "#AA4499", "#BBBBBB", "#555555"), levels(um$sample_id))
set.seed(PROJECT_SEED); um <- um[sample(nrow(um)), ]   # no patient drawn last on top
rm(s6_obj); invisible(gc())
umap_p <- function(e) { d <- dplyr::filter(um, emb == e)
  ggplot(d, aes(u1, u2, colour = sample_id)) +
    ggrastr::rasterise(geom_point(size = 0.05, alpha = 0.5, stroke = 0), dpi = 600) +
    scale_colour_manual(values = PAT, name = "Patient") +
    facet_wrap(~ emb) + theme_publication() +
    umap_corner(d$u1, d$u2) +
    theme(strip.text = element_text(size = PT_ANNOT)) +
    guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1), ncol = 1))
}
s6a <- umap_p("Uncorrected"); s6b <- umap_p("Aligned by patient (Harmony)")
# (c) Clusters and how far one man dominates them.
s6_emb <- read.csv(path_qc("embedding_comparison.csv")) |>
  mutate(e = sprintf("%s\n(median %d%%\nfrom one patient)",
                     c(wnn_unadjusted = "Uncorrected", wnn_sample_aligned = "Aligned")[embedding],
                     round(100 * median_max_patient_fraction)),
         e = factor(e, e[order(embedding != "wnn_unadjusted")]))
cl <- s6_emb |> transmute(e, `Clusters` = n_clusters, `Over 80% from one patient` = n_clusters_single_patient_gt80pct) |>
  tidyr::pivot_longer(-e, names_to = "m", values_to = "n") |> mutate(m = factor(m, c("Clusters", "Over 80% from one patient")))
s6c <- ggplot(cl, aes(e, n, fill = m)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.68) +
  geom_text(aes(label = n), position = position_dodge(width = 0.72), vjust = -0.4, size = PT_ANNOT / .pt, family = PUB_FONT, colour = INK) +
  scale_fill_manual(values = c(Clusters = "grey75", `Over 80% from one patient` = "grey30"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 40, 10), expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Clusters") + theme_publication() +
  theme(legend.position = "top", legend.direction = "vertical", axis.ticks.x = element_blank(),
        axis.text.x = element_text(size = PT_ANNOT - 0.5, lineheight = 0.95))
# (d) LSI components against sequencing depth.
lsi <- read.csv(path_qc("lsi_depth_correlation.csv"))
S6_THR <- settings$dimreduc$atac_lsi_depth_cor_threshold
s6_drop <- lsi |> filter(abs(correlation) > S6_THR)
stopifnot(identical(s6_drop$component, 1L))
s6d <- ggplot(lsi, aes(component, correlation)) +
  geom_hline(yintercept = c(-1, 1) * S6_THR, linetype = "dashed", colour = ACCENT, linewidth = 0.4) +
  geom_point(size = 1.1, colour = MUTED) +
  geom_point(data = s6_drop, size = 1.8, colour = INK) +
  annotate("text", x = s6_drop$component + 1.2, y = s6_drop$correlation, hjust = 0, size = (PT_ANNOT - 1) / .pt, family = PUB_FONT,
           label = sprintf("Excluded (r = %.2f)", s6_drop$correlation)) +
  labs(x = "ATAC LSI component", y = "Correlation with\nsequencing depth") + theme_publication()
s6a <- s6a + theme(legend.position = "none")
s6_top <- (s6a | s6b) + plot_layout(guides = "collect") & theme(legend.position = "right")
s6 <- tag_panels(s6_top / (s6c | s6d) + plot_layout(heights = c(1.25, 1)))
save_panel(s6a, panel_file("sfig:embedding_choice", "a", "umap_uncorrected"), HALF, 70)
save_panel(s6b, panel_file("sfig:embedding_choice", "b", "umap_aligned"), HALF, 70)
save_panel(s6c, panel_file("sfig:embedding_choice", "c", "cluster_domination"), HALF, 60)
save_panel(s6d, panel_file("sfig:embedding_choice", "d", "lsi_depth"), HALF, 60)
save_sup(s6, display_file("sfig:embedding_choice"), FIG_W_DOUBLE, 140)

# =============================================================================
# sfig:annotation_evidence — Annotation evidence
# =============================================================================
message("\n", display_label("sfig:annotation_evidence"), " ...")
# One row per cluster, read across: whether each of the three methods gives the
# final name, what a dissenting method said, the confidence R/12 assigned by
# rule, cluster size, atlas match, and whether one man dominates. Greys only:
# nothing here is about grade.
ev <- tbl("cluster_annotation_evidence.csv")
# The high-confidence threshold of R/12, checked against its output below; 80%
# from one man is the concern line used for clusters throughout.
CONF_HIGH <- 0.60; SHARE_FLAG <- 0.80
lab_ct <- function(x) short_ct(x)
# Rows: grouped by final cell type (in the atlas order), largest cluster first.
ev <- ev |>
  mutate(final = lab_ct(cell_type_reviewed),
         conf = factor(c(high = "High", medium = "Medium", low_review_required = "Low")[annotation_confidence],
                       c("High", "Medium", "Low")),
         ct_rank = match(cell_type_reviewed, names(CT))) |>
  arrange(ct_rank, desc(n_nuclei)) |>
  mutate(row = factor(paste0(final, " · ", cluster), levels = rev(paste0(final, " · ", cluster))))
stopifnot(!anyNA(ev$ct_rank), !anyNA(ev$conf),
          all(ev$median_transfer_score[ev$conf == "High"] >= CONF_HIGH))
row_y <- scale_y_discrete(expand = expansion(add = 0.6))
# Rows worth reading (not High) are shaded in every column.
shade <- function() geom_rect(data = filter(ev, conf != "High") |> mutate(yi = as.integer(row)),
                              aes(ymin = yi - 0.5, ymax = yi + 0.5), xmin = -Inf, xmax = Inf,
                              fill = "grey92", inherit.aes = FALSE)
bare_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
top_x <- theme(axis.title.x = element_text(size = PT_ANNOT), axis.text.x = element_text(size = PT_ANNOT - 1))
# (1) Evidence: each source's call against the final label.
evid <- ev |> transmute(row, final, conf,
                        Reference = lab_ct(cell_type_reference), Markers = lab_ct(marker_best),
                        Chromatin = lab_ct(atac_best)) |>
  tidyr::pivot_longer(c(Reference, Markers, Chromatin), names_to = "source", values_to = "call") |>
  mutate(source = factor(source, c("Reference", "Markers", "Chromatin")),
         agrees = call == final)
# R/12 scores agreement against the reference label and keeps it unless markers
# and chromatin both disagree; the figure shows agreement with the final label.
stopifnot(with(ev, all(cell_type_reviewed[conf != "Low"] == cell_type_reference[conf != "Low"])),
          with(ev, all(marker_best[conf == "Low"] == cell_type_reviewed[conf == "Low"])))
p_ev <- ggplot(evid, aes(source, row)) + shade() +
  geom_point(aes(fill = agrees), shape = 21, size = 2, colour = INK, stroke = 0.35) +
  scale_fill_manual(values = c(`TRUE` = INK, `FALSE` = "white"), labels = c(`TRUE` = "Method agrees with the cluster's name", `FALSE` = "Method disagrees"),
                    name = NULL, breaks = c("TRUE", "FALSE")) +
  scale_x_discrete(position = "top", labels = c(Reference = "Reference atlas", Markers = "Marker genes", Chromatin = "Chromatin"),
                   expand = expansion(add = 0.5)) + row_y +
  labs(x = NULL, y = NULL) + theme_publication() + coord_cartesian(clip = "off") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(size = PT_ANNOT - 0.5, angle = 90, hjust = 0, vjust = 0.5),
        axis.text.y = element_text(size = PT_ANNOT - 1))
dis <- evid |> filter(!agrees) |> group_by(row) |>
  summarise(txt = paste0(c(Reference = "Atlas", Markers = "Markers", Chromatin = "Chromatin")[as.character(source)], ": ", call, collapse = "; "), .groups = "drop")
p_dis <- ggplot(dis, aes(0, row)) + shade() +
  geom_text(aes(label = txt), hjust = 0, size = (PT_ANNOT - 1.5) / .pt, family = PUB_FONT, colour = INK) +
  scale_x_continuous(limits = c(0, 1), breaks = 0.5, labels = "What the other\nmethod called it", position = "top", expand = c(0, 0)) +
  scale_y_discrete(limits = levels(ev$row), expand = expansion(add = 0.6)) +
  labs(x = NULL, y = NULL) + theme_publication() + bare_y + coord_cartesian(clip = "off") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(size = PT_ANNOT - 0.5))
p_conf <- ggplot(ev, aes(1, row)) + shade() +
  geom_text(aes(label = conf), size = (PT_ANNOT - 1) / .pt, family = PUB_FONT, colour = INK,
            fontface = ifelse(ev$conf == "Low", "bold", "plain")) +
  scale_x_continuous(breaks = 1, labels = "Confidence", position = "top", expand = expansion(add = 0.5)) + row_y +
  labs(x = NULL, y = NULL) + theme_publication() + bare_y +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x.top = element_text(size = PT_ANNOT - 0.5))
p_n <- ggplot(ev, aes(n_nuclei, row)) + shade() +
  geom_col(fill = "grey55", width = 0.65, orientation = "y") +
  scale_x_log10(breaks = c(1, 10, 100, 1000), labels = c("1", "10", "100", "1k"), position = "top",
                expand = expansion(mult = c(0, 0.05))) + row_y +
  labs(x = "Nuclei in\ncluster", y = NULL) + theme_publication() + bare_y + top_x
p_tr <- ggplot(ev, aes(median_transfer_score, row)) + shade() +
  geom_vline(xintercept = CONF_HIGH, linetype = "dashed", colour = ACCENT, linewidth = 0.4) +
  geom_point(size = 1.6, colour = INK) +
  scale_x_continuous(limits = c(0.5, 1), breaks = c(0.6, 0.8, 1), position = "top") + row_y +
  labs(x = "Match to\natlas (0–1)", y = NULL) + theme_publication() + bare_y + top_x
p_pt <- ggplot(ev, aes(100 * max_patient_fraction, row)) + shade() +
  geom_vline(xintercept = 100 * SHARE_FLAG, linetype = "dashed", colour = ACCENT, linewidth = 0.4) +
  geom_point(size = 1.6, colour = INK) +
  # Clear of a cluster drawn from one man, whose dot sits at 100.
  geom_text(aes(x = 110, label = n_patients), hjust = 0, size = (PT_ANNOT - 2) / .pt, family = PUB_FONT, colour = INK) +
  scale_x_continuous(limits = c(0, 124), breaks = c(0, 40, 80), position = "top") + row_y +
  coord_cartesian(clip = "off") +
  labs(x = "Share from one\npatient (%) · patients", y = NULL) + theme_publication() + bare_y + top_x
s4 <- (p_ev | p_dis | p_conf | p_n | p_tr | p_pt) +
  plot_layout(widths = c(0.9, 1.4, 0.8, 1.1, 1, 1.3), guides = "collect") &
  theme(legend.position = "bottom", legend.text = element_text(size = PT_ANNOT))
save_sup(s4, display_file("sfig:annotation_evidence"), FIG_W_DOUBLE, 150)

# ---- sfig:cell_states. The cell populations ----------------------------------------
# Was a main figure. Its maps and grade comparisons became panels e-h of the
# merged Figure 1, and the maps are no longer drawn here: same states, same
# palette, same embeddings, so the figure was printing Figure 1 over again.
# What stays is what Figure 1 does not carry - the external cohort, the
# per-patient shares, the differences with confidence intervals (Figure 1 draws
# those differences as bare bars) and the compartment-level comparison.
message("\n", display_label("sfig:cell_states"), " ...")
# One distinct colour per state, none shared between the compartments (Tol's
# colour-blind-safe set, without the grade colours or the threshold vermillion).
# The compartment-level comparison joins this figure: it asks of the cell types
# what (d) asks of the states, and the Results cite the two together.
prop_ct <- tbl("composition_propeller.csv") |>
  filter(!is.na(diff_proportion)) |>
  mutate(cell_type = factor(cell_type_reviewed, levels = names(CT)))
p_comp <- ggplot(prop_ct, aes(100 * diff_proportion,
                              reorder(short_ct(cell_type), diff_proportion))) +
  no_effect_v(0) +
  geom_errorbar(aes(xmin = 100 * diff_ci_low, xmax = 100 * diff_ci_high), orientation = "y",
                width = 0, linewidth = 0.4, colour = "grey60") +
  geom_point(size = 1.8, colour = INK) +
  scale_x_continuous(breaks = c(-20, 0, 20)) +
  labs(x = "\u0394 share of nuclei, % (4+3 \u2212 3+4)", y = NULL) +
  theme_publication() +
  # Eight rows in 55 mm leave room the default tick size does not use.
  theme(axis.text.y = element_text(size = PT_AXIS_TITLE))

# All fourteen reproducible states in one figure. They were defined by two
# settings groups - the immune compartments and the stromal and vascular ones -
# but the abstract claims fourteen states across the microenvironment, and a
# figure showing only the five immune ones left the other nine in a supplement
# the claim did not point at. One palette, fourteen distinct hues, grouped by
# compartment so a reader can tell at a glance which map a colour belongs to.
state_figure(c("immune_substates", "tissue_states"),
             c(t_cell = "T cells", myeloid = "Myeloid cells",
               fibroblast = "Fibroblasts and mural cells", endothelial = "Endothelium"),
             "sfig:cell_states", extra = p_comp,
             ct_pal = list(t_cell      = c("#332288", "#AA3377"),
                           myeloid     = c("#EE6677", "#66CCEE", "#999933"),
                           fibroblast  = c("#882255", "#CC6677", "#DDCC77",
                                           "#6699CC", "#44AA99", "#661100"),
                           endothelial = c("#117733", "#EE8866", "#77AADD")),
             map_widths = c(1.06, 1.06, 1.06, 0.82),
             heights = c(60, 166, 140), markers_id = "sfig:immune_state_markers",
             external = TRUE, main = TRUE, prefix = "cell_states",
             map_legend = FALSE, fig_width = 190, show_maps = FALSE)

# The stromal and vascular states are no longer drawn separately: they are in
# the merged cell-state figure above, with the immune ones.

# =============================================================================
# sfig:partition_null panel b — the exploratory tier of the released resource
# =============================================================================
# This was a supplementary figure of its own, eleven figures away from the
# panel above. It asks the same question of the same null at a looser
# threshold, so the reader was being sent across the supplement to compare two
# tiers of one control. It is panel b now; panel a is p2c, built much earlier.
message("\n", display_label("sfig:partition_null"), " panel b ...")
# Nominal hits (P < 0.01) per result table against the exact permutation null:
# each table relative to the median of the 126 divisions of the ten men, so
# tables of any size share one axis. The textbook 1% expectation is marked to
# show how far it misjudges the background in this cohort. Same data as
# Supplementary Table 5, at P < 0.01 rather than FDR.
s8_st <- tbl("permutation_statistics.csv") |> filter(set == "primary", statistic == "n_nominal_p01", !is.na(value)) |>
  left_join(tbl("permutation_partitions.csv")[, c("split", "is_grade_split")], by = "split")
# Features tested, from the result tables themselves: the resource manifest has
# no row for a table with nothing to export.
tested <- function(mod, ct) nrow(tbl(sprintf(c(RNA = "de_pseudobulk_%s.csv", ATAC = "da_pseudobulk_%s.csv",
                                               motif = "chromvar_motif_activity_%s.csv")[[mod]], ct)))
nul <- s8_st |> group_by(modality, cell_type) |>
  summarise(obs = value[is_grade_split], med = median(value), lo = quantile(value, 0.05), hi = quantile(value, 0.95),
            p = mean(value >= value[is_grade_split]), n_splits = n(), .groups = "drop") |>
  mutate(textbook = 0.01 * mapply(tested, modality, cell_type))
stopifnot(all(nul$n_splits == 126), !anyNA(nul$textbook))
# Everything relative to the null median, with one added to both so that a count
# of zero can be drawn on a log scale.
rel <- function(x) (x + 1) / (nul$med + 1)
nul <- nul |> mutate(r_obs = rel(obs), r_lo = rel(lo), r_hi = rel(hi), r_tb = rel(textbook),
                     modality = factor(c(RNA = "Genes", ATAC = "Regions", motif = "Motifs")[modality], c("Genes", "Regions", "Motifs")),
                     cell_type = factor(cell_type, levels = rev(names(CT))))
S8_KEY <- c("Observed (3+4 vs 4+3)",
            "Exhaustive patient-partition null\n5th\u201395th percentile",
            "1% of features tested")
s8 <- ggplot(nul, aes(y = cell_type)) +
  no_effect_v(1) +
  geom_segment(aes(x = r_lo, xend = r_hi, yend = cell_type, colour = S8_KEY[2]), linewidth = 2.6, lineend = "round") +
  geom_point(aes(x = r_tb, shape = S8_KEY[3]), size = 3.2, colour = INK, stroke = 0.9) +
  geom_point(aes(x = r_obs, shape = S8_KEY[1]), size = 2.3, fill = INK, colour = INK) +
  facet_wrap(~ modality, nrow = 1) +
  scale_colour_manual(values = setNames("grey75", S8_KEY[2]), name = NULL) +
  scale_shape_manual(values = setNames(c(23, 124), S8_KEY[c(1, 3)]), name = NULL, breaks = S8_KEY[c(1, 3)]) +
  scale_x_log10(breaks = c(0.25, 1, 4, 16), labels = c("0.25", "1", "4", "16")) +
  scale_y_discrete(labels = short_ct) +
  labs(x = expression("Features at " * italic(P) * " < 0.01, relative to the median division"), y = NULL) +
  theme_publication() +
  theme(legend.position = "top", legend.box = "horizontal", strip.text = element_text(size = PT_ANNOT),
        panel.spacing.x = unit(4, "mm")) +
  guides(colour = guide_legend(order = 2, override.aes = list(linewidth = 2.6)), shape = guide_legend(order = 1))
save_panel(s8, panel_file("sfig:partition_null", "b", "exploratory_tier"), FIG_W_DOUBLE, 70)
# Both tiers, stacked, sharing the cell-type axis and the modality facets.
save_sup(tag_panels(p2c / s8 + patchwork::plot_layout(heights = c(60, 70))),
         display_file("sfig:partition_null"), FIG_W_DOUBLE, 130)


# =============================================================================
# fig:grade_spectrum — is the difference a step at the boundary or a gradient?
# =============================================================================
message("\n", display_label("fig:grade_spectrum"), " ...")
# The 3+4 against 4+3 contrast cannot distinguish a difference confined to that
# boundary from one point on a gradient running the length of the grade scale.
# The profile can. The figure is built in the order the argument runs: first
# every candidate across every transition, so the reader sees that ADIRF was
# not chosen after the fact, then ADIRF's own profile in each cohort.
GG <- c("3+3", "3+4", "4+3", "8", "9-10")
STEPS <- c(GG1_GG2 = "3+3 / 3+4", GG2_GG3 = "3+4 / 4+3",
           GG3_GG4 = "4+3 / 8",   GG4_GG5 = "8 / 9-10")
BOUNDARY <- 2L                      # the transition that decides management
# Drawn at the double-column width like every other figure. A wider figure is
# placed on a turned page, where it is printed at 104% of its drawn size while
# an upright figure is printed at 92%; the type would then be an eighth larger
# here than in the rest of the paper, which reads as a zoomed figure.
spec_tbl <- tbl("candidate_gene_grade_spectrum.csv")
co_short <- function(x) ifelse(grepl("TCGA", x), "TCGA-PRAD", "Rayford 2021")
# Gene symbols are italic; the lead gene is bold italic so its row is found at
# a glance. Rendered by element_markdown on the axis.
LEAD_GENE <- "ADIRF"
md_lead <- function(g) ifelse(g == LEAD_GENE, paste0("***", g, "***"), paste0("*", g, "*"))

# (a) The screen. Every candidate, every transition, both cohorts. Size is the
# step in units of the gene's own spread across tumors, which is what makes
# two platforms and seven expression levels comparable; direction is the shape;
# the correction is the fill. Without this panel the reader has to take on
# trust that ADIRF is the only one, and the contrast is the point of the figure.
scr <- spec_tbl |>
  select(external_cohort, gene, all_of(paste0("step_mad_", names(STEPS))),
         all_of(paste0("p_", names(STEPS))), all_of(paste0("q_", names(STEPS)))) |>
  tidyr::pivot_longer(-c(external_cohort, gene), names_to = c(".value", "key"),
                      names_pattern = "^(step_mad|p|q)_(GG._GG.)$") |>
  mutate(step = factor(unname(STEPS[key]), unname(STEPS)),
         cohort = factor(co_short(external_cohort), c("TCGA-PRAD", "Rayford 2021")),
         state = factor(ifelse(q < 0.05, "FDR < 0.05",
                        ifelse(p < 0.05, "P < 0.05 only", "Not significant")),
                        c("FDR < 0.05", "P < 0.05 only", "Not significant")),
         dir = factor(ifelse(step_mad < 0, "Lower in the higher grade",
                                           "Higher in the higher grade"),
                      c("Higher in the higher grade", "Lower in the higher grade")),
         # The lead gene is set bold as well as italic, so the row the figure is
         # about is found at a glance. This was a hand edit on the drawn SVG
         # until now; in the script it survives a rebuild. Order is taken on the
         # plain symbol, so the markup cannot disturb it.
         gene = factor(md_lead(gene), md_lead(rev(sort(unique(gene))))))
pscreen <- ggplot(scr, aes(step, gene)) +
  annotate("rect", xmin = BOUNDARY - 0.5, xmax = BOUNDARY + 0.5,
           ymin = -Inf, ymax = Inf, fill = "grey93", colour = NA) +
  geom_point(aes(size = abs(step_mad), fill = state, shape = dir),
             colour = INK, stroke = 0.3) +
  facet_wrap(~ cohort) +
  scale_shape_manual(values = c("Higher in the higher grade" = 24,
                                "Lower in the higher grade" = 25), name = NULL) +
  # P italic in the key, as it is everywhere else in the paper.
  scale_fill_manual(values = c("FDR < 0.05" = INK, "P < 0.05 only" = "grey70",
                               "Not significant" = "white"),
                    labels = c("FDR < 0.05" = "FDR < 0.05",
                               "P < 0.05 only" = "*P* < 0.05 only",
                               "Not significant" = "Not significant"),
                    name = NULL, drop = FALSE) +
  scale_size_area(max_size = 3.6, name = "Step size (MAD units)",
                  breaks = c(0.1, 0.3, 0.5)) +
  guides(fill  = guide_legend(order = 1, override.aes = list(shape = 22, size = 2.8)),
         shape = guide_legend(order = 2, override.aes = list(fill = "white", size = 2.4)),
         size  = guide_legend(order = 3, override.aes = list(shape = 25, fill = "white"))) +
  labs(x = "Adjacent grade groups compared", y = NULL) +
  theme_publication() +
  theme(axis.text.y = ggtext::element_markdown(),
        axis.text.x = element_text(size = PT_ANNOT - 2, angle = 30, hjust = 1),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
        legend.position = "right", legend.box = "vertical",
        legend.box.just = "left", legend.margin = margin(l = 0),
        legend.spacing.y = unit(0.5, "mm"),
        legend.text = ggtext::element_markdown(size = PT_ANNOT - 1),
        legend.title = element_text(size = PT_ANNOT - 1),
        legend.key.height = unit(3.2, "mm"),
        strip.text = element_text(size = PT_ANNOT))

# (b, c) ADIRF itself: the one gene the screen leaves standing.
gs <- spec_tbl |> filter(gene == "ADIRF")
stopifnot(nrow(gs) == 2)
long_gs <- bind_rows(lapply(seq_len(nrow(gs)), function(i) {
  r <- gs[i, ]
  data.frame(cohort = r$external_cohort, gg = factor(GG, GG),
             med = as.numeric(r[paste0("median_GG", 1:5)]),
             lo  = as.numeric(r[paste0("lo_GG", 1:5)]),
             hi  = as.numeric(r[paste0("hi_GG", 1:5)]),
             n   = as.integer(r[paste0("n_GG", 1:5)]))
}))
# Center each cohort on its own median and scale, so two platforms share an axis.
long_gs <- long_gs |> group_by(cohort) |>
  mutate(s = stats::mad(med), c0 = stats::median(med),
         med = (med - c0)/s, lo = (lo - c0)/s, hi = (hi - c0)/s) |> ungroup()
QS <- lapply(seq_len(nrow(gs)), function(i)
  as.numeric(gs[i, paste0("q_", names(STEPS))]))
names(QS) <- gs$external_cohort
YBRK <- min(long_gs$lo) - 0.30; YSIG <- max(long_gs$hi) + 0.34
fmt_q <- function(q) ifelse(q < 0.001, sprintf("%.1e", q), sprintf("%.3f", q))
gs_panel <- function(co, ylab, show_y) {
  d <- long_gs[long_gs$cohort == co, ]
  # All four FDRs on ONE line. They used to alternate, every other one a line
  # higher, to keep them from running together in a third of a row; staggered
  # they read as four unrelated notes rather than one row of results, and the
  # eye cannot compare them. At this size the four fit side by side - the
  # overlap checker confirms it - so they sit level and are compared at a
  # glance.
  ann <- data.frame(x = seq_along(STEPS) + 0.5, y = YSIG, lab = fmt_q(QS[[co]]),
                    sig = QS[[co]] < 0.05)
  ann$ytext <- ann$y + 0.26
  ggplot(d, aes(gg, med)) +
    # The band covers BOTH grade groups of the comparison this paper is about,
    # 3+4 and 4+3, not just the higher one. Shading 4+3 alone marked where the
    # expression lands; shading the pair marks the comparison being made, which
    # is what the panel exists to show.
    annotate("rect", xmin = BOUNDARY - 0.5, xmax = BOUNDARY + 1.5,
             ymin = -Inf, ymax = Inf, fill = "grey93", colour = NA) +
    geom_line(aes(group = 1), linewidth = 0.4, colour = INK) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.12, linewidth = 0.4, colour = INK) +
    geom_point(size = 1.9, colour = INK) +
    geom_segment(data = ann, aes(x = x - 0.42, xend = x + 0.42, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3, colour = INK) +
    geom_text(data = ann, aes(x = x, y = ytext, label = lab), inherit.aes = FALSE,
              family = PUB_FONT, size = (PT_ANNOT - 2.5)/.pt, colour = INK,
              fontface = ifelse(ann$sig, "bold", "plain")) +
    geom_text(aes(y = YBRK, label = n), family = PUB_FONT,
              size = (PT_ANNOT - 2.5)/.pt, colour = INK) +
    coord_cartesian(ylim = c(YBRK - 0.16, YSIG + 0.62)) +
    labs(x = "Gleason pattern / grade", y = ylab,
         title = co_short(co)) +
    theme_publication() +
    # Three panels share this row, so the grade labels turn rather than collide
    # and the counts lose their "n=" prefix, which the legend supplies instead.
    # The default 2 mm margins are cut to half a millimetre on the inner sides:
    # across three panels that is several millimetres of gutter returned to the
    # plots, which is the only width available once the page is full.
    theme(plot.margin = margin(1, 0.5, 1, 0.5, "mm"),
          plot.title = element_text(size = PT_ANNOT, hjust = 0),
          axis.text.x  = element_text(angle = 45, hjust = 1, size = PT_ANNOT - 1),
          axis.title.x = element_text(size = PT_ANNOT - 1),
          axis.text.y  = if (show_y) element_text() else element_blank(),
          axis.ticks.y = if (show_y) element_line() else element_blank(),
          axis.title.y = ggtext::element_markdown(lineheight = 1.15, margin = margin(r = 1)))
}
cos <- c("TCGA-PRAD", "Rayford 2021 (GSE169038)")
# One line, not two. A rotated title costs width per LINE, so dropping to one
# gives (b) back several millimetres where the row has none to spare. The
# centering is not lost: the legend says each cohort is centered on its own
# median and scaled so the two platforms share an axis.
pb <- gs_panel(cos[1], "*ADIRF* (MAD units)", TRUE)
pc <- gs_panel(cos[2], NULL, FALSE)

# (d) What the boundary is worth clinically, as two groups of men rather than
# as a model. The earlier version drew the continuous model's predictions at
# three ADIRF levels; this draws the Kaplan-Meier of the men themselves, which
# is the question a reader asks and the form every public tool answers it in.
#
# THE SPLIT IS THE LOWER TERTILE, AND IT WAS NOT SEARCHED FOR. ADIRF carries
# its risk in the bottom of its range, so a median split buries it: the same
# men give HR 0.84 and P = 0.39 cut at the median against HR 0.65 and P = 0.035
# cut at a third. Every threshold from the 10th to the 90th percentile is
# published in adirf_cutpoint_sensitivity.csv so the dependence can be read off
# rather than taken on trust, and the paper's own test stays the continuous one.
#
# The curve is unadjusted and across all grades. Adding Gleason score takes the
# association to HR 0.96 and P = 0.26, which is the real finding here and is
# stated in the legend: ADIRF tracks grade, and grade is what tracks outcome.
# Follow-up is cut at 120 months. Both arms are essentially exhausted by then -
# what lies beyond is one censored man in the high group - and an axis run out
# to 165 would spend a third of the panel drawing nothing. The rows are dropped
# here rather than by a scale limit, so the figure never discards a point while
# drawing it.
pfk <- tbl("outcome_survival_curves.csv") |>
  filter(curve == "ADIRF high vs low, lower tertile", time_months <= 120) |>
  mutate(grp = factor(group, c("low ADIRF", "high ADIRF")))
# base indexing: S4Vectors masks dplyr::slice once the Bioconductor stack loads
pf_cut_all <- tbl("adirf_cutpoint_sensitivity.csv")
pf_cut <- pf_cut_all[which.min(abs(pf_cut_all$percentile - 1/3)), ]
# Hazard ratio with its 95% interval, and the P beneath it. Printing a P on a
# plot is the one place this figure departs from the house rule that sends
# them to a supplementary table; it is on the panel by the author's decision,
# because this is the result a reader comes to the figure for. Two lines, so
# the string does not run under the curve on a panel this narrow.
# Drawn as rich text, not plain: P is a statistical variable and is italic here
# as it is in the running text and in every other key.
pf_note <- sprintf("HR %.2f (%.2f\u2013%.2f)<br>*P* = %s", pf_cut$hazard_ratio,
                   pf_cut$ci_low, pf_cut$ci_high,
                   format(signif(pf_cut$p_two_sided, 2)))
pd <- ggplot(pfk, aes(time_months, 100 * survival, colour = grp, linetype = grp)) +
  geom_step(linewidth = 0.5) +
  # Set in a few months from the axis rather than flush against it, and
  # anchored at its FOOT: two lines hung from the top ran under the x axis in
  # the composite, where the panel is shorter than its standalone export, and
  # the second line landed on the "0" tick.
  ggtext::geom_richtext(data = data.frame(x = 5, y = 4), aes(x, y),
                        label = pf_note, inherit.aes = FALSE,
                        hjust = 0, vjust = 0, colour = INK,
                        family = PUB_FONT, size = PT_ANNOT / .pt, lineheight = 1.05,
                        fill = NA, label.color = NA,
                        label.padding = unit(rep(0, 4), "pt")) +
  scale_colour_manual(values = c("low ADIRF" = INK, "high ADIRF" = "grey55"),
                      name = NULL, labels = c("low *ADIRF*", "high *ADIRF*")) +
  scale_linetype_manual(values = c("low ADIRF" = "solid", "high ADIRF" = "longdash"),
                        name = NULL, labels = c("low *ADIRF*", "high *ADIRF*")) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(breaks = seq(0, 120, 60), expand = expansion(mult = c(0, 0.03))) +
  # The axis carries the conventional name for the endpoint. TCGA's own term
  # is the progression-free interval, which the Methods define, and the
  # curve is its survival function drawn as a percentage.
  labs(x = "Months after surgery", y = "Progression-free survival (%)") +
  theme_publication() +
  # The legend sits inside, top right: past 60 months both curves are below
  # 0.75 and that corner is empty. Keeping it in the panel gives the row back
  # the height a legend underneath would have taken. Bottom right put it on
  # top of the hazard ratio, which holds the other corner.
  # The right margin stays: the last tick reads "120" and needs room to sit
  # inside the canvas. Cut to half a millimetre it ran 12 px over the edge,
  # which the canvas check caught.
  theme(plot.margin = margin(1, 2, 1, 0.5, "mm"),
        axis.title.x = element_text(size = PT_ANNOT),
        axis.title.y = element_text(margin = margin(r = 1)),
        legend.position = c(0.96, 0.98), legend.justification = c(1, 1),
        legend.direction = "vertical",
        legend.background = element_blank(), legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0, "mm"),
        legend.key.width = unit(4, "mm"),
        legend.key.height = unit(3, "mm"),
        legend.text = ggtext::element_markdown(size = PT_ANNOT - 1))

save_panel(pscreen, panel_file("fig:grade_spectrum", "a", "all_candidate_genes"),
           FIG_W_DOUBLE, 70)
save_panel(pd, panel_file("fig:grade_spectrum", "d", "tcga_progression"), 92, 66)
save_panel(pb, panel_file("fig:grade_spectrum", "b", "tcga_profile"), HALF, 70)
save_panel(pc, panel_file("fig:grade_spectrum", "c", "rayford_profile"), HALF, 70)
# Two rows. The screen spans the top; the three ADIRF panels share the second,
# which puts the grade profile in both cohorts next to the outcome it predicts
# instead of a row apart.
#
# The second row is freed from (a)'s panel alignment. Left to align, its three
# panels are squeezed into the width of (a)'s plotting area and stop short
# where (a)'s legend begins, wasting a fifth of the page and crushing the grade
# labels. Freed, the row takes the full width and each panel gets the space it
# needs to be read. (b) is widest because it alone carries the y title.
save_composite(tag_panels(patchwork::free(pscreen, type = "panel", side = "lr") /
                            ((pb | pc | pd) +
                               plot_layout(widths = c(1, 0.88, 1.02))) +
                            plot_layout(heights = c(70, 72))),
               display_file("fig:grade_spectrum"), FIG_W_DOUBLE, 142,
               max_height_mm = 142)


# =============================================================================
# sfig:patient_covariates — what each patient brings to the grade comparison
# =============================================================================
# Per-donor sequencing depth, the nuclei behind each locus and nodal status are
# shown ALONGSIDE the six regions, so that a reader can see for themselves
# whether a technical or clinical variable travels with grade.
# It does: four of the five 4+3 tumors are node-positive against one of five
# 3+4. That is the figure's reason for existing - it is drawn so the
# confounding is visible rather than described, and the text says plainly that
# a node-adjusted model is not estimable at this size.
message("\n", display_label("sfig:patient_covariates"), " ...")

.ss <- read_samples()
.ss <- .ss[.ss$analysis_gleason7_all_races, ]
.aq <- read.csv(path_qc("atac_summary_by_sample.csv"), stringsAsFactors = FALSE)
.ss$frags  <- .aq$median_total_fragments[match(.ss$sample_id, .aq$sample_id)]
.pv <- tbl("candidate_region_patient_values.csv")
.ss$lum <- vapply(.ss$sample_id, function(x) {
  v <- .pv$n_nuclei[.pv$sample_id == x & .pv$cell_type == "luminal_epithelial_KLK3"]
  if (length(v)) max(v) else NA_real_ }, numeric(1))
stopifnot("a patient has no depth or luminal count" = !anyNA(.ss$frags), !anyNA(.ss$lum))

# patients read left to right as grade then nodal status, so the two line up
.ss$pN <- ifelse(is.na(.ss$pathologic_n_stage), "not assessed", .ss$pathologic_n_stage)
.ss <- .ss[order(.ss$gleason_group, .ss$pN, .ss$sample_id), ]
.lvl <- .ss$sample_id
.fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
.rows <- c("Gleason", "Stage", "Nodes", "Age", "ATAC fragments", "Luminal nuclei")
.ann <- data.frame(
  sample = factor(rep(.lvl, times = length(.rows)), levels = .lvl),
  row    = factor(rep(.rows, each = nrow(.ss)), levels = rev(.rows)),
  lab    = c(sub("gleason_", "", sub("plus", "+", .ss$gleason_group)),
             .ss$pathologic_t_stage, .ss$pN, as.character(.ss$age),
             .fmt(round(.ss$frags)), .fmt(.ss$lum)),
  stringsAsFactors = FALSE)
# only the two columns a reader is being asked to compare carry colour
.ann$fill <- ifelse(.ann$row == "Nodes" & .ann$lab == "N1", "node positive",
             ifelse(.ann$row == "Gleason", paste("Gleason", .ann$lab), "none"))
.gc <- pal_gleason()
sA <- ggplot(.ann, aes(sample, row)) +
  geom_tile(aes(fill = fill), colour = "white", linewidth = 0.9) +
  geom_text(aes(label = lab), family = PUB_FONT, size = (PT_ANNOT - 2)/.pt, colour = INK) +
  scale_fill_manual(values = c(`Gleason 3+4` = unname(.gc["gleason_3plus4"]),
                               `Gleason 4+3` = unname(.gc["gleason_4plus3"]),
                               `node positive` = "grey72", none = "grey97"),
                    guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(axis.text = element_text(size = PT_ANNOT, colour = INK),
        panel.border = element_blank(), panel.grid = element_blank(),
        axis.ticks = element_blank())

# the same six regions, one point per patient, with nodal status on the point
.rb <- tbl("robust_differential_peaks.csv")
.pv6 <- .pv[.pv$peak %in% .rb$peak, ]
.pv6$g <- ifelse(grepl("^ADIRF", .pv6$gene), "ADIRF", sub(";.*", "", .pv6$gene))
.pv6$g <- factor(paste0("*", .pv6$g, "*"),
                 levels = paste0("*", c("ADIRF", setdiff(unique(sub(";.*","",.rb$assigned_gene)), 
                   grep("^ADIRF", .rb$assigned_gene, value = TRUE))), "*"))
.pv6 <- .pv6[!is.na(.pv6$g), ]
.pv6$grade <- factor(sub("gleason_", "", sub("plus", "+", .pv6$grade)), levels = c("3+4", "4+3"))
.pv6$pN <- ifelse(is.na(.ss$pathologic_n_stage[match(.pv6$sample_id, .ss$sample_id)]), "not assessed",
                  .ss$pathologic_n_stage[match(.pv6$sample_id, .ss$sample_id)])
.pv6$pN <- factor(.pv6$pN, levels = c("N0", "N1", "NX", "not assessed"))
sB <- ggplot(.pv6, aes(grade, log2_cpm)) +
  geom_point(aes(fill = grade, shape = pN), size = 2.4, colour = INK, stroke = 0.45,
             position = position_jitter(width = 0.12, height = 0, seed = PROJECT_SEED)) +
  facet_wrap(~ g, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = setNames(unname(.gc[c("gleason_3plus4","gleason_4plus3")]),
                                      c("3+4","4+3")), guide = "none") +
  scale_shape_manual(values = c(N0 = 21, N1 = 24, NX = 22, `not assessed` = 4), name = NULL,
                     drop = FALSE) +
  labs(x = NULL, y = "Accessibility (log2 CPM)") +
  theme_publication() +
  theme(axis.text = element_text(size = PT_ANNOT, colour = INK),
        axis.title.y = element_text(size = PT_ANNOT, colour = INK,
                                    margin = margin(r = 2, unit = "mm")),
        plot.margin = margin(1, 1, 1, 3, "mm"),
        panel.spacing.x = unit(3, "mm"),
        strip.text = ggtext::element_markdown(size = PT_ANNOT, colour = INK),
        legend.position = "right", legend.text = element_text(size = PT_ANNOT))

save_panel(sA, panel_file("sfig:patient_covariates", "a", "patient_table"), FIG_W_DOUBLE, 50,
           dir = path_figures("panels"))
save_panel(sB, panel_file("sfig:patient_covariates", "b", "regions_by_node"), FIG_W_DOUBLE, 62,
           dir = path_figures("panels"))
save_sup(tag_panels(wrap_elements(full = sA) / wrap_elements(full = sB) +
                    plot_layout(heights = c(50, 62))),
         display_file("sfig:patient_covariates"), FIG_W_DOUBLE, 112)

# =============================================================================
# sfig:candidate_regions_external — the regions in the external chromatin cohorts
# =============================================================================
# The counterpart of the figure above. That one shows the candidate GENES in
# the expression cohorts; until this was added, the external CHROMATIN evidence
# appeared in no figure at all, which left the paper displaying its secondary
# modality externally and not its primary one.
#
# WHAT THIS FIGURE MUST NOT IMPLY
#   Neither chromatin cohort tests 3+4 against 4+3. Both contrast tumors by
#   DOMINANT pattern - pattern 4 or 5 against pattern 3 - which is a broader
#   grade question. Drawn beside the discovery contrast without saying so, the
#   panel would read as two independent tests of the boundary, which is the
#   claim the paper is careful not to make. So each facet is headed with the
#   contrast it actually tests and the tumors it tests it in, read from the
#   tables rather than typed, and the three x axes are free: an effect here and
#   an effect there are not the same quantity and are not drawn on one scale.
message("\n", display_label("sfig:candidate_regions_external"), " ...")

.eks <- tbl("candidate_region_external_accessibility.csv")
.atc <- tbl("candidate_region_tcga_accessibility.csv")
stopifnot("the two chromatin cohorts do not carry the same six regions" =
            setequal(.eks$peak, .atc$peak), nrow(.eks) == 6L)

# The chr10 region is labelled ADIRF everywhere a panel names it, though the
# tables carry the full assignment; see R/tools/fig2_common.R for why.
.lab <- function(g) ifelse(grepl("^ADIRF-AS1", g), "ADIRF", sub(";.*", "", g))
# Significance in three tiers, the same reading as fig:grade_spectrum panel a:
# filled where it survives correction across the six regions, grey where only
# the uncorrected one-sided P is below 0.05, hollow otherwise.
.tier <- function(fdr, p) factor(ifelse(fdr < 0.05, "FDR < 0.05",
                                 ifelse(p < 0.05, "P < 0.05 only", "Not significant")),
                                 levels = c("FDR < 0.05", "P < 0.05 only", "Not significant"))
.head <- function(co, n3, n45, contrast)
  sprintf("%s\n%s\n%d vs %d tumors", co, contrast, n3, n45)

.ext <- bind_rows(
  data.frame(gene = .lab(.eks$gene), lfc = .eks$logFC_here_4plus3_vs_3plus4,
             tier = .tier(0, 0),            # selected at FDR < 0.05 by construction
             src  = "This cohort\n4+3 vs 3+4\n5 vs 5 patients"),
  data.frame(gene = .lab(.eks$gene), lfc = .eks$logFC_external_pattern4_vs_pattern3,
             tier = .tier(.eks$fdr_across_regions, .eks$pvalue_prespecified_direction),
             src  = .head("Eksi 2021", .eks$n_tumors_pattern3[1], .eks$n_tumors_pattern4_5[1],
                          "pattern 4 or 5 vs pattern 3")),
  data.frame(gene = .lab(.atc$gene), lfc = .atc$logFC_tcga_pattern4_vs_pattern3,
             tier = .tier(.atc$fdr_across_regions, .atc$pvalue_prespecified_direction),
             src  = .head("TCGA-PRAD ATAC", .atc$n_tumors_pattern3[1], .atc$n_tumors_pattern4_5[1],
                          "pattern 4 or 5 vs pattern 3")))
# Regions ordered by the effect that found them, strongest at the TOP, so the
# row order is the same question in all three facets and the region the paper
# is about leads. A discrete y scale draws its first level at the bottom, so
# the strongest (most negative here) has to be the last level.
.first <- .ext$src == unique(.ext$src)[1]
.ord <- .ext$gene[.first][order(.ext$lfc[.first], decreasing = TRUE)]
.ext$src  <- factor(.ext$src, levels = unique(.ext$src))
.ext$gene <- factor(paste0("*", .ext$gene, "*"), levels = paste0("*", .ord, "*"))

s20c <- ggplot(.ext, aes(lfc, gene)) +
  no_effect_v(0) +
  geom_segment(aes(x = 0, xend = lfc, yend = gene), linewidth = 0.3, colour = MUTED) +
  geom_point(aes(fill = tier), shape = 21, size = 2.2, colour = INK, stroke = 0.4) +
  facet_wrap(~ src, scales = "free_x", nrow = 1) +
  # P italic in the key, as it is everywhere else in the paper.
  scale_fill_manual(values = c(`FDR < 0.05` = INK, `P < 0.05 only` = "grey70",
                               `Not significant` = "white"),
                    labels = c(`FDR < 0.05` = "FDR < 0.05",
                               `P < 0.05 only` = "*P* < 0.05 only",
                               `Not significant` = "Not significant"),
                    name = NULL, drop = FALSE) +
  labs(x = "Accessibility difference (log2), each cohort's own contrast", y = NULL) +
  theme_publication() +
  theme(legend.position = "right", legend.text = ggtext::element_markdown(size = PT_ANNOT),
        strip.text = element_text(size = PT_ANNOT, lineheight = 1.15))
s20c <- s20c + md_y()

save_panel(s20c, panel_file("sfig:candidate_regions_external", "", "regions_external"),
           FIG_W_DOUBLE, 72, dir = path_figures("panels"))
save_sup(s20c, display_file("sfig:candidate_regions_external"), FIG_W_DOUBLE, 72)

# =============================================================================
# sfig:detection_limits — Detection limits in full
# =============================================================================
message("\n", display_label("sfig:detection_limits"), " ...")
# Recall of injected effects at FDR < 0.05. Fold changes (genes, regions) on a
# log axis; motif shifts in standard deviations on their own; abundance tertiles
# told apart by grey and line type; the 80% recall line in the accent colour.
# Open circles mark each curve's detection limit; black lines mark the six
# candidate regions at their observed fold, against what the cohort can detect.
# The 80% recall that defines a detection limit (Methods).
RECALL <- 0.8
s11_dl <- tbl("detection_limits.csv") |>
  mutate(cell_type = factor(cell_type, levels = names(CT)),
         tier = factor(c(high = "High", mid = "Mid", low = "Low", all = "All motifs")[abundance_tier],
                       c("High", "Mid", "Low", "All motifs")))
# Every line in the figure is named in one key. The three tertiles and the single
# motif curve are the data; the last two entries are the reference marks, which
# were drawn but unexplained. They share the colour and line type scales so that
# they appear in the same legend rather than needing a second colour scale.
S14_REC <- "80% recall"
S14_REG <- "Candidate region, observed fold"
S14_LIM <- "Detection limit"
TIER_COL <- c(High = "grey10", Mid = "grey45", Low = "grey70", `All motifs` = INK)
TIER_LT  <- c(High = "solid", Mid = "longdash", Low = "dotted", `All motifs` = "solid")
KEY_COL <- c(TIER_COL, setNames(c(ACCENT, INK), c(S14_REC, S14_REG)))
KEY_LT  <- c(TIER_LT,  setNames(c("dashed", "solid"), c(S14_REC, S14_REG)))
# "High"/"Mid"/"Low" alone do not say what they are tertiles of once the key also
# carries reference marks, so each says so.
KEY_LAB <- c(High = "High tertile", Mid = "Mid tertile", Low = "Low tertile")
key_label <- function(x) ifelse(x %in% names(KEY_LAB), KEY_LAB[x], x)
# Each curve's detection limit (the smallest tested effect with median recall at
# least 80%), from the pipeline's summary, marked as an open point on its curve.
lim <- tbl("detection_limit_summary.csv") |> dplyr::filter(modality %in% c("RNA", "ATAC", "motif"), !is.na(detection_limit)) |>
  dplyr::select(modality, cell_type, abundance_tier, effect_size = detection_limit)
lim_pts <- s11_dl |> mutate(cell_type = as.character(cell_type)) |>
  dplyr::inner_join(lim, by = c("modality", "cell_type", "abundance_tier", "effect_size")) |>
  mutate(cell_type = factor(cell_type, levels = levels(s11_dl$cell_type)),
         modality = c(RNA = "Genes", ATAC = "Regions", motif = "Motifs")[modality])
stopifnot(all(lim_pts$median_recall >= RECALL), nrow(lim_pts) == nrow(lim))
# The six candidate regions, at their observed fold in their own cell type.
rob11 <- tbl("robust_differential_peaks.csv") |>
  transmute(cell_type = factor(cell_type, levels = levels(s11_dl$cell_type)),
            modality = factor("Regions", levels = c("Genes", "Regions")),
            fold = 2^abs(logFC_full), gene = sub(";.*", "", assigned_gene))
curve <- function(d, xscale, xlab, show_ct, legend) {
  lp <- lim_pts |> dplyr::filter(modality %in% as.character(unique(d$modality)))
  if (is.factor(d$modality)) lp$modality <- factor(lp$modality, levels = levels(d$modality))
  ggplot(d, aes(effect_size, median_recall, colour = tier, linetype = tier)) +
    geom_hline(data = data.frame(tier = S14_REC), aes(yintercept = RECALL, colour = tier, linetype = tier),
               linewidth = 0.35, inherit.aes = FALSE) +
    geom_line(linewidth = 0.5) + geom_point(size = 0.7) +
    geom_point(data = lp, aes(shape = S14_LIM), size = 2.1, fill = "white", stroke = 0.6, colour = INK) +
    (if (any(d$modality == "Regions")) list(
      geom_vline(data = transform(rob11, tier = S14_REG), aes(xintercept = fold, colour = tier, linetype = tier),
                 linewidth = 0.35, inherit.aes = FALSE),
      geom_text(data = rob11 |> dplyr::arrange(cell_type, fold) |> dplyr::group_by(cell_type) |>
                  dplyr::mutate(y = 0.42 - 0.15 * (dplyr::row_number() - 1),
                                # near the right edge, the label goes left of its line
                                # the gap keeps the gene name off its own rule
                                right = fold < 5, x = ifelse(right, fold * 1.16, fold / 1.16)) |> dplyr::ungroup(),
                aes(x = x, y = y, label = gene, hjust = ifelse(right, 0, 1)), inherit.aes = FALSE,
                size = (PT_ANNOT - 2.5) / .pt, family = PUB_FONT, fontface = "italic", colour = INK)) else NULL) +
    facet_grid(modality ~ cell_type, labeller = labeller(cell_type = function(x) short_ct(x))) +
    # One key for every line in the panel. `limits` keeps the entries that this
    # block does not draw - the motif curve above, the two fold-change tiers
    # below - out of its own key, and `labels` spells out what a tertile is.
    scale_colour_manual(values = KEY_COL, name = NULL, labels = key_label,
                        limits = intersect(names(KEY_COL), c(as.character(d$tier), S14_REC, if (any(d$modality == "Regions")) S14_REG)),
                        guide = if (legend) "legend" else "none") +
    scale_linetype_manual(values = KEY_LT, name = NULL, labels = key_label,
                          limits = intersect(names(KEY_LT), c(as.character(d$tier), S14_REC, if (any(d$modality == "Regions")) S14_REG)),
                          guide = if (legend) "legend" else "none") +
    scale_shape_manual(values = setNames(21, S14_LIM), name = NULL,
                       guide = if (legend) "legend" else "none") +
    xscale + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
    labs(x = xlab, y = "Recovered at FDR < 0.05") + theme_publication() +
    theme(strip.text.y.right = element_text(angle = -90, size = PT_ANNOT),
          strip.text.x = if (show_ct) element_text(size = PT_ANNOT) else element_blank(),
          panel.spacing.x = unit(2, "mm"), axis.text.x = element_text(size = PT_ANNOT - 1),
          legend.position = "top", legend.key.width = unit(8, "mm")) +
    # Six keys in one row ran off the page. Two rows keep the whole key inside
  # the figure at either block's width.
  guides(shape = guide_legend(order = 2, override.aes = list(fill = "white", colour = INK)),
           colour = guide_legend(order = 1, nrow = if (legend && any(d$modality == "Regions")) 2 else 1),
           linetype = guide_legend(order = 1, nrow = if (legend && any(d$modality == "Regions")) 2 else 1))
}
fc <- s11_dl |> dplyr::filter(modality != "motif") |>
  mutate(modality = factor(c(RNA = "Genes", ATAC = "Regions")[modality], c("Genes", "Regions")))
mo <- s11_dl |> dplyr::filter(modality == "motif") |> mutate(modality = "Motifs")
pf <- curve(fc, scale_x_continuous(trans = "log2", breaks = c(2, 4, 8)), "Injected fold change (log scale)", TRUE, TRUE)
# The motif block carries its own key: it has one curve over all motifs rather
# than the three abundance tertiles, so the key above b does not describe it.
pm <- curve(mo, scale_x_continuous(breaks = c(1, 2, 3, 4)), "Injected shift in motif activity (SD)", FALSE, TRUE) +
  # The same title over two lines. This block is a third of the height, so set
  # on one line the turned title reached the top of the panel and stood level
  # with the panel letter. Margins cannot separate them - the letter sits in
  # the margin and moves with it - but a shorter title can.
  labs(y = "Recovered at\nFDR < 0.05")
s11 <- tag_panels(pf / pm + plot_layout(heights = c(2, 1)))
save_panel(s11, panel_file("sfig:detection_limits", "", "detection_curves"), FIG_W_DOUBLE, 120)
save_sup(s11, display_file("sfig:detection_limits"), FIG_W_DOUBLE, 120)

# ---- Every candidate region, patient by patient ------------------------------
# Panel b of sfig:leave_one_patient_out. It was a figure of its own, but the
# Results cite the two in one parenthesis and both are the same six regions
# across the same ten patients, so a reader was comparing two figures to read
# one argument. The figure is written below, where panel a is built.
message("\n", display_label("sfig:leave_one_patient_out"), " panel b ...")
s17 <- region_boxes(pvals) + facet_wrap(~ facet, nrow = 2, scales = "free_y")
save_panel(s17, panel_file("sfig:leave_one_patient_out", "b", "regions_by_patient"),
           FIG_W_DOUBLE, 110)

# =============================================================================
# sfig:leave_one_patient_out — Leave-one-patient-out
# =============================================================================
message("\n", display_label("sfig:leave_one_patient_out"), " ...")
# Every leave-one-patient-out estimate for the six regions (R/23), against the
# full-cohort estimate, marked by whether it kept FDR < 0.05; the patient whose
# removal moves each region most is labeled. Figure 4b shows only the range.
refits_f <- path_sensitivity("lopo_refits_da.csv")
if (!file.exists(refits_f))
  stop(display_label("sfig:leave_one_patient_out"), " needs ", .rel_to_root(refits_f), ", written by R/23; run the pipeline.")
rf <- read.csv(refits_f, stringsAsFactors = FALSE)
s7_rob <- tbl("robust_differential_peaks.csv") |>
  mutate(label = gene_md(sub(";.*", "", assigned_gene), short_ct(cell_type)))
ORDER <- s7_rob$label[order(s7_rob$logFC_full)]          # the candidate-regions figure's order
S7_FDR <- settings$statistics$fdr_significant
s7d <- rf |> left_join(s7_rob[, c("peak", "label", "logFC_full", "most_influential_patient")], by = "peak") |>
  mutate(label = factor(label, levels = ORDER),
         held = ifelse(FDR < S7_FDR, "FDR < 0.05", ifelse(PValue < 0.05, "P < 0.05 only", "Not significant")),
         held = factor(held, c("FDR < 0.05", "P < 0.05 only", "Not significant")))
stopifnot(!anyNA(s7d$label), all(table(s7d$peak) == nrow(samples)))
inf <- s7d |> filter(dropped_patient == most_influential_patient)
s7 <- ggplot(s7d, aes(logFC, label)) +
  no_effect_v(0) +
  # The full-cohort estimate, as a grey bar behind the ten re-fits.
  geom_segment(data = s7_rob |> mutate(label = factor(label, ORDER), yi = as.integer(label)),
               aes(x = logFC_full, xend = logFC_full, y = yi - 0.32, yend = yi + 0.32),
               colour = "grey55", linewidth = 1.1, inherit.aes = FALSE) +
  # Ten re-fits to a row, many of them close together: spread a little wider so
  # the ones that agree do not print as a single mark.
  geom_point(aes(shape = held), size = 1.6, colour = INK, fill = "white", stroke = 0.4,
             position = position_jitter(height = 0.27, width = 0, seed = PROJECT_SEED)) +
  ggrepel::geom_text_repel(data = inf, aes(label = paste0("−", dropped_patient)), size = (PT_ANNOT - 1.5) / .pt,
                           family = PUB_FONT, colour = INK, nudge_y = 0.35, direction = "x", segment.size = 0.2,
                           min.segment.length = 0, seed = PROJECT_SEED) +
  # P italic in the key, as it is everywhere else in the paper.
  scale_shape_manual(values = c(`FDR < 0.05` = 16, `P < 0.05 only` = 21, `Not significant` = 4),
                     labels = c(`FDR < 0.05` = "FDR < 0.05", `P < 0.05 only` = "*P* < 0.05 only",
                                `Not significant` = "Not significant"),
                     name = "Leave-one-patient-out estimate", drop = FALSE) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
  coord_cartesian(clip = "off") +
  labs(x = fc_expr("Accessibility"), y = NULL) +
  theme_publication() + md_y() +
  theme(legend.position = "top", legend.title = element_text(size = PT_ANNOT),
        legend.text = ggtext::element_markdown(size = PT_LEGEND, colour = INK),
        plot.margin = margin(5, 8, 5, 5)) +
  guides(shape = guide_legend(title.position = "left"))
save_panel(s7, panel_file("sfig:leave_one_patient_out", "a", "leave_one_patient_out"),
           FIG_W_DOUBLE, 90)
# (a) the regions with each patient left out, (b) every patient drawn - the
# claim and the data behind it, in the order the Results cite them.
# 200 mm is over the 170 mm house ceiling and is allowed deliberately: a
# supplementary figure is placed in a 165 x 206 mm box, so at 180 mm wide the
# width binds until about 225 mm of height. At 200 it still reduces by 165/180,
# the same as every other supplementary figure, and the type matches theirs.
save_sup(tag_panels(s7 / s17 + patchwork::plot_layout(heights = c(90, 110))),
         display_file("sfig:leave_one_patient_out"), FIG_W_DOUBLE, 200, max_h = 200)

# =============================================================================
# sfig:promoter_baseline — Why the differential regions are promoters
# =============================================================================
message("\n", display_label("sfig:promoter_baseline"), " ...")
# The promoter share of what could be tested, for every cell type, against the
# full peak set; each differential region on its own cell type's row. Read from
# the tables, never retyped (these values were once hard-coded and went stale).
pb12 <- tbl("da_promoter_baseline.csv")
full <- pb12$pct_promoter[pb12$set == "full_common_peak_set"]; n_full <- pb12$n_peaks[pb12$set == "full_common_peak_set"]
ct12 <- pb12 |> dplyr::filter(set != "full_common_peak_set") |>
  mutate(cell_type = factor(set, levels = rev(intersect(names(CT), set))), lab = sprintf("%s tested", format(n_peaks, big.mark = ",")))
stopifnot(!anyNA(ct12$cell_type), nrow(ct12) == 7)
reg12 <- tbl("robust_differential_peaks.csv") |>
  transmute(cell_type = factor(cell_type, levels = levels(ct12$cell_type)), gene = sub(";.*", "", assigned_gene),
            context = ifelse(genomic_context == "promoter", "Promoter", "Gene body")) |>
  left_join(ct12[, c("cell_type", "pct_promoter")], by = "cell_type") |>
  group_by(cell_type) |> mutate(k = row_number(), nk = n()) |> ungroup() |>
  mutate(y = as.integer(cell_type) + (k - (nk + 1) / 2) * 0.32)
s12 <- ggplot(ct12, aes(pct_promoter, cell_type)) +
  geom_col(fill = "grey82", width = 0.62) +
  geom_vline(xintercept = full, linetype = "dashed", colour = INK, linewidth = 0.35) +
  annotate("text", x = full, y = 7.6, label = sprintf("All %s regions: %.1f%%", format(n_full, big.mark = ","), full),
           hjust = -0.04, size = (PT_ANNOT - 1) / .pt, family = PUB_FONT, colour = INK) +
  geom_text(aes(x = pct_promoter + 1.5, label = lab), hjust = 0, size = (PT_ANNOT - 1.5) / .pt, family = PUB_FONT, colour = "grey25") +
  geom_point(data = reg12, aes(x = 112, y = y, shape = context), size = 1.9, colour = INK, fill = "white", stroke = 0.5, inherit.aes = FALSE) +
  geom_text(data = reg12, aes(x = 116, y = y, label = gene), hjust = 0, size = (PT_ANNOT - 1.5) / .pt,
            family = PUB_FONT, fontface = "italic", colour = INK, inherit.aes = FALSE) +
  scale_shape_manual(values = c(Promoter = 16, `Gene body` = 21), name = "Differential region") +
  scale_x_continuous(limits = c(0, 140), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  scale_y_discrete(labels = short_ct, expand = expansion(add = c(0.6, 0.9))) +
  coord_cartesian(clip = "off") +
  labs(x = "Tested regions at promoters (%)", y = NULL) + theme_publication() +
  # The scale runs past 100 only to hold the column of named regions to the
  # right of the bars. Without the axis line the percentage axis ends at its
  # last tick, rather than appearing to run to 140%.
  theme(legend.position = "top", axis.line.x = element_blank())
save_panel(s12, panel_file("sfig:promoter_baseline", "", "promoter_baseline"), 120, 84)
save_sup(s12, display_file("sfig:promoter_baseline"), 120, 84)

# S13 was retired (2026-09-18): its counts are Figure 2c and Supplementary
# Table 5, every result is in the released tables, and its one observation (the
# neighboring luminal regions) is a sentence in the Results.

# ---- sfig:ranked_gene_set_shift. The ranked gene-set shift -------
# The ranked analysis that first showed the one-sided expression shift, its
# exact null, what the one-sidedness follows and the corrections it survived.
# Figure 3 now shows the same question man by man (R/31).
message("\n", display_label("sfig:ranked_gene_set_shift"), " ...")
asym <- tbl("pathway_direction_asymmetry.csv")
da_asym <- tbl("da_direction_asymmetry.csv")
bal <- bind_rows(
  data.frame(cell_type = asym$cell_type, what = "Expression: significant gene sets",
             pct = asym$pct_up_3plus4),
  data.frame(cell_type = da_asym$cell_type, what = "Chromatin: all regions",
             pct = da_asym$pct_all_peaks_negative_logFC)) |>
  mutate(cell_type = factor(cell_type, levels = rev(names(CT))))
# Modality is told apart by shape. Teal and ochre mean 3+4 and 4+3 in every
# panel, so they cannot also mean chromatin and expression.
s19a <- ggplot(bal, aes(pct, cell_type, shape = what)) +
  no_effect_v(50) +
  geom_line(aes(group = cell_type), colour = "grey80", linewidth = 0.5) +
  geom_point(size = 1.9, colour = INK, fill = "white", stroke = 0.5) +
  scale_shape_manual(values = c(`Expression: significant gene sets` = 16,
                                `Chromatin: all regions` = 21), name = NULL) +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_discrete(labels = short_ct) +
  labs(x = "Higher in 3+4 (%)", y = NULL) +
  theme_publication() +
  theme(legend.position = "top") + guides(shape = guide_legend(nrow = 2))
save_panel(s19a, panel_file("sfig:ranked_gene_set_shift", "a", "direction_balance"), HALF, 60)

perm_stats <- tbl("permutation_statistics.csv") |>
  filter(set == "primary", modality == "RNA", statistic == "pct_sets_up_3plus4", !is.na(value)) |>
  left_join(tbl("permutation_partitions.csv")[, c("split", "is_grade_split")], by = "split") |>
  mutate(one_sided = abs(value - 50) + 50,
         cell_type = factor(cell_type, levels = rev(names(CT))))
perm_stats$what <- factor(ifelse(perm_stats$is_grade_split, NULL_KEY[1], NULL_KEY[2]),
                          levels = NULL_KEY)
# The empirical p-values are Supplementary Table 6, not printed on the panel.
s19b <- ggplot(perm_stats, aes(one_sided, cell_type)) +
  geom_point(data = ~ dplyr::filter(.x, !is_grade_split),
             aes(shape = what, fill = what, colour = what), size = 0.6, alpha = 0.5,
             position = position_jitter(height = 0.18, width = 0, seed = PROJECT_SEED)) +
  geom_point(data = ~ dplyr::filter(.x, is_grade_split),
             aes(shape = what, fill = what, colour = what), size = 2.2, stroke = 0.3) +
  scale_shape_manual(values = c(23, 16), name = NULL, drop = FALSE) +
  scale_fill_manual(values = c(INK, NEUTRAL), name = NULL, drop = FALSE) +
  scale_colour_manual(values = c(INK, NEUTRAL), name = NULL, drop = FALSE) +
  # Many divisions sit at exactly 100%, where the axis ends: without the right
  # margin their points are cut in half by the panel edge and read as a solid
  # slab rather than as a pile-up at the ceiling.
  scale_x_continuous(limits = c(50, 100), breaks = c(50, 75, 100),
                     expand = expansion(mult = c(0.02, 0.05))) +
  scale_y_discrete(labels = short_ct) +
  labs(x = "Gene sets in the majority direction (%)", y = NULL) +
  theme_publication() +
  theme(legend.position = "top") +
  guides(shape = guide_legend(nrow = 2, override.aes = list(size = c(2.2, 1.4), alpha = 1)))
save_panel(s19b, panel_file("sfig:ranked_gene_set_shift", "b", "permutation_null"), HALF, 60)

# What the one-sidedness follows across divisions is Supplementary Figure 16b.
dec <- tbl("decontamination_comparison.csv", path_investigations)
dep <- tbl("depth_matched_comparison.csv", path_investigations)
bym <- tbl("pathway_direction_by_model.csv")
# One chain on the ten men: the analysis as run, then each correction. A share
# is shown only where at least MIN_SETS gene sets are significant; downsampling
# leaves some cell types with one to three, where a share means nothing.
MIN_SETS <- 10
STEP_LABEL <- c("As analyzed", "+ ambient correction", "+ depth matching", "+ age", "pT3 tumors only")
steps <- bind_rows(
  bym |> filter(ranking == "grade") |> transmute(cell_type, step = STEP_LABEL[1], pct = pct_up_3plus4, n = n_sig_sets),
  dec |> transmute(cell_type, step = STEP_LABEL[2], pct = pct_up_3plus4_decont, n = n_sig_sets_decont),
  dep |> transmute(cell_type, step = STEP_LABEL[3], pct = pct_up_3plus4_depthmatched, n = n_sig_sets_depthmatched),
  bym |> filter(ranking == "age_adjusted") |> transmute(cell_type, step = STEP_LABEL[4], pct = pct_up_3plus4, n = n_sig_sets),
  bym |> filter(ranking == "T3_only") |> transmute(cell_type, step = STEP_LABEL[5], pct = pct_up_3plus4, n = n_sig_sets)) |>
  mutate(pct = ifelse(n >= MIN_SETS, pct, NA_real_),
         step = factor(step, levels = STEP_LABEL),
         cell_type = factor(cell_type, levels = rev(names(CT))))
# The corrections must start from the same result as the main analysis.
base_chk <- merge(dec[, c("cell_type", "pct_up_3plus4_raw")],
                  bym[bym$ranking == "grade", c("cell_type", "pct_up_3plus4")], by = "cell_type")
stopifnot(isTRUE(all.equal(base_chk$pct_up_3plus4_raw, base_chk$pct_up_3plus4, tolerance = 1e-6)),
          !anyNA(steps$step), !anyNA(steps$cell_type))
s19d <- ggplot(steps, aes(step, cell_type, fill = pct)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  # Halves round up, as in the text (sprintf alone rounds 92.5 to 92).
  geom_text(aes(label = ifelse(is.na(pct), "\u2013", sprintf("%.0f", floor(pct + 0.5)))),
            size = (PT_ANNOT - 1) / .pt, family = PUB_FONT,
            colour = ifelse(!is.na(steps$pct) & abs(steps$pct - 50) > 40, "white", INK)) +
  scale_fill_gradient2(low = DIVERGE_GRADE[1], mid = DIVERGE_GRADE[2], high = DIVERGE_GRADE[3],
                       midpoint = 50, limits = c(0, 100), na.value = "grey94",
                       name = "Higher in\n3+4 (%)") +
  scale_y_discrete(labels = short_ct) +
  # The grey cells sit outside the colour scale, so the panel says what they
  # are rather than leaving the reader to infer it from the key.
  labs(x = NULL, y = NULL,
       caption = sprintf("– under %d significant gene sets: no share shown", MIN_SETS)) +
  theme_publication() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1, size = PT_ANNOT),
        plot.caption = element_text(size = PT_ANNOT - 1, colour = INK, hjust = 0),
        legend.key.width = unit(2, "mm"), legend.title = element_text(size = PT_ANNOT))
# The 40-degree step labels cost about a quarter of the height. Set level and
# wrapped they take two short lines, and the tiles get the rest.
save_panel(s19d, panel_file("sfig:ranked_gene_set_shift", "c", "corrections"), HALF, 72,
           standalone = list(scale_x_discrete(labels = function(x) stringr::str_wrap(x, 11)),
                             theme(axis.text.x = element_text(angle = 0, hjust = 0.5,
                                                              size = PT_ANNOT - 1, lineheight = 0.95))))

sg <- tbl("rna_shift_signatures.csv") |>
  filter(ranking == "grade") |>
  mutate(signature = recode(sub("^HALLMARK_|^DEMAGALHAES_", "", signature),
                            AGING_UP = "Aging up", AGING_DN = "Aging down",
                            HYPOXIA = "Hypoxia",
                            UNFOLDED_PROTEIN_RESPONSE = "Unfolded protein response",
                            TNFA_SIGNALING_VIA_NFKB = "TNF-α via NF-κB\n(immediate early)",
                            APOPTOSIS = "Apoptosis", OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation"),
         cell_type = factor(cell_type, levels = names(CT)),
         significance = -log10(pmax(pval, 1e-10)))
# Significance as filled (FDR < 0.05) or open; P values and FDR are Supplementary Table 15.
sg$sig <- factor(ifelse(sg$padj_within_ranking < 0.05, "FDR < 0.05", "Not significant"),
                 levels = c("FDR < 0.05", "Not significant"))
# Significance is the outline, not the fill: as filled-against-open symbols, the
# key had to be drawn in a black that appears nowhere among the coloured dots.
# Every dot now carries the effect in its fill and its significance in its ring,
# and the key shows both against the same neutral fill.
s19e <- ggplot(sg, aes(cell_type, signature)) +
  geom_point(aes(fill = NES, colour = sig), shape = 21, size = 2.4, stroke = 0.7) +
  scale_colour_manual(values = c(`FDR < 0.05` = INK, `Not significant` = "grey75"),
                      name = NULL, drop = FALSE) +
  # Named by direction rather than by a contrast written the other way round
  # from the panels beside it.
  scale_fill_gradient2(low = DIVERGE_GRADE[3], mid = "grey85", high = DIVERGE_GRADE[1],
                       midpoint = 0, name = "NES\n(above 0:\nhigher in 4+3)") +
  scale_x_discrete(labels = short_ct, position = "top") +
  labs(x = NULL, y = NULL) +
  theme_publication() +
  theme(axis.text.x.top = element_text(angle = 45, hjust = 0, size = PT_ANNOT - 1),
        axis.text.y = element_text(size = PT_ANNOT - 1, lineheight = 0.95),
        legend.position = "right", legend.key.height = unit(3, "mm"), legend.key.width = unit(2.4, "mm"),
        legend.title = element_text(size = PT_ANNOT), legend.text = element_text(size = PT_ANNOT)) +
  guides(fill = guide_colourbar(order = 1),
         colour = guide_legend(order = 2, override.aes = list(fill = "grey85", size = 2.4)))
# Standalone the right-hand legend column costs about a fifth of the width, and
# the dot grid is what the panel is for: the two keys move to a strip underneath,
# where the colour-bar title also fits on one line.
save_panel(s19e, panel_file("sfig:ranked_gene_set_shift", "d", "signatures"), HALF, 82,
           standalone = list(
             theme(legend.position = "bottom", legend.box = "horizontal",
                   legend.title.position = "top", legend.box.spacing = unit(2, "mm"),
                   legend.key.width = unit(3.2, "mm"), legend.key.height = unit(3.2, "mm")),
             guides(fill = guide_colourbar(order = 1, title = "NES (above 0: higher in 4+3)",
                                           title.position = "top",
                                           barwidth = unit(26, "mm"), barheight = unit(2.4, "mm"),
                                           direction = "horizontal"),
                    colour = guide_legend(order = 2, ncol = 1, title = NULL,
                                          override.aes = list(fill = "grey85", size = 2.4)))))

save_sup(tag_panels((s19a | s19b) / (s19d | s19e) + plot_layout(heights = c(56, 70))),
         display_file("sfig:ranked_gene_set_shift"), FIG_W_DOUBLE, 140)

# ---- sfig:shift_associations. What the transcriptional shift follows -----------------
message("\n", display_label("sfig:shift_associations"), " ...")
# (a) The transcriptional shift with each patient removed in turn; (b) what the
# shift follows across all 126 divisions, every clinical and technical measure.
asym <- tbl("pathway_direction_asymmetry.csv")
REMOVED_PT3 <- "Any pT3 patient"
loo_sup <- tbl("rna_shift_leave_one_out.csv") |>
  left_join(asym[, c("cell_type", "pct_up_3plus4")] |> dplyr::rename(full = pct_up_3plus4),
            by = "cell_type") |>
  mutate(cell_type = factor(cell_type, levels = rev(names(CT))),
         who = ifelse(dropped_stage == "T2", paste0(dropped_patient, " (pT2)"), REMOVED_PT3))
pt2_ids <- sort(setdiff(unique(loo_sup$who), REMOVED_PT3))
stopifnot(length(pt2_ids) <= 2)
# Two distinct colours that are neither grade colours nor the threshold vermillion.
who_col <- c(setNames(c("#332288", "#AA3377")[seq_along(pt2_ids)], pt2_ids), setNames(NEUTRAL, REMOVED_PT3))
s16a <- ggplot(loo_sup, aes(pct_up_3plus4, cell_type)) +
  no_effect_v(50) +
  # The all-patient reference is a thin full-height rule drawn last. As a thick
  # tick under the dots it was buried by them - on two rows barely a fifth of
  # it survived - and drawn over them it cut the dots in half. Thin and on top,
  # it is visible on every row and hides nothing.
  geom_point(aes(colour = who), size = 1.3,
             position = position_jitter(height = 0.15, width = 0, seed = PROJECT_SEED)) +
  # droplevels first: the factor carries every cell type in the atlas, the
  # discrete axis drops the ones this panel has no row for, and indexing the
  # undropped levels puts the rules above the rows they belong to.
  geom_segment(data = distinct(loo_sup, cell_type, full) |>
                 mutate(yi = as.integer(droplevels(cell_type))),
               aes(x = full, xend = full, y = yi - 0.38, yend = yi + 0.38),
               colour = INK, linewidth = 0.45, inherit.aes = FALSE) +
  # Carries the key for that rule; the mark itself is the segment above.
  geom_point(data = distinct(loo_sup, cell_type, full), aes(x = full, shape = "All ten patients"),
             size = 4.6, colour = INK, alpha = 0) +
  scale_colour_manual(values = who_col, breaks = c(pt2_ids, REMOVED_PT3), name = "Patient removed") +
  scale_shape_manual(values = c(`All ten patients` = 124), name = NULL) +
  scale_x_continuous(limits = c(0, 100)) +
  scale_y_discrete(labels = short_ct) +
  labs(x = "Gene sets higher in 3+4 (%), each patient removed in turn", y = NULL) +
  theme_publication() +
  theme(legend.position = "right", legend.box = "vertical", legend.title = element_text(size = PT_ANNOT)) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2)),
         shape = guide_legend(order = 2, override.aes = list(alpha = 1)))
save_panel(s16a, panel_file("sfig:shift_associations", "a", "leave_one_out"), FIG_W_DOUBLE, 62)

# Molecules and genes detected rank the ten patients identically, so their
# between-half differences, and every correlation with them, are the same; one row.
COV_LABEL <- c(age = "Δ age", T3 = "Δ pT3 tumors",
               nCount_RNA = "Δ RNA molecules and genes detected",
               percent_mitochondrial = "Δ mitochondrial reads",
               decontx_contamination = "Δ ambient RNA",
               total_fragments = "Δ ATAC fragments", TSS_enrichment = "Δ TSS enrichment",
               fraction_in_peaks = "Δ fraction in peaks", nucleosome_signal = "Δ nucleosome signal")
assoc_all <- tbl("permutation_covariate_association.csv") |>
  mutate(covariate = sub("^diff_(median_|mean_|n_)?", "", covariate))
same <- assoc_all |> filter(covariate %in% c("nCount_RNA", "nFeature_RNA")) |>
  tidyr::pivot_wider(id_cols = cell_type, names_from = covariate, values_from = spearman_rho)
stopifnot(isTRUE(all.equal(same$nCount_RNA, same$nFeature_RNA)))
assoc_all <- assoc_all |> filter(covariate %in% names(COV_LABEL)) |>
  mutate(covariate = factor(unname(COV_LABEL[covariate]), levels = rev(unname(COV_LABEL))),
         cell_type = factor(cell_type, levels = names(CT)))
stopifnot(!anyNA(assoc_all$covariate))
s16b <- ggplot(assoc_all, aes(cell_type, covariate, fill = spearman_rho)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", spearman_rho)), size = (PT_ANNOT - 0.5) / .pt, family = PUB_FONT,
            # White only on the dark grey end; the pink end stays light enough for black.
            colour = ifelse(assoc_all$spearman_rho > 0.55, "white", INK)) +
  scale_fill_gradient2(low = DIVERGE_NEUTRAL[1], mid = DIVERGE_NEUTRAL[2],
                       high = DIVERGE_NEUTRAL[3], midpoint = 0, limits = c(-1, 1),
                       name = "Spearman ρ with\ngene sets higher\nin 3+4 (%)") +
  scale_x_discrete(labels = short_ct, position = "top") +
  labs(x = NULL, y = NULL,
       caption = "Δ, the difference in a measure between the two halves of a division") +
  theme_publication() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(angle = 45, hjust = 0),
        plot.caption = element_text(size = PT_ANNOT - 1, colour = INK, hjust = 0),
        # Smaller than the title above them, and no larger than the numbers in
        # the cells they explain.
        legend.text = element_text(size = PT_ANNOT - 1),
        legend.title = element_text(size = PT_ANNOT), legend.key.width = unit(2.4, "mm"))
# One long covariate name sets the width of the whole label column — nearly a
# third of the canvas. Wrapped, the column halves and the tiles take the rest.
save_panel(s16b, panel_file("sfig:shift_associations", "b", "all_covariates"), FIG_W_DOUBLE, 84,
           standalone = list(scale_y_discrete(labels = function(x) stringr::str_wrap(x, 24)),
                             theme(axis.text.y = element_text(lineheight = 0.95))))

save_sup(tag_panels(s16a / s16b + plot_layout(heights = c(58, 84))), display_file("sfig:shift_associations"),
         FIG_W_DOUBLE, 160)

# =============================================================================
# sfig:shift_structure — Structure of the expression shift
# =============================================================================
message("\n", display_label("sfig:shift_structure"), " ...")
# (a) Expression change by exonic length; (b) whether ranking by age gives the
# same one-sidedness as ranking by grade (the counts are Supplementary Table 10);
# (c) what each cell type's first principal component follows, signed, with the
# fraction in peaks left out (computed against each run's own peaks).
decx_f <- path_tables("rna_shift_by_exonic_length_decile.csv")
if (!file.exists(decx_f))
  stop(display_label("sfig:shift_structure"), " needs ", .rel_to_root(decx_f), ", written by R/30; run the pipeline.")
decx <- tbl("rna_shift_by_exonic_length_decile.csv")
CTL <- setNames(unname(CT[names(CT)]), short_ct(names(CT)))
s10a <- ggplot(decx |> mutate(ct = short_ct(cell_type)), aes(exonic_decile, median_logFC, colour = ct)) +
  no_effect_h(0) + geom_line(linewidth = 0.4) + geom_point(size = 0.8) +
  scale_colour_manual(values = CTL, name = NULL) +
  scale_x_continuous(breaks = c(1, 5, 10), labels = c("1\nshortest", "5", "10\nlongest")) +
  # Three short lines rather than two long ones: rotated, the longest line sets
  # how far the title reaches, and at two lines it reached into the panel tag.
  labs(x = "Exonic length decile",
       y = "Median log<sub>2</sub><br>fold change<br>(4+3 vs 3+4)") +
  theme_publication() + theme(axis.title.y = ggtext::element_markdown(lineheight = 1.1, margin = margin(r = 2))) + theme(legend.key.height = unit(3, "mm"))
# (b) Grade against age.
bym <- tbl("pathway_direction_by_model.csv") |> dplyr::filter(ranking %in% c("grade", "age_only_older_as_3plus4")) |>
  mutate(ranking = factor(c(grade = "3+4 compared with 4+3", age_only_older_as_3plus4 = "Older compared with younger patients")[ranking],
                          c("3+4 compared with 4+3", "Older compared with younger patients")),
         cell_type = factor(cell_type, levels = rev(names(CT))))
s10b <- ggplot(bym, aes(pct_up_3plus4, cell_type, shape = ranking)) +
  no_effect_v(50) +
  geom_point(size = 1.8, colour = INK, fill = "white", stroke = 0.45, position = position_dodge(width = 0.62)) +
  scale_shape_manual(values = c(16, 21), name = NULL) +
  scale_x_continuous(limits = c(0, 100)) + scale_y_discrete(labels = short_ct) +
  labs(x = "Significant gene sets higher in\n3+4 patients, or in older patients (%)", y = NULL) +
  theme_publication() + theme(legend.position = "top", legend.direction = "vertical", legend.margin = margin(0, 0, 0, 0))
# (c) What each cell type's main axis follows, signed.
S10_VAR <- c(grade_4plus3 = "Grade (4+3 vs 3+4)", age = "Age", stage_T3 = "Stage (pT3 vs pT2)",
         nCount_RNA = "RNA molecules", nFeature_RNA = "Genes detected", percent_mitochondrial = "Mitochondrial reads",
         decontx_contamination = "Ambient RNA", total_fragments = "ATAC fragments",
         TSS_enrichment = "TSS enrichment", nucleosome_signal = "Nucleosome signal")
S10_GRP <- c(rep("Clinical", 3), rep("RNA quality", 4), rep("ATAC quality", 3))
ax <- tbl("rna_shift_axis_associations.csv") |> dplyr::filter(axis == "pc1", variable %in% names(S10_VAR)) |>
  mutate(var = factor(S10_VAR[variable], S10_VAR), grp = factor(S10_GRP[match(variable, names(S10_VAR))], unique(S10_GRP)),
         modality = factor(c(RNA = "Expression", ATAC = "Chromatin")[modality], c("Expression", "Chromatin")),
         cell_type = factor(cell_type, levels = rev(names(CT))))
stopifnot(!anyNA(ax$var), !anyNA(ax$modality))
s10c <- ggplot(ax, aes(var, cell_type, fill = spearman_rho)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sub("^-0[.]0$", "0.0", sprintf("%.1f", spearman_rho))), size = (PT_ANNOT - 2) / .pt, family = PUB_FONT, colour = INK) +
  facet_grid(modality ~ grp, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colours = NEUTRAL_RAMP, limits = c(-1, 1), name = expression("Spearman " * rho)) +
  scale_y_discrete(labels = short_ct) + labs(x = NULL, y = NULL) + theme_publication() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = PT_ANNOT - 0.5),
        # Matched to the column labels: set larger, the row names read as the
        # panel's most important text.
        axis.text.y = element_text(size = PT_ANNOT - 0.5),
        strip.text = element_text(size = PT_ANNOT - 0.5),
        # Turned along the block it names. Set horizontally it centered on the
        # middle row and read as a label for that row alone.
        strip.text.y = element_text(angle = -90, hjust = 0.5),
        # No larger than the numbers in the cells the key explains.
        legend.text = element_text(size = PT_ANNOT - 2),
        legend.title = element_text(size = PT_ANNOT - 1),
        legend.key.width = unit(2, "mm"), panel.spacing = unit(1.5, "mm"))
# (a) and (b) keep their own margins rather than aligning with (c)'s wide row labels.
save_panel(s10a, panel_file("sfig:shift_structure", "a", "length_dependence"), HALF, 64)
save_panel(s10b, panel_file("sfig:shift_structure", "b", "grade_or_age"), HALF, 64)
save_panel(s10c, panel_file("sfig:shift_structure", "c", "patient_axes"), FIG_W_DOUBLE, 110)
# (a) and (b) keep their own margins rather than aligning with (c)'s row labels.
save_sup(tag_panels((wrap_elements(full = s10a) | wrap_elements(full = s10b)) / s10c +
                      plot_layout(heights = c(1.35, 1.9))),
         display_file("sfig:shift_structure"), FIG_W_DOUBLE, FIG_H_MAX)

# ---- sfig:outcome. The grade contrast against outcome ------------------------
message("\n", display_label("sfig:outcome"), " ...")
# The last main figure answers the question the reader is left holding: does any
# of this reach outcome? The grade contrast does, in a cohort that had nothing
# to do with the discovery. The candidates do not, and the panels say so rather
# than leaving it to the text. P values are in the Supplementary Tables.
oa  <- read.csv(path_tables("candidate_outcome_association.csv"), stringsAsFactors = FALSE)
ocv <- read.csv(path_tables("outcome_survival_curves.csv"), stringsAsFactors = FALSE)

# (a) Recurrence by grade, with the hazard ratio named in the panel.
kg <- ocv |> filter(curve == "Gleason 4+3 vs 3+4")
# Named by cohort and endpoint: other cohorts now carry a grade anchor too,
# and this panel is the Long recurrence curve.
anch <- oa |> filter(term_kind == "grade anchor", adjustment == "none",
                     grepl("Long", external_cohort),
                     endpoint == "biochemical recurrence")
stopifnot(nrow(anch) == 1, nrow(kg) > 0)
f6a <- ggplot(kg, aes(time_months, survival, colour = group)) +
  geom_step(linewidth = 0.6) +
  annotate("text", x = 0, y = 0.06, hjust = 0, colour = INK, family = PUB_FONT,
           size = PT_ANNOT / .pt,
           label = sprintf("HR %.2f (%.2f–%.2f)", anch$effect, anch$ci_low, anch$ci_high)) +
  scale_colour_manual(values = GL_SHORT, name = NULL) +
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Months after surgery", y = "Free of biochemical recurrence") +
  theme_publication() +
  theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.key.height = unit(3.2, "mm"), legend.background = element_blank())

# (b) Each candidate gene against recurrence, in the direction prespecified by
# the accessibility result.
# Every gene in every cohort that records recurrence, with the pooled estimate
# R/43 computes. One cohort could never settle this: each is small, and a real
# but modest effect shows as agreement across them rather than significance
# within any one. The diamond is that agreement; the grey points are what it is
# made of.
OUT_COH <- c("Long 2014 (GSE54460)" = "Long 2014", "TCGA-PRAD" = "TCGA-PRAD",
             "CamCap Cambridge (GSE70768)" = "Cambridge",
             "CamCap Stockholm (GSE70769)" = "Stockholm")
f6b <- oa |>
  filter(term_kind == "candidate gene", adjustment == "none", stratum == "Gleason 7",
         endpoint %in% c("biochemical recurrence", "biochemical recurrence (curated flag)"),
         external_cohort %in% names(OUT_COH),
         !is.na(effect), ci_low > 0, is.finite(ci_high)) |>
  mutate(src = factor(unname(OUT_COH[external_cohort]), unname(OUT_COH)))
f6bm <- tbl("candidate_outcome_meta.csv") |> filter(stratum == "Gleason 7")
stopifnot(nrow(f6bm) == length(unique(f6b$term)))
# Weakest evidence at the bottom, so the eye starts where the result is.
OUT_RAW <- f6bm$term[order(f6bm$p_prespecified_direction, decreasing = TRUE)]
OUT_ORD <- gene_md(OUT_RAW)
f6b$g  <- factor(gene_md(f6b$term),  OUT_ORD)
f6bm$g <- factor(gene_md(f6bm$term), OUT_ORD)
f6bm$src <- factor("Pooled", "Pooled")
f6bs <- f6bm |> filter(fdr_across_genes < settings$statistics$fdr_significant) |>
  mutate(txt = sprintf("%.2f (%.2f\u2013%.2f), FDR %s", hazard_ratio, ci_low, ci_high,
                       format(fdr_across_genes)))
OUT_GREY <- c(`Long 2014` = "grey72", `TCGA-PRAD` = "grey58",
              Cambridge = "grey44", Stockholm = "grey30")
# Two of the cohorts are small enough that some intervals carry no information -
# MMRN2 in Cambridge runs from 0.3 to 8,000 on fourteen events. An axis wide
# enough to hold that would squeeze every effect worth seeing into a point.
# So the axis is held where the estimates are readable. Six interval ends run
# past it and stop at the edge. The legend says so. This range gives more
# millimetres per decade than the old narrow panel did.
OUT_LO <- 0.02; OUT_HI <- 50
OUT_OFF <- c(-0.30, -0.10, 0.10, 0.30)   # four cohorts, dodged by hand rather
f6b$y <- as.integer(f6b$g) + OUT_OFF[as.integer(f6b$src)]   # than by position_dodge
f6b$xlo <- pmax(f6b$ci_low, OUT_LO); f6b$xhi <- pmin(f6b$ci_high, OUT_HI)
f6bp <- ggplot() +
  # the no-effect line stops below the annotation band rather than running the
  # full height, so it does not strike through the KLF6 estimate written there
  annotate("segment", x = 1, xend = 1, y = 0.4, yend = nlevels(f6bm$g) + 0.45,
           linetype = "dashed", colour = INK, linewidth = 0.35) +
  geom_segment(data = f6b, aes(y = y, yend = y, x = xlo, xend = xhi, colour = src),
               linewidth = 0.3) +
  geom_point(data = f6b, aes(y = y, x = pmin(pmax(effect, OUT_LO), OUT_HI), colour = src),
             size = 1.1) +
  geom_segment(data = f6bm, aes(y = as.integer(g), yend = as.integer(g),
                                x = ci_low, xend = ci_high), linewidth = 0.5, colour = INK) +
  geom_point(data = f6bm, aes(y = as.integer(g), x = hazard_ratio, shape = src), size = 2,
             fill = INK, colour = INK) +
  # named above its own row, so the label never sits on a confidence interval
  geom_text(data = f6bs, aes(x = OUT_LO * 1.12, y = nlevels(f6bm$g) + 0.8, label = txt),
            hjust = 0, family = PUB_FONT, size = (PT_ANNOT - 2)/.pt,
            colour = INK, fontface = "bold") +
  scale_colour_manual(values = OUT_GREY, name = NULL,
                      guide = guide_legend(order = 1, nrow = 2, byrow = TRUE,
                                           override.aes = list(linewidth = 0.6))) +
  scale_shape_manual(values = c(Pooled = 23), name = NULL,
                     guide = guide_legend(order = 2,
                                          override.aes = list(size = 2, fill = INK))) +
  scale_x_log10(limits = c(OUT_LO, OUT_HI), breaks = c(0.1, 1, 10),
                labels = c("0.1", "1", "10"), expand = expansion(mult = 0.01)) +
  scale_y_continuous(breaks = seq_along(levels(f6bm$g)), labels = levels(f6bm$g),
                     limits = c(0.4, nlevels(f6bm$g) + 1.15)) +
  labs(x = "Hazard ratio for biochemical recurrence", y = NULL) +
  theme_publication() + md_y() +
  theme(legend.position = "bottom", legend.key.width = unit(4, "mm"),
        legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
        legend.spacing.y = unit(0.5, "mm"),
        legend.text = element_text(size = PT_ANNOT - 1))

# (b) carries twenty-eight intervals and (a) is one curve, so a single row gave
# the forest half the width and crowded it. It takes a column of its own
# spanning the full height instead. A Decipher panel used to sit under the
# curve, and was dropped because Decipher is a trained risk classifier on a
# different scale from the recurrence endpoint the rest of the figure measures.
# The curve takes two thirds of the freed height rather than all of it: at
# roughly 77 by 83 mm it is close to square, which suits a survival curve and
# gives the y title room to sit on one line. Filling the column would stretch
# it to 77 by 124 and squash the curve into the top.
# PANEL A IS GONE. It showed freedom from biochemical recurrence by Gleason
# group in Long 2014: that 4+3 does worse than 3+4 is the premise of the paper,
# established long before it and cited in the Introduction, so the figure spent
# a third of its width re-deriving textbook. Its hazard ratio is still in the
# text and in Supplementary Table stab:outcome, with every other cohort's.
# f6a is still built above; nothing draws it now.
save_panel(f6bp, panel_file("sfig:outcome", "", "genes_vs_recurrence"), FIG_W_DOUBLE, 124)
save_sup(f6bp, display_file("sfig:outcome"), FIG_W_DOUBLE, 124)

spec <- register_analysis(
  analysis_id = "FIGURES_supplementary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
  n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
  cell_population = "all",
  method = "Supplementary panels built individually at final print size, then composited",
  model = "none", inference = "descriptive",
  notes = "Same visual system as the main figures; no statistics computed here.")
write_result_table(
  transmute(filter(display_items(), kind == "supplementary_figure"), id, figure = label, file),
  "supplementary_figure_index", spec, software_packages = c("ggplot2", "patchwork", "svglite"))

message("\nSupplementary figures: ", .rel_to_root(sup_dir))

# Last word of the step: every panel and figure was checked for ink reaching the
# canvas edge as it was written. Failing here rather than at the first offender
# means one run names them all.
report_clipping()
