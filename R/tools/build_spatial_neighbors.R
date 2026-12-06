# =============================================================================
# build_spatial_neighbors.R — fig:spatial panel (b): ADIRF against its neighbours
#
# Purpose:          The maps in panel (a) show ADIRF disappearing where grade
#                   rises. The obvious objection is that the whole 10q23
#                   neighbourhood goes with it, which would make the loss a
#                   copy-number effect rather than a regulatory one, and the
#                   second objection is that tumour spots simply hold less
#                   epithelium. This panel answers both in the same picture:
#                   every gene along 10q23 measured against benign spots of
#                   the same section, with luminal controls beside them.
#                   ADIRF falls further than anything else on the arm,
#                   including PTEN, while the luminal controls hold.
# Inputs:           results/tables/spatial_10q23_neighbors.csv
# Outputs:          results/figures/panels/<panel_file("fig:spatial","c",...)>
#                   and the same drawing over all six sections, which is the
#                   supplementary figure sfig:spatial_neighbours
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-28
#
# WHY THIS IS NOT A TEST
#   The ratios are per section and per annotation, computed against the benign
#   spots of that same section; spots within a section are not independent and
#   no P value is attached to them. The panel is read as a pattern across genes
#   and sections, not as a hypothesis test, and the legend says so.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggtext) })

FIG_ID <- "fig:spatial"
HERO   <- "ADIRF"

ALL <- read.csv(path_tables("spatial_10q23_neighbors.csv"), stringsAsFactors = FALSE) |>
  filter(!is.na(log2_ratio_to_benign))

# The figure draws the three sections its maps draw, so a reader counting points
# against the maps finds them. All six are measured, and the other three carry
# the same pattern, so they are drawn in full as a supplementary figure rather
# than dropped: see sfig:spatial_neighbours.
FIG_SECTIONS <- c("H1_2", "H1_4", "H2_5")
stopifnot("the figure's sections are not all in the table" =
            all(FIG_SECTIONS %in% ALL$section))

neighbours_panel <- function(d) {
  stopifnot("the hero gene is not in the neighbour table" = any(d$gene == HERO),
            "PTEN should be among the neighbours" = any(d$gene == "PTEN"),
            "more than one annotation is needed" = n_distinct(d$label) > 1)

# Genes read down the arm in genomic order, with the luminal controls last and
# set apart: they are there to show the tumour spots have not simply lost their
# epithelium, which is a different question from what the arm is doing.
# American English in every drawn label, per the project standard. The id and
# the file names keep their spelling: they are identifiers, not reader-facing.
d$role <- factor(ifelse(d$role == "10q23", "10q23 neighborhood", "Luminal control"),
                 levels = c("10q23 neighborhood", "Luminal control"))
ord <- d |> distinct(gene, gene_order, role) |> arrange(role, gene_order)
lab <- setNames(ifelse(ord$gene == HERO,
                       sprintf("<span style='color:%s'>***%s***</span>", ACCENT, ord$gene),
                       sprintf("*%s*", ord$gene)), ord$gene)
d$gene <- factor(d$gene, levels = rev(ord$gene))
d$label <- factor(d$label, levels = c("GG1", "GG2", "GG4"))

# one colour per annotated grade, the same ramp the maps use
# One definition, in theme_publication.R. This panel used to carry its own
# copy; when panels a and b of the same figure were redrawn with GG3 inserted
# between GG2 and GG4, GG2 moved from orange to yellow there and stayed orange
# here, so one figure said two things with one colour and both panels still
# rendered.
GCOL <- pal_grade_group()[c("GG1", "GG2", "GG4")]

p <- ggplot(d, aes(log2_ratio_to_benign, gene)) +
  # the no-effect line, drawn here rather than borrowed: no_effect_v() is
  # defined inside R/35 and this builder is run on its own
  geom_vline(xintercept = 0, linetype = "dashed", colour = INK, linewidth = 0.4) +
  # No banding behind the hero row: a rect placed by row index is numbered
  # against the whole gene list, but facet_grid gives each facet its own y
  # scale, so the band landed on WAPL and on an empty row of the control
  # facet, and the phantom rows it created left a gap under the controls. The
  # accent-coloured label is what marks the row.
  geom_point(aes(fill = label), shape = 21, size = 2.6, colour = INK, stroke = 0.4,
             position = position_jitter(width = 0, height = 0.14, seed = PROJECT_SEED)) +
  facet_grid(role ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = GCOL, name = NULL, drop = FALSE) +
  scale_y_discrete(labels = lab) +
  labs(x = "Expression against benign spots of the same section (log2)", y = NULL) +
  theme_publication() +
  theme(axis.text.y = element_markdown(size = PT_ANNOT, colour = INK),
        axis.text.x = element_text(size = PT_ANNOT, colour = INK),
        axis.title.x = element_text(size = PT_ANNOT, colour = INK),
        strip.placement = "outside",
        # the control facet is three rows tall and its rotated strip is
        # longer than that, so without this it prints as "_uminal contro"
        strip.clip = "off",
        strip.text.y.left = element_text(size = PT_ANNOT, colour = INK, angle = 90),
        legend.position = "top", legend.text = element_text(size = PT_ANNOT, colour = INK),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        panel.grid.major.y = element_blank())

  p
}

save_panel(neighbours_panel(ALL[ALL$section %in% FIG_SECTIONS, ]),
           panel_file(FIG_ID, "c", "neighbours"), width_mm = FIG_W_DOUBLE, height_mm = 92)
save_panel(neighbours_panel(ALL),
           panel_file("sfig:spatial_neighbours", "", "neighbours_all_sections"),
           width_mm = FIG_W_DOUBLE, height_mm = 100)
