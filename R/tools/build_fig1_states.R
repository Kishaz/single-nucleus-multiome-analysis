# =============================================================================
# build_fig1_states.R — the reproducible cell states, one map per compartment
#
# Purpose:          Figure 1's last panel. The fourteen states that survived
#                   the robustness screen, drawn in the compartment each was
#                   defined in. Only robust states are shown: a state that did
#                   not survive is not a finding and does not belong in Fig 1.
# Inputs:           results/investigations/{immune_substate,tissue_state}_assignments.csv
#                   results/investigations/{...}_robustness_summary.csv
# Outputs:          results/figures/panels/fig1_states.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# STAGING, NOT YET A DISPLAY ITEM.
#
# The palette is the one R/35 uses for these states: one hue per state, none
# shared between compartments, and none of them a grade colour.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
FIG_ID <- "fig:design"   # the merged Figure 1: design, atlas and populations
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggtext); library(patchwork); library(forcats) })
BOOST <- 1.65
TYPE  <- BOOST / PANEL_TYPE_SCALE
PT_B  <- PT_BASE  * TYPE
PT_A  <- PT_ANNOT * TYPE
PT_AT <- PT_AXIS_TITLE * TYPE

inv <- function(f) read.csv(path_investigations(f), stringsAsFactors = FALSE)
asg <- bind_rows(inv("immune_substate_assignments.csv"), inv("tissue_state_assignments.csv"))
rob <- bind_rows(inv("immune_substate_robustness_summary.csv"),
                 inv("tissue_state_robustness_summary.csv")) |> filter(robust)

# A state's name is its three defining genes, which tells a reader nothing.
# The project's OWN curated identities live in the canonical-marker tables and
# are preferred over the external match: they are more specific and in places
# differ from it (CCBE1 matched "Pericytes" externally but is curated as smooth
# muscle). One robust state has no curated label and falls back to the external
# match. Two labels carry the gene that defines them, because that gene is the
# point: ACKR1 for venous endothelium and HLA-DRA for the antigen-presenting
# macrophages.
# Labels come from config/, which is where Supplementary Table S4/S6 and the
# supplementary state figure read them. They used to be read from the
# canonical-marker tables instead, which carry a row only for a state that has
# canonical markers: a labelled state without them fell through to the external
# match below and was drawn under a name no table used.
curated <- bind_rows(read.csv(path_config("immune_state_labels.csv"), stringsAsFactors = FALSE),
                     read.csv(path_config("tissue_state_labels.csv"), stringsAsFactors = FALSE)) |>
  distinct(cell_type, state, label)
external <- inv("state_external_validation.csv") |>
  transmute(cell_type, state,
            ext = sub("[ -]*[0-9]+$", "", top_scoring_label))
grade <- bind_rows(inv("immune_substate_grade_tests.csv"),
                   inv("tissue_state_grade_tests.csv")) |>
  transmute(cell_type, state, diff = difference_4plus3_minus_3plus4, p = empirical_p)
# An unlabelled state falls back to its marker triplet, which is what the
# supplementary figure draws. It used to fall back to the external match plus
# the defining gene, which read as a curated identity the tables decline to
# give. The antigen-presenting population is no longer shortened here either:
# one population, one name, wherever a reader meets it.
ext <- full_join(curated, external, by = c("cell_type", "state")) |>
  mutate(lab = dplyr::coalesce(label, state))

CTN <- c(t_cell = "T cells", myeloid = "Myeloid",
         fibroblast = "Fibroblasts", endothelial = "Endothelium")
PAL <- list(t_cell      = c("#332288", "#AA3377"),
            myeloid     = c("#EE6677", "#66CCEE", "#999933"),
            fibroblast  = c("#882255", "#CC6677", "#DDCC77", "#6699CC", "#44AA99", "#661100"),
            endothelial = c("#117733", "#EE8866", "#77AADD"))

d <- asg |>
  semi_join(select(rob, cell_type, state), by = c("cell_type", "state")) |>
  left_join(select(ext, cell_type, state, lab), by = c("cell_type", "state")) |>
  filter(cell_type %in% names(CTN)) |>
  mutate(compartment = factor(unname(CTN[cell_type]), levels = unname(CTN)))
lv <- d |> distinct(cell_type, state) |> arrange(cell_type, state)
cols <- unlist(lapply(names(CTN), function(ct) {
  st <- lv$state[lv$cell_type == ct]
  stats::setNames(PAL[[ct]][seq_along(st)], st)
}))
key <- stats::setNames(d$lab[match(names(cols), d$state)], names(cols))
stopifnot("a state has no validated label" = !anyNA(key))
d$state <- factor(d$state, levels = names(cols))
cat(sprintf("robust states drawn: %d across %d compartments (%s nuclei)\n",
            nlevels(d$state), nlevels(d$compartment), format(nrow(d), big.mark = ",")))

# One plot per compartment rather than facets, so each map is square and each
# carries its own key: a reader sees which states belong to which compartment
# without crossing the panel to a shared legend of fourteen.
# Legends differ in length (2 to 6 states), and because each map is square it
# takes whatever height the legend leaves - so the compartment with the longest
# key ends up with the smallest map. Padding every shorter legend to the
# tallest makes the four blocks identical and the maps the same size.
MAXST <- max(tapply(d$state, d$cell_type, function(x) nlevels(droplevels(x))))
# The padding only equalises the four blocks if ROWMM really is the height of
# one legend row. It was a typed 5.0 and stayed 5.0 when the key grew to 6.2 mm,
# so every short legend was padded about 2 mm per missing row too little, the
# block with six states ended up the tallest anyway, and the two maps in ITS
# row came out smaller than the other two. It is derived from the key now, so
# it cannot drift from it again.
KEY_MM  <- 6.2                      # legend.key.size, below
KEYGAP  <- 0.6                      # legend.key.spacing.y, below
ROWMM   <- KEY_MM + KEYGAP          # one legend row
MAP_MM  <- 46                       # the map-and-bar block; see plot_layout below
one <- function(ct) {
  dd <- d[d$cell_type == ct, ]
  dd$state <- droplevels(dd$state)
  pal <- cols[levels(dd$state)]
  base <- function(pl) pl +
    scale_colour_manual(values = pal, name = NULL, labels = function(x) unname(key[x]),
                        # one column: at this type size a second column gives
                        # each label 41 mm, about 15 characters, and the state
                        # names run to 26
                        guide = guide_legend(ncol = 1,
                                             override.aes = list(size = 5.6, alpha = 1))) +
    scale_fill_manual(values = pal, guide = "none")
  pmap <- base(ggplot(dd, aes(umap_1, umap_2, colour = state)) +
    geom_point(size = 1.05, alpha = 0.95, stroke = 0)) +
    labs(title = unname(CTN[ct])) +
    theme_publication() +
    theme(aspect.ratio = 1,
          plot.title = element_text(size = PT_B, colour = INK, face = "bold", hjust = 0.5),
          axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(), axis.line = element_blank(),
          panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.5),
          plot.margin = margin(2, 0, 6, 2))
  # the grade comparison for the same states, in the same colours
  gg <- grade[grade$cell_type == ct, ]
  gg$state <- factor(gg$state, levels = levels(dd$state))
  gg <- gg[!is.na(gg$state), ]
  pbar <- base(ggplot(gg, aes(100 * diff, forcats::fct_rev(state), fill = state)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.35) +
    geom_col(width = 0.68)) +
    # Two lines, not one. The bar panel is 0.72 of the map, so the centred
    # title is wider than the panel it sits under and overflows both sides.
    # In the right-hand column that overflow falls in the figure margin and
    # survives; in the left-hand column (e and g) the neighbouring panel
    # clips it, and the label read "... 4+3 - 3+".
    labs(x = "\u0394 share, %\n(4+3 \u2212 3+4)", y = NULL, title = " ") +
    theme_publication() +
    theme(plot.title = element_text(size = PT_B),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = PT_A, colour = INK),
          axis.title.x = element_text(size = PT_AT, colour = INK),
          panel.border = element_rect(colour = INK, fill = NA, linewidth = 0.5),
          axis.line = element_blank(),
          axis.ticks = element_line(colour = INK, linewidth = 0.5),
          panel.grid.major.y = element_blank(),
          plot.margin = margin(2, 4, 6, 0))
  # MAP_MM pins the height of the map-and-bar block. Padding the short keys to
  # the tallest equalises the four panels WITHIN a row but not between rows:
  # measured in the composite, e and f matched each other to a hundredth of a
  # millimetre and g and h matched each other, and the two pairs were 8.3 mm
  # apart. Each map is square and height-bound, so that difference came out of
  # the maps and the lower pair drew smaller. Pinning the block stops the map
  # depending on what the key leaves at all; whatever is left over becomes
  # white below the key, where it costs nothing.
  (pmap | pbar) + plot_layout(widths = c(1, 0.72), heights = grid::unit(MAP_MM, "mm"),
                              guides = "collect") &
    theme(legend.position = "bottom", legend.direction = "vertical",
          legend.justification = "center", legend.box.just = "center",
          legend.text = element_text(size = PT_B, colour = INK),
          legend.key.size = unit(KEY_MM, "mm"),   # grown with the dot above
          legend.key.spacing.y = unit(KEYGAP, "mm"),
          legend.box.spacing = unit(1.5, "mm"), legend.margin = margin(0, 0, 0, 0),
          # pad BELOW the key: above it the space would be taken from the plot
          # and every map would shrink. Below, the four maps stay equal.
          legend.box.margin = margin(b = (MAXST - nlevels(dd$state)) * ROWMM * 2.845))
}
ct <- names(CTN)
# Each compartment is also emitted on its own, so Figure 1 can carry them as
# four panels (e-h) rather than one block.
# Panel letters come from the registry, so renumbering Figure 1 is a reorder
# of config/display_items.csv and nothing here changes.
NM <- c(t_cell      = panel_file(FIG_ID, "e", "tcell"),
        myeloid     = panel_file(FIG_ID, "f", "myeloid"),
        fibroblast  = panel_file(FIG_ID, "g", "fibroblast"),
        endothelial = panel_file(FIG_ID, "h", "endothelium"))
for (.c in ct) save_panel(one(.c), NM[[.c]], width_mm = 96, height_mm = 90)

p <- patchwork::wrap_plots(
  list(one(ct[1]), patchwork::plot_spacer(), one(ct[2]),
       one(ct[3]), patchwork::plot_spacer(), one(ct[4])),
  ncol = 3, widths = c(1, 0.18, 1))
save_panel(p, "fig1_states", width_mm = 200, height_mm = 158, max_width_mm = 250, max_height_mm = 220)
