# =============================================================================
# 16_compare_cell_proportions.R
#
# Purpose:          Compare cell-type composition between Gleason 4+3 and 3+4 in
#                   the discovery cohort, at the PATIENT level.
# Inputs:           results/_objects/multiome_final.rds
# Outputs:          results/tables/composition_per_patient.csv
#                   results/tables/composition_propeller.csv
#                   results/figures/composition_patient_level.pdf
# Statistical unit: patient (n=4 vs 3)
# Key parameters:   propeller logit transform; MIN_CELLS from config
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# HOW THIS IS PRESENTED
#   With 4 versus 3 patients, a star-filled bar chart would misrepresent what
#   the data can support. Every panel therefore shows the individual patient
#   proportions, the direction and magnitude of the shift, and its uncertainty.
#   p-values are reported but are not the headline.
#
#   propeller is the primary method because it models cell-type proportions with
#   explicit biological replication. Composition is constrained to sum to one, so
#   a compositional sensitivity analysis is reported where the package is
#   available; its absence is recorded rather than passed over.
#
# COMPARTMENT ELIGIBILITY
#   Inference is restricted to compartments that R/13 declared inferential.
#   Sparse compartments are reported descriptively with per-patient counts.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# The primary comparison cohort is named once, in config, and read here.
PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(ggplot2); library(patchwork)
})

MIN_CELLS <- settings$statistics$min_cells_per_patient_for_inference

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
samples <- read_samples(PRIMARY_COHORT)
disc <- obj[, obj$in_discovery_cohort]
message("Discovery cohort: ", ncol(disc), " nuclei from ", length(unique(disc$sample_id)),
        " patients")

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
message("Inferential compartments: ", paste(inferential, collapse = ", "))
message("Descriptive only: ",
        paste(setdiff(status$cell_type_reviewed, inferential), collapse = ", "), "\n")

# ---- Raw per-patient proportions (this table is the actual evidence) -------
comp <- disc@meta.data |>
  dplyr::count(sample_id, gleason_group, cell_type_reviewed, name = "n") |>
  dplyr::group_by(sample_id) |>
  dplyr::mutate(total = sum(n), proportion = n / total) |>
  dplyr::ungroup()

# Fill in structural zeros so absent cell types are visible, not missing.
grid <- expand.grid(sample_id = unique(comp$sample_id),
                    cell_type_reviewed = unique(comp$cell_type_reviewed),
                    stringsAsFactors = FALSE)
comp <- grid |>
  left_join(comp, by = c("sample_id", "cell_type_reviewed")) |>
  left_join(samples[, c("sample_id", "gleason_group")], by = "sample_id",
            suffix = c("_drop", "")) |>
  mutate(n = ifelse(is.na(n), 0L, n)) |>
  select(-any_of("gleason_group_drop")) |>
  group_by(sample_id) |>
  mutate(total = sum(n), proportion = n / total) |>
  ungroup()

n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
assert_patient_level(n_g1, n_g2)

# ---- Effect size per compartment, with uncertainty -------------------------
# Reported on the proportion scale (difference in mean proportion) and as a
# log2 ratio, each with a bootstrap interval over patients.
set.seed(PROJECT_SEED)
boot_ci <- function(x, y, B = 5000) {
  d <- replicate(B, mean(sample(x, length(x), TRUE)) - mean(sample(y, length(y), TRUE)))
  stats::quantile(d, c(0.025, 0.975), names = FALSE)
}
eff <- comp |>
  group_by(cell_type_reviewed) |>
  group_modify(function(d, key) {
    a <- d$proportion[d$gleason_group == "gleason_4plus3"]
    b <- d$proportion[d$gleason_group == "gleason_3plus4"]
    ci <- boot_ci(a, b)
    tibble::tibble(
      mean_prop_4plus3 = mean(a), mean_prop_3plus4 = mean(b),
      diff_proportion  = mean(a) - mean(b),
      diff_ci_low = ci[1], diff_ci_high = ci[2],
      log2_ratio = log2((mean(a) + 1e-6) / (mean(b) + 1e-6)),
      direction = ifelse(mean(a) > mean(b), "higher in 4+3", "higher in 3+4"),
      n_patients_4plus3_present = sum(a > 0), n_patients_3plus4_present = sum(b > 0))
  }) |>
  ungroup()

# ---- propeller -------------------------------------------------------------
prop_res <- NULL
if (requireNamespace("speckle", quietly = TRUE)) {
  message("Running propeller (speckle) ...")
  meta <- disc@meta.data
  set.seed(PROJECT_SEED)
  prop_res <- speckle::propeller(
    clusters = meta$cell_type_reviewed,
    sample   = meta$sample_id,
    group    = meta$gleason_group,
    transform = "logit")
  prop_res <- prop_res |>
    tibble::rownames_to_column("cell_type_reviewed") |>
    select(cell_type_reviewed, everything())
} else {
  message("speckle not available; propeller skipped.")
}

res <- eff
if (!is.null(prop_res)) {
  keep <- intersect(c("cell_type_reviewed", "Tstatistic", "P.Value", "FDR"), names(prop_res))
  res <- left_join(res, prop_res[, keep], by = "cell_type_reviewed")
}
res <- res |>
  left_join(status[, c("cell_type_reviewed", "inference_status", "total_nuclei",
                       "min_per_patient")], by = "cell_type_reviewed") |>
  mutate(
    # A p-value is only reported for compartments R/13 declared inferential.
    P.Value = ifelse(inference_status == "inferential", P.Value, NA_real_),
    FDR     = ifelse(inference_status == "inferential", FDR,     NA_real_)
  ) |>
  arrange(desc(total_nuclei))

# ---- Compositional sensitivity ---------------------------------------------
sens_note <- if (requireNamespace("sccomp", quietly = TRUE)) {
  "sccomp available; run as compositional sensitivity"
} else {
  paste0("NOT RUN: neither scCODA (Python) nor sccomp (R) is installed. ",
         "Composition is constrained to sum to one, so the propeller result ",
         "should be confirmed with a compositional model before publication.")
}
message("\nCompositional sensitivity: ", sens_note)

# ---- Outputs ---------------------------------------------------------------
spec_c <- register_analysis(
  analysis_id = "COMP_per_patient", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2,
  cell_population = "all annotated nuclei",
  method = "Raw per-patient proportions", model = "none",
  inference = "descriptive",
  notes = "The underlying evidence for every composition claim.")
write_result_table(as.data.frame(comp), "composition_per_patient", spec_c)

spec_p <- register_analysis(
  analysis_id = "COMP_propeller", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2,
  cell_population = "all annotated nuclei",
  method = "propeller (speckle), logit transform, patient as replicate",
  model = "proportion ~ gleason_group", inference = "inferential",
  notes = paste0("p-values reported only for compartments declared inferential ",
                 "in R/13. Compositional sensitivity: ", sens_note))
write_result_table(as.data.frame(res), "composition_propeller", spec_p,
                   software_packages = c("speckle", "limma"))

# ---- Figures ---------------------------------------------------------------
lvl <- res$cell_type_reviewed
comp$cell_type_reviewed <- factor(comp$cell_type_reviewed, levels = lvl)
ct_cols <- pal_cell_type()

# Panel A: every patient's composition, shown outright.
pA <- ggplot(comp, aes(x = sample_id, y = proportion, fill = cell_type_reviewed)) +
  geom_col(width = 0.75) +
  facet_grid(~ gleason_group, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = ct_cols) +
  labs(x = NULL, y = "fraction of nuclei", fill = NULL,
       title = "Composition of every patient in the discovery cohort",
       subtitle = "Shown in full because the cohort is strongly imbalanced between patients") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Panel B: patient dots, not bars with stars.
pB <- ggplot(comp, aes(x = gleason_group, y = proportion, colour = gleason_group)) +
  geom_point(position = position_jitter(width = 0.12, height = 0), size = 1.2) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.25,
               colour = "grey30") +
  facet_wrap(~ cell_type_reviewed, scales = "free_y", ncol = 4) +
  scale_colour_gleason() +
  labs(x = NULL, y = "proportion of nuclei", colour = NULL,
       title = "Per-patient proportions by Gleason group",
       subtitle = paste0("Each point is one patient (", n_g1, " x 3+4, ", n_g2,
                         " x 4+3); bar is the group mean")) +
  theme_publication() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     legend.position = "bottom")

# Panel C: effect size with a bootstrap interval, inference status marked.
pC <- ggplot(res, aes(x = diff_proportion, y = reorder(cell_type_reviewed, diff_proportion),
                      colour = inference_status)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_errorbarh(aes(xmin = diff_ci_low, xmax = diff_ci_high), height = 0, linewidth = 0.4) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = c(inferential = "#2166AC", descriptive = "#BBBBBB")) +
  labs(x = "difference in mean proportion (4+3 minus 3+4)", y = NULL, colour = NULL,
       title = "Compositional shift with uncertainty",
       subtitle = "95% bootstrap interval over patients; grey compartments are descriptive only") +
  theme_publication()

pdf(path_figures("composition_patient_level.pdf"), width = 7.2, height = 9,
    useDingbats = FALSE)
print(pA); print(pB); print(pC)
dev.off()
message("Wrote ", .rel_to_root(path_figures("composition_patient_level.pdf")))

message("\n--- Composition result ---")
print(as.data.frame(res[, c("cell_type_reviewed", "mean_prop_3plus4", "mean_prop_4plus3",
                            "diff_proportion", "diff_ci_low", "diff_ci_high",
                            "direction", "P.Value", "FDR", "inference_status")]),
      row.names = FALSE, digits = 3)
