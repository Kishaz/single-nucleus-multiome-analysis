# =============================================================================
# 13_define_analysis_populations.R
#
# Purpose:          Freeze who is compared and which nuclei are used, after
#                   quality control and cell annotation and before any Gleason
#                   comparison: the cohorts from metadata/samples.csv, and the
#                   compartments with enough nuclei per man to carry inference.
#                   No later script constructs a group itself.
# Inputs:           results/_objects/multiome_annotated.rds
#                   metadata/samples.csv
# Outputs:          results/_objects/multiome_final.rds
#                   results/tables/analysis_cohorts.csv
#                   results/tables/compartment_inference_status.csv
# Statistical unit: patient for cohorts; nucleus for population counts
# Key parameters:   min_cells_per_patient_for_inference (analysis_settings.yml)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-19
#
#   This is the last step before the 3+4 versus 4+3 comparison is looked at;
#   no differential result has been computed at this point.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# The primary comparison cohort is named once, in config, and read here.
PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({ library(dplyr); library(Seurat); library(ggplot2) })

MIN_CELLS <- settings$statistics$min_cells_per_patient_for_inference
MIN_PAT   <- settings$statistics$min_patients_per_group_for_inference

# Reads the annotated object. Malignancy (R/14-R/15) defines no analysis
# population, because the two expression-based callers agreed at chance level,
# so nothing here depends on it.
obj <- readRDS(path_results("_objects", "multiome_annotated.rds"))
samples <- read_samples()
dict <- read.csv(path_metadata("cell_type_dictionary.csv"), stringsAsFactors = FALSE)

# ---- Cohort table ----------------------------------------------------------
cohorts <- c("all_patients", "gleason7_all_races", "gleason_3plus4", "gleason_4plus3")
cohort_tbl <- bind_rows(lapply(cohorts, function(cn) {
  s <- read_samples(cn)
  # cohort_id, not cohort: write_result_table() appends a provenance column
  # called cohort, and two columns of the same name in one CSV is a trap for
  # anything that reads it by name.
  data.frame(cohort_id = cn, n_patients = nrow(s),
             patients = paste(s$sample_id, collapse = ";"),
             role = switch(cn,
               all_patients      = "atlas",
               gleason7_all_races= "comparison (5 vs 5)",
               gleason_3plus4    = "comparison arm",
               gleason_4plus3    = "comparison arm"),
             stringsAsFactors = FALSE)
}))

# ---- Analysis populations --------------------------------------------------
# DECIDED 2026-09-06: the primary population is EPITHELIAL NUCLEI AS ANNOTATED.
# Malignant-cell identification is not part of the manuscript because CopyKAT
# and SCEVAN agreed at close to chance level (median kappa 0.092; CopyKAT called
# one patient entirely diploid), which would also have left one arm with two
# contributing patients. See config/analysis_settings.yml:malignancy and
# results/investigations/malignancy_caller_concordance.csv.
#
# Lineages are NOT mixed: pseudobulk is built per sample x cell type, so
# luminal, basal and club are each tested in their own right.
md <- obj@meta.data
md$cell <- rownames(md)
epi_types <- settings$populations$primary_epithelial_types

md <- md |>
  mutate(
    is_epithelial       = cell_type_reviewed %in% epi_types,
    population_primary  = is_epithelial,
    in_discovery_cohort = sample_id %in% cohort_ids(PRIMARY_COHORT)
  )

obj$population_primary  <- md$population_primary
obj$in_discovery_cohort <- md$in_discovery_cohort

# ---- Per-patient counts in the discovery cohort ----------------------------
pop_counts <- md |>
  filter(in_discovery_cohort) |>
  group_by(sample_id, gleason_group) |>
  summarise(
    n_total = n(),
    n_epithelial = sum(population_primary),
    n_luminal_KLK3 = sum(cell_type_reviewed == settings$populations$headline_compartment),
    n_non_epithelial = sum(!population_primary),
    .groups = "drop") |>
  arrange(gleason_group, sample_id)

# Does the primary population support inference in every patient?
ok_cells    <- all(pop_counts$n_luminal_KLK3 >= MIN_CELLS)
n_g1 <- sum(pop_counts$gleason_group == "gleason_3plus4")
n_g2 <- sum(pop_counts$gleason_group == "gleason_4plus3")
message("\nDiscovery cohort: ", n_g1, " x gleason_3plus4 vs ", n_g2, " x gleason_4plus3")
message("Epithelial nuclei per patient: ",
        min(pop_counts$n_epithelial), " to ", max(pop_counts$n_epithelial))
message("Headline compartment (", settings$populations$headline_compartment,
        ") per patient: ", min(pop_counts$n_luminal_KLK3), " to ",
        max(pop_counts$n_luminal_KLK3))
message("All patients meet the ", MIN_CELLS, "-nucleus floor: ", ok_cells)

# ---- Per-compartment inference status --------------------------------------
# Which compartments can carry patient-level inference, and which are
# descriptive because they are too sparse. Decided here, not per figure.
comp_status <- md |>
  filter(in_discovery_cohort) |>
  count(sample_id, gleason_group, cell_type_reviewed, name = "n") |>
  group_by(cell_type_reviewed) |>
  summarise(
    n_patients_present = n_distinct(sample_id),
    n_patients_ge_min  = sum(n >= MIN_CELLS),
    min_per_patient = min(n), median_per_patient = median(n), max_per_patient = max(n),
    total_nuclei = sum(n),
    n_3plus4_ge_min = sum(n >= MIN_CELLS & gleason_group == "gleason_3plus4"),
    n_4plus3_ge_min = sum(n >= MIN_CELLS & gleason_group == "gleason_4plus3"),
    .groups = "drop") |>
  mutate(inference_status = ifelse(n_3plus4_ge_min >= MIN_PAT & n_4plus3_ge_min >= MIN_PAT,
                                   "inferential", "descriptive")) |>
  arrange(desc(total_nuclei))

saveRDS(obj, path_results("_objects", "multiome_final.rds"))

spec_a <- register_analysis(
  analysis_id = "COHORT_definition", cohort = "all_patients",
  cell_population = "n/a", method = "Frozen cohort definitions from metadata/samples.csv",
  model = "none", inference = "descriptive",
  notes = "Downstream scripts read cohorts via read_samples(); none construct groups.")
write_result_table(cohort_tbl, "analysis_cohorts", spec_a,
                   inputs = path_metadata("samples.csv"))

spec_b <- register_analysis(
  analysis_id = "COHORT_populations", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2,
  cell_population = "epithelial nuclei as annotated",
  method = "Population definition after QC and annotation",
  model = "none (definition)", inference = "descriptive",
  notes = paste0("Malignant-cell identification dropped: CopyKAT and SCEVAN ",
                 "agreed at near chance (median kappa 0.092). Pseudobulk is ",
                 "built per sample x cell type, so lineages are not mixed."))
write_result_table(as.data.frame(pop_counts), "analysis_population_counts", spec_b)

spec_c <- register_analysis(
  analysis_id = "COHORT_compartment_inference_status", cohort = PRIMARY_COHORT,
  cell_population = "all compartments",
  method = paste0("Compartment is inferential only when >= ", MIN_PAT,
                  " patients per group have >= ", MIN_CELLS, " nuclei"),
  model = "none", inference = "descriptive",
  notes = "Fixes which compartments may carry patient-level tests, before any test is run.")
write_result_table(as.data.frame(comp_status), "compartment_inference_status", spec_c)

# ---- Figure ----------------------------------------------------------------
pdf(path_figures("cohort_flow.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
pl <- pop_counts |>
  tidyr::pivot_longer(c(n_epithelial, n_luminal_KLK3, n_non_epithelial),
                      names_to = "population", values_to = "n")
print(ggplot(pl, aes(x = sample_id, y = n, fill = population)) +
  geom_col(position = "dodge", width = 0.75) +
  facet_wrap(~ gleason_group, scales = "free_x") +
  labs(x = NULL, y = "nuclei", fill = NULL,
       title = "Analysis populations in the discovery cohort",
       subtitle = "Primary = epithelial nuclei as annotated; tested per cell type, lineages not mixed") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                     legend.position = "bottom"))

print(ggplot(comp_status, aes(x = reorder(cell_type_reviewed, total_nuclei),
                              y = total_nuclei, fill = inference_status)) +
  geom_col(width = 0.7) + coord_flip() +
  scale_fill_manual(values = c(inferential = "#2166AC", descriptive = "#BBBBBB")) +
  geom_text(aes(label = paste0(n_3plus4_ge_min, "/", n_g1, " vs ",
                               n_4plus3_ge_min, "/", n_g2, " patients")),
            hjust = -0.05, size = 2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(x = NULL, y = "nuclei in discovery cohort", fill = NULL,
       title = "Which compartments can carry patient-level inference",
       subtitle = paste0("Requires >= ", MIN_PAT, " patients per group with >= ",
                         MIN_CELLS, " nuclei")) +
  theme_publication())
dev.off()

message("\n--- Cohorts ---");            print(cohort_tbl[, c("cohort_id","n_patients","role")], row.names = FALSE)
message("\n--- Discovery populations ---"); print(as.data.frame(pop_counts), row.names = FALSE)
message("\n--- Compartment inference status ---")
print(as.data.frame(comp_status[, c("cell_type_reviewed","total_nuclei","min_per_patient",
                                    "median_per_patient","n_3plus4_ge_min","n_4plus3_ge_min",
                                    "inference_status")]), row.names = FALSE)
message("\nCOHORTS ARE NOW FROZEN. No differential result has been computed yet.")
