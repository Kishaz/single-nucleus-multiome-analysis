# =============================================================================
# 08_identify_doublets.R
#
# Purpose:          Identify doublets using BOTH modalities independently, per
#                   patient, and record the evidence rather than only the
#                   exclusion decision.
# Inputs:           data/primary/multiome_arc/...h5, results/qc/qc_filter_decisions.csv.gz
# Outputs:          results/qc/doublet_calls.csv.gz
#                   results/qc/doublet_summary_by_sample.csv
#                   results/qc/doublet_diagnostic.pdf
# Statistical unit: nucleus for calls; sample for the summary
# Key parameters:   scDblFinder defaults; ATAC uses aggregated features
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# WHY PER PATIENT
#   Doublets are a within-library artefact. Estimating them after merging
#   unrelated patients lets real between-patient biology look like a doublet
#   signal. Each sample is processed in isolation.
#
# WHY BOTH MODALITIES
#   No single method classifies perfectly. ATAC and RNA give independent
#   evidence, so nuclei are assigned to three categories rather than two:
#     doublet_supported   both modalities agree it is a doublet  -> REMOVED
#     singlet_supported   both modalities agree it is a singlet  -> retained
#     doublet_uncertain   the modalities disagree                -> RETAINED
#                                                                   and flagged
#   Uncertain nuclei are kept for the sensitivity analysis required by the plan.
#
# ATAC METHOD
#   scDblFinder in ATAC mode with aggregateFeatures = TRUE. Ordinary feature
#   selection performs poorly on sparse accessibility matrices, and feature
#   aggregation is the approach scDblFinder documents for scATAC-like data.
#
# BLINDING: this script does not read gleason_group.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(scDblFinder); library(SingleCellExperiment)
})

all_ids <- read_samples()$sample_id
ids <- cli_sample_subset(all_ids)
cache_dir <- fingerprinted_cache(path_qc("_doublet_cache"),
                                 path_qc("qc_filter_decisions.csv.gz"))

message("Doublet detection for ", length(ids), " sample(s), per patient, both modalities\n")

for (id in ids) {
  f <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(f)) { message("  ", id, " ... cached"); next }
  message("  ", id, " ...")

  d <- load_sample_counts(id)

  # --- RNA ---
  rna <- d$rna[Matrix::rowSums(d$rna) > 0, , drop = FALSE]
  set.seed(PROJECT_SEED)
  sce_r <- scDblFinder(SingleCellExperiment(list(counts = rna)), verbose = FALSE)

  # --- ATAC (aggregated features for sparsity) ---
  pk <- d$peaks[Matrix::rowSums(d$peaks) > 0, , drop = FALSE]
  set.seed(PROJECT_SEED)
  sce_a <- scDblFinder(SingleCellExperiment(list(counts = pk)),
                       aggregateFeatures = TRUE, nfeatures = 25,
                       processing = "normFeatures", verbose = FALSE)

  rna_call  <- as.character(sce_r$scDblFinder.class)
  atac_call <- as.character(sce_a$scDblFinder.class)

  consensus <- dplyr::case_when(
    rna_call == "doublet" & atac_call == "doublet" ~ "doublet_supported",
    rna_call == "singlet" & atac_call == "singlet" ~ "singlet_supported",
    TRUE                                           ~ "doublet_uncertain"
  )

  res <- data.frame(
    sample_id        = id,
    barcode          = colnames(rna),
    rna_doublet_score= as.numeric(sce_r$scDblFinder.score),
    rna_doublet_call = rna_call,
    atac_doublet_score = as.numeric(sce_a$scDblFinder.score),
    atac_doublet_call  = atac_call,
    doublet_consensus  = consensus,
    stringsAsFactors   = FALSE
  )
  saveRDS(res, f)
  message(sprintf("     n=%5d  RNA dbl=%4d (%.1f%%)  ATAC dbl=%4d (%.1f%%)  consensus dbl=%4d  uncertain=%4d",
                  nrow(res), sum(rna_call == "doublet"), 100*mean(rna_call == "doublet"),
                  sum(atac_call == "doublet"), 100*mean(atac_call == "doublet"),
                  sum(consensus == "doublet_supported"),
                  sum(consensus == "doublet_uncertain")))
  rm(sce_r, sce_a, rna, pk, d); gc(verbose = FALSE)
}

have <- file.exists(file.path(cache_dir, paste0(all_ids, ".rds")))
if (!all(have)) {
  message("\nNOTE: ", sum(!have), " sample(s) remaining: ",
          paste(all_ids[!have], collapse = ", "))
  quit(save = "no", status = 0)
}

dbl <- bind_rows(lapply(all_ids, function(i) readRDS(file.path(cache_dir, paste0(i, ".rds")))))
lvl <- paste0("TU", sort(as.integer(sub("^TU", "", all_ids))))
dbl$sample_id <- factor(dbl$sample_id, levels = lvl)

summ <- dbl |>
  group_by(sample_id) |>
  summarise(
    n_nuclei = n(),
    n_rna_doublet  = sum(rna_doublet_call  == "doublet"),
    n_atac_doublet = sum(atac_doublet_call == "doublet"),
    n_doublet_supported = sum(doublet_consensus == "doublet_supported"),
    n_doublet_uncertain = sum(doublet_consensus == "doublet_uncertain"),
    n_singlet_supported = sum(doublet_consensus == "singlet_supported"),
    pct_removed = round(100 * mean(doublet_consensus == "doublet_supported"), 2),
    pct_uncertain = round(100 * mean(doublet_consensus == "doublet_uncertain"), 2),
    # Agreement between the two independent methods, worth reporting honestly.
    modality_agreement = round(100 * mean(rna_doublet_call == atac_doublet_call), 1),
    .groups = "drop")

gz <- gzfile(path_qc("doublet_calls.csv.gz"), "wt")
write.csv(dbl, gz, row.names = FALSE); close(gz)
write.csv(summ, path_qc("doublet_summary_by_sample.csv"), row.names = FALSE)

pdf(path_qc("doublet_diagnostic.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
print(ggplot(dbl, aes(x = rna_doublet_score, y = atac_doublet_score,
                      colour = doublet_consensus)) +
  geom_point(size = 0.3, alpha = 0.4, stroke = 0) +
  facet_wrap(~ sample_id, ncol = 4) +
  scale_colour_manual(values = c(doublet_supported = "#B2182B",
                                 doublet_uncertain = "#E69F00",
                                 singlet_supported = "grey70")) +
  labs(x = "RNA doublet score", y = "ATAC doublet score", colour = NULL,
       title = "Doublet evidence from two independent modalities, per patient",
       subtitle = "Only doublet_supported (both modalities agree) is removed") +
  theme_publication() + theme(legend.position = "bottom"))

long <- summ |>
  select(sample_id, n_doublet_supported, n_doublet_uncertain, n_singlet_supported) |>
  tidyr::pivot_longer(-sample_id, names_to = "category", values_to = "n") |>
  mutate(category = sub("^n_", "", category))
print(ggplot(long, aes(x = sample_id, y = n, fill = category)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(doublet_supported = "#B2182B",
                               doublet_uncertain = "#E69F00",
                               singlet_supported = "grey75")) +
  labs(x = NULL, y = "nuclei", fill = NULL,
       title = "Doublet consensus categories by patient") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                     legend.position = "bottom"))
dev.off()

spec <- register_analysis(
  analysis_id = "QC_doublets", cohort = "all_patients",
  cell_population = "all_qc_passing_nuclei",
  method = "scDblFinder RNA + scDblFinder ATAC (aggregated features), per patient",
  model = "none (descriptive)", inference = "descriptive",
  notes = "Only doublet_supported removed; doublet_uncertain retained and flagged for sensitivity.")
write_result_table(as.data.frame(summ), "qc_doublet_summary", spec, dir = path_qc(),
                   software_packages = c("scDblFinder"))

message("\n--- Doublet summary ---")
print(as.data.frame(summ), row.names = FALSE)
message("\nTotal: ", sum(summ$n_doublet_supported), " removed, ",
        sum(summ$n_doublet_uncertain), " uncertain (retained, flagged), ",
        sum(summ$n_singlet_supported), " singlet-supported")
