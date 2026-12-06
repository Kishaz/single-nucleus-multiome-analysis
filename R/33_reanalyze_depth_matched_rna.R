# =============================================================================
# 33_reanalyze_depth_matched_rna.R
#
# Purpose:          Test whether per-nucleus sequencing depth drives the one-way
#                   lean of the expression gene-set results.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/compartment_inference_status.csv
#                   results/investigations/decontamination_comparison.csv  (raw baseline)
# Outputs:          results/investigations/depth_matched_comparison.csv
#                   results/investigations/fgsea_depthmatched_<celltype>.csv
#                   results/investigations/depth_matched_rna.pdf
# Statistical unit: PATIENT (5 vs 5, the ten-man comparison)
# Key parameters:   downsampling target = per-compartment 10th percentile of
#                   per-nucleus UMI, applied identically to every patient
# Author:           Samuel Mwamburi
#
# THE TEST
#   Every nucleus is downsampled to a common UMI total within each compartment,
#   so depth is equalised across patients by construction, and the analysis is
#   repeated. If the lean collapses toward 50%, depth was driving it; if it
#   survives, depth is not the explanation. Downsampling discards real signal,
#   so this is a diagnostic, not a replacement for the primary analysis.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# Results go to results/investigations/ (see path_investigations()).
dir.create(path_investigations(), recursive = TRUE, showWarnings = FALSE)
.write_result_table_core <- write_result_table
write_result_table <- function(..., dir = path_investigations()) {
  .write_result_table_core(..., dir = dir)
}

source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

# The comparison the paper makes: the ten men, five of each grade.
DIAGNOSTIC_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(edgeR)
  library(fgsea); library(msigdbr); library(ggplot2)
})

FDR_SIG <- settings$statistics$fdr_significant

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$sample_id %in% cohort_ids(DIAGNOSTIC_COHORT)]
samples <- read_samples(DIAGNOSTIC_COHORT)
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
# Baseline comes from R/32, which computes it on this same cohort. The
# primary-cohort file written by R/29 describes a different comparison.
raw_asym <- read.csv(path_investigations("decontamination_comparison.csv"),
                     stringsAsFactors = FALSE)
raw_asym <- raw_asym[, c("cell_type", "n_sig_sets_raw", "pct_up_3plus4_raw")]
n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")

counts <- GetAssayData(disc, assay = "RNA", layer = "counts")
meta <- disc@meta.data; meta$cell <- rownames(meta)

collections <- load_gene_set_collections()   # shared with R/29

cmp <- list()

for (ct in inferential) {
  message("\n", ct, " ...")
  idx <- which(meta$cell_type_reviewed == ct)
  sub <- counts[, idx, drop = FALSE]
  tot <- Matrix::colSums(sub)

  # Target depth: the 10th percentile of per-nucleus UMI across the whole
  # compartment. Nuclei below it are dropped rather than up-sampled.
  target <- max(200, floor(quantile(tot, 0.10)))
  keep <- tot >= target
  sub <- sub[, keep, drop = FALSE]
  smeta <- meta[idx[keep], ]
  message("  target ", target, " UMI/nucleus | retained ", ncol(sub), " of ", length(idx))

  set.seed(PROJECT_SEED)
  ds <- Seurat::SampleUMI(sub, max.umi = target, upsample = FALSE, verbose = FALSE)
  dimnames(ds) <- dimnames(sub)

  chk <- smeta |> mutate(umi = Matrix::colSums(ds)) |>
    group_by(gleason_group) |> summarise(median_umi = median(umi), .groups = "drop")
  message("  post-downsampling median UMI: ",
          paste(chk$gleason_group, round(chk$median_umi), collapse = " | "))

  pb <- pseudobulk(ds, smeta$cell_type_reviewed, smeta$sample_id, ct, samples$sample_id)
  f <- fit_edger(pb, grade_covariates(samples), id_col = "gene")
  if (is.null(f)) next
  tt <- f$table
  stat <- rank_statistic(tt, settings$statistics$pathway_ranking_statistic,
                         exclude_pattern = settings$qc$mitochondrial_pattern, id_col = "gene")
  res <- run_gsea(stat, collections, settings$statistics$pathway_min_set_size,
                  settings$statistics$pathway_max_set_size, FDR_SIG, PROJECT_SEED,
                  collapse = FALSE)
  res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  sig <- res[res$padj < FDR_SIG, ]

  spec <- register_analysis(
    analysis_id = paste0("GSEA_depthmatched_", ct), cohort = DIAGNOSTIC_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = n_g1, n_group2 = n_g2, cell_population = ct,
    method = paste0("fgsea on depth-matched pseudobulk (", target, " UMI/nucleus)"),
    model = "~ gleason_group", inference = "descriptive",
    notes = "Diagnostic. Downsampling discards real signal and is not the primary analysis.")
  write_result_table(as.data.frame(res), paste0("fgsea_depthmatched_", ct), spec,
                     software_packages = c("edgeR", "fgsea", "Seurat"))

  raw_row <- raw_asym[raw_asym$cell_type == ct, , drop = FALSE]
  # Explicit column names: `raw_row$n_sig_sets` previously resolved to
  # n_sig_sets_raw only through R's partial matching of data-frame names, and a
  # compartment absent from the baseline would have broken the row below.
  if (nrow(raw_row) != 1L) {
    message("  no baseline for ", ct, " in this cohort; skipped")
    next
  }
  cmp[[ct]] <- data.frame(
    cell_type = ct, target_umi = target,
    n_nuclei_retained = ncol(ds), n_nuclei_original = length(idx),
    median_umi_3plus4_post = round(chk$median_umi[chk$gleason_group == "gleason_3plus4"]),
    median_umi_4plus3_post = round(chk$median_umi[chk$gleason_group == "gleason_4plus3"]),
    n_genes_fdr05 = sum(tt$FDR < FDR_SIG),
    n_sig_sets_raw = raw_row[["n_sig_sets_raw"]], n_sig_sets_depthmatched = nrow(sig),
    pct_up_3plus4_raw = raw_row[["pct_up_3plus4_raw"]],
    pct_up_3plus4_depthmatched = ifelse(nrow(sig) > 0,
                                        round(100 * mean(sig$NES < 0), 1), NA_real_),
    stringsAsFactors = FALSE)
  message(sprintf("  sets FDR<0.05: %d | asymmetry %.1f%% -> %.1f%%",
                  nrow(sig), raw_row$pct_up_3plus4, cmp[[ct]]$pct_up_3plus4_depthmatched))
}

comparison <- bind_rows(cmp) |>
  mutate(dist_from_50_raw = abs(pct_up_3plus4_raw - 50),
         dist_from_50_depthmatched = abs(pct_up_3plus4_depthmatched - 50),
         asymmetry_reduced = dist_from_50_depthmatched < dist_from_50_raw)

resolved <- mean(comparison$dist_from_50_depthmatched, na.rm = TRUE) < 25
verdict <- if (resolved) "DEPTH_WAS_THE_DRIVER" else "ASYMMETRY_SURVIVES_DEPTH_MATCHING"
comparison$verdict <- verdict

message("\n--- Raw vs depth-matched ---")
print(as.data.frame(comparison[, c("cell_type","target_umi","n_sig_sets_raw",
                                   "n_sig_sets_depthmatched","pct_up_3plus4_raw",
                                   "pct_up_3plus4_depthmatched","asymmetry_reduced")]),
      row.names = FALSE)
message("\nMean distance from 50%: raw ", round(mean(comparison$dist_from_50_raw, na.rm = TRUE), 1),
        " -> depth-matched ", round(mean(comparison$dist_from_50_depthmatched, na.rm = TRUE), 1))
message("\n=== VERDICT: ", verdict, " ===")

spec_c <- register_analysis(
  analysis_id = "GSEA_depth_matched_comparison", cohort = DIAGNOSTIC_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "Direction asymmetry before and after per-nucleus depth matching",
  model = "~ gleason_group", inference = "descriptive",
  notes = paste0("Final technical check on the RNA modality. Verdict: ", verdict))
write_result_table(as.data.frame(comparison), "depth_matched_comparison", spec_c,
                   software_packages = c("Seurat", "edgeR", "fgsea"))

pdf(path_investigations("depth_matched_rna.pdf"), width = 7.6, height = 6, useDingbats = FALSE)
pl <- comparison |>
  select(cell_type, raw = pct_up_3plus4_raw, depth_matched = pct_up_3plus4_depthmatched) |>
  tidyr::pivot_longer(-cell_type, names_to = "analysis", values_to = "pct")
print(ggplot(pl, aes(x = pct, y = reorder(cell_type, pct), colour = analysis)) +
  geom_vline(xintercept = 50, linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
  geom_line(aes(group = cell_type), colour = "grey70", linewidth = 0.3) +
  geom_point(size = 2) +
  scale_colour_manual(values = c(raw = "grey55", depth_matched = "#2166AC")) +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "% of significant gene sets enriched in 3+4", y = NULL, colour = NULL,
       title = "Direction asymmetry before and after depth matching",
       subtitle = "If depth is the driver, the blue points move toward the dashed line") +
  theme_publication())
dev.off()
