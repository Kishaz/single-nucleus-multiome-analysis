# =============================================================================
# 22_compare_chromatin_accessibility.R
#
# Purpose:          Patient-level pseudobulk differential ACCESSIBILITY between
#                   Gleason 4+3 and 3+4, on the common peak set, per cell type.
#                   This is the primary modality for the manuscript.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tracks/common_peak_set.rds
#                   results/tables/compartment_inference_status.csv
# Outputs:          results/tables/da_pseudobulk_<celltype>.csv
#                   results/tables/da_summary.csv
#                   results/tables/da_direction_asymmetry.csv
#                   results/figures/da_pseudobulk.pdf
# Statistical unit: PATIENT (n=4 vs 3)
# Key parameters:   edgeR filterByExpr; glmQLFit(robust = TRUE); FDR 0.05
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# WHY ATAC IS THE PRIMARY MODALITY HERE
#   R/29 and R/32 established that the RNA contrast is confounded: mitochondrial
#   content (2.9x) and ambient contamination (2.0x) are perfectly separated by
#   Gleason group, per-nucleus depth is ~0.6x in the 4+3 arm, and ambient
#   correction did not resolve the resulting 94-98% direction asymmetry.
#
#   Every ATAC quality metric is balanced between the arms, by contrast:
#     fraction_in_peaks 0.99, TSS_enrichment 0.98, nucleosome_signal 1.03,
#     total_fragments 1.12; none perfectly separated; Wilcoxon p 0.40-0.86.
#   Same nuclei, same patients, independent measurement.
#
# THE SAME GUARD IS APPLIED HERE
#   Direction asymmetry is computed as a first-class output, not an afterthought.
#   If differential accessibility shows the same 90%+ one-way pattern the RNA did,
#   it is confounded too and must not be interpreted. That check is built in.
#
# FEATURE SPACE
#   The 239,917-peak common set from R/09, built without Gleason labels. No
#   per-run CellRanger peak definition enters this analysis.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# The primary comparison cohort is named once, in config, and read here.
PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(edgeR); library(ggplot2); library(ggrepel)
})

FDR_SIG  <- settings$statistics$fdr_significant
FDR_SUGG <- settings$statistics$fdr_suggestive_upper

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]

n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
assert_patient_level(n_g1, n_g2)
message("Discovery cohort: ", n_g1, " x 3+4 vs ", n_g2, " x 4+3 patients")

atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
message("Common peak set: ", nrow(atac), " peaks x ", ncol(atac), " nuclei")
meta <- disc@meta.data

# Pseudobulk and the model come from R/functions/pseudobulk.R (shared).
make_pb <- function(ct) {
  pseudobulk(atac, meta$cell_type_reviewed, meta$sample_id, ct, samples$sample_id)
}

run_edger <- function(pb) {
  f <- fit_edger(pb, grade_covariates(samples), id_col = "peak")
  if (is.null(f)) return(NULL)
  list(table = f$table,
       ng1 = f$n_group[["gleason_3plus4"]], ng2 = f$n_group[["gleason_4plus3"]],
       n_peaks_tested = f$n_features, bcv = f$bcv,
       lib_sizes = f$y$samples$lib.size, samples = colnames(f$y))
}

# Peak annotation: where in the genome do the differential peaks sit?
annotate_peaks <- function(peaks) {
  gr <- StringToGRanges(peaks, sep = c("-", "-"))
  # The ChromatinAssay annotation is EXON-level and has no type == "gene"
  # records, so filtering it that way yields an empty GRanges and every peak is
  # classified "distal". Gene ranges come from the EnsDb instead.
  tss <- GenomicRanges::promoters(gene_ranges_hg38(), upstream = 2000, downstream = 200)
  d <- GenomicRanges::distanceToNearest(gr, tss)
  cls <- rep("distal", length(gr))
  cls[S4Vectors::queryHits(d)[S4Vectors::mcols(d)$distance == 0]] <- "promoter"
  data.frame(peak = peaks, class = cls, stringsAsFactors = FALSE)
}

summ <- list(); all_res <- list(); asym <- list()

for (ct in inferential) {
  message("\n", ct, " ...")
  pb <- make_pb(ct); if (is.null(pb)) next
  fit <- run_edger(pb)
  if (is.null(fit)) { message("  insufficient replicates"); next }
  tt <- fit$table |>
    mutate(evidence = case_when(FDR < FDR_SIG ~ "significant",
                                FDR < FDR_SUGG ~ "suggestive", TRUE ~ "ns"),
           direction = ifelse(logFC > 0, "more open in 4+3", "more open in 3+4"))
  ann <- annotate_peaks(tt$peak)
  tt <- left_join(tt, ann, by = "peak")
  all_res[[ct]] <- tt

  sig <- tt[tt$FDR < FDR_SIG, ]
  ng <- nrow(tt)
  # The guard learned from the RNA analysis.
  pct_open_3plus4 <- if (nrow(sig)) round(100 * mean(sig$logFC < 0), 1) else NA_real_
  asym[[ct]] <- data.frame(
    cell_type = ct, n_sig_peaks = nrow(sig),
    n_open_4plus3 = sum(sig$logFC > 0), n_open_3plus4 = sum(sig$logFC < 0),
    pct_open_3plus4 = pct_open_3plus4,
    pct_all_peaks_negative_logFC = round(100 * mean(tt$logFC < 0), 1),
    median_logFC_all_peaks = round(median(tt$logFC), 4),
    stringsAsFactors = FALSE)

  spec <- register_analysis(
    analysis_id = paste0("DA_", ct), cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = fit$ng1, n_group2 = fit$ng2, cell_population = ct,
    method = "edgeR quasi-likelihood F-test on patient-level pseudobulk ATAC counts",
    model = "~ gleason_group", covariates = NULL, inference = "inferential",
    notes = paste0("Common peak set from R/09, built without Gleason ",
                   "labels. ATAC quality metrics are balanced between arms, ",
                   "unlike RNA (see R/29)."))
  write_result_table(tt, paste0("da_pseudobulk_", ct), spec,
                     inputs = path_results("tracks", "common_peak_set.rds"),
                     software_packages = c("edgeR", "Signac"))

  summ[[ct]] <- data.frame(
    cell_type = ct, n_patients_3plus4 = fit$ng1, n_patients_4plus3 = fit$ng2,
    n_peaks_tested = fit$n_peaks_tested, bcv = round(fit$bcv, 3),
    n_fdr05 = nrow(sig), n_fdr10 = sum(tt$FDR < FDR_SUGG),
    min_fdr = signif(min(tt$FDR), 3),
    n_open_4plus3 = sum(sig$logFC > 0), n_open_3plus4 = sum(sig$logFC < 0),
    pct_sig_promoter = if (nrow(sig)) round(100 * mean(sig$class == "promoter"), 1) else NA,
    pct_all_promoter = round(100 * mean(tt$class == "promoter"), 1),
    n_nominal_p01 = sum(tt$PValue < 0.01), expected_p01 = round(0.01 * ng),
    enrichment_p01 = round(sum(tt$PValue < 0.01) / (0.01 * ng), 2),
    stringsAsFactors = FALSE)
  message(sprintf("  %2d vs %2d patients | %6d peaks | BCV %.3f | FDR<0.05: %d | p01 enrich %.2f",
                  fit$ng1, fit$ng2, fit$n_peaks_tested, fit$bcv, nrow(sig),
                  summ[[ct]]$enrichment_p01))
}

summary_tbl <- bind_rows(summ); asym_tbl <- bind_rows(asym)

spec_s <- register_analysis(
  analysis_id = "DA_summary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "edgeR quasi-likelihood on patient-level pseudobulk ATAC",
  model = "~ gleason_group", inference = "inferential",
  notes = "pct_sig_promoter vs pct_all_promoter shows whether differential peaks are promoter-biased.")
write_result_table(summary_tbl, "da_summary", spec_s, software_packages = "edgeR")

# The promoter baseline. In sparse compartments filterByExpr keeps a feature
# space that is far more promoter-rich than the peak set it was drawn from, so
# any promoter concentration among differential peaks reflects what was
# TESTABLE, not mechanism. The comparison only means something if the whole
# peak set is measured the same way, so it is computed here rather than being
# quoted from a previous run.
all_peaks <- GRangesToString(readRDS(path_results("tracks", "common_peak_set.rds")),
                             sep = c("-", "-"))
prom_base <- rbind(
  data.frame(set = "full_common_peak_set", n_peaks = length(all_peaks),
             pct_promoter = round(100 * mean(annotate_peaks(all_peaks)$class == "promoter"), 1),
             stringsAsFactors = FALSE),
  data.frame(set = summary_tbl$cell_type, n_peaks = summary_tbl$n_peaks_tested,
             pct_promoter = summary_tbl$pct_all_promoter, stringsAsFactors = FALSE))

spec_p <- register_analysis(
  analysis_id = "DA_promoter_baseline", cohort = PRIMARY_COHORT,
  comparison = "tested feature space vs the full peak set",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "Promoter overlap (TSS -2000/+200) of the full peak set and of each tested set",
  model = "none", inference = "descriptive",
  notes = "Shows that promoter concentration among differential peaks reflects testability.")
write_result_table(prom_base, "da_promoter_baseline", spec_p,
                   inputs = path_results("tracks", "common_peak_set.rds"),
                   software_packages = "Signac")

spec_a <- register_analysis(
  analysis_id = "DA_direction_asymmetry", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "Direction balance of significant peaks", model = "none",
  inference = "descriptive",
  notes = paste0("Confound guard. The RNA analysis showed 94-98% one-way ",
                 "asymmetry, which indicated a global technical shift. A ",
                 "comparable pattern here would mean the same."))
write_result_table(asym_tbl, "da_direction_asymmetry", spec_a)

pdf(path_figures("da_pseudobulk.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
for (ct in names(all_res)) {
  tt <- all_res[[ct]]
  s <- summary_tbl[summary_tbl$cell_type == ct, ]
  lab <- tt |> filter(FDR < FDR_SUGG) |> arrange(FDR) |> head(15)
  print(ggplot(tt, aes(x = logFC, y = -log10(PValue), colour = evidence)) +
    geom_point(size = 0.35, alpha = 0.4, stroke = 0) +
    scale_colour_manual(values = c(significant = "#B2182B", suggestive = "#E69F00",
                                   ns = "grey80")) +
    { if (nrow(lab)) geom_text_repel(data = lab, aes(label = peak), size = 1.5,
                                     max.overlaps = 20, colour = "grey20") } +
    labs(x = "log2 fold change in accessibility (4+3 vs 3+4)", y = "-log10 p", colour = NULL,
         title = paste0(ct, ": differential accessibility"),
         subtitle = paste0(s$n_patients_3plus4, " x 3+4 vs ", s$n_patients_4plus3,
                           " x 4+3; BCV ", s$bcv, "; ", s$n_fdr05,
                           " peaks at FDR<0.05; common peak set")) +
    theme_publication())
}
print(ggplot(asym_tbl |> filter(!is.na(pct_open_3plus4)),
             aes(x = reorder(cell_type, pct_open_3plus4), y = pct_open_3plus4)) +
  geom_col(fill = "grey65", width = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
  coord_flip() +
  geom_text(aes(label = paste0(n_open_3plus4, "/", n_sig_peaks)), hjust = -0.1, size = 2.2) +
  scale_y_continuous(limits = c(0, 115), expand = c(0, 0)) +
  labs(x = NULL, y = "% of significant peaks more open in 3+4",
       title = "Direction balance of differential peaks (confound guard)",
       subtitle = "The RNA analysis sat at 94-98%, which indicated a technical shift") +
  theme_publication())
dev.off()

message("\n--- DA summary ---")
print(as.data.frame(summary_tbl), row.names = FALSE)
message("\n--- Direction asymmetry (guard) ---")
print(as.data.frame(asym_tbl), row.names = FALSE)
