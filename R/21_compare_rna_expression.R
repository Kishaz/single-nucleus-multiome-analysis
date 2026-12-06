# =============================================================================
# 21_compare_rna_expression.R
#
# Purpose:          Patient-level pseudobulk differential expression between
#                   Gleason 4+3 and 3+4, per cell type, using edgeR
#                   quasi-likelihood.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/compartment_inference_status.csv
# Outputs:          results/tables/de_pseudobulk_<celltype>.csv
#                   results/tables/de_summary.csv
#                   results/tables/pseudobulk_counts_<celltype>.csv.gz
#                   results/figures/de_pseudobulk.pdf
# Statistical unit: PATIENT (n=4 vs 3)
# Key parameters:   edgeR filterByExpr; glmQLFit(robust = TRUE); FDR 0.05
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# WHY PSEUDOBULK
#   Treating cells from one patient as independent observations inflates the
#   apparent sample size by three orders of magnitude and produces false
#   discoveries. Raw counts are summed within patient x cell type, so the matrix
#   tested is genes x 7 patients, not genes x 20,000 cells.
#
# RAW COUNTS ONLY
#   Aggregation uses the RNA counts layer. Normalized, scaled, integrated and
#   Harmony-adjusted values are never used here.
#
# MODEL
#   Primary: ~ gleason_group, with no covariates. With seven patients, adding
#   age and stage would exhaust the residual degrees of freedom. Age- and
#   stage-adjusted models are run separately in the sensitivity script, and
#   stage is partly collinear with grade in this cohort (all three 4+3 patients
#   are T3; two of four 3+4 are T2), which is reported as a limitation.
#
# SCOPE
#   Formal tests run only for compartments R/13 declared inferential. Others get
#   pseudobulk matrices written for inspection but no p-values.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# The primary comparison cohort is named once, in config, and read here.
PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(edgeR)
  library(ggplot2); library(ggrepel)
})

FDR_SIG  <- settings$statistics$fdr_significant
FDR_SUGG <- settings$statistics$fdr_suggestive_upper

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]

n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
assert_patient_level(n_g1, n_g2)
message("Discovery cohort: ", n_g1, " x 3+4 vs ", n_g2, " x 4+3 patients")
message("Testing compartments: ", paste(inferential, collapse = ", "), "\n")

counts_all <- GetAssayData(disc, assay = "RNA", layer = "counts")
meta <- disc@meta.data

# Pseudobulk and the model come from R/functions/pseudobulk.R, shared with every
# other comparison so that adjusted and permuted fits are the same model.
make_pseudobulk <- function(ct) {
  pseudobulk(counts_all, meta$cell_type_reviewed, meta$sample_id, ct, samples$sample_id)
}

run_edger <- function(pb, ct) {
  f <- fit_edger(pb, grade_covariates(samples), id_col = "gene")
  if (is.null(f)) return(NULL)
  list(table = f$table, y = f$y,
       ng1 = f$n_group[["gleason_3plus4"]], ng2 = f$n_group[["gleason_4plus3"]],
       n_genes_tested = f$n_features, bcv = f$bcv)
}

run_deseq2 <- function(pb) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) return(NULL)
  cnt <- pb$counts[, pb$n_cells > 0, drop = FALSE]
  sinfo <- samples[match(colnames(cnt), samples$sample_id), ]
  cd <- data.frame(gleason_group = factor(sinfo$gleason_group,
                                          levels = c("gleason_3plus4", "gleason_4plus3")),
                   row.names = colnames(cnt))
  cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
  dds <- DESeq2::DESeqDataSetFromMatrix(round(cnt), cd, ~ gleason_group)
  dds <- DESeq2::DESeq(dds, quiet = TRUE, fitType = "local")
  r <- as.data.frame(DESeq2::results(dds, name = "gleason_group_gleason_4plus3_vs_gleason_3plus4"))
  r$gene <- rownames(r)
  r
}

summ <- list(); all_res <- list()

for (ct in status$cell_type_reviewed) {
  pb <- make_pseudobulk(ct)
  if (is.null(pb)) next
  gz <- gzfile(path_tables(paste0("pseudobulk_counts_", ct, ".csv.gz")), "wt")
  write.csv(cbind(gene = rownames(pb$counts), as.data.frame(pb$counts)), gz, row.names = FALSE)
  close(gz)

  if (!ct %in% inferential) {
    message(sprintf("  %-24s descriptive only - pseudobulk written, no test", ct))
    summ[[ct]] <- data.frame(cell_type = ct, tested = FALSE,
                             n_patients_3plus4 = NA_integer_, n_patients_4plus3 = NA_integer_,
                             n_genes_tested = NA_integer_, bcv = NA_real_,
                             n_fdr05 = NA_integer_, n_fdr10 = NA_integer_,
                             min_fdr = NA_real_,
                             n_up_4plus3 = NA_integer_, n_down_4plus3 = NA_integer_,
                             n_nominal_p01 = NA_integer_, expected_p01 = NA_real_,
                             enrichment_p01 = NA_real_, n_nominal_p05 = NA_integer_,
                             expected_p05 = NA_real_, enrichment_p05 = NA_real_,
                             min_log2fc_nominal = NA_real_, deseq2_spearman = NA_real_,
                             stringsAsFactors = FALSE)
    next
  }

  fit <- run_edger(pb, ct)
  if (is.null(fit)) { message(sprintf("  %-24s skipped (insufficient replicates)", ct)); next }
  tt <- fit$table

  ds <- try(run_deseq2(pb), silent = TRUE)
  if (!inherits(ds, "try-error") && !is.null(ds)) {
    tt <- tt |>
      left_join(ds[, c("gene", "log2FoldChange", "padj")], by = "gene") |>
      rename(deseq2_log2FC = log2FoldChange, deseq2_padj = padj)
    conc <- suppressWarnings(cor(tt$logFC, tt$deseq2_log2FC, use = "complete.obs",
                                 method = "spearman"))
  } else conc <- NA_real_

  tt <- tt |>
    mutate(evidence = case_when(FDR < FDR_SIG  ~ "significant",
                                FDR < FDR_SUGG ~ "suggestive",
                                TRUE           ~ "ns"),
           direction = ifelse(logFC > 0, "up in 4+3", "up in 3+4"))
  all_res[[ct]] <- tt

  spec <- register_analysis(
    analysis_id = paste0("DE_", ct), cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = fit$ng1, n_group2 = fit$ng2, cell_population = ct,
    method = "edgeR quasi-likelihood F-test on patient-level pseudobulk (raw counts)",
    model = "~ gleason_group", covariates = NULL, inference = "inferential",
    notes = paste0("DESeq2 run as sensitivity; Spearman correlation of log2FC = ",
                   round(conc, 3), ". FDR<0.05 significant; 0.05-0.10 labeled suggestive."))
  write_result_table(tt, paste0("de_pseudobulk_", ct), spec,
                     software_packages = c("edgeR", "DESeq2"))

  # Whether ANY signal is present is judged from the p-value distribution, not
  # from the count of surviving genes. With 4 vs 3 patients a compartment can
  # carry a real, coordinated shift and still yield no gene at FDR<0.05; an
  # excess of small p-values over the uniform expectation is the evidence that
  # such a shift exists and should be pursued with ranked pathway analysis.
  ng <- nrow(tt)
  summ[[ct]] <- data.frame(
    cell_type = ct, tested = TRUE,
    n_patients_3plus4 = fit$ng1, n_patients_4plus3 = fit$ng2,
    n_genes_tested = fit$n_genes_tested, bcv = round(fit$bcv, 3),
    n_fdr05 = sum(tt$FDR < FDR_SIG), n_fdr10 = sum(tt$FDR < FDR_SUGG),
    min_fdr = signif(min(tt$FDR), 3),
    n_up_4plus3 = sum(tt$FDR < FDR_SIG & tt$logFC > 0),
    n_down_4plus3 = sum(tt$FDR < FDR_SIG & tt$logFC < 0),
    n_nominal_p01 = sum(tt$PValue < 0.01),
    expected_p01  = round(0.01 * ng),
    enrichment_p01 = round(sum(tt$PValue < 0.01) / (0.01 * ng), 2),
    n_nominal_p05 = sum(tt$PValue < 0.05),
    expected_p05  = round(0.05 * ng),
    enrichment_p05 = round(sum(tt$PValue < 0.05) / (0.05 * ng), 2),
    # Smallest |log2FC| a gene of typical abundance would need to reach nominal
    # p<0.05 at this between-patient variability. Indicative only: edgeR's
    # empirical Bayes shrinkage makes the real threshold somewhat lower.
    min_log2fc_nominal = round(qt(0.975, fit$ng1 + fit$ng2 - 2) *
                               fit$bcv * sqrt(1/fit$ng1 + 1/fit$ng2) / log(2), 2),
    deseq2_spearman = round(conc, 3),
    stringsAsFactors = FALSE)
  message(sprintf("  %-24s %2d vs %2d patients | %5d genes | BCV %.3f | FDR<0.05: %d | FDR<0.10: %d",
                  ct, fit$ng1, fit$ng2, fit$n_genes_tested, fit$bcv,
                  sum(tt$FDR < FDR_SIG), sum(tt$FDR < FDR_SUGG)))
}

summary_tbl <- bind_rows(summ)
spec_s <- register_analysis(
  analysis_id = "DE_summary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "edgeR quasi-likelihood on patient-level pseudobulk",
  model = "~ gleason_group", inference = "inferential",
  notes = paste0("BCV is the between-patient biological coefficient of variation. ",
                 "enrichment_p01/p05 compare observed small p-values with the ",
                 "uniform expectation and indicate whether coordinated signal is ",
                 "present even when no single gene survives FDR correction."))
write_result_table(summary_tbl, "de_summary", spec_s, software_packages = "edgeR")

# ---- Figures ---------------------------------------------------------------
pdf(path_figures("de_pseudobulk.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
for (ct in names(all_res)) {
  tt <- all_res[[ct]]
  lab <- tt |> filter(FDR < FDR_SUGG) |> arrange(FDR) |> head(20)
  print(ggplot(tt, aes(x = logFC, y = -log10(PValue), colour = evidence)) +
    geom_point(size = 0.4, alpha = 0.5, stroke = 0) +
    scale_colour_manual(values = c(significant = "#B2182B", suggestive = "#E69F00",
                                   ns = "grey80")) +
    { if (nrow(lab)) geom_text_repel(data = lab, aes(label = gene), size = 1.8,
                                     max.overlaps = 30, colour = "grey20") } +
    labs(x = "log2 fold change (4+3 vs 3+4)", y = "-log10 p", colour = NULL,
         title = paste0(ct, ": patient-level pseudobulk"),
         subtitle = paste0(summary_tbl$n_patients_3plus4[summary_tbl$cell_type == ct],
                           " x 3+4 vs ",
                           summary_tbl$n_patients_4plus3[summary_tbl$cell_type == ct],
                           " x 4+3 patients; BCV ",
                           summary_tbl$bcv[summary_tbl$cell_type == ct],
                           "; ", sum(tt$FDR < FDR_SIG), " genes at FDR<0.05")) +
    theme_publication())
}
pv <- bind_rows(lapply(names(all_res), function(ct)
  data.frame(cell_type = ct, PValue = all_res[[ct]]$PValue)))
print(ggplot(pv, aes(x = PValue)) +
  geom_histogram(breaks = seq(0, 1, 0.02), fill = "grey70") +
  geom_hline(data = pv |> count(cell_type) |> mutate(expected = n * 0.02),
             aes(yintercept = expected), colour = "#B2182B", linewidth = 0.3,
             linetype = "dashed") +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 3) +
  labs(x = "nominal p-value", y = "genes",
       title = "p-value distributions, patient-level pseudobulk",
       subtitle = "Dashed line is the uniform expectation; a left-hand excess indicates coordinated signal that individual genes cannot carry at n=4 vs 3") +
  theme_publication())

print(ggplot(summary_tbl |> filter(tested), aes(x = reorder(cell_type, n_fdr05),
                                                y = n_fdr05)) +
  geom_col(fill = "#2166AC", width = 0.7) + coord_flip() +
  geom_text(aes(label = paste0(n_fdr05, "  (BCV ", bcv, ")")), hjust = -0.1, size = 2.2) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(x = NULL, y = "genes at FDR < 0.05",
       title = "Differentially expressed genes per compartment",
       subtitle = "Patient-level pseudobulk, edgeR quasi-likelihood") +
  theme_publication())
dev.off()

message("\n--- DE summary ---")
print(as.data.frame(summary_tbl), row.names = FALSE)
