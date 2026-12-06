# =============================================================================
# 04_calculate_rna_quality.R
#
# Purpose:          Recompute RNA quality metrics for every nucleus from the
#                   filtered CellRanger matrices, per sample and independently.
#                   Metrics only - NO threshold is chosen here, and nothing in
#                   this script may reference Gleason status.
# Inputs:           data/primary/multiome_arc/.../filtered_feature_bc_matrix.h5
#                   metadata/samples.csv
# Outputs:          results/qc/rna_per_nucleus.csv.gz   (one row per nucleus)
#                   results/qc/rna_summary_by_sample.csv
#                   results/qc/<ID>_rna_qc.pdf          (one report per patient)
#                   results/qc/rna_qc_all_samples.pdf
# Statistical unit: nucleus for metrics; sample for the summary table
# Key parameters:   mitochondrial / ribosomal gene patterns (analysis_settings.yml)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# BLINDING: this script never reads gleason_group. Thresholds are set in
# R/06_apply_quality_filters.R, also blind. See plan section 7.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(Seurat); library(hdf5r)
})

MT_PATTERN <- settings$qc$mitochondrial_pattern
RB_PATTERN <- settings$qc$ribosomal_pattern

samples <- read_samples()
# Deliberately drop clinical columns so a Gleason label cannot leak into a plot.
ids <- samples$sample_id

message("Computing RNA QC for ", length(ids), " samples")
message("Blinded: gleason_group is not read by this script.\n")

per_nucleus <- list(); per_sample <- list()

for (id in ids) {
  h5 <- path_sample_h5(id)
  x  <- Read10X_h5(h5)                       # list: Gene Expression + Peaks
  stopifnot(is.list(x), "Gene Expression" %in% names(x))
  rna <- x[["Gene Expression"]]

  # Collapse duplicated gene symbols (the ARC reference contains a few).
  if (anyDuplicated(rownames(rna))) {
    rna <- rna[!duplicated(rownames(rna)), , drop = FALSE]
  }

  mt <- grep(MT_PATTERN, rownames(rna), value = TRUE)
  rb <- grep(RB_PATTERN, rownames(rna), value = TRUE)

  nCount  <- Matrix::colSums(rna)
  nFeature<- Matrix::colSums(rna > 0)
  pct_mt  <- if (length(mt)) 100 * Matrix::colSums(rna[mt, , drop = FALSE]) / pmax(nCount, 1) else 0
  pct_rb  <- if (length(rb)) 100 * Matrix::colSums(rna[rb, , drop = FALSE]) / pmax(nCount, 1) else 0

  d <- data.frame(
    sample_id            = id,
    barcode              = colnames(rna),
    nCount_RNA           = as.numeric(nCount),
    nFeature_RNA         = as.integer(nFeature),
    percent_mitochondrial= as.numeric(pct_mt),
    percent_ribosomal    = as.numeric(pct_rb),
    stringsAsFactors     = FALSE
  )
  # Complexity: low values flag nuclei whose reads pile onto few genes.
  d$log10_genes_per_umi <- log10(d$nFeature_RNA) / log10(pmax(d$nCount_RNA, 2))
  per_nucleus[[id]] <- d

  q <- function(v, p) as.numeric(quantile(v, p, na.rm = TRUE))
  per_sample[[id]] <- data.frame(
    sample_id = id,
    n_nuclei  = nrow(d),
    n_mt_genes = length(mt), n_rb_genes = length(rb),
    median_nCount_RNA   = median(d$nCount_RNA),
    q05_nCount_RNA      = q(d$nCount_RNA, .05),
    q95_nCount_RNA      = q(d$nCount_RNA, .95),
    median_nFeature_RNA = median(d$nFeature_RNA),
    q05_nFeature_RNA    = q(d$nFeature_RNA, .05),
    median_percent_mt   = median(d$percent_mitochondrial),
    q95_percent_mt      = q(d$percent_mitochondrial, .95),
    pct_nuclei_mt_gt10  = 100 * mean(d$percent_mitochondrial > 10),
    pct_nuclei_mt_gt25  = 100 * mean(d$percent_mitochondrial > 25),
    median_percent_rb   = median(d$percent_ribosomal),
    median_complexity   = median(d$log10_genes_per_umi),
    pct_nuclei_lt500_umi= 100 * mean(d$nCount_RNA < 500),
    stringsAsFactors    = FALSE
  )
  message(sprintf("  %-5s n=%5d  medUMI=%6.0f  medGenes=%5.0f  medMT%%=%5.2f  medCplx=%.3f",
                  id, nrow(d), median(d$nCount_RNA), median(d$nFeature_RNA),
                  median(d$percent_mitochondrial), median(d$log10_genes_per_umi)))
}

pn <- bind_rows(per_nucleus)
ps <- bind_rows(per_sample)

# Sample order is fixed numerically so every QC figure is comparable.
lvl <- paste0("TU", sort(as.integer(sub("^TU", "", ids))))
pn$sample_id <- factor(pn$sample_id, levels = lvl)
ps$sample_id <- factor(ps$sample_id, levels = lvl)

gz <- gzfile(path_qc("rna_per_nucleus.csv.gz"), "wt")
write.csv(pn, gz, row.names = FALSE); close(gz)
write.csv(ps, path_qc("rna_summary_by_sample.csv"), row.names = FALSE)

# ---- Per-patient QC reports (plan section 6: no pooled-only QC figure) -----
for (id in lvl) {
  d <- pn[pn$sample_id == id, ]
  pdf(path_qc(paste0(id, "_rna_qc.pdf")), width = 7, height = 5, useDingbats = FALSE)
  op <- par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), cex = 0.7)
  hist(log10(d$nCount_RNA), breaks = 60, col = "grey80", border = "white",
       main = paste0(id, ": UMI/nucleus"), xlab = "log10 nCount_RNA")
  hist(log10(d$nFeature_RNA), breaks = 60, col = "grey80", border = "white",
       main = "Genes/nucleus", xlab = "log10 nFeature_RNA")
  hist(d$percent_mitochondrial, breaks = 60, col = "grey80", border = "white",
       main = "Mitochondrial %", xlab = "percent_mitochondrial")
  hist(d$log10_genes_per_umi, breaks = 60, col = "grey80", border = "white",
       main = "Complexity", xlab = "log10 genes per UMI")
  plot(d$nCount_RNA, d$nFeature_RNA, log = "xy", pch = 16, cex = 0.25,
       col = adjustcolor("grey20", 0.3), main = "UMI vs genes",
       xlab = "nCount_RNA", ylab = "nFeature_RNA")
  plot(d$nCount_RNA, d$percent_mitochondrial, log = "x", pch = 16, cex = 0.25,
       col = adjustcolor("grey20", 0.3), main = "UMI vs MT%",
       xlab = "nCount_RNA", ylab = "percent_mitochondrial")
  par(op); dev.off()
}
message("\nWrote ", length(lvl), " per-patient RNA QC reports to results/qc/")

# ---- Cross-sample comparison ----------------------------------------------
pdf(path_qc("rna_qc_all_samples.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
print(qc_violin(pn, "nCount_RNA", log10 = TRUE, ylab = "nCount_RNA (log10)",
                title = "RNA UMI per nucleus, by patient (n printed below each violin)"))
print(qc_violin(pn, "nFeature_RNA", log10 = TRUE, ylab = "nFeature_RNA (log10)",
                title = "Genes detected per nucleus, by patient"))
print(qc_violin(pn, "percent_mitochondrial", ylab = "mitochondrial %",
                title = "Mitochondrial fraction per nucleus, by patient"))
print(qc_violin(pn, "log10_genes_per_umi", ylab = "log10 genes per UMI",
                title = "Transcriptional complexity per nucleus, by patient"))
print(qc_scatter(pn, "nCount_RNA", "nFeature_RNA",
                 title = "UMI vs genes, per patient"))
dev.off()

spec <- register_analysis(
  analysis_id = "QC_rna_per_sample", cohort = "all_patients",
  cell_population = "all_nuclei_prefilter",
  method = "Recomputed from CellRanger-ARC filtered matrices",
  model = "none (descriptive)", inference = "descriptive",
  notes = "Blind to Gleason status. No thresholds applied.")
write_result_table(as.data.frame(ps), "qc_rna_summary_by_sample", spec,
                   dir = path_qc(), inputs = vapply(ids, path_sample_h5, character(1)),
                   software_packages = c("Seurat", "Matrix", "hdf5r"))

message("\n--- RNA QC summary ---")
print(as.data.frame(ps[, c("sample_id","n_nuclei","median_nCount_RNA",
                           "median_nFeature_RNA","median_percent_mt",
                           "pct_nuclei_mt_gt10","median_complexity")]),
      row.names = FALSE, digits = 4)
