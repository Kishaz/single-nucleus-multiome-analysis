# =============================================================================
# 07_check_rna_contamination.R
#
# Purpose:          Assess ambient RNA contamination as a DIAGNOSTIC. Primary
#                   counts are NOT replaced unless contamination is substantial
#                   and that decision is recorded explicitly.
# Inputs:           data/primary/multiome_arc/...h5, results/qc/qc_filter_decisions.csv.gz
# Outputs:          results/qc/decontx_per_nucleus.csv.gz
#                   results/qc/decontx_summary_by_sample.csv
#                   results/qc/ambient_rna_diagnostic.pdf
#                   results/qc/_decontx_cache/<fingerprint>/<ID>.rds  (corrected counts kept
#                     for the sensitivity re-run, not used as primary)
# Statistical unit: nucleus for contamination; sample for the summary
# Key parameters:   contamination_concern_threshold (analysis_settings.yml)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# WHY DecontX AND NOT SoupX/CellBender
#   The raw droplet matrices are not on this machine (metadata/upstream_availability.md),
#   so empty-droplet based correction cannot be applied in its ideal form.
#   DecontX estimates contamination from the filtered matrix alone.
#
# THE DIAGNOSTIC QUESTION
#   Not "what is the contamination number" but "is prostate epithelial mRNA
#   (KLK3, KLK2, MSMB, ACPP, NKX3-1) appearing inside immune nuclei?" In a
#   cohort that is 30-97% luminal epithelial per patient, that is the specific
#   failure mode that would corrupt the sparse immune compartments.
#
# BLINDING: this script does not read gleason_group.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(Seurat); library(celda)
  library(SingleCellExperiment)
})

CONCERN <- settings$ambient_rna$contamination_concern_threshold
EPI <- settings$ambient_rna$diagnostic_marker_sets$epithelial_in_immune
IMM <- settings$ambient_rna$diagnostic_marker_sets$immune_in_epithelial

all_ids <- read_samples()$sample_id
ids <- cli_sample_subset(all_ids)
cache_dir <- decontx_cache_dir()

message("Ambient RNA diagnostic for ", length(ids), " sample(s)")
message("Concern threshold: median contamination > ", CONCERN, "\n")

for (id in ids) {
  f <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(f)) { message("  ", id, " ... cached"); next }
  message("  ", id, " ...")

  d <- load_sample_counts(id)
  rna <- d$rna
  rna <- rna[Matrix::rowSums(rna) > 0, , drop = FALSE]

  # DecontX needs cluster labels to model the ambient profile. They are derived
  # here from the RNA alone and used ONLY for decontamination; the analysis
  # clustering happens later in R/11 and R/12.
  set.seed(PROJECT_SEED)
  so <- CreateSeuratObject(rna) |>
    NormalizeData(verbose = FALSE) |>
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) |>
    ScaleData(verbose = FALSE) |>
    RunPCA(npcs = 30, verbose = FALSE) |>
    FindNeighbors(dims = 1:30, verbose = FALSE) |>
    FindClusters(resolution = 0.8, verbose = FALSE)
  z <- as.integer(Idents(so))

  set.seed(PROJECT_SEED)
  sce <- SingleCellExperiment(list(counts = rna))
  sce <- decontX(sce, z = z, verbose = FALSE)

  contam <- sce$decontX_contamination
  dec    <- decontXcounts(sce)

  # Marker-bleed diagnostic: in nuclei that look immune by marker, how much of
  # the transcriptome is prostate epithelial?
  present <- function(g) intersect(g, rownames(rna))
  epi_g <- present(EPI); imm_g <- present(IMM)
  tot   <- Matrix::colSums(rna)
  epi_f <- if (length(epi_g)) Matrix::colSums(rna[epi_g, , drop = FALSE]) / pmax(tot, 1) else 0
  imm_f <- if (length(imm_g)) Matrix::colSums(rna[imm_g, , drop = FALSE]) / pmax(tot, 1) else 0
  # Same fractions after correction, to show whether decontamination would help.
  totd  <- Matrix::colSums(dec)
  epi_fd<- if (length(epi_g)) Matrix::colSums(dec[epi_g, , drop = FALSE]) / pmax(totd, 1) else 0

  # "Immune-like" = expresses immune markers and essentially no KLK3.
  immune_like <- imm_f > 0.001 & epi_f < 0.05

  saveRDS(list(
    per_nucleus = data.frame(
      sample_id = id, barcode = colnames(rna),
      decontx_contamination = as.numeric(contam),
      cluster = z,
      epithelial_fraction_raw = as.numeric(epi_f),
      epithelial_fraction_decont = as.numeric(epi_fd),
      immune_fraction_raw = as.numeric(imm_f),
      immune_like = immune_like,
      stringsAsFactors = FALSE),
    decont_counts = dec,
    genes_used = list(epithelial = epi_g, immune = imm_g)
  ), f)

  message(sprintf("     n=%5d  medContam=%.3f  q90=%.3f  immune-like n=%d  medEpiFrac(immune-like)=%.4f",
                  ncol(rna), median(contam), quantile(contam, .9),
                  sum(immune_like),
                  if (any(immune_like)) median(epi_f[immune_like]) else NA_real_))
  rm(so, sce, dec, rna); gc(verbose = FALSE)
}

# ---- Assemble --------------------------------------------------------------
have <- file.exists(file.path(cache_dir, paste0(all_ids, ".rds")))
if (!all(have)) {
  message("\nNOTE: ", sum(!have), " sample(s) remaining: ",
          paste(all_ids[!have], collapse = ", "))
  quit(save = "no", status = 0)
}

pn <- bind_rows(lapply(all_ids, function(i)
  readRDS(file.path(cache_dir, paste0(i, ".rds")))$per_nucleus))
lvl <- paste0("TU", sort(as.integer(sub("^TU", "", all_ids))))
pn$sample_id <- factor(pn$sample_id, levels = lvl)

ps <- pn |>
  group_by(sample_id) |>
  summarise(
    n_nuclei = n(),
    median_contamination = median(decontx_contamination),
    q90_contamination    = quantile(decontx_contamination, .9),
    pct_nuclei_contam_gt_threshold = 100 * mean(decontx_contamination > CONCERN),
    n_immune_like = sum(immune_like),
    median_epi_fraction_in_immune_like_raw =
      ifelse(any(immune_like), median(epithelial_fraction_raw[immune_like]), NA_real_),
    median_epi_fraction_in_immune_like_decont =
      ifelse(any(immune_like), median(epithelial_fraction_decont[immune_like]), NA_real_),
    .groups = "drop")

gz <- gzfile(path_qc("decontx_per_nucleus.csv.gz"), "wt")
write.csv(pn[, setdiff(names(pn), "cluster")], gz, row.names = FALSE); close(gz)
write.csv(ps, path_qc("decontx_summary_by_sample.csv"), row.names = FALSE)

# ---- The decision ----------------------------------------------------------
overall_median <- median(pn$decontx_contamination)
substantial <- overall_median > CONCERN
decision <- if (substantial) "USE_CORRECTED_COUNTS" else "KEEP_ORIGINAL_COUNTS"

message("\n=== AMBIENT RNA DECISION ===")
message("Overall median DecontX contamination: ", round(overall_median, 4))
message("Concern threshold: ", CONCERN)
message("Decision: ", decision)
if (!substantial) {
  message("Contamination is below the concern threshold, so PRIMARY COUNTS ARE\n",
          "UNCHANGED. Corrected counts are cached under results/qc/_decontx_cache/\n",
          "for the sensitivity re-run required by the plan.")
} else {
  message("Contamination is substantial. Corrected counts become primary and\n",
          "key findings must be re-run both ways. Record this in the Methods.")
}

pdf(path_qc("ambient_rna_diagnostic.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
print(qc_violin(pn, "decontx_contamination", ylab = "DecontX contamination",
                threshold = CONCERN,
                title = "Estimated ambient contamination per nucleus, by patient"))
il <- pn[pn$immune_like, ]
if (nrow(il)) {
  print(ggplot(il, aes(x = sample_id)) +
    geom_boxplot(aes(y = epithelial_fraction_raw), outlier.size = 0.2,
                 linewidth = 0.25, fill = "grey85", width = 0.6) +
    labs(x = NULL, y = "prostate epithelial transcript fraction",
         title = "Epithelial mRNA inside immune-like nuclei (the failure mode that matters)",
         subtitle = paste0("KLK3/KLK2/MSMB/ACPP/NKX3-1 as a fraction of the transcriptome; ",
                           nrow(il), " immune-like nuclei")) +
    theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
}
dev.off()

spec <- register_analysis(
  analysis_id = "QC_ambient_rna", cohort = "all_patients",
  cell_population = "all_qc_passing_nuclei",
  method = "DecontX (celda), per sample, clusters from RNA only",
  model = "none (diagnostic)", inference = "descriptive",
  notes = paste0("Raw droplet matrices unavailable, so empty-droplet methods ",
                 "cannot be used. Decision: ", decision, "."))
write_result_table(as.data.frame(ps), "qc_ambient_rna_summary", spec, dir = path_qc(),
                   software_packages = c("celda", "Seurat"))

message("\n--- Ambient RNA summary ---")
print(as.data.frame(ps), row.names = FALSE, digits = 4)
