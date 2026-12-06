# =============================================================================
# 24_compare_tf_motif_activity.R
#
# Purpose:          TF motif activity (chromVAR) on the common peak set, tested
#                   at the PATIENT level between Gleason 4+3 and 3+4.
# Inputs:           results/_objects/multiome_final.rds
#                   JASPAR2024 CORE vertebrates
# Outputs:          results/_objects/multiome_chromvar.rds
#                   results/tables/chromvar_motif_activity_<celltype>.csv
#                   results/tables/chromvar_summary.csv
#                   results/tables/chromvar_direction_asymmetry.csv
#                   results/figures/chromvar.pdf
# Statistical unit: PATIENT (n=5 vs 5)
# Key parameters:   JASPAR2024 CORE vertebrates (frozen); limma moderated t
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# WHY THIS ANALYSIS, AND WHY NOW
#   The per-peak test carries a punishing multiple-testing burden: 185,218 peaks
#   in luminal epithelium alone. chromVAR tests roughly 800 motifs instead, a
#   ~230-fold smaller burden, and each motif aggregates signal across thousands
#   of peaks. Weak but coordinated regulatory shifts that no single peak can
#   support become detectable, WITHOUT weakening the correction. This is the
#   legitimate route to more power on this dataset.
#
#   It also runs on the ATAC modality, whose quality metrics are balanced
#   between the arms (folds 0.96-1.07), unlike RNA.
#
# PATIENT IS THE REPLICATE - AND DEVIATIONS ARE COMPUTED ON PSEUDOBULK
#   Per-cell deviations are never wanted here: testing them would treat 35,264
#   nuclei as independent observations, and they would only be averaged to
#   patient level afterwards anyway. chromVAR is therefore run directly on
#   patient x cell-type pseudobulk - 80 columns (10 patients x 8 cell types)
#   rather than 35,264.
#
#   This is cheaper by three orders of magnitude and matches the statistical
#   unit exactly. It also avoids a practical failure: RunChromVAR on the full
#   single-cell matrix deadlocked in BiocParallel, with all 14 forked workers
#   asleep at 0% CPU for 39 minutes.
#
# THE SAME CONFOUND GUARD APPLIES
#   Direction asymmetry is computed as a first-class output. The RNA analysis
#   sat at 88-98% one-way, which is what a global technical shift looks like.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(JASPAR2024); library(TFBSTools); library(motifmatchr)
  library(BSgenome.Hsapiens.UCSC.hg38); library(chromVAR)
  library(limma); library(ggplot2); library(ggrepel)
  library(SummarizedExperiment)
})

FDR_SIG <- settings$statistics$fdr_significant
# The deviations are expensive, so they are cached - keyed on everything they
# are computed from, so a changed cohort, label or peak set can never reuse
# them. (The cache was once unkeyed.) The current result is always copied to
# the fixed path below, which R/25 and R/26 read.
cache_dir <- fingerprinted_cache(
  path_results("_objects", "_chromvar_cache"),
  c(path_results("_objects", "multiome_final.rds"),
    path_results("tracks", "common_peak_set.rds")))
cache_file <- file.path(cache_dir, "multiome_chromvar.rds")
obj_file <- path_results("_objects", "multiome_chromvar.rds")

samples <- read_samples(PRIMARY_COHORT)
n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
assert_patient_level(n_g1, n_g2)

# Nested parallelism is what deadlocked the single-cell run; keep everything serial.
suppressPackageStartupMessages(library(BiocParallel))
BiocParallel::register(BiocParallel::SerialParam())
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]

if (file.exists(cache_file)) {
  message("Loading cached chromVAR pseudobulk result (inputs unchanged) ...")
  cv <- readRDS(cache_file)
} else {
  obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
  disc <- obj[, obj$in_discovery_cohort]
  rm(obj); gc(verbose = FALSE)
  DefaultAssay(disc) <- "ATAC"
  message("Discovery cohort: ", ncol(disc), " nuclei, ", nrow(disc[["ATAC"]]), " peaks")

  message("Fetching JASPAR2024 CORE vertebrates (frozen version) ...")
  jdb <- RSQLite::dbConnect(RSQLite::SQLite(), JASPAR2024::db(JASPAR2024::JASPAR2024()))
  pfm <- TFBSTools::getMatrixSet(jdb, list(collection = "CORE",
                                           tax_group = "vertebrates",
                                           all_versions = FALSE))
  RSQLite::dbDisconnect(jdb)
  message("  motifs: ", length(pfm))

  message("Matching motifs to the common peak set ...")
  set.seed(PROJECT_SEED)
  disc <- AddMotifs(disc, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm, verbose = FALSE)
  mo <- Motifs(disc[["ATAC"]])
  motif_mat <- GetMotifData(mo, slot = "data")            # peaks x motifs
  motif_names <- GetMotifData(mo, slot = "motif.names")

  # ---- Patient x cell-type pseudobulk ------------------------------------
  meta <- disc@meta.data
  atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
  grp <- interaction(meta$sample_id, meta$cell_type_reviewed, drop = TRUE, sep = "||")
  ind <- Matrix::sparse.model.matrix(~ 0 + grp); colnames(ind) <- levels(grp)
  pb <- atac %*% ind
  message("Pseudobulk: ", nrow(pb), " peaks x ", ncol(pb), " patient-compartment columns")

  peaks_gr <- StringToGRanges(rownames(pb), sep = c("-", "-"))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = as.matrix(pb)), rowRanges = peaks_gr)
  se <- chromVAR::addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)
  keep <- chromVAR::filterPeaks(se, non_overlapping = TRUE, ix_return = TRUE)
  se <- se[keep, ]
  message("Peaks retained after chromVAR filtering: ", nrow(se))

  set.seed(PROJECT_SEED)
  bg <- chromVAR::getBackgroundPeaks(se, niterations = 50)
  set.seed(PROJECT_SEED)
  d <- chromVAR::computeDeviations(object = se,
                                   annotations = motif_mat[keep, , drop = FALSE],
                                   background_peaks = bg)
  cv <- list(z = SummarizedExperiment::assays(d)$z,
             motif_names = motif_names,
             columns = colnames(pb),
             n_peaks_used = nrow(se))
  saveRDS(cv, cache_file)
  message("Saved ", .rel_to_root(cache_file))
}
file.copy(cache_file, obj_file, overwrite = TRUE)

zmat <- cv$z                                    # motifs x patient-compartment
# GetMotifData(slot = "motif.names") returns a LIST; flatten it to a character
# vector or tt$tf becomes a list column and write.csv fails.
.mn <- cv$motif_names
tf_name <- vapply(rownames(zmat), function(id) {
  v <- .mn[[id]]
  if (is.null(v) || !length(v) || is.na(v[1]) || v[1] == "") id else as.character(v[1])
}, character(1))
names(tf_name) <- rownames(zmat)
col_sample <- sub("\\|\\|.*$", "", colnames(zmat))
col_ct     <- sub("^.*\\|\\|", "", colnames(zmat))
message("chromVAR deviations: ", nrow(zmat), " motifs x ", ncol(zmat), " columns")

summ <- list(); all_res <- list(); asym <- list()

for (ct in inferential) {
  sel <- which(col_ct == ct)
  if (!length(sel)) next
  pm <- zmat[, sel, drop = FALSE]
  colnames(pm) <- col_sample[sel]
  pm <- pm[, intersect(samples$sample_id, colnames(pm)), drop = FALSE]
  ok <- rowSums(is.finite(pm)) == ncol(pm)
  pm <- pm[ok, , drop = FALSE]
  if (ncol(pm) < nrow(samples)) {
    message("\n", ct, ": only ", ncol(pm), " patients contribute; skipping")
    next
  }

  sinfo <- samples[match(colnames(pm), samples$sample_id), ]
  grp <- factor(sinfo$gleason_group, levels = c("gleason_3plus4", "gleason_4plus3"))
  design <- model.matrix(~ grp)
  # Moderated t across motifs; appropriate for a small, balanced design.
  fit <- eBayes(lmFit(pm, design), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  tt$motif <- rownames(tt)
  tt$tf <- unname(tf_name[tt$motif])
  # Columns are assigned directly rather than via rename(): S4Vectors (loaded
  # with SummarizedExperiment) masks dplyr::rename and fails here.
  tt$direction <- ifelse(tt$logFC > 0, "higher in 4+3", "higher in 3+4")
  tt$evidence  <- ifelse(tt$adj.P.Val < FDR_SIG, "significant",
                  ifelse(tt$adj.P.Val < settings$statistics$fdr_suggestive_upper,
                         "suggestive", "ns"))
  tt$mean_diff <- tt$logFC
  tt$FDR       <- tt$adj.P.Val
  tt$logFC <- NULL; tt$adj.P.Val <- NULL

  all_res[[ct]] <- tt
  sig <- tt[tt$FDR < FDR_SIG, ]

  spec <- register_analysis(
    analysis_id = paste0("CHROMVAR_", ct), cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = n_g1, n_group2 = n_g2, cell_population = ct,
    method = "chromVAR deviation z-scores averaged to patient level; limma moderated t",
    model = "~ gleason_group", inference = "inferential",
    notes = paste0("JASPAR2024 CORE vertebrates, frozen. ", nrow(tt),
                   " motifs tested: a far smaller multiple-testing burden than ",
                   "testing each peak, on the same data."))
  write_result_table(tt, paste0("chromvar_motif_activity_", ct), spec,
                     software_packages = c("chromVAR", "Signac", "limma", "JASPAR2024"))

  asym[[ct]] <- data.frame(
    cell_type = ct, n_sig = nrow(sig),
    n_higher_4plus3 = sum(sig$mean_diff > 0), n_higher_3plus4 = sum(sig$mean_diff < 0),
    pct_higher_3plus4 = if (nrow(sig)) round(100 * mean(sig$mean_diff < 0), 1) else NA_real_,
    pct_all_motifs_negative = round(100 * mean(tt$mean_diff < 0), 1),
    stringsAsFactors = FALSE)

  ng <- nrow(tt)
  summ[[ct]] <- data.frame(
    cell_type = ct, n_patients = ncol(pm), n_motifs_tested = ng,
    n_fdr05 = nrow(sig), n_fdr10 = sum(tt$FDR < settings$statistics$fdr_suggestive_upper),
    min_fdr = signif(min(tt$FDR), 3),
    n_nominal_p01 = sum(tt$P.Value < 0.01), expected_p01 = round(0.01 * ng),
    enrichment_p01 = round(sum(tt$P.Value < 0.01) / (0.01 * ng), 2),
    top_tf = tt$tf[1], top_diff = round(tt$mean_diff[1], 3),
    top_fdr = signif(tt$FDR[1], 3),
    stringsAsFactors = FALSE)
  message(sprintf("\n%-24s %d patients | %4d motifs | FDR<0.05: %3d | top %s (FDR %.3g)",
                  ct, ncol(pm), ng, nrow(sig), tt$tf[1], tt$FDR[1]))
}

summary_tbl <- bind_rows(summ); asym_tbl <- bind_rows(asym)

spec_s <- register_analysis(
  analysis_id = "CHROMVAR_summary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "chromVAR patient-level motif activity, limma moderated t",
  model = "~ gleason_group", inference = "inferential",
  notes = "Motif families that cannot distinguish paralogous TFs are reported at family level.")
write_result_table(summary_tbl, "chromvar_summary", spec_s,
                   software_packages = c("chromVAR", "limma"))
write_result_table(asym_tbl, "chromvar_direction_asymmetry", spec_s)

pdf(path_figures("chromvar.pdf"), width = 7.6, height = 8, useDingbats = FALSE)
for (ct in names(all_res)) {
  tt <- all_res[[ct]]
  lab <- tt |> arrange(P.Value) |> head(20)
  print(ggplot(tt, aes(x = mean_diff, y = -log10(P.Value), colour = evidence)) +
    geom_point(size = 0.7, alpha = 0.7, stroke = 0) +
    scale_colour_manual(values = c(significant = "#B2182B", suggestive = "#E69F00",
                                   ns = "grey78")) +
    geom_text_repel(data = lab, aes(label = tf), size = 2, max.overlaps = 25,
                    colour = "grey20") +
    labs(x = "difference in mean chromVAR deviation (4+3 minus 3+4)",
         y = "-log10 p", colour = NULL,
         title = paste0(ct, ": TF motif activity"),
         subtitle = paste0(n_g1, " x 3+4 vs ", n_g2, " x 4+3 patients; ",
                           nrow(tt), " motifs; ", sum(tt$FDR < FDR_SIG),
                           " at FDR<0.05")) +
    theme_publication())
}
if (nrow(asym_tbl[!is.na(asym_tbl$pct_higher_3plus4), ])) {
  print(ggplot(asym_tbl |> filter(!is.na(pct_higher_3plus4)),
               aes(x = reorder(cell_type, pct_higher_3plus4), y = pct_higher_3plus4)) +
    geom_col(fill = "grey65", width = 0.7) +
    geom_hline(yintercept = 50, linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
    coord_flip() + scale_y_continuous(limits = c(0, 100)) +
    labs(x = NULL, y = "% of significant motifs higher in 3+4",
         title = "Direction balance of significant motifs (confound guard)",
         subtitle = "The RNA analysis sat at 88-98%, which indicated a technical shift") +
    theme_publication())
}
dev.off()

message("\n--- chromVAR summary ---")
print(as.data.frame(summary_tbl), row.names = FALSE)
message("\n--- Direction asymmetry (guard) ---")
print(as.data.frame(asym_tbl), row.names = FALSE)
