# =============================================================================
# 11_build_cell_embeddings.R
#
# Purpose:          Build TWO joint embeddings - one uncorrected, one
#                   sample-aligned - so the effect of alignment is visible
#                   rather than assumed. Used for clustering, visualisation and
#                   annotation ONLY.
# Inputs:           results/_objects/multiome_raw.rds
# Outputs:          results/_objects/multiome_embedded.rds
#                   results/qc/lsi_depth_correlation.csv
#                   results/qc/embedding_comparison.pdf
# Statistical unit: nucleus (visualisation); no inference here
# Key parameters:   config/analysis_settings.yml:dimreduc
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# WHY TWO EMBEDDINGS
#   Patient is not synonymous with technical batch. These are eleven different
#   tumors; removing sample_id signal indiscriminately can delete real biology.
#   Producing both an uncorrected and a Harmony-aligned WNN lets us show whether
#   alignment changes the cell-type structure, instead of asserting it was
#   necessary. Neither is ever used for differential testing - that is enforced
#   by config (integrated_values_allowed_in_inference: false) and by the fact
#   that R/21 and R/22 aggregate RAW counts.
#
# LSI COMPONENT 1
#   Standard practice: LSI-1 usually captures sequencing depth rather than
#   biology. Its correlation with depth is computed, reported, and the component
#   is dropped when it exceeds the configured threshold.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(patchwork)
})

cfg <- settings$dimreduc
stopifnot(isFALSE(cfg$integrated_values_allowed_in_inference))

obj <- readRDS(path_results("_objects", "multiome_raw.rds"))
message("Loaded ", ncol(obj), " nuclei")

# ---- RNA -------------------------------------------------------------------
DefaultAssay(obj) <- "RNA"
set.seed(PROJECT_SEED)
obj <- obj |>
  NormalizeData(verbose = FALSE) |>
  FindVariableFeatures(nfeatures = cfg$rna_n_variable_features, verbose = FALSE) |>
  ScaleData(verbose = FALSE) |>
  RunPCA(npcs = cfg$rna_n_pcs, reduction.name = "pca", verbose = FALSE)

# ---- ATAC ------------------------------------------------------------------
DefaultAssay(obj) <- "ATAC"
set.seed(PROJECT_SEED)
obj <- obj |>
  RunTFIDF(method = cfg$atac_tfidf_method, verbose = FALSE) |>
  FindTopFeatures(min.cutoff = cfg$atac_min_cutoff, verbose = FALSE) |>
  RunSVD(n = cfg$atac_n_lsi, reduction.name = "lsi", verbose = FALSE)

dc <- DepthCor(obj, reduction = "lsi", n = cfg$atac_n_lsi)$data
depth_cor <- data.frame(component = dc$Component, correlation = dc$counts)
write.csv(depth_cor, path_qc("lsi_depth_correlation.csv"), row.names = FALSE)

drop <- depth_cor$component[abs(depth_cor$correlation) > cfg$atac_lsi_depth_cor_threshold]
lsi_use <- setdiff(seq_len(cfg$atac_n_lsi), drop)
message("LSI components dropped for depth correlation (|r| > ",
        cfg$atac_lsi_depth_cor_threshold, "): ",
        if (length(drop)) paste(drop, collapse = ", ") else "none")
message("LSI components retained: ", length(lsi_use))

# ---- Embedding 1: uncorrected WNN ------------------------------------------
message("\nBuilding wnn_unadjusted ...")
set.seed(PROJECT_SEED)
obj <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "lsi"),
                               dims.list = list(1:cfg$rna_n_pcs, lsi_use),
                               knn.graph.name = "wknn_unadj",
                               snn.graph.name = "wsnn_unadj",
                               weighted.nn.name = "wnn_unadj", verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- RunUMAP(obj, nn.name = "wnn_unadj", reduction.name = "umap_unadj",
               reduction.key = "wnnUNADJ_", verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- FindClusters(obj, graph.name = "wsnn_unadj", algorithm = 3,
                    resolution = 0.8, verbose = FALSE)
obj$clusters_unadjusted <- Idents(obj)

# ---- Embedding 2: sample-aligned WNN ---------------------------------------
message("Building wnn_sample_aligned (Harmony on both modalities) ...")
suppressPackageStartupMessages(library(harmony))
set.seed(PROJECT_SEED)
obj <- RunHarmony(obj, group.by.vars = "sample_id", reduction.use = "pca",
                  reduction.save = "harmony_rna", assay.use = "RNA",
                  project.dim = FALSE, verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- RunHarmony(obj, group.by.vars = "sample_id", reduction.use = "lsi",
                  reduction.save = "harmony_atac", assay.use = "ATAC",
                  project.dim = FALSE, verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- FindMultiModalNeighbors(obj, reduction.list = list("harmony_rna", "harmony_atac"),
                               dims.list = list(1:cfg$rna_n_pcs, seq_along(lsi_use)),
                               knn.graph.name = "wknn_align",
                               snn.graph.name = "wsnn_align",
                               weighted.nn.name = "wnn_align", verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- RunUMAP(obj, nn.name = "wnn_align", reduction.name = "umap_align",
               reduction.key = "wnnALIGN_", verbose = FALSE)
set.seed(PROJECT_SEED)
obj <- FindClusters(obj, graph.name = "wsnn_align", algorithm = 3,
                    resolution = 0.8, verbose = FALSE)
obj$clusters_aligned <- Idents(obj)

message("Clusters: unadjusted = ", nlevels(obj$clusters_unadjusted),
        ", aligned = ", nlevels(obj$clusters_aligned))

# ---- How much did alignment change? ----------------------------------------
# A cluster dominated by one patient is the pattern a reviewer will look for.
dom <- function(cl) {
  t <- table(cl, obj$sample_id)
  round(100 * max(prop.table(t, 1)[cbind(seq_len(nrow(t)), max.col(prop.table(t, 1)))]), 1)
  apply(prop.table(t, 1), 1, max)
}
cmp <- data.frame(
  embedding = c("wnn_unadjusted", "wnn_sample_aligned"),
  n_clusters = c(nlevels(obj$clusters_unadjusted), nlevels(obj$clusters_aligned)),
  n_clusters_single_patient_gt80pct = c(sum(dom(obj$clusters_unadjusted) > 0.8),
                                        sum(dom(obj$clusters_aligned) > 0.8)),
  median_max_patient_fraction = c(round(median(dom(obj$clusters_unadjusted)), 3),
                                  round(median(dom(obj$clusters_aligned)), 3)),
  stringsAsFactors = FALSE)

saveRDS(obj, path_results("_objects", "multiome_embedded.rds"))

pdf(path_qc("embedding_comparison.pdf"), width = 9, height = 7, useDingbats = FALSE)
for (red in c("umap_unadj", "umap_align")) {
  lab <- if (red == "umap_unadj") "uncorrected WNN" else "sample-aligned WNN"
  cl  <- if (red == "umap_unadj") "clusters_unadjusted" else "clusters_aligned"
  p1 <- DimPlot(obj, reduction = red, group.by = cl, label = TRUE, label.size = 2,
                raster = TRUE) + ggtitle(paste0(lab, ": clusters")) + theme_publication() + NoLegend()
  p2 <- DimPlot(obj, reduction = red, group.by = "sample_id", raster = TRUE) +
    ggtitle("by patient") + theme_publication()
  p3 <- DimPlot(obj, reduction = red, group.by = "gleason_group", raster = TRUE) +
    scale_colour_gleason() + ggtitle("by Gleason group") + theme_publication()
  p4 <- FeaturePlot(obj, reduction = red, features = "RNA.weight", raster = TRUE) +
    ggtitle("RNA modality weight") + theme_publication()
  print((p1 | p2) / (p3 | p4))
}
print(ggplot(depth_cor, aes(x = component, y = correlation)) +
  geom_point(size = 0.8) + geom_hline(yintercept = c(-1,1)*cfg$atac_lsi_depth_cor_threshold,
                                      linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
  labs(x = "LSI component", y = "correlation with sequencing depth",
       title = "LSI depth correlation",
       subtitle = paste0("Components beyond the dashed lines are excluded; dropped: ",
                         if (length(drop)) paste(drop, collapse = ", ") else "none")) +
  theme_publication())
dev.off()

spec <- register_analysis(
  analysis_id = "EMB_wnn", cohort = "all_patients", cell_population = "all_valid_nuclei",
  method = "Seurat WNN over RNA PCA and ATAC LSI; Harmony variant for comparison",
  model = "none (visualisation and annotation only)", inference = "descriptive",
  notes = "Neither embedding is used for differential testing.")
write_result_table(cmp, "embedding_comparison", spec, dir = path_qc(),
                   software_packages = c("Seurat", "Signac", "harmony"))

message("\n--- Embedding comparison ---")
print(cmp, row.names = FALSE)
