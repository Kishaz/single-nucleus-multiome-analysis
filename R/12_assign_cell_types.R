# =============================================================================
# 12_assign_cell_types.R
#
# Purpose:          Assign cell types using four independent lines of evidence,
#                   and record the evidence rather than only the final label.
# Inputs:           results/_objects/multiome_embedded.rds
#                   data/references/prostate_portal_300921.RDS
#                   metadata/cell_type_dictionary.csv
# Outputs:          results/_objects/multiome_annotated.rds
#                   results/tables/cell_type_annotation.csv
#                   results/tables/cluster_annotation_evidence.csv
#                   results/figures/annotation_evidence.pdf
# Statistical unit: cluster for assignment; nucleus for the stored label
# Key parameters:   annotation confidence thresholds (below)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# FOUR LEVELS OF EVIDENCE
#   1  Prostate Cell Atlas reference transfer  -> cell_type_reference
#   2  Canonical RNA marker score              -> marker agreement
#   3  ATAC gene-activity support              -> chromatin agreement
#   4  Consolidation by a fixed rule           -> cell_type_reviewed
#      (no manual step: the rule below decides every cluster)
#
# RULE
#   No cluster receives a biologically elaborate name because one marker or one
#   pathway score is significant. Labels stay at the broad, descriptive level in
#   metadata/cell_type_dictionary.csv. Sub-states are only named later, and only
#   where per-patient counts support it.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(SingleCellExperiment)
  library(patchwork)
})

CONF_HIGH <- 0.60   # median transfer score for "high" confidence
CONF_MED  <- 0.40

obj <- readRDS(path_results("_objects", "multiome_embedded.rds"))
dict <- read.csv(path_metadata("cell_type_dictionary.csv"), stringsAsFactors = FALSE)
message("Object: ", ncol(obj), " nuclei")

# Which clustering to annotate on is decided in config from the evidence in
# R/11, not by default. The uncorrected WNN is almost entirely patient-separated
# here (median 85% single-patient purity across 35 clusters), so annotating on it
# would produce per-patient clusters rather than cell types. The aligned
# embedding is used for CLUSTERING AND ANNOTATION ONLY; no test uses it.
cluster_col <- if (identical(settings$dimreduc$clustering_embedding, "wnn_sample_aligned"))
  "clusters_aligned" else "clusters_unadjusted"
umap_red <- if (cluster_col == "clusters_aligned") "umap_align" else "umap_unadj"
message("Annotating on: ", settings$dimreduc$clustering_embedding,
        "  (", cluster_col, ")")
obj$annotation_cluster <- obj@meta.data[[cluster_col]]
stopifnot(!is.null(obj$annotation_cluster), !anyNA(obj$annotation_cluster))
Idents(obj) <- obj$annotation_cluster
message("Clusters to annotate: ", nlevels(droplevels(factor(obj$annotation_cluster))))

# ---- Level 1: reference transfer -------------------------------------------
message("\nLevel 1: Prostate Cell Atlas reference transfer ...")
ref_sce <- readRDS(path_references("prostate_portal_300921.RDS"))
ref <- CreateSeuratObject(counts = assay(ref_sce, "counts"),
                          meta.data = as.data.frame(colData(ref_sce)))
ref$celltype <- as.character(ref$celltype)
rm(ref_sce); gc(verbose = FALSE)

set.seed(PROJECT_SEED)
ref <- ref |>
  NormalizeData(verbose = FALSE) |>
  FindVariableFeatures(nfeatures = 3000, verbose = FALSE) |>
  ScaleData(verbose = FALSE) |>
  RunPCA(npcs = 50, verbose = FALSE)

DefaultAssay(obj) <- "RNA"
set.seed(PROJECT_SEED)
anchors <- FindTransferAnchors(reference = ref, query = obj,
                               dims = 1:50, reference.reduction = "pca",
                               normalization.method = "LogNormalize", verbose = FALSE)
pred <- TransferData(anchorset = anchors, refdata = ref$celltype,
                     dims = 1:50, verbose = FALSE)
obj$cell_type_reference <- pred$predicted.id
obj$annotation_score    <- pred$prediction.score.max
message("  transferred labels: ", paste(sort(unique(obj$cell_type_reference)), collapse = ", "))

# ---- Level 2: canonical marker scores --------------------------------------
message("Level 2: canonical marker scores ...")
marker_sets <- setNames(
  lapply(strsplit(dict$supporting_markers, ";"), function(g) trimws(g[g != "-"])),
  dict$cell_type)
marker_sets <- marker_sets[lengths(marker_sets) > 0]
marker_sets <- lapply(marker_sets, function(g) intersect(g, rownames(obj[["RNA"]])))
marker_sets <- marker_sets[lengths(marker_sets) >= 2]

set.seed(PROJECT_SEED)
obj <- AddModuleScore(obj, features = marker_sets, name = "mk_", assay = "RNA",
                      seed = PROJECT_SEED, search = FALSE)
mk_cols <- paste0("mk_", seq_along(marker_sets))
names(obj@meta.data)[match(mk_cols, names(obj@meta.data))] <-
  paste0("markerscore_", names(marker_sets))
ms_cols <- paste0("markerscore_", names(marker_sets))

# Per cluster, which marker set scores highest?
cl_marker <- obj@meta.data |>
  group_by(cluster = annotation_cluster) |>
  summarise(across(all_of(ms_cols), mean), .groups = "drop")
best_marker <- names(marker_sets)[apply(cl_marker[, ms_cols], 1, which.max)]
names(best_marker) <- cl_marker$cluster

# ---- Level 3: ATAC gene-activity support -----------------------------------
message("Level 3: ATAC gene activity ...")
DefaultAssay(obj) <- "ATAC"
set.seed(PROJECT_SEED)
ga <- GeneActivity(obj, features = unique(unlist(marker_sets)), verbose = FALSE)
obj[["GENEACT"]] <- CreateAssayObject(counts = ga)
DefaultAssay(obj) <- "GENEACT"
obj <- NormalizeData(obj, verbose = FALSE)
ga_sets <- lapply(marker_sets, function(g) intersect(g, rownames(obj[["GENEACT"]])))
ga_sets <- ga_sets[lengths(ga_sets) >= 2]

# AddModuleScore draws control genes from expression bins and cannot operate on
# an assay this small (gene activity was computed for marker genes only). The
# score is therefore the mean z-scored gene activity of the set, which is
# transparent and sufficient for a supporting line of evidence.
ga_mat <- GetAssayData(obj, assay = "GENEACT", layer = "data")
ga_z <- t(scale(t(as.matrix(ga_mat))))
ga_z[!is.finite(ga_z)] <- 0
as_cols <- paste0("atacscore_", names(ga_sets))
for (k in seq_along(ga_sets)) {
  obj@meta.data[[as_cols[k]]] <- colMeans(ga_z[ga_sets[[k]], , drop = FALSE])
}

cl_atac <- obj@meta.data |>
  group_by(cluster = annotation_cluster) |>
  summarise(across(all_of(as_cols), mean), .groups = "drop")
best_atac <- names(ga_sets)[apply(cl_atac[, as_cols], 1, which.max)]
names(best_atac) <- cl_atac$cluster
DefaultAssay(obj) <- "RNA"

# ---- Level 4: consolidate per cluster and flag for review ------------------
message("Level 4: consolidating evidence per cluster ...")
ref_to_dict <- setNames(dict$cell_type, dict$reference_label)

ev <- obj@meta.data |>
  group_by(cluster = annotation_cluster) |>
  summarise(
    n_nuclei = n(),
    n_patients = n_distinct(sample_id),
    max_patient_fraction = round(max(table(sample_id)) / n(), 3),
    reference_label = names(sort(table(cell_type_reference), decreasing = TRUE))[1],
    reference_purity = round(max(table(cell_type_reference)) / n(), 3),
    median_transfer_score = round(median(annotation_score), 3),
    .groups = "drop") |>
  mutate(
    cell_type_reference = unname(ref_to_dict[reference_label]),
    marker_best = unname(best_marker[as.character(cluster)]),
    atac_best   = unname(best_atac[as.character(cluster)]),
    marker_agrees = cell_type_reference == marker_best,
    atac_agrees   = cell_type_reference == atac_best,
    n_evidence_agreeing = 1L + marker_agrees + atac_agrees,
    annotation_confidence = case_when(
      n_evidence_agreeing == 3L & median_transfer_score >= CONF_HIGH ~ "high",
      n_evidence_agreeing >= 2L & median_transfer_score >= CONF_MED  ~ "medium",
      TRUE                                                            ~ "low_review_required"
    ),
    # Consolidation rule (applied automatically): keep the reference label unless
    # confidence is low; then take the label markers and chromatin agree on, or
    # mark the cluster unresolved if they disagree with each other.
    cell_type_reviewed = case_when(
      annotation_confidence != "low_review_required" ~ cell_type_reference,
      marker_best == atac_best                       ~ marker_best,
      TRUE                                           ~ "unresolved"
    )
  )

lab <- setNames(ev$cell_type_reviewed, ev$cluster)
conf <- setNames(ev$annotation_confidence, ev$cluster)
obj$cell_type_reviewed    <- unname(lab[as.character(obj$annotation_cluster)])
obj$annotation_confidence <- unname(conf[as.character(obj$annotation_cluster)])
obj$broad_compartment <- dict$broad_compartment[match(obj$cell_type_reviewed, dict$cell_type)]
obj$broad_compartment[is.na(obj$broad_compartment)] <- "unresolved"

# Sperm is a non-prostate contaminant and is excluded downstream.
obj$excluded_population <- obj$cell_type_reviewed == "sperm"
message("\nSperm-mapped nuclei (contaminant, excluded downstream): ",
        sum(obj$excluded_population))

saveRDS(obj, path_results("_objects", "multiome_annotated.rds"))

# ---- Outputs ---------------------------------------------------------------
comp <- obj@meta.data |>
  dplyr::count(sample_id, gleason_group, cell_type_reviewed, name = "n") |>
  dplyr::group_by(sample_id) |>
  dplyr::mutate(fraction = round(n / sum(n), 5)) |>
  dplyr::ungroup()

spec_ev <- register_analysis(
  analysis_id = "ANN_cluster_evidence", cohort = "all_patients",
  cell_population = "all_clusters",
  method = "Prostate Cell Atlas transfer + canonical markers + ATAC gene activity",
  model = "none", inference = "descriptive",
  notes = paste0("Clusters where markers and chromatin both disagree with the reference, and agree ",
                 "with each other, take their label; if they disagree with each other the cluster is ",
                 "marked unresolved. No manual step."))
write_result_table(as.data.frame(ev), "cluster_annotation_evidence", spec_ev,
                   inputs = path_references("prostate_portal_300921.RDS"),
                   software_packages = c("Seurat", "Signac"))

spec_c <- register_analysis(
  analysis_id = "ANN_composition", cohort = "all_patients",
  cell_population = "all_annotated_nuclei",
  method = "Cell counts per patient per type", model = "none",
  inference = "descriptive",
  notes = "Raw per-patient composition; formal testing happens in R/16.")
write_result_table(as.data.frame(comp), "cell_type_annotation", spec_c)

pdf(path_figures("annotation_evidence.pdf"), width = 9, height = 7, useDingbats = FALSE)
ct_cols <- pal_cell_type()
p1 <- DimPlot(obj, reduction = umap_red, group.by = "cell_type_reviewed",
              label = TRUE, label.size = 2, raster = TRUE) +
  ggtitle(paste0("Cell types (", settings$dimreduc$clustering_embedding, ")")) + theme_publication() + NoLegend()
p2 <- DimPlot(obj, reduction = umap_red, group.by = "annotation_confidence",
              raster = TRUE) + ggtitle("Annotation confidence") + theme_publication()
p3 <- FeaturePlot(obj, reduction = umap_red, features = "annotation_score",
                  raster = TRUE) + ggtitle("Reference transfer score") + theme_publication()
p4 <- DimPlot(obj, reduction = umap_red, group.by = "sample_id", raster = TRUE) +
  ggtitle("Patient") + theme_publication()
print((p1 | p2) / (p3 | p4))

print(ggplot(comp, aes(x = sample_id, y = fraction, fill = cell_type_reviewed)) +
  geom_col(width = 0.75) +
  labs(x = NULL, y = "fraction of nuclei", fill = NULL,
       title = "Cell-type composition per patient",
       subtitle = "Raw proportions; strongly imbalanced between patients") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()

message("\n--- Cluster evidence ---")
print(as.data.frame(ev[, c("cluster","n_nuclei","n_patients","cell_type_reference",
                           "marker_best","atac_best","n_evidence_agreeing",
                           "annotation_confidence","cell_type_reviewed")]),
      row.names = FALSE)
message("\n--- Nuclei per cell type ---")
print(sort(table(obj$cell_type_reviewed), decreasing = TRUE))
