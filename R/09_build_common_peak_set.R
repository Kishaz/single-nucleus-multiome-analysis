# =============================================================================
# 09_build_common_peak_set.R
#
# Purpose:          Build ONE common ATAC feature space for all patients, using
#                   ArchR reproducible peak calling with MACS3, so every patient
#                   is measured on the same regions.
# Inputs:           data/primary/multiome_arc/.../atac_fragments.tsv.gz
#                   results/qc/qc_filter_decisions.csv.gz
#                   results/qc/doublet_calls.csv.gz
#                   data/references/blacklist/hg38-blacklist.v2.bed
# Outputs:          results/tracks/common_peak_set.bed
#                   results/tables/common_peak_set_summary.csv
#                   results/qc/peakset_construction.pdf
#                   results/_archr/<fingerprint>/  (ArchR project, gitignored; keyed on the valid nuclei)
# Statistical unit: peak
# Key parameters:   see config/analysis_settings.yml:peaks
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# WHY THIS EXISTS
#   CellRanger defined ATAC peaks independently for each run. Observed peak
#   counts range from 21,822 (TU12) to 107,223 (TU7) - a 4.9-fold range that
#   tracks library depth and permissiveness, not biology. Using those per-run
#   peak sets as the feature space for cross-patient differential accessibility
#   would make peak-set permissiveness look like a biological difference. Every
#   nucleus is therefore recounted against ONE common set.
#
# LABEL BLINDNESS (non-negotiable)
#   Disease status must not determine which peaks enter the feature space.
#   Peaks are called on patient-aware pseudobulk within PRELIMINARY clusters
#   derived from chromatin alone. gleason_group is never read. An assertion at
#   the end verifies this.
#
# ORDERING NOTE
#   The plan calls for peak calling on malignant epithelial pseudobulk, but
#   malignancy is not established until R/14. That is a circular dependency, so
#   the common set is built here from label-free preliminary clusters (ArchR's
#   recommended grouping), which captures cell-type-specific peaks including
#   those of rare compartments. After R/14, R/22 re-derives malignant-epithelial
#   pseudobulk counts AGAINST THIS SAME FIXED FEATURE SPACE; the peak set is not
#   rebuilt using malignancy or Gleason information.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(ArchR); library(GenomicRanges); library(rtracklayer)
})

cfg <- settings$peaks
stopifnot(isFALSE(cfg$use_gleason_labels_when_building))

# ONE THREAD, throughout. ArchR's preliminary LSI and clustering decide which
# groups of nuclei peaks are called in, and multi-threaded they are not
# reproducible: two builds of this step gave 16 and 18 preliminary clusters and
# 239,917 and 259,974 peaks. Everything in the chromatin analysis rests on this
# set, so it is built deterministically even though that is slower.
N_THREADS <- 1
addArchRThreads(threads = N_THREADS, force = TRUE)
addArchRGenome("hg38")
set.seed(PROJECT_SEED)

# The arrows and every stage checkpoint below are built from the valid-nucleus
# set, so the whole ArchR directory is keyed on the table that defines it. An
# unkeyed directory would silently reuse arrows and a clustered project built
# from different nuclei if QC or doublet calls ever changed.
proj_dir <- fingerprinted_cache(path_results("_archr"), path_qc("doublet_calls.csv.gz"))
arrow_dir <- file.path(proj_dir, "arrows")
dir.create(arrow_dir, recursive = TRUE, showWarnings = FALSE)

samples <- read_samples()
all_ids <- samples$sample_id

# ---- Valid barcodes: QC-passing AND not a supported doublet ----------------
dbl <- read.csv(path_qc("doublet_calls.csv.gz"), stringsAsFactors = FALSE)
valid <- dbl[dbl$doublet_consensus != "doublet_supported", c("sample_id", "barcode")]
message("Valid nuclei for peak calling: ", nrow(valid),
        " (QC-passing, doublet_supported removed, doublet_uncertain retained)\n")
valid_list <- split(valid$barcode, valid$sample_id)[all_ids]

# ---- Arrow files (resumable) -----------------------------------------------
arrow_path <- function(id) file.path(arrow_dir, paste0(id, ".arrow"))

# Arrow creation takes several minutes per sample, so it is resumable and can
# be chunked:  Rscript R/09_build_common_peak_set.R --arrows-only TU5 TU6
arrows_only <- "--arrows-only" %in% commandArgs(trailingOnly = TRUE)
requested   <- cli_sample_subset(all_ids)
todo <- requested[!file.exists(arrow_path(requested))]

if (length(todo)) {
  message("Creating ", length(todo), " arrow file(s): ", paste(todo, collapse = ", "))
  owd <- getwd()
  setwd(arrow_dir)
  for (id in todo) {
    message("  ", id, " ...")
    # A killed run leaves partial scratch and QC output behind, which makes the
    # next attempt fail immediately in .tabixToTmp. Clear both for this sample.
    unlink("tmp", recursive = TRUE, force = TRUE)
    unlink(file.path("QualityControl", id), recursive = TRUE, force = TRUE)
    dir.create("tmp", showWarnings = FALSE)
    # Arrow creation is run single-threaded: ArchR's parallel tabix reader
    # intermittently fails to write its temporary HDF5 file otherwise.
    addArchRThreads(threads = 1, force = TRUE)
    createArrowFiles(
      inputFiles   = setNames(path_sample_fragments(id), id),
      sampleNames  = id,
      # MUST be named by sample. An unnamed list is silently ignored, which
      # let ~50-70k background barcodes into the first arrows built.
      validBarcodes= setNames(list(valid_list[[id]]), id),
      # QC was already applied in R/06; these are permissive floors only, so
      # ArchR does not silently re-filter with different thresholds.
      minTSS       = 0,
      minFrags     = 100,
      maxFrags     = 1e+07,
      addTileMat   = TRUE,
      addGeneScoreMat = FALSE,
      force        = TRUE,
      subThreading = FALSE,
      logFile      = file.path(path_logs(), paste0("archr_arrow_", id, ".log"))
    )
  }
  setwd(owd)
  addArchRThreads(threads = N_THREADS, force = TRUE)
} else {
  message("No arrow files to build for the requested samples.")
}

missing <- all_ids[!file.exists(arrow_path(all_ids))]
if (arrows_only || length(missing)) {
  message("\nArrows present: ", sum(file.exists(arrow_path(all_ids))), "/", length(all_ids))
  if (length(missing)) {
    message("Remaining: ", paste(missing, collapse = ", "),
            "\nRerun with those sample IDs to continue.")
  }
  quit(save = "no", status = 0)
}

# ---- Project ---------------------------------------------------------------
proj <- ArchRProject(ArrowFiles = arrow_path(all_ids),
                     outputDirectory = proj_dir, copyArrows = FALSE)
message("\nArchRProject as loaded: ", nCells(proj), " barcodes")

# Restrict to exactly the nuclei that passed QC and are not supported doublets.
# ArchR names cells "<Sample>#<barcode>".
want <- paste0(valid$sample_id, "#", valid$barcode)
have <- getCellNames(proj)
keep <- intersect(have, want)
message("Subsetting to QC-validated nuclei: ", length(keep), " of ", length(have),
        " barcodes in the arrows")
if (length(keep) < 0.95 * nrow(valid)) {
  stop("Only ", length(keep), " of ", nrow(valid),
       " validated nuclei were found in the arrows.", call. = FALSE)
}
proj <- proj[keep, ]
stopifnot(nCells(proj) == length(keep))
message("ArchRProject: ", nCells(proj), " nuclei across ",
        length(unique(proj$Sample)), " samples")

# Stage checkpointing: each heavy stage is saved so an interrupted run resumes
# at the next stage instead of repeating LSI or coverage construction.
stage_file <- function(n) file.path(proj_dir, paste0("_stage_", n, ".rds"))
stage_done <- function(n) file.exists(stage_file(n))
mark_stage <- function(n) saveRDS(TRUE, stage_file(n))

# ---- Preliminary, label-free clustering ------------------------------------
# Used ONLY to group nuclei for peak calling. Not the analysis clustering.
if (stage_done("clusters")) {
  message("\nStage 'clusters' already complete; loading saved project.")
  proj <- loadArchRProject(proj_dir, showLogo = FALSE)
} else {
set.seed(PROJECT_SEED)
proj <- addIterativeLSI(proj, useMatrix = "TileMatrix", name = "LSI_prelim",
                        iterations = 2, varFeatures = 25000, dimsToUse = 1:30,
                        clusterParams = list(resolution = 0.2, n.start = 10),
                        force = TRUE)
set.seed(PROJECT_SEED)
proj <- addClusters(proj, reducedDims = "LSI_prelim", name = "ClustersPrelim",
                    resolution = 0.8, force = TRUE)
saveArchRProject(proj, outputDirectory = proj_dir, load = FALSE)
mark_stage("clusters")
}
message("Preliminary clusters: ", length(unique(proj$ClustersPrelim)))

# Guard: a cluster carried by a single patient cannot yield reproducible peaks.
tab <- table(proj$ClustersPrelim, proj$Sample)
n_patients_per_cluster <- rowSums(tab > 0)
message("Clusters present in >=2 patients: ",
        sum(n_patients_per_cluster >= 2), " of ", length(n_patients_per_cluster))

# ---- Sample-aware pseudobulk coverages -------------------------------------
if (stage_done("coverages")) {
  message("\nStage 'coverages' already complete.")
} else {
message("\nBuilding group coverages (sample-aware pseudo-replicates) ...")
set.seed(PROJECT_SEED)
proj <- addGroupCoverages(proj, groupBy = "ClustersPrelim",
                          minCells = 40, maxCells = 500,
                          minReplicates = 2, maxReplicates = 5,
                          sampleRatio = 0.8, force = TRUE,
                          logFile = file.path(path_logs(), "archr_coverages.log"))
saveArchRProject(proj, outputDirectory = proj_dir, load = FALSE)
mark_stage("coverages")
}

# ---- Reproducible peak set with MACS3 --------------------------------------
# macs_path in the settings file is one machine's path. Fall back to whatever
# macs3 is on PATH, so a clone does not stop here. The settings value still
# wins when it exists, which keeps a pinned binary pinned.
macs <- cfg$macs_path
if (is.null(macs) || !nzchar(macs) || !file.exists(macs)) {
  found <- unname(Sys.which("macs3"))
  if (nzchar(found)) macs <- found
}
if (!file.exists(macs))
  stop("MACS3 not found. Looked at config/analysis_settings.yml:peaks$macs_path\n",
       "  (", cfg$macs_path, ") and for macs3 on PATH. Install MACS3 ",
       cfg$macs_version, " and set macs_path, or put it on PATH.", call. = FALSE)
if (stage_done("peaks")) {
  message("Stage 'peaks' already complete.")
} else {
message("Calling peaks with MACS3 at ", macs, " ...")
set.seed(PROJECT_SEED)
proj <- addReproduciblePeakSet(
  proj, groupBy = "ClustersPrelim", pathToMacs2 = macs,
  genomeSize = 2.7e9, reproducibility = "2",
  extendSummits = 250, cutOff = 0.05,
  excludeChr = c("chrM", "chrY"),
  force = TRUE,
  logFile = file.path(path_logs(), "archr_peaks.log")
)
saveArchRProject(proj, outputDirectory = proj_dir, load = FALSE)
mark_stage("peaks")
}
pk <- getPeakSet(proj)
message("ArchR reproducible peak set: ", length(pk), " peaks")

# ---- Post-filtering --------------------------------------------------------
std <- paste0("chr", c(1:22, "X"))
pk <- pk[as.character(seqnames(pk)) %in% std]
message("After standard-chromosome filter: ", length(pk))

if (isTRUE(cfg$remove_blacklist)) {
  bl <- rtracklayer::import(path_references("blacklist", "hg38-blacklist.v2.bed"))
  seqlevelsStyle(bl) <- "UCSC"
  n0 <- length(pk)
  pk <- pk[!overlapsAny(pk, bl)]
  message("After blacklist removal: ", length(pk), " (removed ", n0 - length(pk), ")")
}
pk <- sort(pk)
stopifnot(!any(duplicated(paste0(seqnames(pk), ":", start(pk), "-", end(pk)))))
# ArchR's fixed-width summits mean peaks should not overlap each other.
stopifnot(sum(countOverlaps(pk, pk) > 1) == 0)

# ---- Export ----------------------------------------------------------------
dir.create(path_results("tracks"), showWarnings = FALSE, recursive = TRUE)
bed <- path_results("tracks", "common_peak_set.bed")
rtracklayer::export(pk, bed, format = "BED")
saveRDS(pk, path_results("tracks", "common_peak_set.rds"))
message("\nWrote ", .rel_to_root(bed))

cr <- read.csv(path_qc("multiome_file_checks.csv"), stringsAsFactors = FALSE)
summ <- data.frame(
  metric = c("common_peaks_final", "archr_peaks_before_filtering",
             "median_peak_width", "preliminary_clusters",
             "clusters_in_2plus_patients", "nuclei_used",
             "cellranger_peaks_min", "cellranger_peaks_max",
             "cellranger_peaks_fold_range"),
  value  = c(length(pk), length(getPeakSet(proj)),
             median(width(pk)), length(unique(proj$ClustersPrelim)),
             sum(n_patients_per_cluster >= 2), nCells(proj),
             min(cr$n_peaks_cellranger), max(cr$n_peaks_cellranger),
             round(max(cr$n_peaks_cellranger) / min(cr$n_peaks_cellranger), 2)),
  stringsAsFactors = FALSE)

spec <- register_analysis(
  analysis_id = "ATAC_common_peak_set", cohort = "all_patients",
  cell_population = "all_valid_nuclei",
  method = paste0("ArchR addReproduciblePeakSet + MACS3 ", cfg$macs_version,
                  ", grouped by label-free preliminary clusters, ",
                  "sample-aware pseudo-replicates, reproducibility >= 2"),
  model = "none (feature construction)", inference = "descriptive",
  notes = "Built WITHOUT Gleason labels. Fixed feature space for all cross-patient DA.")
write_result_table(summ, "common_peak_set_summary", spec,
                   inputs = vapply(all_ids, path_sample_fragments, character(1)),
                   software_packages = c("ArchR", "GenomicRanges"))

# ---- Diagnostics -----------------------------------------------------------
pdf(path_qc("peakset_construction.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
cmp <- data.frame(sample_id = factor(cr$sample_id,
                                     levels = paste0("TU", sort(as.integer(sub("TU","",cr$sample_id))))),
                  cellranger = cr$n_peaks_cellranger)
print(ggplot(cmp, aes(x = sample_id, y = cellranger)) +
  geom_col(fill = "grey75", width = 0.7) +
  geom_hline(yintercept = length(pk), colour = "#B2182B", linewidth = 0.5) +
  annotate("text", x = 1, y = length(pk), hjust = 0, vjust = -0.6, size = 2.2,
           colour = "#B2182B",
           label = paste0("common peak set: ", format(length(pk), big.mark = ","))) +
  labs(x = NULL, y = "peaks",
       title = "Per-run CellRanger peak sets versus the common peak set",
       subtitle = "Per-run sets span 21,822-107,223 peaks and are never used for cross-patient tests") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))

print(ggplot(data.frame(w = width(pk)), aes(x = w)) +
  geom_histogram(bins = 60, fill = "grey70") +
  labs(x = "peak width (bp)", y = "peaks", title = "Common peak set width distribution") +
  theme_publication())

ctab <- as.data.frame(tab)
names(ctab) <- c("cluster", "sample_id", "n")
print(ggplot(ctab, aes(x = sample_id, y = cluster, fill = log10(n + 1))) +
  geom_tile() + scale_fill_viridis_c(option = "mako") +
  labs(x = NULL, y = "preliminary cluster", fill = "log10(n+1)",
       title = "Patient composition of the preliminary clusters used for peak calling",
       subtitle = "Clusters carried by a single patient cannot produce reproducible peaks") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()

saveArchRProject(proj, outputDirectory = proj_dir, load = FALSE)

# ---- Blinding assertion ----------------------------------------------------
stopifnot(!any(c("gleason_group","gleason_sum","self_reported_race") %in% names(proj@cellColData)))
message("\nBlinding assertion passed: no clinical variable entered peak construction.")
message("\n--- Common peak set ---")
print(summ, row.names = FALSE)
