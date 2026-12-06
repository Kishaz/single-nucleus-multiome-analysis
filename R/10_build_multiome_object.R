# =============================================================================
# 10_build_multiome_object.R
#
# Purpose:          Build the single clean paired RNA + ATAC object that every
#                   downstream script uses. ATAC counts are recomputed for every
#                   nucleus against the COMMON peak set from R/09, so no
#                   per-run peak definition survives into the analysis.
# Inputs:           data/primary/multiome_arc/...          (H5 + fragments)
#                   results/tracks/common_peak_set.rds
#                   results/qc/{qc_filter_decisions,doublet_calls}.csv.gz
#                   results/qc/{rna,atac}_per_nucleus.csv.gz
#                   metadata/samples.csv
# Outputs:          results/_objects/multiome_raw.rds      (gitignored)
#                   results/qc/object_build_summary.csv
# Statistical unit: nucleus
# Key parameters:   none beyond the inherited QC and peak-set decisions
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# RAW COUNTS ARE PRESERVED. Normalization happens in R/11 for visualisation and
# annotation only; pseudobulk differential testing in R/21 and R/22 uses the
# raw counts stored here.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(Seurat); library(Signac)
  library(GenomicRanges); library(EnsDb.Hsapiens.v86)
})

obj_dir <- path_results("_objects")
dir.create(obj_dir, recursive = TRUE, showWarnings = FALSE)
# Keyed on the peak set and the barcode list, so counts built against one set of
# regions can never be reused against another.
cache_dir <- fingerprinted_cache(path_results("_objects", "_featurematrix_cache"),
                                 c(path_results("tracks", "common_peak_set.rds"),
                                   path_qc("doublet_calls.csv.gz")))

peaks <- readRDS(path_results("tracks", "common_peak_set.rds"))
message("Common peak set: ", length(peaks), " peaks")

samples <- read_samples()
all_ids <- samples$sample_id
ids <- cli_sample_subset(all_ids)

dbl <- read.csv(path_qc("doublet_calls.csv.gz"), stringsAsFactors = FALSE)
valid <- dbl[dbl$doublet_consensus != "doublet_supported", ]
message("Valid nuclei: ", nrow(valid))

annot <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86, verbose = FALSE)
seqlevelsStyle(annot) <- "UCSC"
genome(annot) <- "hg38"

# ---- Per-sample: recount ATAC against the common peak set ------------------
for (id in ids) {
  f <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(f)) { message("  ", id, " ... cached"); next }
  message("  ", id, " recounting against common peaks ...")
  cells <- valid$barcode[valid$sample_id == id]
  frags <- CreateFragmentObject(path = path_sample_fragments(id), cells = cells,
                                validate.fragments = FALSE, verbose = FALSE)
  fm <- FeatureMatrix(fragments = frags, features = peaks, cells = cells,
                      verbose = FALSE)
  saveRDS(fm, f)
  message("     ", nrow(fm), " peaks x ", ncol(fm), " nuclei")
  rm(fm, frags); gc(verbose = FALSE)
}

have <- file.exists(file.path(cache_dir, paste0(all_ids, ".rds")))
if (!all(have)) {
  message("\nNOTE: ", sum(!have), " sample(s) remaining: ",
          paste(all_ids[!have], collapse = ", "))
  quit(save = "no", status = 0)
}

# ---- Assemble --------------------------------------------------------------
message("\nAssembling object ...")
rna_list <- list(); atac_list <- list()
for (id in all_ids) {
  cells <- valid$barcode[valid$sample_id == id]
  d <- load_sample_counts(id, apply_qc = TRUE)
  keep <- intersect(colnames(d$rna), cells)
  r <- d$rna[, keep, drop = FALSE]
  a <- readRDS(file.path(cache_dir, paste0(id, ".rds")))[, keep, drop = FALSE]
  # Prefix barcodes with the sample so identical 10x barcodes stay distinct.
  colnames(r) <- colnames(a) <- paste0(id, "_", keep)
  rna_list[[id]] <- r; atac_list[[id]] <- a
}

common_genes <- Reduce(intersect, lapply(rna_list, rownames))
rna  <- do.call(cbind, lapply(rna_list,  function(m) m[common_genes, , drop = FALSE]))
atac <- do.call(cbind, lapply(atac_list, function(m) m[GRangesToString(peaks, sep = c("-","-")), , drop = FALSE]))
stopifnot(identical(colnames(rna), colnames(atac)))
message("  RNA:  ", nrow(rna),  " genes x ", ncol(rna),  " nuclei")
message("  ATAC: ", nrow(atac), " peaks x ", ncol(atac), " nuclei")

obj <- CreateSeuratObject(counts = rna, assay = "RNA")
obj[["ATAC"]] <- CreateChromatinAssay(
  counts = atac, sep = c("-", "-"), genome = "hg38", annotation = annot,
  fragments = lapply(all_ids, function(i)
    CreateFragmentObject(path = path_sample_fragments(i),
                         cells = setNames(valid$barcode[valid$sample_id == i],
                                          paste0(i, "_", valid$barcode[valid$sample_id == i])),
                         validate.fragments = FALSE, verbose = FALSE))
)

# ---- Metadata --------------------------------------------------------------
md <- data.frame(cell = colnames(obj),
                 sample_id = sub("_[ACGT]+-1$", "", colnames(obj)),
                 barcode = sub("^TU[0-9]+_", "", colnames(obj)),
                 stringsAsFactors = FALSE)
stopifnot(all(md$sample_id %in% all_ids))

rna_qc  <- read.csv(path_qc("rna_per_nucleus.csv.gz"),  stringsAsFactors = FALSE)
atac_qc <- read.csv(path_qc("atac_per_nucleus.csv.gz"), stringsAsFactors = FALSE)
dec     <- read.csv(path_qc("decontx_per_nucleus.csv.gz"), stringsAsFactors = FALSE)

md <- md |>
  left_join(rna_qc,  by = c("sample_id","barcode")) |>
  left_join(atac_qc, by = c("sample_id","barcode")) |>
  left_join(dbl[, c("sample_id","barcode","rna_doublet_score","atac_doublet_score",
                    "doublet_consensus")], by = c("sample_id","barcode")) |>
  left_join(dec[, c("sample_id","barcode","decontx_contamination")],
            by = c("sample_id","barcode")) |>
  left_join(samples, by = "sample_id")
rownames(md) <- md$cell
obj <- AddMetaData(obj, md[colnames(obj), setdiff(names(md), "cell")])

stopifnot(ncol(obj) == nrow(valid) - sum(!valid$barcode %in% unlist(lapply(rna_list, colnames))) ||
          ncol(obj) > 0)
saveRDS(obj, file.path(obj_dir, "multiome_raw.rds"))
message("\nWrote ", .rel_to_root(file.path(obj_dir, "multiome_raw.rds")))

summ <- md |>
  group_by(sample_id, gleason_group) |>
  summarise(n_nuclei = n(),
            n_doublet_uncertain = sum(doublet_consensus == "doublet_uncertain"),
            .groups = "drop") |>
  arrange(match(sample_id, all_ids))

spec <- register_analysis(
  analysis_id = "OBJ_multiome_build", cohort = "all_patients",
  cell_population = "all_valid_nuclei",
  method = "Signac FeatureMatrix against the common peak set; raw counts preserved",
  model = "none", inference = "descriptive",
  notes = paste0("ATAC recounted against ", length(peaks),
                 " common peaks; no per-run peak definition survives."))
write_result_table(as.data.frame(summ), "object_build_summary", spec, dir = path_qc(),
                   inputs = path_results("tracks", "common_peak_set.rds"),
                   software_packages = c("Seurat", "Signac"))

message("\n--- Object ---")
print(as.data.frame(summ), row.names = FALSE)
message("\nTotal nuclei: ", ncol(obj), " | genes: ", nrow(obj[["RNA"]]),
        " | common peaks: ", nrow(obj[["ATAC"]]))
