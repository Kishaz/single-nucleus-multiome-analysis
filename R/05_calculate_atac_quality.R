# =============================================================================
# 05_calculate_atac_quality.R
#
# Purpose:          Recompute ATAC quality metrics for every nucleus DIRECTLY
#                   FROM THE FRAGMENT FILES, per sample and independently.
#                   Metrics only - no thresholds, no clinical labels.
# Inputs:           data/primary/multiome_arc/.../atac_fragments.tsv.gz (+ .tbi)
#                   .../filtered_feature_bc_matrix.h5   (per-run peaks, FRiP only)
#                   data/references/blacklist/hg38-blacklist.v2.bed
# Outputs:          results/qc/atac_per_nucleus.csv.gz
#                   results/qc/atac_summary_by_sample.csv
#                   results/qc/<ID>_atac_qc.pdf
#                   results/qc/atac_qc_all_samples.pdf
# Statistical unit: nucleus for metrics; sample for the summary table
# Key parameters:   TSS flank 1000 bp; nucleosome region 147-294 bp
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# NOTE ON FRiP: CellRanger's peak matrix counts Tn5 insertions (cut sites), two per
# fragment, so FRiP is insertions in peaks over twice the fragments. Dividing by
# fragments alone, as this script once did, doubled it (values up to 2); no nucleus
# was excluded on it and every comparison that used it was a ratio or a rank, so
# no result changed.
# FRiP is also computed against each run's OWN CellRanger peaks, because that
# is the only peak set available at this stage. It is therefore a DIAGNOSTIC of
# signal-to-background within a sample, and is NOT comparable across samples
# (per-run peak counts differ 4.9-fold). Cross-patient accessibility uses the
# common peak set built in R/09. Signac guidance treats low FRiP (~<0.15) as a
# warning signal rather than a universal per-nucleus exclusion rule.
#
# BLINDING: this script never reads gleason_group. See plan section 8.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(Seurat); library(Signac)
  library(GenomicRanges); library(GenomeInfoDb)
  library(EnsDb.Hsapiens.v86)
})

ids <- read_samples()$sample_id
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli)) {
  stopifnot(all(cli %in% ids))
  ids <- cli   # chunked execution; the cache makes the final assembly complete
}
message("Computing ATAC QC for ", length(ids), " samples")
message("Blinded: gleason_group is not read by this script.\n")

# ---- Annotation (built once, reused) --------------------------------------
message("Building hg38 gene annotation from EnsDb.Hsapiens.v86 ...")
annot <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86, verbose = FALSE)
seqlevelsStyle(annot) <- "UCSC"
genome(annot) <- "hg38"

blacklist <- rtracklayer::import(path_references("blacklist", "hg38-blacklist.v2.bed"))
seqlevelsStyle(blacklist) <- "UCSC"
message("  annotation: ", length(annot), " features; blacklist: ",
        length(blacklist), " regions\n")

std_chr <- paste0("chr", c(1:22, "X", "Y"))

# Resumable: each sample's metrics are cached, so an interrupted run resumes
# where it stopped instead of recomputing TSS enrichment for finished samples.
# Keyed on this script and the settings (fingerprinted_cache() adds both): the
# metric definitions live here, so a changed definition must not be answered from
# a cache built with the old one (a sample-keyed cache would have kept the
# doubled FRiP after it was fixed).
cache_dir <- fingerprinted_cache(path_qc("_atac_cache"))

per_nucleus <- list(); per_sample <- list()

for (id in ids) {
  cache_f <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(cache_f)) {
    cached <- readRDS(cache_f)
    per_nucleus[[id]] <- cached$per_nucleus
    per_sample[[id]]  <- cached$per_sample
    message("  ", id, " ... cached (", nrow(cached$per_nucleus), " nuclei)")
    next
  }
  message("  ", id, " ...")
  h5   <- path_sample_h5(id)
  frag <- path_sample_fragments(id)

  x     <- Read10X_h5(h5)
  peaks <- x[["Peaks"]]
  cells <- colnames(peaks)

  # Restrict the per-run peak matrix to standard chromosomes for the FRiP
  # diagnostic; rownames are "chr-start-end".
  # CellRanger-ARC peak IDs are "chr:start-end" (verified in R/03), so the
  # Signac separator pair is c(":", "-"), not c("-", "-").
  pk_chr <- sub(":.*$", "", rownames(peaks))
  peaks_std <- peaks[pk_chr %in% std_chr, , drop = FALSE]

  gr <- StringToGRanges(rownames(peaks_std), sep = c(":", "-"))
  chrom <- CreateChromatinAssay(
    counts     = peaks_std,
    sep        = c(":", "-"),
    fragments  = frag,
    annotation = annot,
    genome     = "hg38",
    min.cells  = 0, min.features = 0
  )
  obj <- CreateSeuratObject(counts = chrom, assay = "ATAC")

  # --- Metrics computed from the fragment file ---
  obj <- NucleosomeSignal(obj, verbose = FALSE)
  obj <- TSSEnrichment(obj, fast = TRUE, verbose = FALSE)

  # Total fragments and fraction in peaks, from the fragment file directly.
  tf <- CountFragments(fragments = frag, cells = cells, verbose = FALSE)
  rownames(tf) <- tf$CB
  total_frag <- tf[cells, "frequency_count"]
  # Insertions (cut sites) in peaks: the peak matrix counts both ends of a fragment.
  in_peaks   <- Matrix::colSums(peaks_std)

  # Blacklist fraction: reads in blacklist peaks / reads in peaks.
  bl_hit <- queryHits(findOverlaps(gr, blacklist))
  bl_frac <- if (length(bl_hit)) {
    Matrix::colSums(peaks_std[unique(bl_hit), , drop = FALSE]) / pmax(in_peaks, 1)
  } else rep(0, length(cells))

  # Mitochondrial fragment fraction, from the per-run peak rownames.
  mt_rows <- grep("^chrM", rownames(peaks))
  mt_frac <- if (length(mt_rows)) {
    Matrix::colSums(peaks[mt_rows, , drop = FALSE]) / pmax(Matrix::colSums(peaks), 1)
  } else rep(0, length(cells))

  d <- data.frame(
    sample_id                    = id,
    barcode                      = cells,
    total_fragments              = as.numeric(total_frag),
    insertions_in_peaks          = as.numeric(in_peaks),
    fraction_in_peaks            = as.numeric(in_peaks) / pmax(2 * as.numeric(total_frag), 1),
    TSS_enrichment               = as.numeric(obj$TSS.enrichment[cells]),
    nucleosome_signal            = as.numeric(obj$nucleosome_signal[cells]),
    blacklist_fraction           = as.numeric(bl_frac),
    mitochondrial_fragment_fraction = as.numeric(mt_frac),
    stringsAsFactors             = FALSE
  )
  per_nucleus[[id]] <- d

  q <- function(v, p) as.numeric(quantile(v, p, na.rm = TRUE))
  per_sample[[id]] <- data.frame(
    sample_id = id, n_nuclei = nrow(d),
    n_peaks_cellranger      = nrow(peaks),
    n_peaks_standard_chr    = nrow(peaks_std),
    median_total_fragments  = median(d$total_fragments),
    q05_total_fragments     = q(d$total_fragments, .05),
    median_TSS_enrichment   = median(d$TSS_enrichment, na.rm = TRUE),
    q05_TSS_enrichment      = q(d$TSS_enrichment, .05),
    median_nucleosome_signal= median(d$nucleosome_signal, na.rm = TRUE),
    q95_nucleosome_signal   = q(d$nucleosome_signal, .95),
    median_FRiP             = median(d$fraction_in_peaks, na.rm = TRUE),
    pct_nuclei_FRiP_lt15    = 100 * mean(d$fraction_in_peaks < settings$qc$frip_warning_threshold, na.rm = TRUE),
    median_blacklist_frac   = median(d$blacklist_fraction, na.rm = TRUE),
    median_mito_frag_frac   = median(d$mitochondrial_fragment_fraction, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  saveRDS(list(per_nucleus = d, per_sample = per_sample[[id]]), cache_f)
  message(sprintf("     n=%5d  medFrag=%7.0f  medTSS=%5.2f  medNucSig=%5.2f  medFRiP=%.3f",
                  nrow(d), median(d$total_fragments), median(d$TSS_enrichment, na.rm = TRUE),
                  median(d$nucleosome_signal, na.rm = TRUE),
                  median(d$fraction_in_peaks, na.rm = TRUE)))
  rm(obj, chrom, peaks, peaks_std, x); gc(verbose = FALSE)
}

# Assemble from the complete cache, so a chunked run still writes full outputs.
all_ids <- read_samples()$sample_id
cached_all <- file.exists(file.path(cache_dir, paste0(all_ids, ".rds")))
if (!all(cached_all)) {
  message("\nNOTE: ", sum(!cached_all), " sample(s) not yet computed: ",
          paste(all_ids[!cached_all], collapse = ", "),
          "\nRerun this script (optionally with those sample IDs as arguments) to finish.")
  quit(save = "no", status = 0)
}
for (id in all_ids) {
  if (is.null(per_nucleus[[id]])) {
    cached <- readRDS(file.path(cache_dir, paste0(id, ".rds")))
    per_nucleus[[id]] <- cached$per_nucleus; per_sample[[id]] <- cached$per_sample
  }
}
per_nucleus <- per_nucleus[all_ids]; per_sample <- per_sample[all_ids]
ids <- all_ids
pn <- bind_rows(per_nucleus); ps <- bind_rows(per_sample)
lvl <- paste0("TU", sort(as.integer(sub("^TU", "", ids))))
pn$sample_id <- factor(pn$sample_id, levels = lvl)
ps$sample_id <- factor(ps$sample_id, levels = lvl)

gz <- gzfile(path_qc("atac_per_nucleus.csv.gz"), "wt")
write.csv(pn, gz, row.names = FALSE); close(gz)
write.csv(ps, path_qc("atac_summary_by_sample.csv"), row.names = FALSE)

# ---- Per-patient reports --------------------------------------------------
for (id in lvl) {
  d <- pn[pn$sample_id == id, ]
  pdf(path_qc(paste0(id, "_atac_qc.pdf")), width = 7, height = 5, useDingbats = FALSE)
  op <- par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), cex = 0.7)
  hist(log10(pmax(d$total_fragments, 1)), breaks = 60, col = "grey80", border = "white",
       main = paste0(id, ": fragments/nucleus"), xlab = "log10 total_fragments")
  hist(d$TSS_enrichment, breaks = 60, col = "grey80", border = "white",
       main = "TSS enrichment", xlab = "TSS_enrichment")
  hist(d$nucleosome_signal[is.finite(d$nucleosome_signal)], breaks = 60,
       col = "grey80", border = "white", main = "Nucleosome signal", xlab = "nucleosome_signal")
  hist(d$fraction_in_peaks, breaks = 60, col = "grey80", border = "white",
       main = "FRiP (own-run peaks)", xlab = "fraction_in_peaks")
  abline(v = settings$qc$frip_warning_threshold, col = "red", lty = 2)
  plot(d$total_fragments, d$TSS_enrichment, log = "x", pch = 16, cex = 0.25,
       col = adjustcolor("grey20", 0.3), main = "Fragments vs TSS",
       xlab = "total_fragments", ylab = "TSS_enrichment")
  hist(d$blacklist_fraction, breaks = 60, col = "grey80", border = "white",
       main = "Blacklist fraction", xlab = "blacklist_fraction")
  par(op); dev.off()
}
message("\nWrote ", length(lvl), " per-patient ATAC QC reports")

pdf(path_qc("atac_qc_all_samples.pdf"), width = 7.2, height = 8, useDingbats = FALSE)
print(qc_violin(pn, "total_fragments", log10 = TRUE, ylab = "total fragments (log10)",
                title = "ATAC fragments per nucleus, by patient"))
print(qc_violin(pn, "TSS_enrichment", ylab = "TSS enrichment",
                title = "TSS enrichment per nucleus, by patient"))
print(qc_violin(pn, "nucleosome_signal", ylab = "nucleosome signal",
                title = "Nucleosome signal per nucleus, by patient"))
print(qc_violin(pn, "fraction_in_peaks", ylab = "FRiP",
                threshold = settings$qc$frip_warning_threshold,
                title = "FRiP per nucleus (own-run peaks; NOT comparable across patients)"))
dev.off()

spec <- register_analysis(
  analysis_id = "QC_atac_per_sample", cohort = "all_patients",
  cell_population = "all_nuclei_prefilter",
  method = "Recomputed from CellRanger-ARC fragment files (Signac)",
  model = "none (descriptive)", inference = "descriptive",
  notes = "Blind to Gleason status. FRiP uses per-run peaks and is within-sample only.")
write_result_table(as.data.frame(ps), "qc_atac_summary_by_sample", spec,
                   dir = path_qc(),
                   inputs = c(vapply(ids, path_sample_fragments, character(1)),
                              path_references("blacklist", "hg38-blacklist.v2.bed")),
                   software_packages = c("Signac", "Seurat", "GenomicRanges"))

message("\n--- ATAC QC summary ---")
print(as.data.frame(ps[, c("sample_id","n_nuclei","median_total_fragments",
                           "median_TSS_enrichment","median_nucleosome_signal",
                           "median_FRiP","pct_nuclei_FRiP_lt15")]),
      row.names = FALSE, digits = 4)
