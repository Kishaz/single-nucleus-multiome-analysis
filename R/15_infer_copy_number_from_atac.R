# =============================================================================
# 15_infer_copy_number_from_atac.R
#
# Purpose:          An independent attempt to identify malignant epithelial
#                   nuclei, from the chromatin rather than the transcriptome.
#                   Copy-scAT infers arm-level copy number from the depth of ATAC
#                   fragments along the genome; its calls are compared with the
#                   two expression-based callers of R/14.
# Inputs:           results/_objects/multiome_final.rds (nuclei and labels)
#                   data/primary/multiome_arc/<ID>_arc/.../atac_fragments.tsv.gz
#                   data/references/copyscat/ (hg38 chrom sizes, cytobands, CpG
#                     density; generated once with CopyscAT::generateReferences)
#                   results/investigations/malignancy_calls.csv (from R/14)
# Outputs:          results/investigations/atac_cnv_calls.csv
#                   results/investigations/atac_cnv_arm_frequencies.csv
#                   results/investigations/atac_cnv_concordance.csv
# Statistical unit: nucleus (calls); patient (concordance)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY
#   CopyKAT and SCEVAN agreed at close to chance level (median kappa 0.09). If
#   a caller working from an entirely different signal agrees with one of
#   them, malignant-cell identification may be rescued; if it agrees with
#   neither, the case for analyzing epithelium as annotated is stronger.
#
# METHOD
#   Copy-scAT 0.40 (github.com/spcdot/CopyscAT, commit 1a38162), following its
#   tutorial's "known normal cells" workflow. The input matrix reproduces the
#   package's own process_fragment_file.py exactly: for each nucleus, fragment
#   lengths (end - start - 1) are SUMMED into 1-Mb bins by fragment start, over
#   every chromosome of the reference genome file (a fragment COUNT matrix is
#   ~300-fold smaller and every bin then falls below the blacklist cutoff);
#   normalization and collapse to chromosome arms; arm-level centers computed
#   from the patient's own immune and stromal nuclei; mixture-model
#   clustering per arm with those nuclei as the normal reference; cleanup and
#   annotation with the tutorial's parameters.
#
#   annotateCNV4B (normal-referenced annotation) fails under current dplyr
#   (an if_else on a matrix), so annotateCNV4 is used; the normal nuclei still
#   set the baseline through computeCenters and identifyCNVClusters.
#
#   DEPARTURE FROM DEFAULTS: Copy-scAT drops nuclei with <= 10,000 fragments.
#   These nuclei are shallower (median about 6,300), so the minimum is 2,000;
#   calls on shallow nuclei are noisier, which the false-positive rate on the
#   reference nuclei makes visible.
#
# CALLING NUCLEI
#   Copy-scAT reports an estimated copy state per nucleus per chromosome arm.
#   Two rules turn that into a call, on autosomes only:
#   half_copy (diagnostic): an arm is altered when it differs from the median of
#     the patient's normal nuclei by at least half a copy; a nucleus is altered
#     when any arm is. With some forty arms and shallow nuclei this flags almost
#     every normal nucleus, so it has no specificity; it is reported to show that.
#   calibrated (primary): an arm is altered when it lies outside the central 95%
#     of the patient's normal nuclei for that arm; a nucleus is altered when it
#     has at least k altered arms, where k is the smallest count reached by no
#     more than 5% of the patient's normal nuclei. The false-positive rate on the
#     reference nuclei is therefore fixed at <= 5% by construction, and the
#     epithelial rate is read against it. No expression-based call is used.
#
# CACHE
#   Copy-scAT's per-arm output is saved per patient with a stamp of the inputs
#   and parameters, so a change to the calling rules does not rerun it.
#
# DETERMINISM
#   Each patient runs in its own forked worker, seeded; Copy-scAT keeps its
#   settings in a package-level environment, which each fork holds separately.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

dir.create(path_investigations(), recursive = TRUE, showWarnings = FALSE)
.write_result_table_core <- write_result_table
write_result_table <- function(..., dir = path_investigations()) {
  .write_result_table_core(..., dir = dir)
}

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(GenomicRanges); library(CopyscAT); library(parallel)
})

REF <- path_references("copyscat")
ARM_SHIFT <- 0.5
MIN_FRAGMENTS <- 2000
N_WORKERS <- 4L
WORK <- path_investigations("_copyscat_work")
dir.create(WORK, recursive = TRUE, showWarnings = FALSE)

dict <- read.csv(path_metadata("cell_type_dictionary.csv"), stringsAsFactors = FALSE)
epithelial_types <- dict$cell_type[dict$broad_compartment == "epithelial"]
normal_types     <- dict$cell_type[dict$broad_compartment %in% c("immune", "stromal")]

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
nuclei <- data.frame(cell = colnames(obj), sample_id = obj$sample_id,
                     cell_type = obj$cell_type_reviewed, stringsAsFactors = FALSE)
rm(obj); invisible(gc(verbose = FALSE))
nuclei$barcode <- sub("^[^_]+_", "", nuclei$cell)
nuclei$role <- ifelse(nuclei$cell_type %in% epithelial_types, "epithelial",
               ifelse(nuclei$cell_type %in% normal_types, "normal", "other"))

sizes <- read.delim(file.path(REF, "hg38_chrom_sizes.tsv"), header = FALSE,
                    col.names = c("chrom", "length"), stringsAsFactors = FALSE)
# Bin layout of process_fragment_file.py: every chromosome in the genome file,
# in file order, bins 0 .. floor(length / 1e6), named <chrom>_<start>.
bin_index <- do.call(rbind, lapply(seq_len(nrow(sizes)), function(i)
  data.frame(chrom = sizes$chrom[i], bin = 0:floor(sizes$length[i] / 1e6))))
bin_index$name <- paste0(bin_index$chrom, "_", bin_index$bin * 1e6)
bin_index$col <- seq_len(nrow(bin_index))

count_bins <- function(id, barcodes) {
  f <- data.table::fread(cmd = sprintf("gzip -dc %s | grep -v '^#'",
                                       shQuote(path_sample_fragments(id))),
                         sep = "\t", header = FALSE, select = 1:4,
                         col.names = c("chrom", "start", "end", "barcode"))
  f <- f[f$barcode %in% barcodes & f$chrom %in% sizes$chrom, ]
  n_frag <- table(f$barcode)
  keep <- names(n_frag)[n_frag > MIN_FRAGMENTS]
  f <- f[f$barcode %in% keep, ]
  f$bin <- f$start %/% 1e6
  agg <- f[, list(bp = sum(end - start - 1)), by = c("barcode", "chrom", "bin")]
  agg$col <- bin_index$col[match(paste(agg$chrom, agg$bin), paste(bin_index$chrom, bin_index$bin))]
  m <- Matrix::sparseMatrix(i = match(agg$barcode, keep), j = agg$col, x = agg$bp,
                            dims = c(length(keep), nrow(bin_index)),
                            dimnames = list(keep, bin_index$name))
  as.data.frame(as.matrix(m))
}

PARAM_STAMP <- paste("CopyscAT", as.character(packageVersion("CopyscAT")), "min_fragments",
                     MIN_FRAGMENTS, "tutorial-known-normal-v1", sep = "|")

run_patient <- function(id) {
  set.seed(PROJECT_SEED)
  n <- nuclei[nuclei$sample_id == id & nuclei$role != "other", ]
  stamp <- paste(PARAM_STAMP, digest::digest(sort(paste(n$barcode, n$role))), sep = "|")
  cache_file <- file.path(WORK, id, "copyscat_result.rds")
  if (file.exists(cache_file)) {
    cached <- readRDS(cache_file)
    if (identical(cached$stamp, stamp)) return(cached)
  }
  input <- count_bins(id, n$barcode)

  initialiseEnvironment(genomeFile = file.path(REF, "hg38_chrom_sizes.tsv"),
                        cytobandFile = file.path(REF, "hg38_1e+06_cytoband_densities_granges.tsv"),
                        cpgFile = file.path(REF, "hg38_1e+06_cpg_densities.tsv"),
                        binSize = 1e6, minFrags = MIN_FRAGMENTS, cellSuffix = c("-1", "-2"),
                        lowerTrim = 0.5, upperTrim = 0.8)
  dir.create(file.path(WORK, id), showWarnings = FALSE)
  setOutputFile(file.path(WORK, id), id)

  k <- normalizeMatrixN(input, logNorm = FALSE, maxZero = 2000, imputeZeros = FALSE,
                        blacklistProp = 0.8, blacklistCutoff = 125, dividingFactor = 1,
                        upperFilterQuantile = 0.95)
  col <- collapseChrom3N(k, summaryFunction = cutAverage, binExpand = 1,
                         minimumChromValue = 100, logTrans = FALSE, tssEnrich = 1,
                         logBase = 2, minCPG = 300, powVal = 0.73)
  col <- filterCells(col, minimumSegments = 40, minDensity = 0.1)
  kept <- setdiff(colnames(col), "chrom")
  normals <- intersect(n$barcode[n$role == "normal"], kept)
  if (length(normals) < 25) {
    return(list(id = id, status = paste("too few normal nuclei after filtering:", length(normals))))
  }
  mi <- computeCenters(col |> dplyr::select(chrom, dplyr::all_of(normals)),
                       summaryFunction = cutAverage)
  cand <- identifyCNVClusters(col, mi, useDummyCells = TRUE, propDummy = 0.25, minMix = 0.01,
                              deltaMean = 0.03, deltaBIC2 = 0.25, bicMinimum = 0.1,
                              subsetSize = 800, fakeCellSD = 0.09, uncertaintyCutoff = 0.65,
                              summaryFunction = cutAverage, maxClust = 4, mergeCutoff = 3,
                              IQRCutoff = 0.25, medianQuantileCutoff = -1, normalCells = normals)
  clean <- clusterCNV(initialResultList = cand, medianIQR = cand[[3]], minDiff = 1.0)
  fin <- annotateCNV4(clean, saveOutput = FALSE, outputSuffix = "clean_cnv", sdCNV = 0.6,
                      filterResults = TRUE, filterRange = 0.4)
  result <- list(id = id, status = "ok", arms = fin[[3]], n_input = nrow(n),
                 n_min_fragments = nrow(input), n_kept = length(kept),
                 normals = normals, roles = n, stamp = stamp)
  saveRDS(result, cache_file)
  result
}

ids <- read_samples()$sample_id
message("Copy-scAT on ", length(ids), " patients, ", N_WORKERS, " workers ...")
t0 <- Sys.time()
out <- mclapply(ids, function(id) tryCatch(run_patient(id),
                  error = function(e) list(id = id, status = paste("error:", conditionMessage(e)))),
                mc.cores = N_WORKERS, mc.preschedule = FALSE)
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

call_nuclei <- function(a, normals) {
  x <- as.matrix(a)
  nm <- x[intersect(normals, rownames(x)), , drop = FALSE]
  half <- abs(sweep(x, 2, apply(nm, 2, median), "-")) >= ARM_SHIFT
  lo <- apply(nm, 2, quantile, 0.025); hi <- apply(nm, 2, quantile, 0.975)
  cal <- sweep(x, 2, lo, "<") | sweep(x, 2, hi, ">")
  n_norm <- rowSums(cal[rownames(nm), , drop = FALSE])
  k <- which(vapply(seq_len(ncol(x)), function(k) mean(n_norm >= k) <= 0.05, logical(1)))[1]
  list(half = half, cal = cal, k = k)
}

calls <- list(); arm_freq <- list(); status <- list()
for (o in out) {
  status[[o$id]] <- data.frame(sample_id = o$id, status = o$status,
                               n_nuclei_input = o$n_input %||% NA_integer_,
                               n_nuclei_above_min_fragments = o$n_min_fragments %||% NA_integer_,
                               n_nuclei_after_filtering = o$n_kept %||% NA_integer_,
                               n_normal_reference = length(o$normals))
  if (o$status != "ok" || is.null(o$arms) || !nrow(o$arms)) next
  a <- o$arms
  rownames(a) <- a$rowname; a$rowname <- NULL
  a <- a[, !grepl("^chr(X|Y)", colnames(a)), drop = FALSE]
  cn <- call_nuclei(a, o$normals)
  status[[o$id]]$calibrated_k_arms <- cn$k
  role <- o$roles$role[match(rownames(a), o$roles$barcode)]
  cell <- o$roles$cell[match(rownames(a), o$roles$barcode)]
  n_cal <- rowSums(cn$cal)
  calls[[o$id]] <- data.frame(
    sample_id = o$id, cell = cell, role = role,
    n_arms_outside_normal_range = n_cal, calibrated_k = cn$k,
    atac_cnv_call = ifelse(n_cal >= cn$k, "altered", "not_altered"),
    n_arms_half_copy = rowSums(cn$half),
    atac_cnv_call_half_copy = ifelse(rowSums(cn$half) > 0, "altered", "not_altered"),
    arms_outside_normal_range = apply(cn$cal, 1, function(x) paste(colnames(cn$cal)[x], collapse = ";")))
  pct <- function(m, r) round(100 * colMeans(m[role == r, , drop = FALSE]), 1)
  arm_freq[[o$id]] <- data.frame(sample_id = o$id, arm = colnames(cn$cal),
                                 pct_epithelial_outside_normal_range = pct(cn$cal, "epithelial"),
                                 pct_normal_outside_normal_range = pct(cn$cal, "normal"),
                                 pct_epithelial_half_copy = pct(cn$half, "epithelial"),
                                 pct_normal_half_copy = pct(cn$half, "normal"))
}
calls_tbl <- bind_rows(calls); arm_tbl <- bind_rows(arm_freq); status_tbl <- bind_rows(status)
print(status_tbl, row.names = FALSE)

# ---- Concordance with the expression-based callers -----------------------------------
kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  a <- a[ok]; b <- b[ok]
  po <- mean(a == b)
  pe <- mean(a) * mean(b) + (1 - mean(a)) * (1 - mean(b))
  c(n = length(a), observed = po, chance = pe, kappa = if (pe < 1) (po - pe) / (1 - pe) else NA_real_)
}
rna <- read.csv(path_investigations("malignancy_calls.csv"), stringsAsFactors = FALSE)
both <- merge(calls_tbl, rna[, c("cell", "copykat_call", "scevan_call")], by = "cell")
both <- both[both$role == "epithelial", ]
conc <- bind_rows(lapply(split(both, both$sample_id), function(d) {
  atac <- d$atac_cnv_call == "altered"
  ck <- ifelse(d$copykat_call %in% c("malignant", "nonmalignant"), d$copykat_call == "malignant", NA)
  sv <- ifelse(d$scevan_call %in% c("malignant", "nonmalignant"), d$scevan_call == "malignant", NA)
  k1 <- kappa(atac, ck); k2 <- kappa(atac, sv)
  nrm <- calls_tbl[calls_tbl$sample_id == d$sample_id[1] & calls_tbl$role == "normal", ]
  data.frame(sample_id = d$sample_id[1], n_epithelial = nrow(d),
             pct_epithelial_atac_altered = round(100 * mean(atac), 1),
             pct_normal_atac_altered = round(100 * mean(nrm$atac_cnv_call == "altered"), 1),
             pct_epithelial_half_copy_rule = round(100 * mean(d$atac_cnv_call_half_copy == "altered"), 1),
             pct_normal_half_copy_rule = round(100 * mean(nrm$atac_cnv_call_half_copy == "altered"), 1),
             kappa_atac_vs_copykat = round(k1[["kappa"]], 3),
             kappa_atac_vs_scevan = round(k2[["kappa"]], 3),
             observed_agreement_copykat = round(100 * k1[["observed"]], 1),
             observed_agreement_scevan = round(100 * k2[["observed"]], 1))
}))
conc <- merge(status_tbl, conc, by = "sample_id", all.x = TRUE)

spec <- register_analysis(
  analysis_id = "MAL_atac_copy_number", cohort = "all_patients",
  cell_population = "epithelial nuclei; immune and stromal nuclei as reference",
  method = paste0("Copy-scAT 0.40 (commit 1a38162), known-normal workflow, nuclei with > ",
                  MIN_FRAGMENTS, " fragments. Primary call calibrated on the patient's normal ",
                  "nuclei (arm outside their central 95%; at least k such arms, k set so that ",
                  "<= 5% of normal nuclei are called); diagnostic call: any arm >= ",
                  ARM_SHIFT, " copies from the normal median"),
  model = "none", inference = "descriptive",
  notes = paste0("annotateCNV4 used because annotateCNV4B fails under current dplyr. ",
                 "pct_normal_atac_altered is the false-positive rate on reference nuclei."))
write_result_table(calls_tbl, "atac_cnv_calls", spec, software_packages = c("CopyscAT", "Signac"))
write_result_table(arm_tbl, "atac_cnv_arm_frequencies", spec, software_packages = "CopyscAT")
write_result_table(conc, "atac_cnv_concordance", spec, software_packages = "CopyscAT")
print(conc, row.names = FALSE)
