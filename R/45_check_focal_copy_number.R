# =============================================================================
# 45_check_focal_copy_number.R
#
# Purpose:          Whether the lower accessibility of the ADIRF element in
#                   Gleason 4+3 luminal nuclei is loss of DNA copies rather
#                   than regulation. The element lies 0.9 Mb from PTEN, whose
#                   focal deletion is the commonest grade-associated copy
#                   change in prostate cancer, and R/15 resolves 10q only at
#                   arm level.
# Inputs:           results/_objects/multiome_final.rds (nuclei and labels)
#                   data/primary/multiome_arc/<ID>_arc/.../atac_fragments.tsv.gz
#                   results/tracks/common_peak_set.bed
#                   metadata/cell_type_dictionary.csv
#                   results/tables/da_pseudobulk_luminal_epithelial_KLK3.csv
# Outputs:          results/tables/candidate_region_focal_copy_number.csv
#                   results/tables/candidate_region_copy_number_windows.csv
#                   results/tables/candidate_region_copy_profile_10q23.csv
#                   results/tables/da_copy_number_confounding_10q23.csv
#                   results/tables/da_copy_number_confounding_summary.csv
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-15
#
# WHY
#   The arm-level call of R/15 cannot see a deletion a megabase wide. ADIRF is
#   at chr10:86.97 Mb and PTEN at 87.86 Mb, so an interstitial 10q23 loss of
#   the size usually seen in prostate cancer could remove both and produce the
#   accessibility difference without any change in regulation. Nothing in the
#   analysis so far excludes that.
#
# METHOD
#   ATAC fragments falling OUTSIDE called peaks stand in for DNA copy number:
#   background insertions scale with the number of copies and are little
#   affected by regulatory state. Peaks are padded by 250 bp on each side
#   before a fragment is called off-peak. Luminal (KLK3) nuclei are pooled per
#   patient; each 50-kb bin's share of that patient's chr10 off-peak fragments
#   is divided by the cohort median share for that bin. Immune and stromal
#   nuclei of the same tumors are the negative control: germline DNA, so a
#   flat profile is the expected result and a sloped one would mean the proxy
#   is measuring something else.
#
#   The same profile then reads the differential-accessibility table across
#   10q23. Every peak in 84-92 Mb is given the copy difference between the
#   groups at its own position, and its log fold change is regressed on that.
#   A region whose accessibility merely follows its copies has a slope near 1
#   and nothing left over; a regulated element sits off that line.
#
#   The element is the 6.5-kb cluster of peaks that drops in 4+3
#   (chr10:86,966,464-86,972,988), not the single 500-bp lead peak, so the
#   fold change here is smaller than the 6.5-fold reported for that peak. Its
#   accessibility is compared against the local DNA proxy in a 250-kb window
#   around it; the residual is what copy number does not explain.
#
# WHAT IT CHANGES
#   Peaks across 87-89 Mb are overwhelmingly lower in 4+3 and that is copy
#   number, not regulation. None of them is significant and none is a
#   candidate, so no result rests on them, but direction in this window must
#   not be read as a regulatory difference. The tables below mark them.
#
# LIMITS
#   Off-peak background is a proxy, not a measurement, and is not checked here
#   against an orthogonal assay. Luminal nuclei are pooled per patient, so
#   benign and malignant luminal cells are mixed and a subclonal deletion is
#   diluted. Bins are normalized to each patient's chr10 total, so a patient
#   with broader 10q loss has its focal deletions underestimated. A deletion
#   smaller than one 50-kb bin centered on the element would be missed.
#
# PORTED FROM
#   Grants/DuBose_2026/analysis/focal_deletion_check/focal_deletion_check.py,
#   run 2026-10-03. Every value in the three tables below was checked against
#   that script's output before this step was added to the pipeline.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Rsamtools); library(data.table)
})

CHROM      <- "chr10"
CHROM_LEN  <- 133797422L          # hg38
BIN        <- 50000L
PEAK_PAD   <- 250L                # a fragment within this of a peak is not background
ELEMENT    <- c(86966464L, 86972988L)   # the cluster of ADIRF-locus peaks lower in 4+3
LOCAL      <- c(86850000L, 87100000L)   # local DNA window around the element
PROFILE_MB <- c(84, 92)           # the 10q23 window the profile covers
DELETION_MB <- c(87, 89)          # where the 4+3 deletions fall, from the profile
SMOOTH     <- 5L                  # bins in the moving average

# Named windows across 10q23. The two controls sit far from any candidate and
# are there to show the proxy reads flat where nothing is expected.
WINDOWS <- data.frame(
  window = c("control 60-80 Mb", "84.0-86.7 Mb", "86.70-86.95 Mb (BMPR1A)",
             "86.95-87.00 Mb (ADIRF)", "87.0-87.5 Mb", "87.5-88.0 Mb (PTEN)",
             "88.0-88.7 Mb", "88.7-89.1 Mb (to FAS)", "89.1-92.0 Mb",
             "control 100-120 Mb"),
  from_mb = c(60, 84, 86.7, 86.95, 87.0, 87.5, 88.0, 88.7, 89.1, 100),
  to_mb   = c(80, 86.7, 86.95, 87.0, 87.5, 88.0, 88.7, 89.1, 92.0, 120),
  stringsAsFactors = FALSE)

# ---- nuclei -----------------------------------------------------------------
dict <- read.csv(path_metadata("cell_type_dictionary.csv"), stringsAsFactors = FALSE)
reference_types <- dict$cell_type[dict$broad_compartment %in% c("immune", "stromal")]

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
nuclei <- data.frame(cell = colnames(obj), sample_id = as.character(obj$sample_id),
                     cell_type = as.character(obj$cell_type_reviewed),
                     stringsAsFactors = FALSE)
rm(obj); invisible(gc(verbose = FALSE))
nuclei$barcode <- sub("^[^_]+_", "", nuclei$cell)
nuclei$role <- ifelse(nuclei$cell_type == "luminal_epithelial_KLK3", "luminal",
               ifelse(nuclei$cell_type %in% reference_types, "reference", NA_character_))
nuclei <- nuclei[!is.na(nuclei$role), c("sample_id", "barcode", "role")]

samples_tbl <- read.csv(path_metadata("samples.csv"), stringsAsFactors = FALSE)
GRADE <- setNames(sub("^gleason_", "", sub("plus", "+", samples_tbl$gleason_group)),
                  samples_tbl$sample_id)
SAMPLES <- samples_tbl$sample_id
REF_GRADE <- "3+4"                # the group every log2 ratio is taken against

# ---- peaks on this chromosome, padded ---------------------------------------
peaks <- data.table::fread(path_results("tracks", "common_peak_set.bed"),
                           select = 1:3, col.names = c("chrom", "start", "end"))
peaks <- peaks[chrom == CHROM]
ps <- sort(peaks$start - PEAK_PAD)
pe <- (peaks$end + PEAK_PAD)[order(peaks$start - PEAK_PAD)]

# The last peak whose padded start is at or before the midpoint, then a test
# that the midpoint is inside it. This is the Python bisect_right()-1 rule, kept
# as it was so that the two runs can be compared value for value.
in_peak <- function(mid) {
  i <- findInterval(mid, ps)
  i > 0L & mid <= pe[pmax(i, 1L)]
}

# ---- count fragments --------------------------------------------------------
n_bins <- CHROM_LEN %/% BIN + 1L
zeros  <- function() numeric(n_bins)
bg     <- list(luminal = setNames(lapply(SAMPLES, function(.) zeros()), SAMPLES),
               reference = setNames(lapply(SAMPLES, function(.) zeros()), SAMPLES))
lum_total <- setNames(numeric(length(SAMPLES)), SAMPLES)   # all luminal fragments
elem_n    <- setNames(numeric(length(SAMPLES)), SAMPLES)
local_n   <- setNames(numeric(length(SAMPLES)), SAMPLES)

region <- GenomicRanges::GRanges(CHROM, IRanges::IRanges(1L, CHROM_LEN))
for (s in SAMPLES) {
  tb  <- Rsamtools::TabixFile(path_sample_fragments(s))
  txt <- Rsamtools::scanTabix(tb, param = region)[[1]]
  f   <- data.table::fread(text = paste(txt, collapse = "\n"), sep = "\t",
                           header = FALSE, select = 1:4,
                           col.names = c("chrom", "start", "end", "barcode"))
  keep <- nuclei[nuclei$sample_id == s, ]
  f$role <- keep$role[match(f$barcode, keep$barcode)]
  f <- f[!is.na(role)]
  f[, mid := (start + end) %/% 2L]
  f[, bin := mid %/% BIN + 1L]                      # 1-based bin index
  f[, off := !in_peak(mid)]

  for (g in c("luminal", "reference")) {
    tally <- f[role == g & off, .N, by = bin]
    bg[[g]][[s]][tally$bin] <- tally$N
  }
  lum <- f[role == "luminal"]
  lum_total[s] <- nrow(lum)
  elem_n[s]  <- sum(lum$mid >= ELEMENT[1] & lum$mid <= ELEMENT[2])
  # elif in the source: a fragment already counted at the element is not
  # counted again in the local background
  local_n[s] <- sum(!(lum$mid >= ELEMENT[1] & lum$mid <= ELEMENT[2]) &
                    lum$off & lum$mid >= LOCAL[1] & lum$mid <= LOCAL[2])
  message("  ", s, ": ", nrow(lum), " luminal fragments on ", CHROM)
}

# ---- named windows, luminal and the germline control ------------------------
window_log2 <- function(group) {
  share <- t(vapply(SAMPLES, function(s) {
    v <- bg[[group]][[s]]
    vapply(seq_len(nrow(WINDOWS)), function(i) {
      lo <- as.integer(WINDOWS$from_mb[i] * 1e6 / BIN)   # Python slice [lo, hi)
      hi <- as.integer(WINDOWS$to_mb[i]   * 1e6 / BIN)
      sum(v[(lo + 1L):hi]) / sum(v)
    }, numeric(1))
  }, numeric(nrow(WINDOWS))))
  log2(share / rep(matrixStats::colMedians(share), each = nrow(share)))
}
windows_tbl <- do.call(rbind, lapply(c("luminal", "reference"), function(g) {
  L <- window_log2(g)
  data.frame(nuclei = ifelse(g == "luminal", "luminal", "immune_stromal_control"),
             window = rep(WINDOWS$window, each = length(SAMPLES)),
             sample_id = rep(SAMPLES, times = nrow(WINDOWS)),
             gleason_group = rep(GRADE[SAMPLES], times = nrow(WINDOWS)),
             log2_vs_cohort_median = round(as.vector(L), 2),
             stringsAsFactors = FALSE)
}))

# ---- the 50-kb profile across 10q23 -----------------------------------------
# A centered mean of five bins with zeros outside the chromosome, which is what
# numpy's convolve(mode = "same") does; the window is far from either edge.
box_mean <- function(v, k) {
  pad <- c(rep(0, k %/% 2), v, rep(0, k %/% 2))
  vapply(seq_along(v), function(i) mean(pad[i:(i + k - 1L)]), numeric(1))
}
lo_bin <- as.integer(PROFILE_MB[1] * 1e6 / BIN)
hi_bin <- as.integer(PROFILE_MB[2] * 1e6 / BIN)
smoothed <- t(vapply(SAMPLES, function(s) {
  v <- bg$luminal[[s]]
  box_mean(v / sum(v), SMOOTH)[(lo_bin + 1L):hi_bin]
}, numeric(hi_bin - lo_bin)))
profile <- log2(smoothed / rep(matrixStats::colMedians(smoothed), each = nrow(smoothed)))
profile_tbl <- data.frame(
  sample_id = rep(SAMPLES, times = ncol(profile)),
  gleason_group = rep(GRADE[SAMPLES], times = ncol(profile)),
  bin_mid_mb = rep(round((seq(lo_bin, hi_bin - 1L) + 0.5) * BIN / 1e6, 3),
                   each = length(SAMPLES)),
  log2_vs_cohort_median = round(as.vector(profile), 3),
  stringsAsFactors = FALSE)

# ---- the element against the DNA beneath it ---------------------------------
bg_total <- vapply(SAMPLES, function(s) sum(bg$luminal[[s]]), numeric(1))
e_share  <- elem_n[SAMPLES] / lum_total[SAMPLES]
b_share  <- local_n[SAMPLES] / bg_total[SAMPLES]
ref      <- SAMPLES[GRADE[SAMPLES] == REF_GRADE]
e_log2   <- log2(e_share / median(e_share[ref]))
b_log2   <- log2(b_share / median(b_share[ref]))

element_tbl <- data.frame(
  sample_id = SAMPLES,
  gleason_group = unname(GRADE[SAMPLES]),
  element_fragments = unname(elem_n[SAMPLES]),
  local_background_fragments = unname(local_n[SAMPLES]),
  element_log2_vs_3plus4_median = round(unname(e_log2), 2),
  local_background_log2_vs_3plus4_median = round(unname(b_log2), 2),
  residual_log2 = round(unname(e_log2 - b_log2), 2),
  stringsAsFactors = FALSE)

# ---- what the copy profile means for the accessibility table ----------------
# The peaks of 10q23 against the copy difference at their own position. The
# profile is in 50-kb bins, so a peak takes the bin its midpoint falls in.
da <- read.csv(path_tables("da_pseudobulk_luminal_epithelial_KLK3.csv"),
               stringsAsFactors = FALSE)
pos <- do.call(rbind, strsplit(da$peak, "-", fixed = TRUE))
da$chrom <- pos[, 1]
da$start <- as.integer(pos[, 2]); da$end <- as.integer(pos[, 3])
da$mid <- (da$start + da$end) %/% 2L

is43 <- GRADE[SAMPLES] == "4+3"; is34 <- GRADE[SAMPLES] == REF_GRADE
copy_diff <- colMeans(profile[is43, , drop = FALSE]) -
             colMeans(profile[is34, , drop = FALSE])
names(copy_diff) <- seq(lo_bin, hi_bin - 1L)

region <- da[da$chrom == CHROM &
             da$mid >= PROFILE_MB[1] * 1e6 & da$mid < PROFILE_MB[2] * 1e6, ]
region$bin <- region$mid %/% BIN
region$copy_log2_4plus3_minus_3plus4 <- round(unname(copy_diff[as.character(region$bin)]), 3)
region <- region[!is.na(region$copy_log2_4plus3_minus_3plus4), ]

fit <- stats::lm(logFC ~ copy_log2_4plus3_minus_3plus4, data = region)
slope <- unname(stats::coef(fit)[2])
region$logfc_predicted_from_copy <- round(slope * region$copy_log2_4plus3_minus_3plus4, 3)
region$logfc_residual <- round(region$logFC - region$logfc_predicted_from_copy, 3)
region$in_deletion_window <- region$mid >= DELETION_MB[1] * 1e6 &
                             region$mid < DELETION_MB[2] * 1e6

confounding_tbl <- data.frame(
  peak = region$peak, mid_mb = round(region$mid / 1e6, 4),
  in_deletion_window = region$in_deletion_window,
  logFC = round(region$logFC, 3), FDR = signif(region$FDR, 3),
  evidence = region$evidence,
  copy_log2_4plus3_minus_3plus4 = region$copy_log2_4plus3_minus_3plus4,
  logfc_predicted_from_copy = region$logfc_predicted_from_copy,
  logfc_residual = region$logfc_residual,
  stringsAsFactors = FALSE)
confounding_tbl <- confounding_tbl[order(confounding_tbl$mid_mb), ]

summarise_window <- function(d, name) data.frame(
  window = name, n_peaks = nrow(d),
  n_significant = sum(d$evidence == "significant"),
  pct_lower_in_4plus3 = round(100 * mean(d$logFC < 0), 1),
  mean_logfc = round(mean(d$logFC), 3),
  mean_copy_log2 = if ("copy_log2_4plus3_minus_3plus4" %in% names(d))
                     round(mean(d$copy_log2_4plus3_minus_3plus4), 3) else NA_real_,
  stringsAsFactors = FALSE)
confounding_summary <- rbind(
  summarise_window(confounding_tbl[confounding_tbl$in_deletion_window, ],
                   paste0(CHROM, ":", DELETION_MB[1], "-", DELETION_MB[2], " Mb (the deletions)")),
  summarise_window(confounding_tbl[!confounding_tbl$in_deletion_window, ],
                   paste0(CHROM, ":", PROFILE_MB[1], "-", PROFILE_MB[2],
                          " Mb outside the deletions")),
  summarise_window(transform(da[da$chrom == CHROM, ], copy_log2_4plus3_minus_3plus4 = NA_real_),
                   paste0(CHROM, ", every peak")),
  summarise_window(transform(da, copy_log2_4plus3_minus_3plus4 = NA_real_),
                   "every peak tested"))
confounding_summary$slope_logfc_per_copy_log2 <- c(round(slope, 3), NA, NA, NA)

message("  10q23: slope ", round(slope, 2), " logFC per log2 copy; ",
        sum(confounding_tbl$in_deletion_window), " peaks in the deletion window, ",
        confounding_summary$pct_lower_in_4plus3[1], "% lower in 4+3")

# ---- write ------------------------------------------------------------------
spec <- register_analysis(
  analysis_id = "CAND_focal_copy_number",
  cohort = "all_patients",
  comparison = "gleason_4plus3 vs gleason_3plus4",
  cell_population = "luminal epithelium (KLK3); immune and stromal nuclei as the germline control",
  method = paste0(
    "DNA copy proxy from ATAC fragments outside called peaks (peaks padded ",
    PEAK_PAD, " bp). Luminal nuclei pooled per patient; each ", BIN / 1000,
    "-kb bin's share of that patient's ", CHROM, " off-peak fragments divided by the ",
    "cohort median share, log2. Profile smoothed over ", SMOOTH, " bins. Element ",
    "accessibility is all luminal fragments in ", CHROM, ":", ELEMENT[1], "-", ELEMENT[2],
    " as a share of the patient's ", CHROM, " luminal fragments, against the off-peak ",
    "share in ", CHROM, ":", LOCAL[1], "-", LOCAL[2], " excluding the element itself; ",
    "both expressed against the median of the five ", REF_GRADE, " tumors"),
  model = "none", inference = "descriptive",
  n_group1 = 5L, n_group2 = 5L,
  group1_label = "gleason_4plus3", group2_label = "gleason_3plus4",
  notes = paste0("Ported from the focal-deletion check of the DuBose 2026 proposal ",
                 "(2026-10-03) and checked value for value against it. The ",
                 "higher-grade patient is reported but is in neither group. Off-peak ",
                 "background is a proxy for ",
                 "copy number, not a measurement."))

write_result_table(element_tbl, "candidate_region_focal_copy_number", spec,
                   software_packages = c("Rsamtools", "data.table"))
write_result_table(windows_tbl, "candidate_region_copy_number_windows", spec,
                   software_packages = c("Rsamtools", "data.table"))
write_result_table(profile_tbl, "candidate_region_copy_profile_10q23", spec,
                   software_packages = c("Rsamtools", "data.table"))
write_result_table(confounding_tbl, "da_copy_number_confounding_10q23", spec,
                   software_packages = c("Rsamtools", "data.table"))
write_result_table(confounding_summary, "da_copy_number_confounding_summary", spec,
                   software_packages = c("Rsamtools", "data.table"))

message("focal copy-number check: ", nrow(element_tbl), " patients, ",
        nrow(profile_tbl), " profile rows, ", nrow(windows_tbl), " window rows")
