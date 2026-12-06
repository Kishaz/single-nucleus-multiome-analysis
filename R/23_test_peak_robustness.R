# =============================================================================
# 23_test_peak_robustness.R
#
# Purpose:          Test every differential peak for robustness to the removal of each patient, then annotate the peaks that survive to the genes whose promoters they overlap.
# Structure:        2 parts, run in order. Each part is self-contained
#                   and re-seeds the random number generator, so it behaves
#                   exactly as it did when it was a separate script; parts hand
#                   results to one another through files, never in memory.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-11
# =============================================================================


# #############################################################################
# PART 1 OF 2: leave-one-patient-out
# #############################################################################

# =============================================================================
# 19_run_leave_one_patient_out.R
#
# Purpose:          Test whether the differential-accessibility findings survive
#                   removal of any single patient. A result whose sign flips
#                   when one patient is dropped is not robust and does not enter
#                   the manuscript.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/da_pseudobulk_<celltype>.csv
#                   results/tables/da_summary.csv
# Outputs:          results/sensitivity/lopo_da_<celltype>.csv
#                   results/sensitivity/lopo_refits_da.csv   (every leave-one-out estimate)
#                   results/sensitivity/lopo_da_summary.csv
#                   results/figures/lopo_da.pdf
# Statistical unit: PATIENT
# Key parameters:   none beyond the inherited edgeR settings
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# WHY THIS MATTERS HERE
#   The chromatin signal is small: twelve peaks at FDR<0.05 across the cohort,
#   eight of them in basal epithelium from only 417 peaks tested. Compartments
#   that small can have one patient contributing most of the nuclei, and a
#   single patient can then carry the entire result. This check is not optional
#   for a finding of that size.
#
# WHAT COUNTS AS ROBUST
#   Sign stable across all ten leave-one-out runs AND retaining nominal p<0.05
#   in the large majority of them. A sign flip disqualifies the peak outright,
#   as specified in config (sign_flip_disqualifies_robustness).
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(edgeR); library(ggplot2)
})

FDR_SIG <- settings$statistics$fdr_significant
stopifnot(isTRUE(settings$robustness$sign_flip_disqualifies_robustness))

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)
da_summary <- read.csv(path_tables("da_summary.csv"), stringsAsFactors = FALSE)

# Results from a previous run must not survive into this one. Files are written
# only for compartments with a finding, so a compartment that had peaks last time
# and has none now would otherwise leave its old file behind to be read as
# current. That happened: stale club and T-cell files carried peaks that are not
# even in the current peak set.
old_files <- list.files(path_sensitivity(), "^lopo_da_.*[.](csv|prov[.]json)$",
                        full.names = TRUE)
old_files <- c(old_files, list.files(path_sensitivity(), "^lopo_refits_da[.](csv|prov[.]json)$",
                                    full.names = TRUE))
if (length(old_files)) {
  unlink(old_files)
  message("Removed ", length(old_files), " file(s) from a previous run")
}

# Only compartments that actually produced a finding need testing.
targets <- da_summary$cell_type[da_summary$n_fdr05 > 0]
message("Cohort: ", PRIMARY_COHORT, " (", nrow(samples), " patients)")
message("Compartments with FDR<0.05 peaks: ", paste(targets, collapse = ", "), "\n")

atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
meta <- disc@meta.data

# ---- Per-patient contribution: is one patient carrying the compartment? ----
contrib <- meta |>
  dplyr::count(sample_id, cell_type_reviewed, name = "n") |>
  group_by(cell_type_reviewed) |>
  mutate(fraction = round(n / sum(n), 4)) |>
  ungroup()

dominance <- contrib |>
  group_by(cell_type_reviewed) |>
  summarise(max_patient_fraction = max(fraction),
            dominant_patient = sample_id[which.max(fraction)],
            min_nuclei_any_patient = min(n),
            n_patients = n(), .groups = "drop")
message("--- Per-compartment patient dominance ---")
print(as.data.frame(dominance), row.names = FALSE)

# Pseudobulk and the model come from R/functions/pseudobulk.R (shared).
make_pb <- function(ct, drop_patient = NULL) {
  pseudobulk(atac, meta$cell_type_reviewed, meta$sample_id, ct,
             setdiff(samples$sample_id, drop_patient))
}

# Each leave-one-out fit tests EXACTLY the peaks tested in the full-cohort fit.
# Re-running filterByExpr per fit was wrong twice over: in small compartments
# removing one patient could leave a degenerate matrix and crash edgeR's
# normalization, and, worse, it could drop the very peak whose robustness was
# being assessed, so that peak was silently tested in fewer re-fits than it
# appeared to be.
refit <- function(pb, features) {
  f <- fit_edger(pb, grade_covariates(samples), features = features,
                 id_col = "peak", sort_by = "none")
  if (is.null(f)) NULL else f$table
}

all_lopo <- list(); summ <- list(); all_refits <- list()

for (ct in targets) {
  message("\n", ct, " ...")
  full <- read.csv(path_tables(paste0("da_pseudobulk_", ct, ".csv")), stringsAsFactors = FALSE)
  sig_peaks <- full$peak[full$FDR < FDR_SIG]
  if (!length(sig_peaks)) next
  base <- full[full$peak %in% sig_peaks, c("peak", "logFC", "PValue", "FDR")] |>
    rename(logFC_full = logFC, PValue_full = PValue, FDR_full = FDR)

  runs <- list()
  for (drop in samples$sample_id) {
    pb <- make_pb(ct, drop_patient = drop)
    if (is.null(pb)) next
    tt <- refit(pb, features = full$peak)
    if (is.null(tt)) { message("  dropping ", drop, ": insufficient replicates"); next }
    r <- tt[match(sig_peaks, tt$peak), c("logFC", "PValue", "FDR")]
    r$peak <- sig_peaks; r$dropped_patient <- drop
    runs[[drop]] <- r
  }
  lopo <- bind_rows(runs)
  all_refits[[ct]] <- lopo |> mutate(cell_type = ct, .before = 1)

  per_peak <- lopo |>
    group_by(peak) |>
    summarise(
      n_runs = sum(!is.na(logFC)),
      logFC_min = min(logFC, na.rm = TRUE), logFC_max = max(logFC, na.rm = TRUE),
      logFC_median = median(logFC, na.rm = TRUE),
      n_runs_same_sign = NA_integer_, n_runs_nominal_p05 = sum(PValue < 0.05, na.rm = TRUE),
      n_runs_fdr05 = sum(FDR < FDR_SIG, na.rm = TRUE),
      # Which single patient, when removed, changes the estimate most?
      most_influential_patient = dropped_patient[which.max(abs(logFC - median(logFC, na.rm = TRUE)))],
      .groups = "drop") |>
    left_join(base, by = "peak") |>
    mutate(
      n_runs_same_sign = NA_integer_,
      sign_stable = sign(logFC_min) == sign(logFC_max),
      # A peak is robust only if it was tested in every re-fit that could be
      # run, kept its direction in all of them, and held nominal p < 0.05 in at
      # least 80%. A peak that drops out when a patient is removed has not been
      # shown to be robust to that patient.
      n_fits = length(runs),
      robust = sign_stable & (n_runs == length(runs)) &
               (n_runs_nominal_p05 >= ceiling(0.8 * n_runs)),
      verdict = ifelse(!sign_stable, "FAILS: sign flips when a patient is removed",
                ifelse(n_runs < length(runs), "FAILS: not testable in every re-fit",
                ifelse(robust, "robust", "FAILS: loses nominal significance in >20% of runs")))
    ) |>
    arrange(FDR_full)

  all_lopo[[ct]] <- per_peak
  spec <- register_analysis(
    analysis_id = paste0("LOPO_DA_", ct), cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
    n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
    cell_population = ct,
    method = "Leave-one-patient-out re-fit of the edgeR quasi-likelihood model",
    model = "~ gleason_group", inference = "descriptive",
    notes = "A sign flip on removal of any single patient disqualifies the peak.")
  write_result_table(as.data.frame(per_peak), paste0("lopo_da_", ct), spec,
                     dir = path_sensitivity(), software_packages = "edgeR")

  summ[[ct]] <- data.frame(
    cell_type = ct, n_sig_peaks = nrow(per_peak),
    n_sign_stable = sum(per_peak$sign_stable),
    n_robust = sum(per_peak$robust),
    pct_robust = round(100 * mean(per_peak$robust), 1),
    max_patient_fraction = dominance$max_patient_fraction[dominance$cell_type_reviewed == ct],
    dominant_patient = dominance$dominant_patient[dominance$cell_type_reviewed == ct],
    stringsAsFactors = FALSE)
  message(sprintf("  %d peaks | sign-stable %d | robust %d (%.0f%%)",
                  nrow(per_peak), sum(per_peak$sign_stable), sum(per_peak$robust),
                  100 * mean(per_peak$robust)))
}

# No compartment with a finding is a valid outcome and is written as an empty,
# correctly shaped table rather than failing.
summary_tbl <- if (length(summ)) bind_rows(summ) else data.frame(
  cell_type = character(), n_sig_peaks = integer(), n_sign_stable = integer(),
  n_robust = integer(), pct_robust = numeric(), max_patient_fraction = numeric(),
  dominant_patient = character(), stringsAsFactors = FALSE)
if (!nrow(summary_tbl)) message("No compartment had a peak at FDR < 0.05; nothing to test.")
spec_s <- register_analysis(
  analysis_id = "LOPO_DA_summary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
  n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
  cell_population = "per cell type",
  method = "Leave-one-patient-out robustness of differential peaks",
  model = "~ gleason_group", inference = "descriptive",
  notes = "Only peaks marked robust may enter the manuscript.")
write_result_table(summary_tbl, "lopo_da_summary", spec_s, dir = path_sensitivity(),
                   software_packages = "edgeR")
# Every leave-one-out estimate, not only its range: Supplementary Figure 7 shows
# each one. Named outside "lopo_da_*" so the per-compartment reader below does
# not take it for a compartment.
refits_tbl <- if (length(all_refits)) bind_rows(all_refits) else data.frame(
  cell_type = character(), logFC = numeric(), PValue = numeric(), FDR = numeric(),
  peak = character(), dropped_patient = character(), stringsAsFactors = FALSE)
write_result_table(as.data.frame(refits_tbl), "lopo_refits_da", spec_s, dir = path_sensitivity(),
                   software_packages = "edgeR")

pdf(path_figures("lopo_da.pdf"), width = 7.2, height = 7, useDingbats = FALSE)
for (ct in names(all_lopo)) {
  d <- all_lopo[[ct]]
  print(ggplot(d, aes(y = reorder(peak, logFC_full))) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    geom_errorbarh(aes(xmin = logFC_min, xmax = logFC_max), height = 0, linewidth = 0.4,
                   colour = "grey55") +
    geom_point(aes(x = logFC_full, colour = verdict), size = 1.6) +
    scale_colour_manual(values = c("robust" = "#2166AC",
      "FAILS: sign flips when a patient is removed" = "#B2182B",
      "FAILS: loses nominal significance in >20% of runs" = "#E69F00")) +
    labs(x = "log2 fold change (point = full cohort, bar = leave-one-out range)",
         y = NULL, colour = NULL,
         title = paste0(ct, ": leave-one-patient-out robustness"),
         subtitle = paste0(nrow(d), " peaks at FDR<0.05; ", sum(d$robust), " robust")) +
    theme_publication() + theme(axis.text.y = element_text(size = 4.5),
                       legend.position = "bottom", legend.direction = "vertical"))
}
dev.off()

message("\n--- Leave-one-patient-out summary ---")
print(as.data.frame(summary_tbl), row.names = FALSE)
tot <- sum(summary_tbl$n_sig_peaks); rob <- sum(summary_tbl$n_robust)
message("\nAcross all compartments: ", rob, " of ", tot,
        " differential peaks survive leave-one-patient-out.")


# #############################################################################
# PART 2 OF 2: annotation of robust peaks
# #############################################################################

# =============================================================================
# 19b_annotate_robust_peaks.R
#
# Purpose:          Annotate the differential peaks that survived
#                   leave-one-patient-out with their nearest genes, genomic
#                   context and per-patient accessibility, so the candidate
#                   finding can be inspected rather than taken on trust.
# Inputs:           results/sensitivity/lopo_da_<celltype>.csv
#                   results/tables/da_pseudobulk_<celltype>.csv
#                   results/_objects/multiome_final.rds
# Outputs:          results/tables/robust_differential_peaks.csv
#                   results/figures/robust_peaks_per_patient.pdf
# Statistical unit: peak; per-patient values shown for every peak
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-09
#
# These twelve peaks are the only findings in this analysis that are both
# measured on the unconfounded modality and robust to removal of any single
# patient. Per-patient accessibility is plotted for each one, because at 5 vs 5
# a reader must be able to see whether the effect is carried by the whole arm.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(GenomicRanges); library(IRanges); library(ggplot2)
})

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)
# The ChromatinAssay annotation is exon-level and contains no type == "gene"
# records; using it here silently produced NA for every peak. Gene ranges come
# from the EnsDb directly (see R/functions/data_access.R).
genes <- gene_ranges_hg38()
message("Gene ranges for annotation: ", length(genes))

files <- list.files(path_sensitivity(), "^lopo_da_.*\\.csv$", full.names = TRUE)
files <- files[!grepl("summary", files)]

rob <- bind_rows(lapply(files, function(f) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  d$cell_type <- sub("^lopo_da_", "", sub("\\.csv$", "", basename(f)))
  d[d$robust %in% c(TRUE, "TRUE"), ]
}))
message("Robust peaks: ", nrow(rob))
if (!nrow(rob)) {
  # A null result is recorded, not skipped: the table is written with its full
  # set of columns and no rows, so every downstream step can say "none" rather
  # than read a stale file or fail on a missing one.
  empty <- data.frame(
    cell_type = character(), peak = character(), chr = character(),
    start = integer(), end = integer(), width = integer(),
    assigned_gene = character(), promoter_genes = character(),
    n_promoters_overlapped = integer(), nearest_body_gene = character(),
    nearest_body_disagrees = logical(), distance_to_gene = integer(),
    genomic_context = character(), direction = character(),
    logFC_full = numeric(), PValue_full = numeric(), FDR_full = numeric(),
    logFC_min = numeric(), logFC_max = numeric(), n_runs_nominal_p05 = integer(),
    n_runs = integer(), most_influential_patient = character(),
    mean_3plus4_all = numeric(), mean_4plus3_all = numeric(),
    mean_3plus4_AA = numeric(), mean_4plus3_AA = numeric(),
    consistent_in_AA_stratum = logical(), stringsAsFactors = FALSE)
  spec <- register_analysis(
    analysis_id = "ROBUST_differential_peaks", cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    cell_population = "per cell type",
    method = "Differential peaks surviving leave-one-patient-out",
    model = "~ gleason_group", inference = "inferential",
    notes = "NO peak survived leave-one-patient-out.")
  write_result_table(empty, "robust_differential_peaks", spec)
  message("No differential peak survived leave-one-patient-out.")
  quit(save = "no", status = 0)
}

gr <- StringToGRanges(rob$peak, sep = c("-", "-"))
# TWO DIFFERENT QUESTIONS, PREVIOUSLY CONFLATED.
#   nearest() measures distance to the nearest gene BODY, whereas a peak is
#   classified "promoter" by overlapping a TSS window. For five of the twelve
#   robust peaks these gave DIFFERENT genes: the chr10-86971044 peak was
#   labeled AGAP11 by nearest(), but the promoters it actually overlaps belong
#   to MMRN2, ADIRF-AS1 and RP11-96C23.15. Reporting the nearest-body gene for a
#   promoter peak is simply the wrong gene.
#
#   Both are therefore reported. For promoter peaks the assigned gene is the one
#   whose promoter is overlapped; ALL overlapping genes are listed so that
#   ambiguity is visible rather than hidden behind a single label.
tss <- GenomicRanges::promoters(genes, upstream = 2000, downstream = 200)
in_prom <- IRanges::overlapsAny(gr, tss)   # overlapsAny lives in IRanges

nearest_idx <- GenomicRanges::nearest(gr, genes)
ok <- !is.na(nearest_idx)
d2g <- rep(NA_integer_, length(gr))
d2g[ok] <- GenomicRanges::distance(gr[ok], genes[nearest_idx[ok]])
nearest_body_gene <- rep(NA_character_, length(gr))
nearest_body_gene[ok] <- genes$gene_name[nearest_idx[ok]]

hits <- GenomicRanges::findOverlaps(gr, tss)
promoter_genes <- vapply(seq_along(gr), function(i) {
  h <- S4Vectors::subjectHits(hits)[S4Vectors::queryHits(hits) == i]
  if (!length(h)) return(NA_character_)
  paste(sort(unique(GenomicRanges::mcols(tss)$gene_name[h])), collapse = ";")
}, character(1))
n_promoters <- vapply(strsplit(promoter_genes, ";"),
                      function(x) if (length(x) == 1 && is.na(x[1])) 0L else length(x),
                      integer(1))

# The gene reported in the manuscript table.
gene_name <- ifelse(in_prom, promoter_genes, nearest_body_gene)
gene_name[is.na(gene_name) | gene_name == ""] <- "unannotated"

message("Peaks with no annotated nearest gene: ", sum(!ok))
message("Peaks overlapping more than one promoter: ", sum(n_promoters > 1),
        " of ", length(gr))
disagree <- in_prom & !is.na(nearest_body_gene) &
  !mapply(function(p, n) n %in% strsplit(p, ";")[[1]], promoter_genes, nearest_body_gene)
message("Peaks where nearest-body gene differs from the promoter gene: ", sum(disagree))

rob <- rob |>
  mutate(chr = as.character(seqnames(gr)),
         start = start(gr), end = end(gr), width = width(gr),
         assigned_gene = gene_name,
         promoter_genes = promoter_genes,
         n_promoters_overlapped = n_promoters,
         nearest_body_gene = nearest_body_gene,
         nearest_body_disagrees = disagree,
         distance_to_gene = d2g,
         genomic_context = ifelse(in_prom, "promoter",
                            ifelse(!is.na(d2g) & d2g == 0, "gene body",
                            ifelse(is.na(d2g), "no annotated gene", "distal"))),
         direction = ifelse(logFC_full > 0, "more open in 4+3", "more open in 3+4"))

# ---- Per-patient accessibility for every robust peak -----------------------
atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
meta <- disc@meta.data
per_patient <- bind_rows(lapply(seq_len(nrow(rob)), function(i) {
  ct <- rob$cell_type[i]; pk <- rob$peak[i]
  idx <- which(meta$cell_type_reviewed == ct)
  sp <- factor(meta$sample_id[idx], levels = samples$sample_id)
  # CPM within compartment, so patients with more nuclei are not favored.
  tot <- tapply(Matrix::colSums(atac[, idx, drop = FALSE]), sp, sum)
  hit <- tapply(as.numeric(atac[pk, idx]), sp, sum)
  data.frame(peak = pk, cell_type = ct, sample_id = names(hit),
             cpm = as.numeric(hit) / as.numeric(tot) * 1e6,
             stringsAsFactors = FALSE)
})) |>
  left_join(samples[, c("sample_id", "gleason_group", "self_reported_race")],
            by = "sample_id") |>
  filter(!is.na(cpm))

# Does the effect hold within the AA stratum alone?
strat <- per_patient |>
  group_by(peak, cell_type) |>
  summarise(
    mean_3plus4_all = mean(cpm[gleason_group == "gleason_3plus4"]),
    mean_4plus3_all = mean(cpm[gleason_group == "gleason_4plus3"]),
    mean_3plus4_AA = mean(cpm[gleason_group == "gleason_3plus4" & self_reported_race == "AA"]),
    mean_4plus3_AA = mean(cpm[gleason_group == "gleason_4plus3" & self_reported_race == "AA"]),
    .groups = "drop") |>
  mutate(direction_all = ifelse(mean_4plus3_all > mean_3plus4_all, "up in 4+3", "up in 3+4"),
         direction_AA  = ifelse(mean_4plus3_AA  > mean_3plus4_AA,  "up in 4+3", "up in 3+4"),
         consistent_in_AA_stratum = direction_all == direction_AA)

rob <- rob |> left_join(strat, by = c("peak", "cell_type"))
message("Consistent in the AA-only stratum: ", sum(rob$consistent_in_AA_stratum),
        " of ", nrow(rob))

# FDR ACROSS ALL COMPARTMENTS, NOT ONLY WITHIN ONE
#   The discovery FDR is controlled within each compartment, which is the right
#   unit for a test run separately in each. A reviewer asked the stricter
#   question: do these regions survive correction over every region tested in
#   every compartment? That is one family of 195,941 tests rather than seven
#   smaller ones, and it is a harder standard than the analysis was designed
#   around. Reporting it as a column means the answer travels with the regions
#   instead of being recomputed by hand whenever it is asked for.
# The compartments tested are the ones that have a differential table, read off
# disk rather than named here, so this cannot fall out of step with the set the
# differential step actually produced.
.da_files <- list.files(dirname(path_tables("x.csv")), "^da_pseudobulk_.*[.]csv$",
                        full.names = TRUE)
stopifnot("no differential tables to correct across" = length(.da_files) > 0)
.all_p <- do.call(rbind, lapply(.da_files, function(f) {
  x <- read.csv(f, stringsAsFactors = FALSE)
  data.frame(peak = x$peak,
             cell_type = sub("^da_pseudobulk_(.*)[.]csv$", "\\1", basename(f)),
             PValue = x$PValue, stringsAsFactors = FALSE)
}))
.all_p$FDR_all_compartments <- stats::p.adjust(.all_p$PValue, method = "BH")
message("Regions tested across all compartments: ", format(nrow(.all_p), big.mark = ","))
rob <- rob |> left_join(.all_p[, c("peak", "cell_type", "FDR_all_compartments")],
                        by = c("peak", "cell_type"))
stopifnot("a robust peak has no across-compartment FDR" = !anyNA(rob$FDR_all_compartments))

out <- rob |>
  select(cell_type, peak, chr, start, end, width, assigned_gene, promoter_genes,
         n_promoters_overlapped, nearest_body_gene, nearest_body_disagrees,
         distance_to_gene, genomic_context, direction, logFC_full, PValue_full, FDR_full,
         FDR_all_compartments,
         logFC_min, logFC_max, n_runs_nominal_p05, n_runs, most_influential_patient,
         mean_3plus4_all, mean_4plus3_all, mean_3plus4_AA, mean_4plus3_AA,
         consistent_in_AA_stratum) |>
  arrange(cell_type, FDR_full)

spec <- register_analysis(
  analysis_id = "ROBUST_differential_peaks", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
  n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
  cell_population = "per cell type",
  method = "Differential peaks surviving leave-one-patient-out, annotated to nearest gene",
  model = "~ gleason_group", inference = "inferential",
  notes = paste0("assigned_gene is the promoter gene for promoter peaks and the ",
                 "nearest gene otherwise; promoter_genes lists ALL overlapping ",
                 "promoters so ambiguity is visible. ",
                 "The only findings both measured on the unconfounded ATAC ",
                 "modality and robust to removal of any single patient. ",
                 "consistent_in_AA_stratum reports whether the direction holds ",
                 "in the AA patients alone."))
write_result_table(as.data.frame(out), "robust_differential_peaks", spec,
                   software_packages = c("Signac", "GenomicRanges"))

pdf(path_figures("robust_peaks_per_patient.pdf"), width = 7.6, height = 8,
    useDingbats = FALSE)
pp <- per_patient |>
  left_join(rob[, c("peak", "assigned_gene", "genomic_context")], by = "peak") |>
  mutate(label = paste0(assigned_gene, "\n", peak))
print(ggplot(pp, aes(x = gleason_group, y = cpm, colour = gleason_group,
                     shape = self_reported_race)) +
  geom_point(size = 1.5, position = position_jitter(width = 0.12, height = 0)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.22,
               colour = "grey35") +
  facet_wrap(~ label, scales = "free_y", ncol = 4) +
  scale_colour_gleason() +
  labs(x = NULL, y = "accessibility (CPM within compartment)", colour = NULL,
       shape = "race",
       title = "Per-patient accessibility at every robust differential peak",
       subtitle = "Each point is one patient; shape distinguishes the three EA patients") +
  theme_publication() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     strip.text = element_text(size = 4.5),
                     legend.position = "bottom"))
dev.off()

message("\n--- Robust differential peaks ---")
print(as.data.frame(out[, c("cell_type", "assigned_gene", "n_promoters_overlapped",
                            "nearest_body_gene", "genomic_context",
                            "direction", "logFC_full", "FDR_full",
                            "consistent_in_AA_stratum")]), row.names = FALSE)
