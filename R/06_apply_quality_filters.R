# =============================================================================
# 06_apply_quality_filters.R
#
# Purpose:          Choose per-sample QC thresholds and apply them, producing a
#                   fully documented record of which nuclei were removed and
#                   why.
# Inputs:           results/qc/rna_per_nucleus.csv.gz
#                   results/qc/atac_per_nucleus.csv.gz
#                   config/analysis_settings.yml  (outer rails)
# Outputs:          config/qc_thresholds.csv      (the chosen thresholds)
#                   results/qc/qc_filter_decisions.csv.gz  (per-nucleus verdict)
#                   results/qc/qc_filter_summary.csv       (per-sample flow)
#                   results/qc/qc_filter_flow.pdf
# Statistical unit: nucleus for decisions; sample for the flow table
# Key parameters:   MAD multiplier (n_mads); outer rails in analysis_settings.yml
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# BLINDING (plan section 7)
#   This script loads ONLY the QC tables and sample IDs. It never reads
#   gleason_group, race, stage or age. An assertion at the end verifies that no
#   clinical column entered the environment. Thresholds are adaptive per sample
#   because library depth varies ~10-fold across patients (median RNA UMI 912
#   in TU6 to 8,741 in TU1); a single global cutoff would remove nuclei in
#   proportion to library depth rather than in proportion to quality.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

N_MADS <- 3          # median +/- 3 MAD on the log scale, the scater convention
rails  <- settings$qc$outer_rails

rna  <- read.csv(path_qc("rna_per_nucleus.csv.gz"),  stringsAsFactors = FALSE)
atac <- read.csv(path_qc("atac_per_nucleus.csv.gz"), stringsAsFactors = FALSE)
qc <- inner_join(rna, atac, by = c("sample_id", "barcode"))
message("Joined RNA+ATAC QC for ", nrow(qc), " nuclei across ",
        dplyr::n_distinct(qc$sample_id), " samples")
stopifnot(nrow(qc) == nrow(rna), nrow(qc) == nrow(atac))

# ---- Adaptive per-sample thresholds ---------------------------------------
# Lower bounds only, except for RNA count (upper, for potential multiplets) and
# mitochondrial / nucleosome (upper, for damage). Bounds are the MORE PERMISSIVE
# of the adaptive value and the outer rail, so the rails act as a floor on
# stringency and the adaptive term handles depth differences between patients.
lo_mad <- function(v, n = N_MADS) {
  lv <- log10(pmax(v, 1e-6)); 10^(median(lv) - n * mad(lv))
}
hi_mad <- function(v, n = N_MADS) {
  lv <- log10(pmax(v, 1e-6)); 10^(median(lv) + n * mad(lv))
}

thr <- qc |>
  group_by(sample_id) |>
  summarise(
    minimum_rna_counts   = max(rails$min_rna_counts,   round(lo_mad(nCount_RNA))),
    minimum_rna_features = max(rails$min_rna_features, round(lo_mad(nFeature_RNA))),
    maximum_rna_counts   = round(hi_mad(nCount_RNA)),
    maximum_mitochondrial_percent = min(rails$max_mitochondrial_percent,
                                        max(5, round(median(percent_mitochondrial) +
                                                     N_MADS * mad(percent_mitochondrial), 2))),
    minimum_atac_fragments = max(rails$min_atac_fragments, round(lo_mad(total_fragments))),
    minimum_tss            = max(rails$min_tss_enrichment,
                                 round(median(TSS_enrichment, na.rm = TRUE) -
                                       N_MADS * mad(TSS_enrichment, na.rm = TRUE), 2)),
    maximum_nucleosome_signal = min(rails$max_nucleosome_signal,
                                    round(median(nucleosome_signal, na.rm = TRUE) +
                                          N_MADS * mad(nucleosome_signal, na.rm = TRUE), 2)),
    # FRiP is recorded for transparency but NOT used to exclude nuclei: it is
    # computed against each run's own peak set and is not comparable between
    # patients. Signac treats low FRiP as a warning signal, not a hard cutoff.
    minimum_frip = NA_real_,
    .groups = "drop"
  ) |>
  mutate(
    set_blind = TRUE,
    date_set  = format(Sys.Date()),
    reason    = paste0("median +/- ", N_MADS,
                       " MAD on log10 scale per sample, bounded by outer rails in ",
                       "config/analysis_settings.yml; FRiP diagnostic only")
  )

write.csv(thr, path_config("qc_thresholds.csv"), row.names = FALSE)
message("Wrote ", .rel_to_root(path_config("qc_thresholds.csv")))

# ---- Apply -----------------------------------------------------------------
qc <- qc |>
  left_join(thr, by = "sample_id") |>
  mutate(
    fail_rna_counts_low   = nCount_RNA            < minimum_rna_counts,
    fail_rna_counts_high  = nCount_RNA            > maximum_rna_counts,
    fail_rna_features_low = nFeature_RNA          < minimum_rna_features,
    fail_mito_high        = percent_mitochondrial > maximum_mitochondrial_percent,
    fail_atac_frag_low    = total_fragments       < minimum_atac_fragments,
    fail_tss_low          = TSS_enrichment        < minimum_tss,
    fail_nucleosome_high  = nucleosome_signal     > maximum_nucleosome_signal
  )
fail_cols <- grep("^fail_", names(qc), value = TRUE)
qc[fail_cols] <- lapply(qc[fail_cols], function(z) ifelse(is.na(z), FALSE, z))

qc$n_failed <- rowSums(qc[fail_cols])
qc$pass_qc  <- qc$n_failed == 0L
# Human-readable reason, so any excluded nucleus can be explained individually.
qc$fail_reason <- apply(qc[fail_cols], 1, function(z)
  if (!any(z)) "pass" else paste(sub("^fail_", "", fail_cols[z]), collapse = ";"))

message("\nRetained ", sum(qc$pass_qc), " of ", nrow(qc), " nuclei (",
        round(100 * mean(qc$pass_qc), 1), "%)")

# ---- Flow table ------------------------------------------------------------
flow <- qc |>
  group_by(sample_id) |>
  summarise(
    n_input = n(),
    n_fail_rna_counts_low   = sum(fail_rna_counts_low),
    n_fail_rna_counts_high  = sum(fail_rna_counts_high),
    n_fail_rna_features_low = sum(fail_rna_features_low),
    n_fail_mito_high        = sum(fail_mito_high),
    n_fail_atac_frag_low    = sum(fail_atac_frag_low),
    n_fail_tss_low          = sum(fail_tss_low),
    n_fail_nucleosome_high  = sum(fail_nucleosome_high),
    n_pass  = sum(pass_qc),
    pct_pass = round(100 * mean(pass_qc), 2),
    .groups = "drop"
  )
lvl <- paste0("TU", sort(as.integer(sub("^TU", "", unique(qc$sample_id)))))
flow$sample_id <- factor(flow$sample_id, levels = lvl)
flow <- flow[order(flow$sample_id), ]

keep <- qc[, c("sample_id","barcode","pass_qc","n_failed","fail_reason", fail_cols)]
gz <- gzfile(path_qc("qc_filter_decisions.csv.gz"), "wt")
write.csv(keep, gz, row.names = FALSE); close(gz)
write.csv(flow, path_qc("qc_filter_summary.csv"), row.names = FALSE)

# ---- Figure ----------------------------------------------------------------
long <- flow |>
  select(sample_id, starts_with("n_fail_")) |>
  tidyr::pivot_longer(-sample_id, names_to = "reason", values_to = "n") |>
  mutate(reason = sub("^n_fail_", "", reason))

p <- ggplot(long, aes(x = sample_id, y = n, fill = reason)) +
  geom_col(width = 0.7) +
  labs(x = NULL, y = "nuclei excluded", fill = NULL,
       title = "QC exclusions by patient and reason",
       subtitle = paste0("Thresholds set per sample, blind to Gleason status; ",
                         "median +/- ", N_MADS, " MAD (log10), bounded by outer rails")) +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

p2 <- ggplot(flow, aes(x = sample_id)) +
  geom_col(aes(y = n_input), fill = "grey85", width = 0.7) +
  geom_col(aes(y = n_pass),  fill = "grey35", width = 0.7) +
  geom_text(aes(y = n_input, label = paste0(pct_pass, "%")), vjust = -0.4,
            size = PT_ANNOT / .pt) +
  labs(x = NULL, y = "nuclei", title = "Nuclei before (light) and after (dark) QC",
       subtitle = "Percentage retained printed above each bar") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

pdf(path_qc("qc_filter_flow.pdf"), width = 7.2, height = 4, useDingbats = FALSE)
print(p2); print(p); dev.off()

# ---- Blinding assertion ----------------------------------------------------
clinical <- c("gleason_group","gleason_sum","gleason_primary","self_reported_race",
              "age","pathologic_t_stage","grade_group")
stopifnot(!any(clinical %in% names(qc)), !any(clinical %in% names(thr)))
message("Blinding assertion passed: no clinical column entered this script.")

spec <- register_analysis(
  analysis_id = "QC_filter_flow", cohort = "all_patients",
  cell_population = "all_nuclei",
  method = paste0("Per-sample adaptive thresholds, median +/- ", N_MADS,
                  " MAD (log10), bounded by outer rails"),
  model = "none (descriptive)", inference = "descriptive",
  notes = "Thresholds chosen blind to Gleason status; FRiP recorded but not used to exclude.")
write_result_table(as.data.frame(flow), "qc_filter_summary", spec, dir = path_qc(),
                   inputs = c(path_qc("rna_per_nucleus.csv.gz"),
                              path_qc("atac_per_nucleus.csv.gz")))

message("\n--- Filter flow ---")
print(as.data.frame(flow[, c("sample_id","n_input","n_pass","pct_pass")]), row.names = FALSE)
message("\n--- Chosen thresholds ---")
print(as.data.frame(thr[, c("sample_id","minimum_rna_counts","minimum_rna_features",
                            "maximum_rna_counts","maximum_mitochondrial_percent",
                            "minimum_atac_fragments","minimum_tss",
                            "maximum_nucleosome_signal")]), row.names = FALSE)
