# =============================================================================
# 32_reanalyze_ambient_corrected_rna.R
#
# Purpose:          Repeat the pseudobulk DE and ranked pathway analysis on
#                   DecontX-CORRECTED counts, and test directly whether the
#                   technical confound identified in R/29 resolves.
# Inputs:           results/_objects/multiome_final.rds
#                   results/qc/_decontx_cache/<fingerprint>/<ID>.rds (corrected counts)
#                   results/tables/compartment_inference_status.csv
#                   (the raw-count baseline is recomputed here, on the same nuclei)
# Outputs:          results/investigations/de_pseudobulk_decont_<celltype>.csv
#                   results/investigations/fgsea_decont_<celltype>.csv
#                   results/investigations/decontamination_comparison.csv
#                   results/investigations/decontaminated_reanalysis.pdf
# Statistical unit: PATIENT (5 vs 5, the ten-man comparison)
# Author:           Samuel Mwamburi
# WHY
#   Expression gene-set results lean one way in most cell types. If ambient RNA
#   were the cause, correcting the counts for it should pull that balance back
#   towards 50 per cent. The analysis is repeated on DecontX-corrected counts
#   and compared with the same analysis on raw counts of the same nuclei.
#   Whichever way it comes out is recorded.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# Results go to results/investigations/ (see path_investigations()).
dir.create(path_investigations(), recursive = TRUE, showWarnings = FALSE)
.write_result_table_core <- write_result_table
write_result_table <- function(..., dir = path_investigations()) {
  .write_result_table_core(..., dir = dir)
}

source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

# The comparison the paper makes: the ten men, five of each grade.
DIAGNOSTIC_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(edgeR)
  library(fgsea); library(msigdbr); library(ggplot2)
})

FDR_SIG <- settings$statistics$fdr_significant

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$sample_id %in% cohort_ids(DIAGNOSTIC_COHORT)]
samples <- read_samples(DIAGNOSTIC_COHORT)
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")
assert_patient_level(n_g1, n_g2)

# ---- Assemble decontaminated counts for the discovery cohort ---------------
message("Loading DecontX-corrected counts ...")
meta <- disc@meta.data
meta$cell <- rownames(meta)
dec_list <- list()
for (id in samples$sample_id) {
  cached <- readRDS(file.path(decontx_cache_dir(), paste0(id, ".rds")))
  m <- cached$decont_counts
  want <- meta$barcode[meta$sample_id == id]
  keep <- intersect(colnames(m), want)
  m <- m[, keep, drop = FALSE]
  colnames(m) <- paste0(id, "_", keep)
  dec_list[[id]] <- m
  message("  ", id, ": ", ncol(m), " nuclei")
}
common_genes <- Reduce(intersect, lapply(dec_list, rownames))
dec <- do.call(cbind, lapply(dec_list, function(m) m[common_genes, , drop = FALSE]))
rm(dec_list); gc(verbose = FALSE)
message("Decontaminated matrix: ", nrow(dec), " genes x ", ncol(dec), " nuclei")

meta <- meta[match(colnames(dec), meta$cell), ]
stopifnot(identical(meta$cell, colnames(dec)))

# ---- Pseudobulk + edgeR on corrected counts --------------------------------
# DecontX returns fractional counts; they are rounded because edgeR's negative
# binomial model requires integers. This is standard for decontaminated data.
make_pb <- function(ct) {
  pb <- pseudobulk(dec, meta$cell_type_reviewed, meta$sample_id, ct, samples$sample_id)
  if (!is.null(pb)) pb$counts <- round(pb$counts)
  pb
}

run_edger <- function(pb) {
  f <- fit_edger(pb, grade_covariates(samples), id_col = "gene")
  if (is.null(f)) NULL else list(table = f$table, bcv = f$bcv, n = f$n_features)
}

# ---- Gene sets and ranking: shared with R/29 ---------------------------------
collections <- load_gene_set_collections()
RANKING <- settings$statistics$pathway_ranking_statistic
MT <- settings$qc$mitochondrial_pattern
gsea_for <- function(tt) {
  stat <- rank_statistic(tt, RANKING, exclude_pattern = MT, id_col = "gene")
  run_gsea(stat, collections, settings$statistics$pathway_min_set_size,
           settings$statistics$pathway_max_set_size, FDR_SIG, PROJECT_SEED,
           collapse = FALSE)
}

cmp <- list(); tops_dec <- list()
# The uncorrected baseline is computed HERE, on this cohort. Reading it from
# results/tables/pathway_direction_asymmetry.csv would take whichever cohort is
# currently primary, which is not the one this diagnostic describes.
cnt_raw <- GetAssayData(disc, assay = "RNA", layer = "counts")
# Select nuclei by NAME, never by position: `meta` is in the order of the
# decontaminated matrix, the object is not, and positional indices once summed
# the wrong nuclei here - silently.
cnt_raw <- cnt_raw[, meta$cell]
baseline_asym <- function(ct) {
  pb <- pseudobulk(cnt_raw, meta$cell_type_reviewed, meta$sample_id, ct, samples$sample_id)
  if (is.null(pb)) return(NULL)
  f <- fit_edger(pb, grade_covariates(samples), id_col = "gene")
  if (is.null(f)) return(NULL)
  b <- direction_balance(gsea_for(f$table), FDR_SIG)
  data.frame(cell_type = ct, n_sig_sets = b$n_sig_sets, pct_up_3plus4 = b$pct_up_3plus4)
}

message("\nComputing the uncorrected baseline for ", DIAGNOSTIC_COHORT, " ...")
raw_asym <- bind_rows(lapply(inferential, baseline_asym))
message("Baseline computed for ", nrow(raw_asym), " compartments.")

for (ct in inferential) {
  message("\n", ct, " ...")
  pb <- make_pb(ct); if (is.null(pb)) next
  fit <- run_edger(pb); if (is.null(fit)) { message("  insufficient replicates"); next }
  tt <- fit$table
  tt$evidence <- ifelse(tt$FDR < FDR_SIG, "significant",
                 ifelse(tt$FDR < settings$statistics$fdr_suggestive_upper, "suggestive", "ns"))
  tt$direction <- ifelse(tt$logFC > 0, "up in 4+3", "up in 3+4")

  spec_de <- register_analysis(
    analysis_id = paste0("DE_decont_", ct), cohort = DIAGNOSTIC_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = n_g1, n_group2 = n_g2, cell_population = ct,
    method = "edgeR QL on DecontX-corrected pseudobulk (rounded)",
    model = "~ gleason_group", inference = "inferential",
    notes = "Sensitivity re-analysis testing whether ambient RNA drives the R/29 result.")
  write_result_table(tt, paste0("de_pseudobulk_decont_", ct), spec_de,
                     software_packages = c("edgeR", "celda"))

  # fgsea on the corrected ranking, MT excluded exactly as in R/29
  res <- gsea_for(tt)
  res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  res <- res |> mutate(direction = ifelse(NES > 0, "enriched in 4+3", "enriched in 3+4")) |>
    arrange(padj)

  spec_gs <- register_analysis(
    analysis_id = paste0("GSEA_decont_", ct), cohort = DIAGNOSTIC_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = n_g1, n_group2 = n_g2, cell_population = ct,
    method = "fgseaMultilevel on DecontX-corrected pseudobulk ranking",
    model = "~ gleason_group", inference = "inferential",
    notes = "Mitochondrial genes excluded, as in R/29.")
  write_result_table(as.data.frame(res), paste0("fgsea_decont_", ct), spec_gs,
                     software_packages = c("fgsea", "celda"))

  sig <- res[res$padj < FDR_SIG, ]
  tops_dec[[ct]] <- head(sig[order(sig$padj), c("pathway", "NES", "padj")], 10) |>
    mutate(cell_type = ct)

  raw_row <- raw_asym[raw_asym$cell_type == ct, , drop = FALSE]
  if (nrow(raw_row) != 1L) {
    message("  no baseline for ", ct, " in this cohort; skipped")
    next
  }
  cmp[[ct]] <- data.frame(
    cell_type = ct, bcv_decont = round(fit$bcv, 3),
    n_genes_tested_decont = fit$n,
    n_fdr05_genes_decont = sum(tt$FDR < FDR_SIG),
    n_sig_sets_raw = raw_row[["n_sig_sets"]], n_sig_sets_decont = nrow(sig),
    pct_up_3plus4_raw = raw_row[["pct_up_3plus4"]],
    pct_up_3plus4_decont = ifelse(nrow(sig) > 0, round(100 * mean(sig$NES < 0), 1), NA_real_),
    stringsAsFactors = FALSE)
  message(sprintf("  BCV %.3f | genes FDR<0.05: %d | sets FDR<0.05: %d | asymmetry %.1f%% -> %.1f%%",
                  fit$bcv, sum(tt$FDR < FDR_SIG), nrow(sig),
                  raw_row$pct_up_3plus4, cmp[[ct]]$pct_up_3plus4_decont))
}

comparison <- bind_rows(cmp) |>
  mutate(asymmetry_from_50_raw    = abs(pct_up_3plus4_raw - 50),
         asymmetry_from_50_decont = abs(pct_up_3plus4_decont - 50),
         asymmetry_reduced = asymmetry_from_50_decont < asymmetry_from_50_raw)

# Shared-pathway check on the corrected results
shared_dec <- bind_rows(tops_dec) |> count(pathway, name = "n_compartments") |>
  filter(n_compartments >= 3)

resolved <- all(comparison$asymmetry_from_50_decont < 35, na.rm = TRUE) &&
            nrow(shared_dec) < 3
verdict <- if (resolved) "AMBIENT_RNA_WAS_THE_DRIVER_USE_CORRECTED_COUNTS" else
                         "CONFOUND_PERSISTS_AFTER_DECONTAMINATION"

message("\n--- Raw vs decontaminated ---")
print(as.data.frame(comparison[, c("cell_type","n_sig_sets_raw","n_sig_sets_decont",
                                   "pct_up_3plus4_raw","pct_up_3plus4_decont",
                                   "asymmetry_reduced")]), row.names = FALSE)
message("\nPathways shared across >=3 compartments: raw 3, decontaminated ", nrow(shared_dec))
message("\n=== VERDICT: ", verdict, " ===")

comparison$verdict <- verdict
comparison$n_shared_pathways_decont <- nrow(shared_dec)
spec_c <- register_analysis(
  analysis_id = "GSEA_decontamination_comparison", cohort = DIAGNOSTIC_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "Direction asymmetry before and after DecontX correction",
  model = "~ gleason_group", inference = "descriptive",
  notes = paste0("Diagnostic comparison, not a second attempt at a preferred ",
                 "answer. Verdict: ", verdict))
write_result_table(as.data.frame(comparison), "decontamination_comparison", spec_c,
                   software_packages = c("celda", "edgeR", "fgsea"))

pdf(path_investigations("decontaminated_reanalysis.pdf"), width = 7.6, height = 6,
    useDingbats = FALSE)
pl <- comparison |>
  select(cell_type, raw = pct_up_3plus4_raw, decontaminated = pct_up_3plus4_decont) |>
  tidyr::pivot_longer(-cell_type, names_to = "counts", values_to = "pct")
print(ggplot(pl, aes(x = pct, y = reorder(cell_type, pct), colour = counts)) +
  geom_vline(xintercept = 50, linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
  geom_line(aes(group = cell_type), colour = "grey70", linewidth = 0.3) +
  geom_point(size = 2) +
  scale_colour_manual(values = c(raw = "grey55", decontaminated = "#2166AC")) +
  scale_x_continuous(limits = c(0, 100)) +
  labs(x = "% of significant gene sets enriched in 3+4", y = NULL, colour = NULL,
       title = "Direction asymmetry before and after ambient-RNA correction",
       subtitle = "A real contrast sits near the dashed line; a global technical shift does not") +
  theme_publication())
dev.off()
message("Wrote ", .rel_to_root(path_investigations("decontaminated_reanalysis.pdf")))
