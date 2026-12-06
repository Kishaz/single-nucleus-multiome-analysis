# =============================================================================
# 29_test_rna_pathways.R
#
# Purpose:          Ranked pathway analysis of the expression comparison, preceded by the check that decides whether mitochondrial genes are excluded and followed by the check that decides whether the pathway results may be interpreted at all.
# Structure:        3 parts, run in order. Each part is self-contained
#                   and re-seeds the random number generator, so it behaves
#                   exactly as it did when it was a separate script; parts hand
#                   results to one another through files, never in memory.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-11
# =============================================================================


# #############################################################################
# PART 1 OF 3: mitochondrial artefact check
# #############################################################################

# =============================================================================
# 16b_check_mitochondrial_artefact.R
#
# Purpose:          Decide whether the mitochondrial genes appearing among the
#                   top nominal hits in luminal epithelium reflect biology or a
#                   technical difference in mitochondrial content, BEFORE any
#                   pathway analysis is run.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/de_pseudobulk_luminal_epithelial_KLK3.csv
#                   results/qc/rna_per_nucleus.csv.gz
# Outputs:          results/tables/mitochondrial_artefact_check.csv
#                   results/figures/mitochondrial_artefact_check.pdf
#                   config decision consumed by R/29
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# WHY THIS MATTERS
#   MT-ND2, MT-CO1 and MT-ND4L are all among the strongest nominal hits and all
#   are up in 4+3. If that reflects mitochondrial content rather than
#   transcription, it would drag oxidative-phosphorylation gene sets through
#   ranked GSEA and produce a confident, wrong pathway result.
#
# THE PRIOR
#   This is single-NUCLEUS RNA-seq. Nuclei should contain almost no
#   mitochondrial transcript, and what is present is largely ambient. Observed
#   median mitochondrial fraction is 0.07-0.84% per patient, consistent with
#   that. Mitochondrial genes are therefore weak candidates for biology here
#   regardless of the test result.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))

# This step examines the primary comparison's expression results (from R/21),
# so it uses the primary cohort.
PRIMARY_COHORT <- settings$cohorts$primary

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(ggplot2); library(patchwork)
})

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort & obj$cell_type_reviewed == "luminal_epithelial_KLK3"]
samples <- read_samples(PRIMARY_COHORT)
de <- read.csv(path_tables("de_pseudobulk_luminal_epithelial_KLK3.csv"),
               stringsAsFactors = FALSE)

mt_genes <- grep(settings$qc$mitochondrial_pattern, de$gene, value = TRUE)
message("Mitochondrial genes in the tested set: ", length(mt_genes), " (",
        paste(head(mt_genes, 8), collapse = ", "), ")")

# ---- 1. Does mitochondrial CONTENT differ by group? ------------------------
per_patient <- disc@meta.data |>
  group_by(sample_id, gleason_group) |>
  summarise(n_nuclei = n(),
            mean_pct_mito = mean(percent_mitochondrial),
            median_pct_mito = median(percent_mitochondrial),
            .groups = "drop") |>
  arrange(gleason_group, sample_id)

a <- per_patient$mean_pct_mito[per_patient$gleason_group == "gleason_4plus3"]
b <- per_patient$mean_pct_mito[per_patient$gleason_group == "gleason_3plus4"]
wt <- suppressWarnings(wilcox.test(a, b))
tt <- t.test(a, b)
message("\nMean mitochondrial % per patient:")
print(as.data.frame(per_patient), row.names = FALSE)
message(sprintf("4+3 mean %.3f%% vs 3+4 mean %.3f%%  |  Wilcoxon p = %.3f  |  t-test p = %.3f",
                mean(a), mean(b), wt$p.value, tt$p.value))

# ---- 2. Do the MT genes behave as a coherent block? ------------------------
mt_de <- de[de$gene %in% mt_genes, ]
non_mt <- de[!de$gene %in% mt_genes, ]
message("\nMT genes: median log2FC ", round(median(mt_de$logFC), 3),
        " | ", sum(mt_de$logFC > 0), "/", nrow(mt_de), " up in 4+3")
message("Non-MT genes: median log2FC ", round(median(non_mt$logFC), 3))
binom <- binom.test(sum(mt_de$logFC > 0), nrow(mt_de), p = mean(non_mt$logFC > 0))
message("Binomial p for MT directional bias vs background: ", signif(binom$p.value, 3))

# Rank of MT genes in the full ranked list - how much of the top do they occupy?
de_ranked <- de[order(de$PValue), ]
mt_ranks <- which(de_ranked$gene %in% mt_genes)
message("MT gene ranks by p-value (of ", nrow(de), "): ",
        paste(head(sort(mt_ranks), 12), collapse = ", "))

# ---- 3. Is per-patient MT expression explained by MT content? -------------
pb <- read.csv(path_tables("pseudobulk_counts_luminal_epithelial_KLK3.csv.gz"),
               stringsAsFactors = FALSE)
rownames(pb) <- pb$gene; pb$gene <- NULL
cpm <- sweep(as.matrix(pb), 2, colSums(pb), "/") * 1e6
mt_cpm <- colSums(cpm[intersect(mt_genes, rownames(cpm)), , drop = FALSE])
link <- data.frame(sample_id = names(mt_cpm), mt_pseudobulk_cpm = as.numeric(mt_cpm)) |>
  inner_join(per_patient, by = "sample_id")
rho <- cor(link$mt_pseudobulk_cpm, link$mean_pct_mito, method = "spearman")
message("\nSpearman(pseudobulk MT CPM, per-nucleus mean MT%) = ", round(rho, 3),
        "  across ", nrow(link), " patients")

# ---- Decision --------------------------------------------------------------
# MT genes are excluded from the ranked list for pathway analysis if EITHER
# their behavior is a coherent directional block OR their pseudobulk level
# tracks per-nucleus mitochondrial content. In single-nucleus data both are
# signatures of contamination rather than transcriptional regulation.
coherent  <- binom$p.value < 0.05 && (sum(mt_de$logFC > 0) == nrow(mt_de) ||
                                      sum(mt_de$logFC < 0) == nrow(mt_de))
tracks    <- !is.na(rho) && abs(rho) >= 0.7
exclude   <- coherent || tracks

decision <- if (exclude) "EXCLUDE_MT_FROM_RANKED_LIST" else "RETAIN_MT"
message("\n=== DECISION: ", decision, " ===")
message("coherent directional block: ", coherent, " | tracks MT content: ", tracks)
if (exclude) {
  message("Mitochondrial genes will be removed from the ranked statistic before\n",
          "fgsea, so oxidative-phosphorylation sets cannot be driven by them.")
}

res <- data.frame(
  n_mt_genes_tested = nrow(mt_de),
  mt_median_log2fc = round(median(mt_de$logFC), 4),
  non_mt_median_log2fc = round(median(non_mt$logFC), 4),
  n_mt_up_in_4plus3 = sum(mt_de$logFC > 0),
  binomial_p_directional_bias = signif(binom$p.value, 4),
  best_mt_rank_by_pvalue = min(mt_ranks),
  mean_pct_mito_3plus4 = round(mean(b), 4),
  mean_pct_mito_4plus3 = round(mean(a), 4),
  wilcoxon_p_mito_content = signif(wt$p.value, 4),
  ttest_p_mito_content = signif(tt$p.value, 4),
  spearman_cpm_vs_content = round(rho, 3),
  coherent_directional_block = coherent,
  tracks_mito_content = tracks,
  decision = decision,
  stringsAsFactors = FALSE)

spec <- register_analysis(
  analysis_id = "DE_mitochondrial_artefact_check", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(per_patient$gleason_group == "gleason_3plus4"),
  n_group2 = sum(per_patient$gleason_group == "gleason_4plus3"),
  cell_population = "luminal_epithelial_KLK3",
  method = "Directional-block test and correlation with per-nucleus mitochondrial fraction",
  model = "none (diagnostic)", inference = "descriptive",
  notes = paste0("Run BEFORE pathway analysis. Decision: ", decision,
                 ". Single-nucleus data should contain little mitochondrial ",
                 "transcript, so MT signal is a contamination candidate a priori."))
write_result_table(res, "mitochondrial_artefact_check", spec)
writeLines(decision, path_results("tables", "mt_decision.txt"))

pdf(path_figures("mitochondrial_artefact_check.pdf"), width = 7.2, height = 6,
    useDingbats = FALSE)
p1 <- ggplot(per_patient, aes(x = gleason_group, y = mean_pct_mito, colour = gleason_group)) +
  geom_point(size = 1.6, position = position_jitter(width = 0.1, height = 0)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, linewidth = 0.25, colour = "grey30") +
  scale_colour_gleason() +
  labs(x = NULL, y = "mean mitochondrial % per patient",
       title = "Mitochondrial content", subtitle = sprintf("Wilcoxon p = %.3f", wt$p.value)) +
  theme_publication() + theme(legend.position = "none",
                     axis.text.x = element_text(angle = 20, hjust = 1))
p2 <- ggplot(link, aes(x = mean_pct_mito, y = mt_pseudobulk_cpm, colour = gleason_group)) +
  geom_point(size = 1.6) + scale_colour_gleason() +
  labs(x = "per-nucleus mean mitochondrial %", y = "pseudobulk MT CPM",
       title = "Does MT expression track MT content?",
       subtitle = paste0("Spearman rho = ", round(rho, 3))) +
  theme_publication() + theme(legend.position = "none")
p3 <- ggplot(de, aes(x = logFC)) +
  geom_density(fill = "grey85", colour = "grey50", linewidth = 0.3) +
  geom_rug(data = mt_de, aes(x = logFC), colour = "#B2182B", linewidth = 0.4) +
  labs(x = "log2 fold change (4+3 vs 3+4)", y = "density",
       title = "Where the MT genes sit in the fold-change distribution",
       subtitle = "Red ticks are mitochondrial genes") +
  theme_publication()
print((p1 | p2) / p3)
dev.off()
message("Wrote ", .rel_to_root(path_figures("mitochondrial_artefact_check.pdf")))


# #############################################################################
# PART 2 OF 3: ranked pathway analysis
# #############################################################################

# =============================================================================
# 17_test_rna_pathways.R
#
# Purpose:          Ranked pathway analysis on the FULL pseudobulk statistic.
#                   No individual gene survives FDR correction at 4 vs 3
#                   patients, but the p-value distribution shows coordinated
#                   signal in luminal epithelium, which is what ranked GSEA is
#                   designed to detect.
# Inputs:           results/tables/de_pseudobulk_<celltype>.csv
#                   results/tables/mt_decision.txt   (from R/29)
# Outputs:          results/tables/fgsea_<celltype>.csv
#                   results/tables/fgsea_summary.csv
#                   results/figures/fgsea.pdf
# Statistical unit: patient (inherited from the pseudobulk statistic)
# Key parameters:   MSigDB collections; fgseaMultilevel; FDR 0.05
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# RANKING
#   Genes are ranked by sign(log2FC) * -log10(p) from the edgeR quasi-likelihood
#   test, so the whole distribution contributes rather than an arbitrary
#   significance cut.
#
# MITOCHONDRIAL GENES ARE EXCLUDED
#   R/29 established that all 13 mitochondrial genes move the same way (up in
#   4+3, binomial p = 7.5e-05), that they occupy ranks 4, 5 and 7 of 17,976, and
#   that pseudobulk MT level tracks per-nucleus mitochondrial content at
#   Spearman 0.857. That is contamination, not transcription, and leaving it in
#   would drive oxidative-phosphorylation sets to a confident wrong answer.
#
# REDUNDANCY
#   Overlapping gene sets are collapsed with fgsea::collapsePathways so that ten
#   near-identical interferon sets are not reported as ten discoveries.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

# The primary comparison cohort is named once, in config, and read here.
PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(fgsea); library(msigdbr); library(ggplot2)
})

FDR_SIG  <- settings$statistics$fdr_significant
MIN_SIZE <- settings$statistics$pathway_min_set_size
MAX_SIZE <- settings$statistics$pathway_max_set_size
RANKING  <- settings$statistics$pathway_ranking_statistic
RANKING_SENS <- settings$statistics$pathway_ranking_sensitivity

mt_decision <- readLines(path_tables("mt_decision.txt"))[1]
exclude_mt <- identical(mt_decision, "EXCLUDE_MT_FROM_RANKED_LIST")
message("Mitochondrial genes: ", if (exclude_mt) "EXCLUDED (see R/29)" else "retained")

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
samples <- read_samples(PRIMARY_COHORT)
n_g1 <- sum(samples$gleason_group == "gleason_3plus4")
n_g2 <- sum(samples$gleason_group == "gleason_4plus3")

# ---- Gene sets -------------------------------------------------------------
message("\nLoading MSigDB collections ...")
collections <- load_gene_set_collections()
for (nm in names(collections)) {
  message("  ", nm, ": ", length(collections[[nm]]), " sets")
}
mt_pattern <- if (exclude_mt) settings$qc$mitochondrial_pattern else NULL

read_de <- function(ct) {
  f <- path_tables(paste0("de_pseudobulk_", ct, ".csv"))
  if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL
}

run_fgsea <- function(ct, ranking = RANKING, collapse = TRUE) {
  de <- read_de(ct)
  if (is.null(de)) return(NULL)
  stat <- rank_statistic(de, ranking, exclude_pattern = mt_pattern, id_col = "gene")
  res <- run_gsea(stat, collections, MIN_SIZE, MAX_SIZE, FDR_SIG, PROJECT_SEED,
                  collapse = collapse)
  if (is.null(res)) return(NULL)
  res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ";")
  res <- res |>
    mutate(direction = ifelse(NES > 0, "enriched in 4+3", "enriched in 3+4"),
           evidence  = ifelse(padj < FDR_SIG, "significant", "ns")) |>
    arrange(padj, desc(abs(NES)))
  list(res = res, n_ranked = length(stat))
}

summ <- list(); all_res <- list()
for (ct in inferential) {
  message("\n", ct, " ...")
  o <- run_fgsea(ct)
  if (is.null(o)) { message("  no result"); next }
  res <- o$res; all_res[[ct]] <- res

  spec <- register_analysis(
    analysis_id = paste0("GSEA_", ct), cohort = PRIMARY_COHORT,
    comparison = "gleason_4plus3 vs gleason_3plus4",
    group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
    n_group1 = n_g1, n_group2 = n_g2, cell_population = ct,
    method = paste0("fgseaMultilevel on ", RANKING, " from edgeR QL pseudobulk"),
    model = "~ gleason_group", inference = "inferential",
    notes = paste0("Mitochondrial genes ", if (exclude_mt) "EXCLUDED" else "retained",
                   " (R/29). Unnamed Ensembl IDs dropped. Redundant sets ",
                   "collapsed via collapsePathways; is_main_pathway marks the ",
                   "non-redundant representatives."))
  write_result_table(as.data.frame(res), paste0("fgsea_", ct), spec,
                     software_packages = c("fgsea", "msigdbr"))

  sig <- res[res$padj < FDR_SIG, ]
  main <- sig[sig$is_main_pathway, ]
  summ[[ct]] <- data.frame(
    cell_type = ct, n_genes_ranked = o$n_ranked,
    n_sets_tested = nrow(res),
    n_sig = nrow(sig), n_sig_nonredundant = nrow(main),
    n_up_4plus3 = sum(sig$NES > 0), n_up_3plus4 = sum(sig$NES < 0),
    min_padj = signif(min(res$padj), 3),
    top_pathway = if (nrow(main)) main$pathway[1] else
                  if (nrow(sig)) sig$pathway[1] else res$pathway[1],
    top_NES = if (nrow(main)) round(main$NES[1], 2) else round(res$NES[1], 2),
    stringsAsFactors = FALSE)
  message(sprintf("  %d sets tested | %d significant (%d non-redundant) | min padj %.3g",
                  nrow(res), nrow(sig), nrow(main), min(res$padj)))
}

summary_tbl <- bind_rows(summ)
spec_s <- register_analysis(
  analysis_id = "GSEA_summary", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = "fgseaMultilevel across Hallmark, Reactome and GO BP",
  model = "~ gleason_group", inference = "inferential",
  notes = "n_sig_nonredundant is the count after collapsing overlapping sets.")
write_result_table(summary_tbl, "fgsea_summary", spec_s, software_packages = "fgsea")

# ---- Sensitivity to the ranking statistic -------------------------------------
# The direction balance is the quantity the manuscript leans on, so it is
# reported under both rankings.
sens <- bind_rows(lapply(names(all_res), function(ct) {
  p <- direction_balance(all_res[[ct]], FDR_SIG)
  names(p) <- paste0(names(p), "_primary")
  q <- direction_balance(run_fgsea(ct, RANKING_SENS, collapse = FALSE)$res, FDR_SIG)
  names(q) <- paste0(names(q), "_sensitivity")
  cbind(data.frame(cell_type = ct), p, q)
}))
spec_r <- register_analysis(
  analysis_id = "GSEA_ranking_sensitivity", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = n_g1, n_group2 = n_g2, cell_population = "per cell type",
  method = paste0("Direction balance of significant sets: primary ranking ", RANKING,
                  ", sensitivity ranking ", RANKING_SENS),
  model = "~ gleason_group", inference = "descriptive")
write_result_table(sens, "pathway_ranking_sensitivity", spec_r, software_packages = "fgsea")

# ---- Figures ---------------------------------------------------------------
pdf(path_figures("fgsea.pdf"), width = 7.6, height = 8, useDingbats = FALSE)
for (ct in names(all_res)) {
  res <- all_res[[ct]]
  top <- res |> filter(is_main_pathway | padj < FDR_SIG) |> arrange(padj) |> head(25)
  if (!nrow(top)) top <- res |> arrange(padj) |> head(25)
  top$label <- gsub("_", " ", sub("^(HALLMARK|REACTOME|GOBP)_", "", top$pathway))
  top$label <- substr(top$label, 1, 60)
  print(ggplot(top, aes(x = NES, y = reorder(label, NES), fill = direction)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("enriched in 4+3" = pal_gleason()[["gleason_4plus3"]],
                                 "enriched in 3+4" = pal_gleason()[["gleason_3plus4"]])) +
    geom_text(aes(label = ifelse(padj < FDR_SIG,
                                 paste0("FDR ", signif(padj, 2)), "")),
              hjust = ifelse(top$NES > 0, -0.1, 1.1), size = 1.9, colour = "grey25") +
    labs(x = "normalized enrichment score", y = NULL, fill = NULL,
         title = paste0(ct, ": ranked pathway enrichment"),
         subtitle = paste0(n_g1, " x 3+4 vs ", n_g2, " x 4+3 patients; ",
                           sum(res$padj < FDR_SIG), " sets at FDR<0.05; ",
                           "mitochondrial genes excluded")) +
    theme_publication() + theme(axis.text.y = element_text(size = 5)))
}
dev.off()

message("\n--- fgsea summary ---")
print(as.data.frame(summary_tbl), row.names = FALSE)


# #############################################################################
# PART 3 OF 3: technical confound check
# #############################################################################

# =============================================================================
# 17b_check_technical_confounds.R
#
# Purpose:          Test whether the pathway enrichments from R/29 are driven by
#                   technical differences between the Gleason groups rather than
#                   by biology, BEFORE any pathway result is interpreted.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/fgsea_<celltype>.csv
#                   results/tables/de_pseudobulk_<celltype>.csv
# Outputs:          results/tables/technical_confound_check.csv
#                   results/tables/pathway_direction_asymmetry.csv
#                   results/figures/technical_confound_check.pdf
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-07
#
# WHAT PROMPTED THIS
#   Two patterns in the R/29 output are what a global technical shift looks
#   like, not what cell-type-specific biology looks like:
#     (a) the SAME pathways top independent compartments - aerobic respiration
#         in luminal and fibroblast, TNFA/NFKB in endothelial, club and myeloid;
#     (b) the direction balance is extremely asymmetric - fibroblast 16 sets up
#         in 4+3 against 451 up in 3+4; endothelial 8 against 386.
#   If 4+3 libraries are systematically shallower, more contaminated or less
#   complex, most genuine gene sets will appear depleted in 4+3 in every
#   compartment at once.
#
#   Note this cohort has NO batch variable (metadata/samples.csv), so a batch
#   effect cannot be modelled or excluded. That makes this check the only
#   available guard.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary
source(file.path(.r, "R", "functions", "theme_publication.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(ggplot2); library(patchwork)
})

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
samples <- read_samples(PRIMARY_COHORT)

# ---- 1. Do technical metrics differ by Gleason group? ----------------------
metrics <- c("nCount_RNA", "nFeature_RNA", "percent_mitochondrial",
             "percent_ribosomal", "log10_genes_per_umi", "decontx_contamination",
             "total_fragments", "TSS_enrichment", "fraction_in_peaks",
             "nucleosome_signal")

pp <- disc@meta.data |>
  group_by(sample_id, gleason_group) |>
  summarise(across(all_of(metrics), median), n_nuclei = n(), .groups = "drop")

compare_metrics <- function(pp) bind_rows(lapply(metrics, function(m) {
  a <- pp[[m]][pp$gleason_group == "gleason_4plus3"]
  b <- pp[[m]][pp$gleason_group == "gleason_3plus4"]
  w <- suppressWarnings(wilcox.test(a, b))
  data.frame(metric = m,
             median_3plus4 = signif(median(b), 4), median_4plus3 = signif(median(a), 4),
             fold_4plus3_over_3plus4 = signif(median(a) / median(b), 3),
             # Perfect separation means every 4+3 patient sits above (or below)
             # every 3+4 patient - the strongest possible confound at n=4v3,
             # and the Wilcoxon p-value floor for this design is 0.057.
             perfectly_separated = (min(a) > max(b)) || (max(a) < min(b)),
             wilcoxon_p = signif(w$p.value, 3),
             stringsAsFactors = FALSE)
}))
tech <- compare_metrics(pp)

message("--- Technical metrics by Gleason group (per-patient medians) ---")
print(as.data.frame(tech), row.names = FALSE)

confounded <- tech$metric[tech$perfectly_separated]
message("\nPerfectly separated by group: ",
        if (length(confounded)) paste(confounded, collapse = ", ") else "none")

# ---- 2. Direction asymmetry across compartments ----------------------------
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]

asym <- bind_rows(lapply(inferential, function(ct) {
  f <- path_tables(paste0("fgsea_", ct, ".csv"))
  if (!file.exists(f)) return(NULL)
  r <- read.csv(f, stringsAsFactors = FALSE)
  sig <- r[r$padj < settings$statistics$fdr_significant, ]
  de <- read.csv(path_tables(paste0("de_pseudobulk_", ct, ".csv")), stringsAsFactors = FALSE)
  data.frame(cell_type = ct,
             n_sig_sets = nrow(sig),
             n_up_4plus3 = sum(sig$NES > 0), n_up_3plus4 = sum(sig$NES < 0),
             pct_up_3plus4 = round(100 * mean(sig$NES < 0), 1),
             # A genuine biological contrast should not push nearly all gene
             # sets one way; a global depth or complexity shift will.
             median_logFC_all_genes = round(median(de$logFC, na.rm = TRUE), 4),
             pct_genes_negative_logFC = round(100 * mean(de$logFC < 0, na.rm = TRUE), 1),
             stringsAsFactors = FALSE)
}))
message("\n--- Pathway direction asymmetry ---")
print(as.data.frame(asym), row.names = FALSE)

# ---- 3. Do the shared top pathways recur across compartments? --------------
tops <- bind_rows(lapply(inferential, function(ct) {
  f <- path_tables(paste0("fgsea_", ct, ".csv"))
  if (!file.exists(f)) return(NULL)
  r <- read.csv(f, stringsAsFactors = FALSE)
  r <- r[r$padj < settings$statistics$fdr_significant & r$is_main_pathway, ]
  if (!nrow(r)) return(NULL)
  head(r[order(r$padj), c("pathway", "NES", "padj")], 10) |> mutate(cell_type = ct)
}))
shared <- tops |> count(pathway, name = "n_compartments") |>
  filter(n_compartments >= 3) |> arrange(desc(n_compartments))
message("\nPathways in the top 10 of >=3 independent compartments: ", nrow(shared))
if (nrow(shared)) print(as.data.frame(head(shared, 10)), row.names = FALSE)

# ---- 4. Verdict ------------------------------------------------------------
n_perfect <- length(confounded)
# Direction asymmetry is the PRIMARY symptom and is judged on its own. An
# earlier version of this logic keyed only on perfect separation of a technical
# metric, and so returned "no confound" for the all-race cohort even though
# 89-98% of significant sets in six of seven compartments still pointed one way.
# Balanced technical metrics do not license interpretation if the output still
# looks like a global shift.
n_extreme <- sum(asym$pct_up_3plus4 > 85 | asym$pct_up_3plus4 < 15, na.rm = TRUE)
frac_extreme <- n_extreme / nrow(asym)
verdict <- if (frac_extreme >= 0.5) {
  "PATHWAY_RESULTS_CONFOUNDED_DO_NOT_INTERPRET"
} else if (n_extreme > 0 || n_perfect >= 1 || nrow(shared) >= 3) {
  "PARTIAL_CONFOUNDING_INTERPRET_WITH_CAUTION"
} else "NO_STRONG_TECHNICAL_CONFOUND_DETECTED"

message("\n=== VERDICT: ", verdict, " ===")
message(n_perfect, " metric(s) perfectly separated by group; ",
        n_extreme, " of ", nrow(asym), " compartments with extreme (>85% or <15%) ",
        "direction asymmetry; ", nrow(shared),
        " pathway(s) shared across >=3 compartments")

res <- tech |> mutate(verdict = verdict, n_metrics_perfectly_separated = n_perfect,
                      n_compartments_extreme_asymmetry = n_extreme,
                      n_compartments_assessed = nrow(asym),
                      n_pathways_shared_3plus_compartments = nrow(shared))
spec <- register_analysis(
  analysis_id = "GSEA_technical_confound_check", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(samples$gleason_group == "gleason_3plus4"),
  n_group2 = sum(samples$gleason_group == "gleason_4plus3"),
  cell_population = "all discovery nuclei",
  method = "Per-patient technical metrics tested against Gleason group; pathway direction asymmetry",
  model = "none (diagnostic)", inference = "descriptive",
  notes = paste0("Run BEFORE interpreting any pathway result. Verdict: ", verdict,
                 ". This cohort has no batch variable, so batch cannot be ",
                 "modelled or excluded."))
write_result_table(as.data.frame(res), "technical_confound_check", spec)
write_result_table(as.data.frame(asym), "pathway_direction_asymmetry", spec)

pdf(path_figures("technical_confound_check.pdf"), width = 7.6, height = 8,
    useDingbats = FALSE)
long <- pp |> tidyr::pivot_longer(all_of(metrics), names_to = "metric", values_to = "value")
print(ggplot(long, aes(x = gleason_group, y = value, colour = gleason_group)) +
  geom_point(size = 1.4, position = position_jitter(width = 0.1, height = 0)) +
  stat_summary(fun = median, geom = "crossbar", width = 0.4, linewidth = 0.22,
               colour = "grey35") +
  facet_wrap(~ metric, scales = "free_y", ncol = 4) +
  scale_colour_gleason() +
  labs(x = NULL, y = "per-patient median", colour = NULL,
       title = "Technical metrics by Gleason group",
       subtitle = "Each point is one patient. Perfect separation at n=4 vs 3 is a confound, not a result.") +
  theme_publication() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                     legend.position = "bottom"))
print(ggplot(asym, aes(x = reorder(cell_type, pct_up_3plus4), y = pct_up_3plus4)) +
  geom_col(fill = "grey65", width = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "#B2182B", linewidth = 0.3) +
  coord_flip() +
  geom_text(aes(label = paste0(n_up_3plus4, "/", n_sig_sets)), hjust = -0.1, size = 2.2) +
  scale_y_continuous(limits = c(0, 115), expand = c(0, 0)) +
  labs(x = NULL, y = "% of significant gene sets enriched in 3+4",
       title = "Direction asymmetry of significant gene sets",
       subtitle = "A real contrast should sit near 50%; a global technical shift pushes sets one way") +
  theme_publication())
dev.off()
message("Wrote ", .rel_to_root(path_figures("technical_confound_check.pdf")))
