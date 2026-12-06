# =============================================================================
# 31_score_programs_by_patient.R
#
# Purpose:          Score named gene programmes in every man, in every cell
#                   type, from the expression and from the promoter
#                   accessibility of the same nuclei, and test each against the
#                   exact null of all 126 balanced divisions of the ten men.
# Inputs:           results/tables/pseudobulk_counts_<celltype>.csv.gz
#                   results/tables/fgsea_<celltype>.csv
#                   results/tables/permutation_partitions.csv
#                   results/_objects/multiome_final.rds
# Outputs:          results/tables/program_selection.csv
#                   results/tables/program_scores_by_patient.csv
#                   results/tables/program_grade_tests.csv
#                   results/tables/program_block_tests.csv
#                   results/tables/program_block_null.csv
#                   results/tables/program_cell_type_tests.csv
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-18
#
# WHY
#   The ranked gene-set analysis (R/29) reports how many sets move and in
#   which direction, pooled over thousands of genes. It cannot show whether
#   the men of one grade actually sit apart, and its one-sidedness turned out
#   to be common to arbitrary divisions of the same men (R/25). Scoring each
#   man directly puts the comparison back on the unit the paper uses, and
#   scoring the promoters of the same genes asks whether the chromatin shares
#   whatever the transcriptome shows.
#
# SCORE
#   Each gene is put on a common scale across the ten men (z-score of log CPM)
#   and averaged over the programme's genes. The man's own average over every
#   scored gene is then subtracted, so a man whose whole profile sits high
#   (depth, TSS signal) does not appear high on every programme. As a check,
#   the same score is computed against expression-matched control genes, as
#   Seurat's module scores do. Promoter accessibility is summed over every peak
#   overlapping a gene's promoter (-2 kb to +200 bp of the transcription start,
#   as in R/23), normalized to the man's total accessibility in that cell type.
#
# WHICH PROGRAMMES
#   Luminal proliferation (E2F targets, G2M checkpoint) and androgen response
#   are fixed in advance: they are what Gleason pattern 4 is expected to move.
#   The programmes that carry the expression shift are chosen by a rule, not
#   by eye: the Hallmark sets significant in the most cell types in R/29, ties
#   broken by median enrichment, adding a set only if it shares fewer than
#   MAX_JACCARD of its genes with each set already chosen. Hypoxia and p53
#   (the first choice, before the rule) are kept as a sensitivity set. Every
#   Hallmark inflammation and immune-signaling set is tested as its own block.
#
# TESTS
#   Per programme and cell type: the difference in mean score, 4+3 minus 3+4,
#   and the share of the 126 divisions at least as large in absolute value.
#   Per block: one score per man (mean over the block's programmes and cell
#   types), tested the same way; these are the tests the text relies on.
#   Both are repeated in the eight pT3 tumors alone, against all 56 ways of
#   choosing their three 3+4 men. Each block that spans cell types is also
#   tested within each cell type, so a claim made for the pooled block can be
#   checked cell type by cell type.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(Seurat); library(Signac); library(edgeR)
  library(GenomicRanges)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
N_RULE_PROGRAMS <- 3L     # programmes the rule picks to carry the shift
MAX_JACCARD <- 0.10       # most gene overlap allowed between chosen programmes
N_CONTROL_BINS <- 25L     # expression bins for the matched-control check

CELL_TYPES <- c("luminal_epithelial_KLK3", "basal_epithelial", "club_epithelial",
                "fibroblast", "endothelial", "myeloid", "t_cell")
LUMINAL <- "luminal_epithelial_KLK3"
H <- function(x) paste0("HALLMARK_", x)
GRADE_PROGRAMS <- H(c("E2F_TARGETS", "G2M_CHECKPOINT", "ANDROGEN_RESPONSE"))
SENSITIVITY_PROGRAMS <- H(c("TNFA_SIGNALING_VIA_NFKB", "HYPOXIA", "P53_PATHWAY"))
IMMUNE_PROGRAMS <- H(c("INFLAMMATORY_RESPONSE", "INTERFERON_GAMMA_RESPONSE",
                       "INTERFERON_ALPHA_RESPONSE", "IL6_JAK_STAT3_SIGNALING",
                       "IL2_STAT5_SIGNALING", "COMPLEMENT", "ALLOGRAFT_REJECTION"))

samples <- read_samples(PRIMARY_COHORT)
ids <- samples$sample_id
g43 <- ids[samples$gleason_group == "gleason_4plus3"]
g34 <- setdiff(ids, g43)
pT3 <- ids[samples$pathologic_t_stage != "T2"]
assert_patient_level(length(g34), length(g43))
assert_patient_level(length(intersect(g34, pT3)), length(intersect(g43, pT3)), min_per_group = 3)

# ---- The divisions -------------------------------------------------------------------------
# The same 126 divisions as every other exact null in the paper (R/25).
parts <- read.csv(path_tables("permutation_partitions.csv"), stringsAsFactors = FALSE) |>
  dplyr::filter(set == "primary")
DIVISIONS <- strsplit(parts$members_labeled_4plus3, ";")
stopifnot(length(DIVISIONS) == choose(10, 5) / 2, sum(parts$is_grade_split) == 1,
          all(unlist(DIVISIONS) %in% ids))
GRADE_DIVISION <- which(parts$is_grade_split)
# Within pT3 alone the groups are unequal (three against five), so no division
# is its own mirror and all 56 are distinct.
DIVISIONS_T3 <- combn(pT3, length(intersect(g34, pT3)), simplify = FALSE)

# Difference in mean score between the two groups of every division.
division_diffs <- function(x, divisions, pool) {
  vapply(divisions, function(s) mean(x[setdiff(pool, s)]) - mean(x[s]), numeric(1))
}
exact_test <- function(x) {
  x <- x[ids]
  obs <- mean(x[g43]) - mean(x[g34])
  null <- division_diffs(x, DIVISIONS, ids)
  xt <- x[pT3]
  obs_t3 <- mean(xt[intersect(g43, pT3)]) - mean(xt[intersect(g34, pT3)])
  null_t3 <- division_diffs(xt, DIVISIONS_T3, pT3)
  c(diff_4plus3_minus_3plus4 = obs,
    p_exact = mean(abs(null) >= abs(obs) - 1e-12),
    diff_pT3_only = obs_t3,
    p_exact_pT3_only = mean(abs(null_t3) >= abs(obs_t3) - 1e-12))
}

# ---- Gene sets and the selection rule ------------------------------------------------------
hallmark <- load_gene_set_collections()$HALLMARK
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
fg <- bind_rows(lapply(CELL_TYPES, function(ct)
  read.csv(path_tables(paste0("fgsea_", ct, ".csv")), stringsAsFactors = FALSE) |>
    dplyr::filter(collection == "HALLMARK") |> mutate(cell_type = ct)))
breadth <- fg |>
  dplyr::filter(!pathway %in% GRADE_PROGRAMS) |>
  group_by(pathway) |>
  summarise(n_cell_types_significant = sum(padj < FDR_SIG),
            median_NES = median(NES), .groups = "drop") |>
  arrange(desc(n_cell_types_significant), desc(abs(median_NES)))
chosen <- character(0); reason <- character(nrow(breadth))
for (i in seq_len(nrow(breadth))) {
  p <- breadth$pathway[i]
  if (length(chosen) >= N_RULE_PROGRAMS) { reason[i] <- "rule already complete"; next }
  if (breadth$n_cell_types_significant[i] == 0) { reason[i] <- "significant in no cell type"; next }
  ov <- vapply(chosen, function(q) jaccard(hallmark[[p]], hallmark[[q]]), numeric(1))
  if (length(ov) && max(ov) >= MAX_JACCARD) {
    reason[i] <- sprintf("shares %.0f%% of genes with %s", 100 * max(ov), names(ov)[which.max(ov)])
    next
  }
  chosen <- c(chosen, p); reason[i] <- "chosen"
}
selection <- breadth |> mutate(rank = row_number(), chosen = pathway %in% chosen, reason = reason)
stopifnot(length(chosen) == N_RULE_PROGRAMS)
message("Programmes chosen by the rule: ", paste(sub("HALLMARK_", "", chosen), collapse = ", "))

SETS <- hallmark[unique(c(GRADE_PROGRAMS, chosen, SENSITIVITY_PROGRAMS, IMMUNE_PROGRAMS))]
programs_for <- function(ct) {
  p <- c(chosen, SENSITIVITY_PROGRAMS, IMMUNE_PROGRAMS)
  if (ct == LUMINAL) p <- c(GRADE_PROGRAMS, p)
  unique(p)
}

# ---- Scaling -------------------------------------------------------------------------------
scaled <- function(y) {
  lc <- cpm(y, log = TRUE, prior.count = 2)
  list(z = t(scale(t(lc))), mean = rowMeans(lc))
}
rna_matrix <- function(ct) {
  m <- read.csv(path_tables(paste0("pseudobulk_counts_", ct, ".csv.gz")), row.names = 1,
                check.names = FALSE)
  m <- as.matrix(m[, ids])
  m <- m[!grepl(settings$qc$mitochondrial_pattern, rownames(m)), ]
  y <- calcNormFactors(DGEList(m))
  scaled(y[rowSums(cpm(y) >= 1) >= 5, , keep.lib.sizes = FALSE])
}
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]; rm(obj); invisible(gc())
atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
meta <- disc@meta.data
rm(disc); invisible(gc())
tss <- GenomicRanges::promoters(gene_ranges_hg38(), upstream = 2000, downstream = 200)
atac_matrix <- function(ct) {
  pb <- pseudobulk(atac, meta$cell_type_reviewed, meta$sample_id, ct, ids)
  m <- pb$counts[, ids]
  nf <- calcNormFactors(DGEList(m))$samples
  h <- findOverlaps(Signac::StringToGRanges(rownames(m)), tss)
  gm <- rowsum(m[queryHits(h), , drop = FALSE], mcols(tss)$gene_name[subjectHits(h)])
  y <- DGEList(gm, lib.size = nf$lib.size, norm.factors = nf$norm.factors)
  scaled(y[rowSums(gm > 0) >= 5 & rowSums(gm) >= 10, ])
}

score <- function(sc, genes, method = c("all_gene", "matched_control")) {
  method <- match.arg(method)
  f <- intersect(genes, rownames(sc$z))
  if (method == "all_gene") return(colMeans(sc$z[f, , drop = FALSE]) - colMeans(sc$z))
  bins <- cut(rank(sc$mean, ties.method = "first"), N_CONTROL_BINS, labels = FALSE)
  names(bins) <- rownames(sc$z)
  ctrl <- setdiff(names(bins)[bins %in% bins[f]], f)
  colMeans(sc$z[f, , drop = FALSE]) - colMeans(sc$z[ctrl, , drop = FALSE])
}

# ---- Score and test every programme in every cell type -------------------------------------
scores <- list(); tests <- list()
for (modality in c("RNA", "ATAC")) for (ct in CELL_TYPES) {
  sc <- if (modality == "RNA") rna_matrix(ct) else atac_matrix(ct)
  for (p in programs_for(ct)) {
    x <- score(sc, SETS[[p]], "all_gene")
    xm <- score(sc, SETS[[p]], "matched_control")
    scores[[length(scores) + 1]] <- data.frame(modality, cell_type = ct, program = p,
                                               sample_id = ids, score = round(x[ids], 5))
    tests[[length(tests) + 1]] <- data.frame(
      modality, cell_type = ct, program = p,
      n_genes_in_set = length(SETS[[p]]),
      n_genes_scored = length(intersect(SETS[[p]], rownames(sc$z))),
      t(exact_test(x)),
      p_exact_matched_control = exact_test(xm)[["p_exact"]])
  }
}
scores <- bind_rows(scores)
family_of <- function(program, cell_type) dplyr::case_when(
  program %in% GRADE_PROGRAMS & cell_type == LUMINAL ~ "figure: luminal grade programmes",
  program %in% chosen ~ "figure: programmes chosen by the rule",
  program %in% SENSITIVITY_PROGRAMS ~ "sensitivity: hypoxia and p53 set",
  program %in% IMMUNE_PROGRAMS ~ "inflammation and immune signaling")
tests <- bind_rows(tests) |>
  mutate(family = family_of(program, cell_type),
         # The heat map is one family: its 24 rows share one correction.
         family_q = ifelse(startsWith(family, "figure"), "figure", family)) |>
  group_by(modality, family_q) |>
  mutate(q_BH_within_family = p.adjust(p_exact, "BH")) |>
  ungroup() |> select(-family_q) |>
  mutate(across(c(diff_4plus3_minus_3plus4, diff_pT3_only), ~ round(.x, 4)),
         across(c(p_exact, p_exact_pT3_only, p_exact_matched_control, q_BH_within_family),
                ~ signif(.x, 4)))

# ---- One test per block --------------------------------------------------------------------
BLOCKS <- list(
  luminal_proliferation = list(programs = H(c("E2F_TARGETS", "G2M_CHECKPOINT")), cells = LUMINAL),
  luminal_androgen_response = list(programs = H("ANDROGEN_RESPONSE"), cells = LUMINAL),
  programmes_chosen_by_rule = list(programs = chosen, cells = CELL_TYPES),
  sensitivity_hypoxia_p53_set = list(programs = SENSITIVITY_PROGRAMS, cells = CELL_TYPES),
  inflammation_and_immune_signaling = list(programs = IMMUNE_PROGRAMS, cells = CELL_TYPES))
block_scores <- bind_rows(lapply(names(BLOCKS), function(b) scores |>
  dplyr::filter(program %in% BLOCKS[[b]]$programs, cell_type %in% BLOCKS[[b]]$cells) |>
  group_by(modality, sample_id) |>
  summarise(score = mean(score), n_scores_averaged = n_distinct(paste(program, cell_type)),
            .groups = "drop") |>
  mutate(block = b)))
block_tests <- block_scores |>
  group_by(block, modality) |>
  group_modify(~ {
    x <- setNames(.x$score, .x$sample_id)
    r <- exact_test(x)
    data.frame(n_scores_averaged = .x$n_scores_averaged[1], t(r),
               rank_of_pT2_men = paste(rank(-x[ids])[samples$pathologic_t_stage == "T2"],
                                       collapse = ","))
  }) |> ungroup() |>
  mutate(programs = vapply(block, function(b) paste(sub("HALLMARK_", "", BLOCKS[[b]]$programs),
                                                    collapse = ";"), ""),
         across(c(diff_4plus3_minus_3plus4, diff_pT3_only), ~ round(.x, 4)),
         across(c(p_exact, p_exact_pT3_only), ~ signif(.x, 4)))
cell_type_tests <- bind_rows(lapply(names(BLOCKS), function(b) {
  if (length(BLOCKS[[b]]$cells) < 2) return(NULL)
  scores |>
    dplyr::filter(program %in% BLOCKS[[b]]$programs) |>
    group_by(modality, cell_type, sample_id) |>
    summarise(score = mean(score), .groups = "drop") |>
    group_by(modality, cell_type) |>
    group_modify(~ data.frame(t(exact_test(setNames(.x$score, .x$sample_id))))) |>
    ungroup() |> mutate(block = b, .before = 1)
})) |>
  mutate(across(c(diff_4plus3_minus_3plus4, diff_pT3_only), ~ round(.x, 4)),
         across(c(p_exact, p_exact_pT3_only), ~ signif(.x, 4)))
block_null <- block_scores |>
  group_by(block, modality) |>
  group_modify(~ {
    x <- setNames(.x$score, .x$sample_id)
    data.frame(split = parts$split, is_grade_split = parts$is_grade_split,
               abs_difference = round(abs(division_diffs(x, DIVISIONS, ids)), 5))
  }) |> ungroup()
stopifnot(all(abs(block_null$abs_difference[block_null$is_grade_split] -
                  abs(block_tests$diff_4plus3_minus_3plus4[match(
                    paste(block_null$block, block_null$modality)[block_null$is_grade_split],
                    paste(block_tests$block, block_tests$modality))])) < 1e-3))
print(as.data.frame(block_tests[, c("block", "modality", "diff_4plus3_minus_3plus4", "p_exact",
                                    "p_exact_pT3_only", "rank_of_pT2_men")]))

# ---- Write ---------------------------------------------------------------------------------
spec <- register_analysis(
  analysis_id = "PROGRAMS_by_patient", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = length(g34), n_group2 = length(g43), cell_population = "per cell type",
  method = paste0("Per-patient programme score (gene z-scores across patients, averaged over ",
                  "the programme, minus the patient's all-gene average) from pseudobulk ",
                  "expression and from gene-level promoter accessibility (-2 kb/+200 bp); ",
                  "exact test against the 126 balanced divisions of R/25 and, in pT3 ",
                  "tumors alone, the 56 divisions of three against five"),
  model = "difference in mean score", inference = "inferential",
  notes = paste0("Programmes carrying the shift chosen by rule from R/29 (breadth, then ",
                 "median NES, gene overlap < ", MAX_JACCARD, "); block tests are the ",
                 "primary tests. p_exact_matched_control repeats the score against ",
                 "expression-matched control genes."))
write_result_table(selection, "program_selection", spec, software_packages = "msigdbr")
write_result_table(scores, "program_scores_by_patient", spec,
                   software_packages = c("edgeR", "Signac", "msigdbr"))
write_result_table(tests, "program_grade_tests", spec,
                   software_packages = c("edgeR", "Signac", "msigdbr"))
write_result_table(block_tests, "program_block_tests", spec,
                   software_packages = c("edgeR", "Signac", "msigdbr"))
write_result_table(cell_type_tests, "program_cell_type_tests", spec,
                   software_packages = c("edgeR", "Signac", "msigdbr"))
write_result_table(block_null, "program_block_null", spec,
                   software_packages = c("edgeR", "Signac", "msigdbr"))
