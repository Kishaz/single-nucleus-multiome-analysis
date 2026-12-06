# =============================================================================
# 27_test_clinical_confounding.R
#
# Purpose:          Ask whether the grade comparison is really a comparison of
#                   age or stage. Every accessibility and expression compartment
#                   is refitted with age, then stage, as a covariate, and within
#                   T3 tumors alone; and the expression pathways are ranked by
#                   age alone, to see whether the one-directional RNA shift
#                   follows age as closely as it follows grade.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/{de,da}_pseudobulk_<celltype>.csv
#                   results/tables/robust_differential_peaks.csv
# Outputs:          results/tables/clinical_collinearity.csv
#                   results/tables/adjusted_model_concordance.csv
#                   results/tables/candidate_features_adjusted.csv
#                   results/tables/pathway_direction_by_model.csv
# Statistical unit: patient (5 vs 5; 3 vs 5 within T3)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY
#   The 4+3 men are younger (mean 53 against 65 years) and every 4+3 tumor is
#   T3, against three of the five 3+4 tumors. Age almost separates the grades:
#   only one 4+3 man is older than the youngest 3+4 men. Any grade difference is
#   therefore also, potentially, an age or stage difference, and most of the
#   significant expression pathways point towards the OLDER group.
#
# WHAT THIS CAN AND CANNOT SHOW
#   Ten patients cannot estimate independent effects of grade, age and stage.
#   With age and grade this collinear, the age-adjusted grade coefficient rests
#   on the few men whose ages overlap and its uncertainty is large. The purpose
#   is sensitivity: does a result keep its direction and rough size when age or
#   stage is accounted for? Age and stage are fitted one at a time, never
#   together, and race is not added (the African-American stratum is reported
#   separately).
#
# FIXED FEATURE SETS
#   Every refit tests exactly the features tested in the primary fit, so that
#   estimates are compared on the same genes and peaks, and a candidate is never
#   silently filtered out of a sensitivity model.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix); library(edgeR)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
RANKING <- settings$statistics$pathway_ranking_statistic
MT      <- settings$qc$mitochondrial_pattern

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]
meta <- disc@meta.data
samples <- read_samples(PRIMARY_COHORT)
cov_all <- grade_covariates(samples)
status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
t3 <- rownames(cov_all)[cov_all$stage == "T3"]

# ---- 1. How entangled are grade, age and stage? --------------------------------
g <- as.integer(cov_all$group == "gleason_4plus3")
collin <- data.frame(
  quantity = c("mean_age_3plus4", "mean_age_4plus3", "median_age_3plus4", "median_age_4plus3",
               "age_range_3plus4", "age_range_4plus3", "point_biserial_r_age_grade",
               "wilcoxon_p_age_by_grade", "n_T2_3plus4", "n_T3_3plus4", "n_T2_4plus3",
               "n_T3_4plus3", "vif_grade_in_age_model"),
  value = c(
    mean(cov_all$age[g == 0]), mean(cov_all$age[g == 1]),
    median(cov_all$age[g == 0]), median(cov_all$age[g == 1]),
    paste(range(cov_all$age[g == 0]), collapse = "-"),
    paste(range(cov_all$age[g == 1]), collapse = "-"),
    round(cor(g, cov_all$age), 3),
    signif(suppressWarnings(wilcox.test(cov_all$age ~ g, exact = FALSE))$p.value, 3),
    sum(g == 0 & cov_all$stage == "T2"), sum(g == 0 & cov_all$stage == "T3"),
    sum(g == 1 & cov_all$stage == "T2"), sum(g == 1 & cov_all$stage == "T3"),
    round(1 / (1 - cor(g, cov_all$age)^2), 2)),
  stringsAsFactors = FALSE)
spec_c <- register_analysis(
  analysis_id = "CONF_collinearity", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(g == 0), n_group2 = sum(g == 1), cell_population = "patients",
  method = "Age and pathological stage by Gleason group", model = "none",
  inference = "descriptive")
write_result_table(collin, "clinical_collinearity", spec_c)
print(collin, row.names = FALSE)

# ---- 2. Refits ----------------------------------------------------------------------
models <- list(
  grade           = list(formula = ~ group,         patients = rownames(cov_all)),
  age_adjusted    = list(formula = ~ age + group,   patients = rownames(cov_all)),
  stage_adjusted  = list(formula = ~ stage + group, patients = rownames(cov_all)),
  T3_only         = list(formula = ~ group,         patients = t3))

candidates <- rbind(
  read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE) |>
    transmute(modality = "ATAC", cell_type, feature = peak),
  bind_rows(lapply(inferential, function(ct) {
    f <- path_tables(paste0("de_pseudobulk_", ct, ".csv"))
    if (!file.exists(f)) return(NULL)
    d <- read.csv(f, stringsAsFactors = FALSE)
    d <- d[d$FDR < FDR_SIG, ]
    if (nrow(d)) data.frame(modality = "RNA", cell_type = ct, feature = d$gene) else NULL
  })))
message("Candidates carried through every model: ", nrow(candidates))

assays <- list(RNA  = list(counts = GetAssayData(disc, assay = "RNA",  layer = "counts"),
                           table = "de_pseudobulk_", id = "gene"),
               ATAC = list(counts = GetAssayData(disc, assay = "ATAC", layer = "counts"),
                           table = "da_pseudobulk_", id = "peak"))

concord <- list(); cand <- list(); rna_tables <- list()
for (mod in names(assays)) {
  A <- assays[[mod]]
  for (ct in inferential) {
    f <- path_tables(paste0(A$table, ct, ".csv"))
    if (!file.exists(f)) next
    primary <- read.csv(f, stringsAsFactors = FALSE)
    features <- primary[[A$id]]
    message(sprintf("%s %-24s %6d features", mod, ct, length(features)))
    for (m in names(models)) {
      M <- models[[m]]
      pb <- pseudobulk(A$counts, meta$cell_type_reviewed, meta$sample_id, ct, M$patients)
      fit <- fit_edger(pb, cov_all[M$patients, , drop = FALSE], M$formula,
                       features = features, id_col = A$id, sort_by = "none")
      if (is.null(fit)) { message("    ", m, ": insufficient patients"); next }
      tt <- fit$table
      if (mod == "RNA") rna_tables[[paste(ct, m)]] <- tt
      both <- merge(primary[, c(A$id, "logFC", "PValue")], tt[, c(A$id, "logFC", "PValue")],
                    by = A$id, suffixes = c("_primary", "_model"))
      nom <- both$PValue_primary < 0.01
      concord[[paste(mod, ct, m)]] <- data.frame(
        modality = mod, cell_type = ct, model_name = m,
        n_patients_3plus4 = fit$n_group[["gleason_3plus4"]],
        n_patients_4plus3 = fit$n_group[["gleason_4plus3"]],
        n_features = nrow(tt), n_fdr05 = sum(tt$FDR < FDR_SIG),
        n_nominal_p01 = sum(tt$PValue < 0.01),
        spearman_logFC_vs_primary = round(cor(both$logFC_primary, both$logFC_model,
                                              method = "spearman"), 3),
        slope_logFC_vs_primary = round(unname(coef(lm(logFC_model ~ logFC_primary, both))[2]), 3),
        n_primary_nominal_p01 = sum(nom),
        pct_primary_nominal_same_sign = if (any(nom))
          round(100 * mean(sign(both$logFC_primary[nom]) == sign(both$logFC_model[nom])), 1)
          else NA_real_,
        stringsAsFactors = FALSE)
      mine <- candidates[candidates$modality == mod & candidates$cell_type == ct, ]
      if (nrow(mine)) {
        hit <- tt[match(mine$feature, tt[[A$id]]), c("logFC", "PValue", "FDR")]
        cand[[paste(mod, ct, m)]] <- cbind(mine, model_name = m, hit,
                                           n_patients = sum(fit$n_group))
      }
    }
  }
}

concord_tbl <- bind_rows(concord)
cand_tbl <- bind_rows(cand) |>
  group_by(modality, cell_type, feature) |>
  mutate(logFC_primary = logFC[model_name == "grade"],
         same_direction_as_primary = sign(logFC) == sign(logFC_primary),
         logFC_ratio_to_primary = round(logFC / logFC_primary, 2)) |>
  ungroup() |> as.data.frame()

spec_m <- register_analysis(
  analysis_id = "CONF_adjusted_models", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "per cell type",
  method = paste0("edgeR QL refits on the primary feature set: ~group, ~age+group, ",
                  "~stage+group, and ~group within T3 tumors (3 vs 5)"),
  model = "see model_name column", covariates = c("age", "pathological stage"),
  inference = "descriptive",
  notes = paste0("Sensitivity analyses. Age and grade are strongly collinear, so the ",
                 "adjusted grade coefficient is imprecise; the question is whether ",
                 "direction and rough size are kept, not significance."))
write_result_table(concord_tbl, "adjusted_model_concordance", spec_m, software_packages = "edgeR")
write_result_table(cand_tbl, "candidate_features_adjusted", spec_m, software_packages = "edgeR")

# ---- 3. Does the pathway shift follow grade, or age? --------------------------------
# Ranked by grade (primary), by grade adjusted for age, by grade within T3, and
# by AGE ALONE (~ age, no grade term). If the one-directional shift is a
# property of age, the age-only ranking should reproduce it.
collections <- load_gene_set_collections()
gsea_balance <- function(tt, stat_sign = 1) {
  st <- stat_sign * rank_statistic(tt, RANKING, exclude_pattern = MT, id_col = "gene")
  res <- run_gsea(sort(st, decreasing = TRUE), collections,
                  settings$statistics$pathway_min_set_size,
                  settings$statistics$pathway_max_set_size,
                  FDR_SIG, PROJECT_SEED, collapse = FALSE)
  direction_balance(res, FDR_SIG)
}

pw <- list()
for (ct in inferential) {
  for (m in c("grade", "age_adjusted", "T3_only")) {
    tt <- rna_tables[[paste(ct, m)]]
    if (is.null(tt)) next
    pw[[paste(ct, m)]] <- cbind(cell_type = ct, ranking = m, gsea_balance(tt))
  }
  # Age alone (~ age, no grade term). The per-year coefficient's statistic is
  # negated so that "up in 3+4" reads as "up in the OLDER patients", matching
  # the grade comparison, in which 3+4 is the older group.
  primary <- read.csv(path_tables(paste0("de_pseudobulk_", ct, ".csv")), stringsAsFactors = FALSE)
  pb <- pseudobulk(assays$RNA$counts, meta$cell_type_reviewed, meta$sample_id, ct,
                   rownames(cov_all))
  fit <- fit_edger(pb, cov_all, ~ age, features = primary$gene, id_col = "gene",
                   sort_by = "none", test = "age")
  if (!is.null(fit)) {
    row <- cbind(cell_type = ct, ranking = "age_only_older_as_3plus4",
                 gsea_balance(fit$table, stat_sign = -1))
    both <- merge(primary[, c("gene", "logFC")], fit$table[, c("gene", "logFC")], by = "gene")
    row$spearman_grade_vs_age_logFC <- round(cor(both$logFC.x, both$logFC.y,
                                                 method = "spearman"), 3)
    pw[[paste(ct, "age_only")]] <- row
  }
}
pw_tbl <- bind_rows(pw)
spec_p <- register_analysis(
  analysis_id = "CONF_pathway_direction_by_model", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4; and age",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "per cell type",
  method = paste0("fgsea direction balance under grade, age-adjusted grade, grade ",
                  "within T3, and age alone (older patients aligned with 3+4)"),
  model = "see ranking column", covariates = "age", inference = "descriptive",
  notes = paste0("spearman_grade_vs_age_logFC: correlation between the grade and ",
                 "per-year age coefficients across genes (negative = older ",
                 "patients resemble 3+4)."))
write_result_table(pw_tbl, "pathway_direction_by_model", spec_p,
                   software_packages = c("edgeR", "fgsea"))

message("\n--- candidate features across models ---")
print(cand_tbl[, c("modality", "cell_type", "feature", "model_name", "logFC", "PValue",
                   "same_direction_as_primary")], row.names = FALSE)
message("\n--- pathway direction by model ---")
print(pw_tbl, row.names = FALSE)
