# =============================================================================
# 25_permute_patient_labels.R
#
# Purpose:          An exact null for every headline statistic. Ten patients
#                   split five against five in only 252 ways (126 distinct
#                   splits; swapping the two groups only reverses signs). Every
#                   split is analyzed exactly as the grade comparison is, and
#                   the real grade split is placed within that distribution.
# Inputs:           results/_objects/multiome_final.rds
#                   results/_objects/multiome_chromvar.rds
#                   results/tables/{de,da}_pseudobulk_<celltype>.csv (feature sets)
# Outputs:          results/tables/permutation_partitions.csv
#                   results/tables/permutation_statistics.csv
#                   results/tables/permutation_summary.csv
#                   results/tables/permutation_covariate_association.csv
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY
#   Whether a pathway direction balance is "extreme", or a count of nominal
#   results "nothing", depends on the data's correlation structure as much as
#   on biology, so conventions cannot decide it. Here the reference is the
#   cohort itself: how often does an arbitrary balanced
#   split of these ten men produce a signal as large, or as one-sided, as the
#   grade split does?
#
#   Each split also has a difference in mean age, mitochondrial content,
#   ambient contamination and sequencing depth between its two halves. Across
#   the 126 splits, the statistic that tracks the RNA direction imbalance most
#   closely identifies what that imbalance follows.
#
# FAITHFUL TO THE PRIMARY ANALYSIS
#   The model, gene ranking and gene sets are those of R/21-R/24 and R/29 (shared code in
#   R/functions/pseudobulk.R). Feature sets are fixed to those of the primary
#   fit; with five patients per group filterByExpr selects the same features
#   for every balanced split in any case. Two concessions to run time, applied
#   identically to the grade split so that it is compared like with like:
#   gene-set p-values use fgsea's default precision (eps = 1e-10) rather than
#   exact, which changes nothing at FDR 0.05, and redundant sets are not
#   collapsed.
#
# DETERMINISM
#   Splits run in parallel, each in a forked worker with single-threaded
#   linear algebra, and each seeds itself; the result does not depend on the
#   number of workers or the order in which they finish. Each split is cached,
#   keyed on its inputs, so an interrupted run resumes.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))
source(file.path(.r, "R", "functions", "permutation.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(edgeR); library(limma); library(parallel)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
RANKING <- settings$statistics$pathway_ranking_statistic
MT      <- settings$qc$mitochondrial_pattern
N_WORKERS <- max(1L, min(14L, parallel::detectCores() - 2L))

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
samples_all <- read_samples()
samples <- read_samples(PRIMARY_COHORT)
patients <- samples$sample_id
observed_4plus3 <- sort(samples$sample_id[samples$gleason_group == "gleason_4plus3"])

# ---- Patient-level inputs, computed once -----------------------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
keep <- obj$sample_id %in% patients
meta <- obj@meta.data[keep, ]
rna  <- GetAssayData(obj, assay = "RNA",  layer = "counts")[, keep]
atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")[, keep]

tech_metrics <- c("nCount_RNA", "nFeature_RNA", "percent_mitochondrial",
                  "decontx_contamination", "total_fragments", "TSS_enrichment",
                  "fraction_in_peaks", "nucleosome_signal")
tech <- meta |> group_by(sample_id) |>
  summarise(across(all_of(tech_metrics), median), .groups = "drop") |> as.data.frame()
rownames(tech) <- tech$sample_id
clin <- grade_covariates(samples_all, patients)

primary_features <- function(prefix, ct, id) {
  f <- path_tables(paste0(prefix, ct, ".csv"))
  if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE)[[id]] else NULL
}
pb_rna <- list(); pb_atac <- list(); feat_rna <- list(); feat_atac <- list()
all_pts <- patients
for (ct in inferential) {
  feat_rna[[ct]]  <- primary_features("de_pseudobulk_", ct, "gene")
  feat_atac[[ct]] <- primary_features("da_pseudobulk_", ct, "peak")
  pb_rna[[ct]]  <- pseudobulk(rna,  meta$cell_type_reviewed, meta$sample_id, ct, all_pts)
  pb_atac[[ct]] <- pseudobulk(atac, meta$cell_type_reviewed, meta$sample_id, ct, all_pts)
}
rm(obj, rna, atac); invisible(gc(verbose = FALSE))

cv <- readRDS(path_results("_objects", "multiome_chromvar.rds"))
zmat <- cv$z
z_sample <- sub("\\|\\|.*$", "", colnames(zmat))
z_ct     <- sub("^.*\\|\\|", "", colnames(zmat))
rm(cv)

collections <- load_gene_set_collections()

# ---- One split ---------------------------------------------------------------------
# The per-split analysis lives in R/functions/permutation.R so that the split
# cache is keyed on that code alone: editing how results are summarized here
# does not throw away hours of split fits.
split_data <- list(clin = clin, inferential = inferential, feat_rna = feat_rna,
                   feat_atac = feat_atac, pb_rna = pb_rna, pb_atac = pb_atac,
                   zmat = zmat, z_sample = z_sample, z_ct = z_ct,
                   collections = collections, ranking = RANKING, mt_pattern = MT,
                   fdr = FDR_SIG, seed = PROJECT_SEED,
                   min_size = settings$statistics$pathway_min_set_size,
                   max_size = settings$statistics$pathway_max_set_size)

# ---- The splits --------------------------------------------------------------------
# Primary: the 126 distinct 5-vs-5 splits are those NOT containing the first
# patient in the 4+3-labeled half, paired with their mirror image. The real
# split is represented by whichever of itself or its mirror is in that set;
# signed statistics are reported for the orientation of the real grade labels.
design_splits <- function(pool, k, distinct_by_mirror) {
  sp <- combn(pool, k, simplify = FALSE)
  if (distinct_by_mirror) sp <- Filter(function(m) !(pool[1] %in% m), sp)
  sp
}
primary_splits <- design_splits(patients, 5, TRUE)
mirror <- function(m, pool) sort(setdiff(pool, m))
obs_key <- if (patients[1] %in% observed_4plus3) mirror(observed_4plus3, patients) else observed_4plus3
obs_flipped <- patients[1] %in% observed_4plus3
message(length(primary_splits), " distinct primary splits; ", N_WORKERS, " workers")

cache <- fingerprinted_cache(
  path_results("_objects", "_permutation_cache"),
  c(path_results("_objects", "multiome_final.rds"),
    path_results("_objects", "multiome_chromvar.rds"),
    path_tables("compartment_inference_status.csv"),
    proj_path("R", "functions", "pseudobulk.R"),
    proj_path("R", "functions", "permutation.R")))

jobs <- lapply(primary_splits, function(m) list(set = "primary", members = sort(m),
                                                pool = patients, what = c("rna", "atac", "motif")))
job_file <- function(j) file.path(cache, paste0(j$set, "_", paste(j$members, collapse = "-"), ".rds"))
todo <- Filter(function(j) !file.exists(job_file(j)), jobs)

# Timing check: `PERMUTATION_TIMING=1 Rscript R/21_...` analyses the grade split
# once, reports how long it took, and stops without writing anything.
if (nzchar(Sys.getenv("PERMUTATION_TIMING"))) {
  t1 <- Sys.time()
  r <- analyse_split(obs_key, patients, split_data)
  secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  print(r)
  message(sprintf("One split: %.0f s -> about %.1f h for %d splits on %d workers",
                  secs, secs * length(jobs) / N_WORKERS / 3600, length(jobs), N_WORKERS))
  quit(save = "no")
}
message(length(jobs) - length(todo), " splits cached; ", length(todo), " to run")

t0 <- Sys.time()
res <- mclapply(todo, function(j) {
  r <- analyse_split(j$members, j$pool, split_data, j$what)
  saveRDS(r, job_file(j))
  TRUE
}, mc.cores = N_WORKERS, mc.preschedule = FALSE)
failed <- which(!vapply(res, isTRUE, logical(1)))
if (length(failed)) {
  stop(length(failed), " splits failed (rerun resumes from the cache), e.g.: ",
       as.character(res[[failed[1]]]), call. = FALSE)
}
message("Splits run in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

# ---- Assemble --------------------------------------------------------------------------
split_id <- function(j) paste0(j$set, ":", paste(j$members, collapse = "-"))
stats <- bind_rows(lapply(jobs, function(j) {
  r <- readRDS(job_file(j))
  if (!nrow(r)) return(NULL)
  cbind(split = split_id(j), set = j$set, r)
}))

part <- bind_rows(lapply(jobs, function(j) {
  a <- j$members; b <- setdiff(j$pool, a)
  observed <- identical(a, obs_key)
  d <- vapply(tech_metrics, function(x) median(tech[a, x]) - median(tech[b, x]), numeric(1))
  data.frame(split = split_id(j), set = j$set, members_labeled_4plus3 = paste(a, collapse = ";"),
             is_grade_split = observed,
             grade_split_is_mirrored = j$set == "primary" && observed && obs_flipped,
             n_true_4plus3_in_group = sum(a %in% observed_4plus3),
             diff_mean_age = mean(clin[a, "age"]) - mean(clin[b, "age"]),
             diff_n_T3 = sum(clin[a, "stage"] == "T3") - sum(clin[b, "stage"] == "T3"),
             t(setNames(d, paste0("diff_median_", tech_metrics))),
             check.names = FALSE)
}))

# Orient signed statistics to the real grade labels: for the mirrored primary
# grade split, "up in 3+4" is "up in the 4+3-labeled half" of the stored split.
signed <- c("pct_sets_up_3plus4", "pct_sig_open_3plus4")
stats <- stats |>
  left_join(part[, c("split", "grade_split_is_mirrored")], by = "split") |>
  mutate(value = ifelse(statistic %in% signed & grade_split_is_mirrored & !is.na(value),
                        100 - value, value)) |>
  select(-grade_split_is_mirrored)

# Where does the grade split fall? Signal statistics: how many splits give at
# least as much. Direction statistics: how many are at least as one-sided
# (distance from 50%), which needs no orientation.
summ <- stats |>
  mutate(score = case_when(
    statistic %in% signed ~ abs(value - 50),
    statistic == "min_fdr" ~ -value,
    TRUE ~ value)) |>
  left_join(part[, c("split", "is_grade_split")], by = "split") |>
  group_by(set, modality, cell_type, statistic) |>
  summarise(n_splits = sum(!is.na(score)),
            grade_split_value = value[is_grade_split][1],
            null_median = median(value, na.rm = TRUE),
            null_q95 = unname(quantile(value, 0.95, na.rm = TRUE)),
            # A grade split with no value (e.g. no significant peaks, so no
            # direction) has no place in the distribution: NA, not p = 0.
            n_splits_at_least_as_extreme = if (is.na(score[is_grade_split][1])) NA_integer_
              else sum(score >= score[is_grade_split][1], na.rm = TRUE),
            empirical_p = n_splits_at_least_as_extreme / n_splits,
            .groups = "drop") |>
  as.data.frame()

# Which patient-level difference does the RNA imbalance follow? Across all
# primary splits, correlate each compartment's one-sidedness with the absolute
# between-half difference in each covariate.
covs <- c("diff_mean_age", "diff_n_T3", paste0("diff_median_", tech_metrics))
assoc <- stats |>
  filter(set == "primary", modality == "RNA", statistic == "pct_sets_up_3plus4",
         !is.na(value)) |>
  left_join(part, by = c("split", "set")) |>
  group_by(cell_type) |>
  group_modify(~ bind_rows(lapply(covs, function(cv) {
    # Signed: does "more sets up in the 3+4-labeled half" go with that half
    # being older / more contaminated / deeper? A positive rho means the
    # imbalance points towards the half with LOWER values of the covariate,
    # because differences are 4+3-labeled minus 3+4-labeled.
    ct <- suppressWarnings(cor.test(.x$value, .x[[cv]], method = "spearman", exact = FALSE))
    data.frame(covariate = cv, n_splits = nrow(.x),
               spearman_rho = round(unname(ct$estimate), 3), p = signif(ct$p.value, 3))
  }))) |>
  ungroup() |> as.data.frame()

spec <- register_analysis(
  analysis_id = "PERM_patient_labels", cohort = PRIMARY_COHORT,
  comparison = "every balanced split of the ten patients (126 distinct)",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "per cell type",
  method = paste0("Exhaustive relabeling of patients; each split analyzed with the ",
                  "primary edgeR QL, fgsea (", RANKING, ") and limma chromVAR models"),
  model = "~ group", inference = "descriptive",
  notes = paste0("empirical_p = share of splits at least as extreme as the grade split ",
                 "(direction statistics: distance from 50%). fgsea at default ",
                 "precision and without collapsing, for all splits alike."))
write_result_table(part, "permutation_partitions", spec)
write_result_table(stats, "permutation_statistics", spec, software_packages = c("edgeR", "fgsea", "limma"))
write_result_table(summ, "permutation_summary", spec, software_packages = c("edgeR", "fgsea", "limma"))
write_result_table(assoc, "permutation_covariate_association", spec)

message("\n--- where the grade split falls ---")
print(summ[summ$statistic %in% c("pct_sets_up_3plus4", "n_fdr05", "n_sig_sets"), ], row.names = FALSE)
message("\n--- what the RNA imbalance follows (strongest per compartment) ---")
print(assoc |> group_by(cell_type) |> slice_max(abs(spearman_rho), n = 3) |> as.data.frame(),
      row.names = FALSE)
