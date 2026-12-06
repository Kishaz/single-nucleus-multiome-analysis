# =============================================================================
# 26_estimate_detection_limits.R
#
# Purpose:          Turn "nothing was significant" into "differences larger than
#                   X would have been found". Known effects are injected into the
#                   real patient-level data and the primary analysis is asked to
#                   recover them.
# Inputs:           results/_objects/multiome_final.rds
#                   results/_objects/multiome_chromvar.rds
#                   results/tables/{de,da}_pseudobulk_<celltype>.csv (feature sets)
#                   results/tables/composition_per_patient.csv
# Outputs:          results/tables/detection_limits.csv
#                   results/tables/detection_limit_summary.csv
# Statistical unit: patient (5 vs 5)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# THE DESIGN
#   Accessibility and expression: the real pseudobulk counts are split into two
#   balanced halves that are NOT the grade split (so no real grade difference
#   can masquerade as recovered signal), and in 4% of features one half is
#   changed by a known fold - half the features up (counts multiplied), half
#   down (binomial thinning). The primary edgeR model is refitted and the share
#   of changed features found at FDR < 0.05 is recorded, by abundance tertile.
#   Because the data are the real patients, the between-patient variability the
#   estimate reflects is the variability the grade comparison actually faced.
#
#   Motif activity: in 5% of motifs a shift of k between-patient standard
#   deviations is added to one half of the patient-level chromVAR z-scores, and
#   limma is refitted.
#
#   Composition: the difference in a cell type's mean proportion detectable with
#   80% power by a two-sided t-test at 5 vs 5, from the observed spread of that
#   proportion between patients.
#
# The detection limit reported is the smallest injected effect recovered in at
# least 80% of cases (median over repeats and splits).
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix)
  library(edgeR); library(limma); library(parallel)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
N_WORKERS <- max(1L, min(14L, parallel::detectCores() - 2L))
FOLDS   <- c(1.25, 1.5, 2, 3, 4, 8)
SD_SHIFTS <- c(0.5, 1, 1.5, 2, 3, 4)
N_SPLITS <- 3          # non-grade balanced splits
N_REPEATS <- 2         # injections per split
FRAC_CHANGED <- 0.04
RECALL_TARGET <- 0.8

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
samples <- read_samples(PRIMARY_COHORT)
cov_all <- grade_covariates(samples)
patients <- rownames(cov_all)
grade_set <- sort(patients[cov_all$group == "gleason_4plus3"])

# Balanced splits that are neither the grade split nor its mirror, chosen once
# with a fixed seed.
all_splits <- combn(patients, 5, simplify = FALSE)
all_splits <- Filter(function(m) !identical(sort(m), grade_set) &&
                       !identical(sort(setdiff(patients, m)), grade_set), all_splits)
set.seed(PROJECT_SEED)
splits <- all_splits[sample(length(all_splits), N_SPLITS)]

obj <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]; rm(obj)
meta <- disc@meta.data
pbs <- list()
for (mod in c("RNA", "ATAC")) {
  counts <- GetAssayData(disc, assay = mod, layer = "counts")
  prefix <- if (mod == "RNA") "de_pseudobulk_" else "da_pseudobulk_"
  id <- if (mod == "RNA") "gene" else "peak"
  for (ct in inferential) {
    f <- path_tables(paste0(prefix, ct, ".csv"))
    if (!file.exists(f)) next
    feats <- read.csv(f, stringsAsFactors = FALSE)[[id]]
    pb <- pseudobulk(counts, meta$cell_type_reviewed, meta$sample_id, ct, patients)
    pb$counts <- pb$counts[feats, , drop = FALSE]
    pbs[[paste(mod, ct, sep = "|")]] <- pb
  }
}
rm(disc, counts); invisible(gc(verbose = FALSE))

# ---- Accessibility and expression --------------------------------------------------
inject_and_fit <- function(key, split_i, rep_i, fold) {
  pb <- pbs[[key]]
  members <- splits[[split_i]]
  set.seed(PROJECT_SEED + 1000 * split_i + 10 * rep_i)
  cnt <- pb$counts
  n <- nrow(cnt)
  changed <- sample(n, round(FRAC_CHANGED * n))
  up <- changed[seq_along(changed) %% 2 == 1]
  down <- setdiff(changed, up)
  cols <- which(colnames(cnt) %in% members)
  cnt[up, cols] <- round(cnt[up, cols] * fold)
  cnt[down, cols] <- matrix(rbinom(length(down) * length(cols),
                                   size = as.vector(cnt[down, cols]), prob = 1 / fold),
                            nrow = length(down))
  pb$counts <- cnt
  cov <- cov_all
  cov$group <- factor(ifelse(rownames(cov) %in% members, "gleason_4plus3", "gleason_3plus4"),
                      levels = GRADE_LEVELS)
  f <- fit_edger(pb, cov, features = rownames(cnt), sort_by = "none")
  if (is.null(f)) return(NULL)
  tt <- f$table[rownames(cnt), ]
  tier <- ntile(tt$logCPM, 3)
  data.frame(key = key, split = split_i, rep = rep_i, fold = fold,
             abundance_tier = c("low", "mid", "high")[tier[changed]],
             found = tt$FDR[changed] < FDR_SIG & sign(tt$logFC[changed]) ==
               ifelse(changed %in% up, 1, -1)) |>
    group_by(key, split, rep, fold, abundance_tier) |>
    summarise(n_changed = n(), recall = mean(found), .groups = "drop") |>
    mutate(false_positives = sum(tt$FDR[-changed] < FDR_SIG))
}

jobs <- expand.grid(key = names(pbs), split = seq_len(N_SPLITS), rep = seq_len(N_REPEATS),
                    fold = FOLDS, stringsAsFactors = FALSE)
message(nrow(jobs), " injection fits on ", N_WORKERS, " workers ...")
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(jobs)), function(i)
  inject_and_fit(jobs$key[i], jobs$split[i], jobs$rep[i], jobs$fold[i]),
  mc.cores = N_WORKERS, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop(sum(bad), " injection fits failed: ", as.character(res[[which(bad)[1]]]),
                   call. = FALSE)
message("done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

feat <- bind_rows(res) |>
  tidyr::separate(key, c("modality", "cell_type"), sep = "\\|") |>
  group_by(modality, cell_type, abundance_tier, fold) |>
  summarise(effect = paste0(dplyr::first(fold), "-fold"), effect_size = dplyr::first(fold),
            median_recall = median(recall), min_recall = min(recall),
            median_false_positives = median(false_positives), n_fits = n(),
            .groups = "drop") |>
  select(-fold)

# ---- Motif activity -------------------------------------------------------------------------
cv <- readRDS(path_results("_objects", "multiome_chromvar.rds"))
zmat <- cv$z
z_sample <- sub("\\|\\|.*$", "", colnames(zmat))
z_ct <- sub("^.*\\|\\|", "", colnames(zmat))
motif <- list()
for (ct in inferential) {
  sel <- which(z_ct == ct & z_sample %in% patients)
  pm <- zmat[, sel, drop = FALSE]; colnames(pm) <- z_sample[sel]
  pm <- pm[, intersect(patients, colnames(pm)), drop = FALSE]
  pm <- pm[rowSums(is.finite(pm)) == ncol(pm), , drop = FALSE]
  if (ncol(pm) < length(patients)) next
  sds <- apply(pm, 1, sd)
  for (si in seq_len(N_SPLITS)) for (ri in seq_len(N_REPEATS)) for (k in SD_SHIFTS) {
    set.seed(PROJECT_SEED + 1000 * si + 10 * ri)
    changed <- sample(nrow(pm), round(0.05 * nrow(pm)))
    grp <- factor(ifelse(colnames(pm) %in% splits[[si]], "b", "a"))
    x <- pm
    x[changed, grp == "b"] <- x[changed, grp == "b"] + k * sds[changed]
    tt <- topTable(eBayes(lmFit(x, model.matrix(~ grp)), trend = TRUE, robust = TRUE),
                   coef = 2, number = Inf, sort.by = "none")
    motif[[length(motif) + 1]] <- data.frame(
      modality = "motif", cell_type = ct, abundance_tier = "all", effect_size = k,
      recall = mean(tt$adj.P.Val[changed] < FDR_SIG & tt$logFC[changed] > 0),
      false_positives = sum(tt$adj.P.Val[-changed] < FDR_SIG))
  }
}
motif_tbl <- bind_rows(motif) |>
  group_by(modality, cell_type, abundance_tier, effect_size) |>
  summarise(effect = paste0(dplyr::first(effect_size), " SD"), median_recall = median(recall),
            min_recall = min(recall), median_false_positives = median(false_positives),
            n_fits = n(), .groups = "drop")

# ---- Composition -------------------------------------------------------------------------------
comp <- read.csv(path_tables("composition_per_patient.csv"), stringsAsFactors = FALSE)
comp <- comp[comp$sample_id %in% patients, ]
t_needed <- qt(0.975, 8) + qt(0.80, 8)
comp_tbl <- comp |>
  group_by(cell_type = cell_type_reviewed) |>
  summarise(mean_proportion = mean(proportion), sd_proportion = sd(proportion), .groups = "drop") |>
  mutate(modality = "composition", abundance_tier = "all",
         detectable_difference = t_needed * sd_proportion * sqrt(2 / 5),
         detectable_fold = (mean_proportion + detectable_difference / 2) /
                           pmax(mean_proportion - detectable_difference / 2, 1e-4))

# ---- Summaries ------------------------------------------------------------------------------------
limits <- bind_rows(feat, motif_tbl)
summary_tbl <- limits |>
  group_by(modality, cell_type, abundance_tier) |>
  summarise(detection_limit = if (any(median_recall >= RECALL_TARGET))
              min(effect_size[median_recall >= RECALL_TARGET]) else NA_real_,
            unit = if (first(modality) == "motif") "SD of patient-level deviation" else "fold change",
            recall_at_largest_effect = median_recall[which.max(effect_size)],
            .groups = "drop") |>
  bind_rows(comp_tbl |> transmute(modality, cell_type, abundance_tier,
                                  detection_limit = round(detectable_difference, 4),
                                  unit = "absolute difference in mean proportion (80% power, t-test)",
                                  recall_at_largest_effect = NA_real_)) |>
  as.data.frame()

spec <- register_analysis(
  analysis_id = "POWER_detection_limits", cohort = PRIMARY_COHORT,
  comparison = "injected effects between balanced non-grade splits",
  group1_label = "half A", group2_label = "half B",
  n_group1 = 5, n_group2 = 5, cell_population = "per cell type",
  method = paste0("Known fold changes injected into ", 100 * FRAC_CHANGED,
                  "% of features of the real pseudobulk (", N_SPLITS, " splits x ",
                  N_REPEATS, " repeats); recall at FDR < ", FDR_SIG,
                  " with the primary edgeR/limma models; composition from a two-sided t-test"),
  model = "~ group", inference = "descriptive",
  notes = paste0("detection_limit = smallest effect recovered with median recall >= ",
                 RECALL_TARGET, ". Composition limits are analytic."))
write_result_table(as.data.frame(limits), "detection_limits", spec,
                   software_packages = c("edgeR", "limma"))
write_result_table(summary_tbl, "detection_limit_summary", spec)
print(summary_tbl, row.names = FALSE)
