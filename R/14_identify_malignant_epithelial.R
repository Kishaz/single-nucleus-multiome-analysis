# =============================================================================
# 14_identify_malignant_epithelial.R
#
# Purpose:          Classify epithelial nuclei as malignant, non-malignant or
#                   uncertain using TWO independent CNV callers plus epithelial
#                   identity, run per patient. Nuclei are allowed to remain
#                   unresolved rather than being forced into a binary call.
# Inputs:           results/_objects/multiome_annotated.rds
# Outputs:          results/investigations/malignancy_calls.csv
#                   results/investigations/malignancy_summary_by_patient.csv
#                   results/investigations/malignancy_caller_concordance.csv
#                   results/investigations/malignancy_evidence.pdf
# Statistical unit: nucleus for the call; patient for the summary
# Key parameters:   config/analysis_settings.yml:malignancy
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
#
# WHY TWO CALLERS
#   No expression-only CNV method is reliable in every setting. CopyKAT is the
#   primary caller and SCEVAN provides independent confirmation; agreement is
#   required for a positive call. Numbat would be preferable because it is
#   allele-aware, but it needs BAM/allelic data that is not available
#   (metadata/upstream_availability.md). It is gated in config, not silently skipped.
#
# WHY PER PATIENT
#   CNV calling compares cells against a normal baseline WITHIN a sample.
#   Pooling patients would let inter-patient expression differences masquerade
#   as copy-number events.
#
# NORMAL REFERENCE
#   Immune and endothelial nuclei from the same patient are used as the
#   diploid baseline. Where a patient has too few, the caller's own baseline
#   estimation is used and the patient is flagged.
#
# BLINDING: gleason_group is not used to make any call.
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

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix)
  # copykat must be ATTACHED, not called via ::. Its gene-coordinate table
  # `full.anno` is an internal data object that is not lazily loaded, so
  # copykat() fails with "object 'full.anno' not found".
  library(copykat)
  library(SCEVAN)
})

cfg <- settings$malignancy
stopifnot(isFALSE(cfg$numbat_enabled))   # gated on BAM recovery
MIN_NORMAL <- 25    # minimum baseline nuclei before we trust a supplied reference
MAX_NORMAL <- 300   # baseline is CAPPED: a few hundred diploid nuclei define the
                    # reference profile as well as a thousand do, and running the
                    # callers single-core (for determinism) makes surplus cells
                    # expensive. The subsample is seeded, so it is reproducible.

obj <- readRDS(path_results("_objects", "multiome_annotated.rds"))
dict <- read.csv(path_metadata("cell_type_dictionary.csv"), stringsAsFactors = FALSE)
epithelial_types <- dict$cell_type[dict$broad_compartment == "epithelial"]
baseline_types   <- dict$cell_type[dict$broad_compartment %in% c("immune", "stromal")]

all_ids <- read_samples()$sample_id
ids <- cli_sample_subset(all_ids)
# Keyed on exactly what the callers see: which nuclei, in which sample, with
# which label. Calls made against one annotation are never reused against
# another, but an identical annotation reuses the ~18 h of caller runs.
label_key <- tempfile(fileext = ".csv")
write.csv(data.frame(cell = colnames(obj), sample_id = obj$sample_id,
                     cell_type = obj$cell_type_reviewed,
                     excluded = obj$excluded_population)[order(colnames(obj)), ],
          label_key, row.names = FALSE)
cache_dir <- fingerprinted_cache(path_investigations("_malignancy_cache"), label_key)
work_root <- file.path(cache_dir, "work"); dir.create(work_root, showWarnings = FALSE)

message("Malignancy calling: CopyKAT (primary) + SCEVAN (confirmation), per patient")
message("Epithelial types: ", paste(epithelial_types, collapse = ", "), "\n")

for (id in ids) {
  f <- file.path(cache_dir, paste0(id, ".rds"))
  if (file.exists(f)) { message("  ", id, " ... cached"); next }
  message("  ", id, " ...")

  full <- obj[, obj$sample_id == id & !obj$excluded_population]

  # Malignancy is only ever called for epithelium. Non-epithelial nuclei are
  # needed solely as the diploid baseline, so the callers are given the
  # epithelial nuclei plus a capped, seeded subsample of the baseline instead of
  # every nucleus in the sample.
  epi_cells <- colnames(full)[full$cell_type_reviewed %in% epithelial_types]
  norm_pool <- colnames(full)[full$cell_type_reviewed %in% baseline_types]
  use_norm  <- length(norm_pool) >= MIN_NORMAL
  set.seed(PROJECT_SEED)
  normals <- if (length(norm_pool) > MAX_NORMAL) sort(sample(norm_pool, MAX_NORMAL))
             else sort(norm_pool)

  sub <- full[, c(epi_cells, normals)]
  DefaultAssay(sub) <- "RNA"
  cnt <- GetAssayData(sub, assay = "RNA", layer = "counts")
  cnt <- cnt[Matrix::rowSums(cnt) > 0, , drop = FALSE]
  is_epi <- sub$cell_type_reviewed %in% epithelial_types

  message("     ", ncol(full), " nuclei | epithelial ", length(epi_cells),
          " | baseline pool ", length(norm_pool), " -> using ", length(normals),
          if (use_norm) "" else "  (TOO FEW - caller baseline)")

  wd <- file.path(work_root, id); dir.create(wd, showWarnings = FALSE)
  owd <- setwd(wd)

  # --- CopyKAT (primary) ---
  ck_file <- file.path(cache_dir, paste0(id, "_copykat.rds"))
  if (file.exists(ck_file)) {
    ck <- readRDS(ck_file)
    message("     CopyKAT ... cached")
  } else {
  ck <- tryCatch({
    set.seed(PROJECT_SEED)
    copykat(rawmat = as.matrix(cnt), id.type = "S", ngene.chr = 5,
                     win.size = 25, KS.cut = 0.1, sam.name = id,
                     distance = "euclidean",
                     norm.cell.names = if (use_norm) normals else "",
                     output.seg = "FALSE", plot.genes = "FALSE",
                     # SINGLE CORE, DELIBERATELY. CopyKAT's multicore path is not
                     # seed-deterministic: TU3 returned 1,913 malignant nuclei on
                     # one run and 1,903 on another under an identical set.seed().
                     # A published number that moves between runs is not
                     # defensible, so throughput is traded for exact
                     # reproducibility. Verified by running TU1 twice.
                     n.cores = 1)
  }, error = function(e) { message("     CopyKAT failed: ", conditionMessage(e)); NULL })
  saveRDS(ck, ck_file)
  }

  ck_call <- rep(NA_character_, ncol(sub)); names(ck_call) <- colnames(sub)
  if (!is.null(ck) && !is.null(ck$prediction)) {
    p <- ck$prediction
    ck_call[p$cell.names] <- p$copykat.pred
  }

  # --- SCEVAN (independent confirmation) ---
  sc_call <- rep(NA_character_, ncol(sub)); names(sc_call) <- colnames(sub)
  sv_file <- file.path(cache_dir, paste0(id, "_scevan.rds"))
  if (file.exists(sv_file)) {
    sv <- readRDS(sv_file)
    message("     SCEVAN ... cached")
  } else {
  sv <- tryCatch({
    set.seed(PROJECT_SEED)
    pipelineCNA(count_mtx = as.matrix(cnt), sample = id,
                        par_cores = 1,   # same determinism requirement as CopyKAT
                        norm_cell = if (use_norm) normals else NULL,
                        SUBCLONES = FALSE, plotTree = FALSE)
  }, error = function(e) { message("     SCEVAN failed: ", conditionMessage(e)); NULL })
  saveRDS(sv, sv_file)
  }
  if (!is.null(sv) && "class" %in% names(sv)) {
    sc_call[rownames(sv)] <- as.character(sv$class)
  }
  setwd(owd)

  norm_ck <- function(x) dplyr::case_when(grepl("^aneuploid", x) ~ "malignant",
                                          grepl("^diploid", x)   ~ "nonmalignant",
                                          TRUE ~ NA_character_)
  norm_sv <- function(x) dplyr::case_when(x %in% c("tumor","malignant") ~ "malignant",
                                          x %in% c("normal","nonmalignant") ~ "nonmalignant",
                                          TRUE ~ NA_character_)
  ckn <- norm_ck(ck_call); svn <- norm_sv(sc_call)

  res <- data.frame(
    sample_id = id, cell = colnames(sub),
    cell_type_reviewed = sub$cell_type_reviewed,
    is_epithelial = is_epi,
    copykat_call = unname(ckn),
    scevan_call  = unname(svn),
    baseline_from_immune_stromal = use_norm,
    n_baseline_nuclei = length(normals),
    stringsAsFactors = FALSE
  )
  saveRDS(res, f)
  message(sprintf("     CopyKAT malignant=%d  SCEVAN malignant=%d  agree=%d",
                  sum(ckn == "malignant", na.rm = TRUE),
                  sum(svn == "malignant", na.rm = TRUE),
                  sum(ckn == svn, na.rm = TRUE)))
  rm(sub, cnt, ck, sv); gc(verbose = FALSE)
}

have <- file.exists(file.path(cache_dir, paste0(all_ids, ".rds")))
if (!all(have)) {
  message("\nNOTE: ", sum(!have), " sample(s) remaining: ",
          paste(all_ids[!have], collapse = ", "))
  quit(save = "no", status = 0)
}

# ---- Consensus -------------------------------------------------------------
calls <- bind_rows(lapply(all_ids, function(i) readRDS(file.path(cache_dir, paste0(i, ".rds")))))

calls <- calls |>
  mutate(malignancy_status = case_when(
    !is_epithelial                                                    ~ "nonmalignant_supported",
    copykat_call == "malignant"    & scevan_call == "malignant"       ~ "malignant_supported",
    copykat_call == "nonmalignant" & scevan_call == "nonmalignant"    ~ "nonmalignant_supported",
    TRUE                                                              ~ "malignancy_uncertain"
  ))

lab <- setNames(calls$malignancy_status, calls$cell)
obj$malignancy_status <- unname(lab[colnames(obj)])
obj$malignancy_status[is.na(obj$malignancy_status)] <- "malignancy_uncertain"
obj$copykat_call <- unname(setNames(calls$copykat_call, calls$cell)[colnames(obj)])
obj$scevan_call  <- unname(setNames(calls$scevan_call,  calls$cell)[colnames(obj)])

summ <- calls |>
  filter(is_epithelial) |>
  group_by(sample_id) |>
  summarise(
    n_epithelial = n(),
    n_malignant_supported = sum(malignancy_status == "malignant_supported"),
    n_nonmalignant_supported = sum(malignancy_status == "nonmalignant_supported"),
    n_uncertain = sum(malignancy_status == "malignancy_uncertain"),
    pct_malignant = round(100 * mean(malignancy_status == "malignant_supported"), 1),
    caller_agreement_pct = round(100 * mean(copykat_call == scevan_call, na.rm = TRUE), 1),
    baseline_from_immune_stromal = first(baseline_from_immune_stromal),
    n_baseline_nuclei = first(n_baseline_nuclei),
    .groups = "drop") |>
  arrange(match(sample_id, all_ids))

# ---- Caller concordance -----------------------------------------------------
# The consensus rule is only meaningful if the two callers agree more than by
# chance. Cohen's kappa on epithelial nuclei is computed and reported, because
# if agreement is at chance level then "malignant_supported" is not a reliable
# biological category and the primary analysis population must change.
concord <- calls |>
  filter(is_epithelial, !is.na(copykat_call), !is.na(scevan_call)) |>
  group_by(sample_id) |>
  summarise(
    n_scored = n(),
    copykat_pct_malignant = round(100 * mean(copykat_call == "malignant"), 1),
    scevan_pct_malignant  = round(100 * mean(scevan_call  == "malignant"), 1),
    observed_agreement_pct = round(100 * mean(copykat_call == scevan_call), 1),
    .groups = "drop") |>
  rowwise() |>
  mutate(
    chance_agreement_pct = {
      a <- copykat_pct_malignant / 100; b <- scevan_pct_malignant / 100
      round(100 * (a * b + (1 - a) * (1 - b)), 1)
    },
    cohens_kappa = {
      po <- observed_agreement_pct / 100; pe <- chance_agreement_pct / 100
      if (pe >= 1) NA_real_ else round((po - pe) / (1 - pe), 3)
    }) |>
  ungroup() |>
  arrange(match(sample_id, all_ids))

message("\n--- CNV caller concordance (epithelial nuclei) ---")
print(as.data.frame(concord), row.names = FALSE)
message("Median Cohen's kappa: ", round(median(concord$cohens_kappa, na.rm = TRUE), 3),
        "   (<0.2 poor, 0.2-0.4 fair, 0.4-0.6 moderate, >0.6 substantial)")

spec_k <- register_analysis(
  analysis_id = "MAL_caller_concordance", cohort = "all_patients",
  cell_population = "epithelial_nuclei",
  method = "Cohen's kappa between CopyKAT and SCEVAN malignant/nonmalignant calls",
  model = "none", inference = "descriptive",
  notes = "Determines whether the two-caller consensus defines a reliable category.")
write_result_table(as.data.frame(concord), "malignancy_caller_concordance", spec_k,
                   software_packages = c("copykat", "SCEVAN"))

spec <- register_analysis(
  analysis_id = "MAL_consensus", cohort = "all_patients",
  cell_population = "epithelial_nuclei",
  method = "CopyKAT (primary) + SCEVAN (confirmation), per patient, agreement required",
  model = "none", inference = "descriptive",
  notes = paste0("Numbat not run: requires BAM/allelic data (see metadata/upstream_availability.md). ",
                 "Nuclei where the callers disagree remain malignancy_uncertain."))
write_result_table(as.data.frame(summ), "malignancy_summary_by_patient", spec,
                   software_packages = c("copykat", "SCEVAN"))
write_result_table(as.data.frame(calls[, c("sample_id","cell","cell_type_reviewed",
                                           "is_epithelial","copykat_call","scevan_call",
                                           "malignancy_status")]),
                   "malignancy_calls", spec)

pdf(path_investigations("malignancy_evidence.pdf"), width = 9, height = 7, useDingbats = FALSE)
print(DimPlot(obj, reduction = "umap_unadj", group.by = "malignancy_status", raster = TRUE) +
  scale_colour_manual(values = pal_malignancy()) +
  ggtitle("Malignancy consensus (CopyKAT + SCEVAN)") + theme_publication())
long <- summ |>
  select(sample_id, n_malignant_supported, n_nonmalignant_supported, n_uncertain) |>
  tidyr::pivot_longer(-sample_id, names_to = "status", values_to = "n") |>
  mutate(status = sub("^n_", "", status),
         sample_id = factor(sample_id, levels = all_ids))
print(ggplot(long, aes(x = sample_id, y = n, fill = status)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(malignant_supported = "#B2182B",
                               nonmalignant_supported = "#2166AC",
                               uncertain = "#BBBBBB")) +
  labs(x = NULL, y = "epithelial nuclei", fill = NULL,
       title = "Malignancy status of epithelial nuclei, by patient",
       subtitle = "A positive call requires BOTH callers to agree") +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1)))
dev.off()

message("\n--- Malignancy summary ---")
print(as.data.frame(summ), row.names = FALSE)
