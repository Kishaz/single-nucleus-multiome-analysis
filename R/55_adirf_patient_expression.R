# =============================================================================
# 55_adirf_patient_expression.R — ADIRF expression, patient by patient
#
# Purpose:          Per-patient ADIRF expression in every compartment where the
#                   gene is detected, so the locus can be shown at the level of
#                   the transcript it is named for rather than only through the
#                   antisense.
# Inputs:           results/_objects/multiome_final.rds (RNA assay)
#                   results/tables/de_pseudobulk_<cell type>.csv
# Outputs:          results/tables/adirf_patient_expression.csv
# Statistical unit: patient. No test is performed here; the grade comparison is
#                   already in de_pseudobulk_<cell type>.csv. This script only
#                   exposes the per-patient values behind it.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# WHY THIS TABLE EXISTS
#   candidate_region_patient_values.csv already carries a per-patient
#   expression column for each candidate region, but it holds whichever gene
#   comes FIRST in that region's promoter list (R/28, section B). For the
#   chr10 region that list is "ADIRF-AS1;MMRN2;RP11-96C23.15", so the column
#   holds the antisense transcript - by list order, not by choice. ADIRF
#   itself is absent from the list because the region sits at the ADIRF-AS1
#   promoter, so its per-patient values were never written anywhere.
#
#   ADIRF is the gene the locus is named for and by far the better measured of
#   the two: logCPM 5.3 against 0.97 in luminal epithelium, roughly twenty
#   times the abundance, and it falls in 4+3 in every compartment where it is
#   detected. The figures name the locus ADIRF, so the figures need ADIRF's
#   own numbers.
#
# NORMALIZATION IS R/28'S, DELIBERATELY
#   Counts are summed per patient within a compartment, then TMM-normalized
#   and converted to log2 CPM with prior.count = 2, over that compartment's
#   tested gene universe - the same three lines R/28 uses for the values this
#   table sits beside. A second normalization would make the two tables
#   quietly incomparable.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))
suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(edgeR)
})

PRIMARY_COHORT <- settings$cohorts$primary
GENES <- c("ADIRF", "ADIRF-AS1")     # the locus gene, and the antisense beside it

samples <- read_samples(PRIMARY_COHORT)
cov_all <- grade_covariates(samples)

obj  <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]; rm(obj); invisible(gc(verbose = FALSE))
meta <- disc@meta.data
rna  <- GetAssayData(disc, assay = "RNA", layer = "counts")

# R/28's lcpm(), restated in the one form it is used here.
lcpm <- function(features, pb) {
  cnt <- pb$counts[features, pb$n_cells > 0, drop = FALSE]
  cpm(calcNormFactors(DGEList(cnt)), log = TRUE, prior.count = 2)
}

cts <- sort(unique(meta$cell_type_reviewed))
out <- list()
for (ct in cts) {
  f <- path_tables(paste0("de_pseudobulk_", ct, ".csv"))
  if (!file.exists(f)) next
  de <- read.csv(f, stringsAsFactors = FALSE)
  have <- intersect(GENES, de$gene)          # tested in this compartment
  if (!length(have)) next
  pb <- pseudobulk(rna, meta$cell_type_reviewed, meta$sample_id, ct, rownames(cov_all))
  if (is.null(pb)) next
  have <- intersect(have, rownames(pb$counts))
  if (!length(have)) next
  e <- lcpm(de$gene, pb)
  for (g in have) {
    v <- e[g, ]
    out[[length(out) + 1]] <- data.frame(
      gene = g, cell_type = ct, sample_id = names(v),
      log2_cpm = round(unname(v), 3),
      n_nuclei = unname(pb$n_cells[names(v)]),
      grade = as.character(cov_all[names(v), "group"]),
      age   = cov_all[names(v), "age"],
      stage = as.character(cov_all[names(v), "stage"]),
      race  = samples$self_reported_race[match(names(v), samples$sample_id)],
      stringsAsFactors = FALSE)
  }
}
tbl <- bind_rows(out)
stopifnot("ADIRF was not recovered in any compartment" = any(tbl$gene == "ADIRF"),
          "luminal epithelium is missing" =
            any(tbl$gene == "ADIRF" & tbl$cell_type == "luminal_epithelial_KLK3"))
message(nrow(tbl), " rows: ", paste(unique(tbl$gene), collapse = ", "), " across ",
        length(unique(tbl$cell_type)), " compartments")

spec <- register_analysis(
  analysis_id = "ADIRF_patient_expression", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5,
  cell_population = "each annotated compartment in which the gene is tested",
  method = paste("Per-patient pseudobulk expression of ADIRF and ADIRF-AS1:",
                 "counts summed per patient within a compartment, TMM-normalized,",
                 "log2 CPM with prior.count = 2 over that compartment's tested genes"),
  model = "none", inference = "descriptive",
  notes = paste("Exposes the per-patient values behind the grade comparison already",
                "reported in de_pseudobulk_<cell type>.csv; no test is performed here."))
write_result_table(tbl, "adirf_patient_expression", spec,
                   inputs = c(path_results("_objects", "multiome_final.rds"),
                              path_tables("de_pseudobulk_luminal_epithelial_KLK3.csv")))
