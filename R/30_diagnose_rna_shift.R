# =============================================================================
# 30_diagnose_rna_shift.R
#
# Purpose:          Characterize the one-directional expression shift instead of
#                   naming its cause in advance. Does it depend on properties of
#                   genes that RNA degradation or processing would act on? Which
#                   patient-level variable does each patient's share of it
#                   follow? Does it resemble ageing, hypoxia or a stress
#                   response? And does the chromatin from the same nuclei show
#                   any comparable axis?
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/de_pseudobulk_<celltype>.csv
#                   results/tables/da_pseudobulk_<celltype>.csv
# Outputs:          results/tables/rna_shift_gene_properties.csv
#                   results/tables/rna_shift_by_length_decile.csv
#                   results/tables/rna_shift_by_exonic_length_decile.csv
#                   results/tables/rna_shift_patient_axes.csv
#                   results/tables/rna_shift_axis_associations.csv
#                   results/tables/rna_shift_signatures.csv
#                   results/tables/rna_shift_leave_one_out.csv
# Statistical unit: gene (properties); patient (axes)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY
#   Mitochondrial content, ambient RNA and depth do not explain the shift
#   (R/29, R/32, R/33), and the 3+4 men are eleven years older, so the shift
#   could be partly age, stage or biology that travels with them. These
#   analyses describe the shift's structure so that its attribution rests on
#   evidence, whichever way it points.
#
# WHAT THE PIECES CAN SAY
#   Gene properties: RNA degradation and incomplete processing act more on long
#     genes and on particular sequence composition; a shift that grows with
#     gene length points to RNA integrity rather than biology.
#   Patient axes: the first principal component of each compartment's
#     patient-level expression, and each patient's resemblance to the grade
#     signature, correlated with grade, age and technical measures. With ten
#     patients these correlations are descriptive; the permutation analysis
#     (R/25) is the formal test.
#   Signatures: whether ageing, hypoxia, unfolded-protein or immediate-early
#     stress programmes are enriched in the grade ranking and in the ranking by
#     age alone.
#   Chromatin: the same axis analysis on accessibility, from the same nuclei.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

# ensembldb and AnnotationDbi mask dplyr's filter() and select(); both are
# called with the dplyr:: prefix below.
suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix); library(edgeR)
  library(GenomicRanges); library(ensembldb); library(EnsDb.Hsapiens.v86)
  library(BSgenome.Hsapiens.UCSC.hg38); library(parallel)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
RANKING <- settings$statistics$pathway_ranking_statistic
MT      <- settings$qc$mitochondrial_pattern
# Derived, not fixed: a fixed count oversubscribes a smaller machine, and the
# leave-one-out below forks one child per fit. Each child is single-threaded
# (init.R) and run_gsea() reseeds before every fgsea call, so the number of
# workers changes the scheduling and nothing in the result. Same expression as
# R/25 and R/26, which fork the same way.
N_WORKERS <- max(1L, min(14L, parallel::detectCores() - 2L))

status <- read.csv(path_tables("compartment_inference_status.csv"), stringsAsFactors = FALSE)
inferential <- status$cell_type_reviewed[status$inference_status == "inferential"]
samples <- read_samples(PRIMARY_COHORT)
cov_all <- grade_covariates(samples)
de <- setNames(lapply(inferential, function(ct)
  read.csv(path_tables(paste0("de_pseudobulk_", ct, ".csv")), stringsAsFactors = FALSE)), inferential)

# ---- 1. Gene properties ---------------------------------------------------------------
message("Gene properties from EnsDb v86 and hg38 ...")
edb <- EnsDb.Hsapiens.v86
g <- genes(edb, filter = GeneBiotypeFilter("protein_coding"), columns = c("gene_name"))
seqlevelsStyle(g) <- "UCSC"
g <- keepStandardChromosomes(g, pruning.mode = "coarse")
g <- g[!duplicated(g$gene_name)]
ex <- exonsBy(edb, by = "gene", filter = GeneIdFilter(g$gene_id))
seqlevelsStyle(ex) <- "UCSC"
ex <- reduce(ex[names(ex) %in% g$gene_id])
exon_len <- sum(width(ex))
seqs <- getSeq(BSgenome.Hsapiens.UCSC.hg38, unlist(ex))
gc_by_exon <- Biostrings::letterFrequency(seqs, "GC")[, 1]
gc <- tapply(gc_by_exon, rep(names(ex), lengths(ex)), sum) / exon_len[names(ex)]
props <- data.frame(gene = g$gene_name,
                    log10_gene_span = log10(width(g)),
                    log10_exonic_length = log10(exon_len[g$gene_id]),
                    exonic_gc = as.numeric(gc[g$gene_id]),
                    stringsAsFactors = FALSE)
props$log10_intronic_length <- log10(pmax(1, 10^props$log10_gene_span - 10^props$log10_exonic_length))

gp <- list(); dec <- list(); dec_ex <- list()
for (ct in inferential) {
  d <- merge(de[[ct]], props, by = "gene")
  d <- d[!grepl(MT, d$gene), ]
  for (p in c("log10_gene_span", "log10_exonic_length", "log10_intronic_length",
              "exonic_gc", "logCPM")) {
    r <- suppressWarnings(cor.test(d$logFC, d[[p]], method = "spearman", exact = FALSE))
    gp[[paste(ct, p)]] <- data.frame(cell_type = ct, property = p, n_genes = nrow(d),
                                     spearman_rho_with_logFC = round(unname(r$estimate), 3),
                                     p = signif(r$p.value, 3))
  }
  d$span_decile <- ntile(d$log10_gene_span, 10)
  dec[[ct]] <- d |> group_by(span_decile) |>
    summarise(cell_type = ct, n_genes = n(),
              median_gene_span_kb = round(median(10^log10_gene_span) / 1e3, 1),
              median_logFC = round(median(logFC), 4),
              pct_higher_in_3plus4 = round(100 * mean(logFC < 0), 1), .groups = "drop")
  # By exonic length too: the measure the text quotes first (Supplementary Figure 10a).
  d$exonic_decile <- ntile(d$log10_exonic_length, 10)
  dec_ex[[ct]] <- d |> group_by(exonic_decile) |>
    summarise(cell_type = ct, n_genes = n(),
              median_exonic_length_kb = round(median(10^log10_exonic_length) / 1e3, 2),
              median_logFC = round(median(logFC), 4),
              pct_higher_in_3plus4 = round(100 * mean(logFC < 0), 1), .groups = "drop")
}
gp_tbl <- bind_rows(gp); dec_tbl <- bind_rows(dec); dec_ex_tbl <- bind_rows(dec_ex)

# ---- 2. Patient-level axes, RNA and ATAC --------------------------------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]; rm(obj)
meta <- disc@meta.data
tech_metrics <- c("nCount_RNA", "nFeature_RNA", "percent_mitochondrial",
                  "decontx_contamination", "total_fragments", "TSS_enrichment",
                  "fraction_in_peaks", "nucleosome_signal")
tech <- meta |> group_by(sample_id) |>
  summarise(across(all_of(tech_metrics), median), .groups = "drop") |> as.data.frame()
rownames(tech) <- tech$sample_id
patient_vars <- cbind(grade_4plus3 = as.integer(cov_all$group == "gleason_4plus3"),
                      age = cov_all$age,
                      stage_T3 = as.integer(cov_all$stage == "T3"),
                      tech[rownames(cov_all), tech_metrics])

axes <- list()
for (mod in c("RNA", "ATAC")) {
  counts <- GetAssayData(disc, assay = mod, layer = "counts")
  prefix <- if (mod == "RNA") "de_pseudobulk_" else "da_pseudobulk_"
  id <- if (mod == "RNA") "gene" else "peak"
  for (ct in inferential) {
    tt <- read.csv(path_tables(paste0(prefix, ct, ".csv")), stringsAsFactors = FALSE)
    pb <- pseudobulk(counts, meta$cell_type_reviewed, meta$sample_id, ct, rownames(cov_all))
    cnt <- pb$counts[tt[[id]], pb$n_cells > 0, drop = FALSE]
    if (mod == "RNA") cnt <- cnt[!grepl(MT, rownames(cnt)), , drop = FALSE]
    lc <- cpm(calcNormFactors(DGEList(cnt)), log = TRUE, prior.count = 2)
    lc <- lc - rowMeans(lc)
    pc <- prcomp(t(lc), center = FALSE)
    ve <- pc$sdev^2 / sum(pc$sdev^2)
    # Each patient's resemblance to the grade signature (nominal p < 0.05
    # features): by construction this separates the grades, so it is
    # informative only through what else it tracks, within grade.
    sigf <- tt[[id]][tt$PValue < 0.05 & tt[[id]] %in% rownames(lc)]
    lfc <- setNames(tt$logFC, tt[[id]])[sigf]
    sim <- if (length(sigf) >= 20) apply(lc[sigf, , drop = FALSE], 2, function(v)
      cor(v, lfc, method = "spearman")) else rep(NA_real_, ncol(lc))
    axes[[paste(mod, ct)]] <- data.frame(
      modality = mod, cell_type = ct, sample_id = colnames(lc),
      pc1 = pc$x[, 1], pc2 = pc$x[, 2],
      pc1_variance = round(ve[1], 3), pc2_variance = round(ve[2], 3),
      grade_signature_similarity = sim, n_signature_features = length(sigf),
      stringsAsFactors = FALSE)
  }
}
axes_tbl <- bind_rows(axes)
axes_tbl <- cbind(axes_tbl, patient_vars[axes_tbl$sample_id, ])

assoc <- list()
for (k in names(axes)) {
  a <- axes_tbl[axes_tbl$modality == axes[[k]]$modality[1] &
                axes_tbl$cell_type == axes[[k]]$cell_type[1], ]
  for (ax in c("pc1", "pc2", "grade_signature_similarity")) {
    if (all(is.na(a[[ax]]))) next
    for (v in colnames(patient_vars)) {
      r <- suppressWarnings(cor(a[[ax]], a[[v]], method = "spearman"))
      # Within grade: residualise both on grade, then correlate.
      within <- if (v != "grade_4plus3" && length(unique(a[[v]])) > 2) {
        suppressWarnings(cor(resid(lm(a[[ax]] ~ a$grade_4plus3)),
                             resid(lm(a[[v]] ~ a$grade_4plus3)), method = "spearman"))
      } else NA_real_
      assoc[[paste(k, ax, v)]] <- data.frame(
        modality = a$modality[1], cell_type = a$cell_type[1], axis = ax, variable = v,
        n_patients = nrow(a), spearman_rho = round(r, 3),
        spearman_rho_within_grade = round(within, 3))
    }
  }
}
assoc_tbl <- bind_rows(assoc)
# PCs have arbitrary sign; report |rho| ranks for PCs.
assoc_tbl$abs_rho <- abs(assoc_tbl$spearman_rho)

# ---- 3. Targeted signatures --------------------------------------------------------------------
sig_names <- c("DEMAGALHAES_AGING_UP", "DEMAGALHAES_AGING_DN", "HALLMARK_HYPOXIA",
               "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
               "HALLMARK_APOPTOSIS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
md <- rbind(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
            msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CGP"))
sigs <- lapply(split(md$gene_symbol, md$gs_name)[sig_names], unique)
stopifnot(!any(vapply(sigs, is.null, logical(1))))

counts_rna <- GetAssayData(disc, assay = "RNA", layer = "counts")
sg <- list()
for (ct in inferential) {
  st_grade <- rank_statistic(de[[ct]], RANKING, exclude_pattern = MT, id_col = "gene")
  pb <- pseudobulk(counts_rna, meta$cell_type_reviewed, meta$sample_id, ct, rownames(cov_all))
  fa <- fit_edger(pb, cov_all, ~ age, features = de[[ct]]$gene, id_col = "gene",
                  sort_by = "none", test = "age")
  rankings <- list(grade = st_grade)
  # The age ranking is the per-year statistic: a positive NES means higher in
  # older patients. (3+4 is the older group, so ageing programmes would appear
  # as positive under `age` and negative under `grade`.)
  if (!is.null(fa)) rankings$age <- rank_statistic(fa$table, RANKING, exclude_pattern = MT,
                                                   id_col = "gene")
  for (rk in names(rankings)) {
    set.seed(PROJECT_SEED)
    r <- fgsea::fgseaMultilevel(sigs, rankings[[rk]], minSize = 10, maxSize = 2000,
                                eps = 0, nproc = 1)
    sg[[paste(ct, rk)]] <- data.frame(
      cell_type = ct, ranking = rk, signature = r$pathway, size = r$size,
      NES = round(r$NES, 3), pval = signif(r$pval, 3), padj_within_ranking = signif(r$padj, 3),
      direction = ifelse(r$NES > 0,
                         ifelse(rk == "grade", "higher in 4+3", "higher with age"),
                         ifelse(rk == "grade", "higher in 3+4", "lower with age")))
  }
}
sg_tbl <- bind_rows(sg)

# ---- 4. Is the imbalance carried by particular patients? -------------------------------------
# The permutation analysis (R/25) found that across arbitrary splits the
# imbalance follows the stage composition of the two halves, and the only two
# organ-confined (T2) tumors are both 3+4. Refit the grade comparison with each
# patient removed in turn, on the primary feature set, and recompute the
# direction balance.
collections <- load_gene_set_collections()
loo_jobs <- expand.grid(ct = inferential, drop = rownames(cov_all), stringsAsFactors = FALSE)
pbs <- lapply(setNames(inferential, inferential), function(ct)
  pseudobulk(counts_rna, meta$cell_type_reviewed, meta$sample_id, ct, rownames(cov_all)))
loo <- bind_rows(mclapply(seq_len(nrow(loo_jobs)), function(i) {
  ct <- loo_jobs$ct[i]; drop <- loo_jobs$drop[i]
  keep <- setdiff(rownames(cov_all), drop)
  f <- fit_edger(pbs[[ct]], cov_all[keep, , drop = FALSE], features = de[[ct]]$gene,
                 id_col = "gene", sort_by = "none")
  if (is.null(f)) return(NULL)
  st <- rank_statistic(f$table, RANKING, exclude_pattern = MT, id_col = "gene")
  res <- run_gsea(st, collections, settings$statistics$pathway_min_set_size,
                  settings$statistics$pathway_max_set_size, FDR_SIG, PROJECT_SEED,
                  collapse = FALSE)
  cbind(cell_type = ct, dropped_patient = drop,
        dropped_grade = as.character(cov_all[drop, "group"]),
        dropped_stage = as.character(cov_all[drop, "stage"]),
        dropped_age = cov_all[drop, "age"],
        direction_balance(res, FDR_SIG))
}, mc.cores = N_WORKERS, mc.preschedule = FALSE))

# ---- Write ---------------------------------------------------------------------------------
spec <- register_analysis(
  analysis_id = "RNASHIFT_diagnosis", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "per cell type",
  method = paste0("Gene-property correlations with the grade log fold change; ",
                  "patient-level principal components and grade-signature similarity ",
                  "against grade, age, stage and technical metrics; fgsea on ",
                  "targeted signatures under the grade and age rankings"),
  model = "~ group; ~ age", inference = "descriptive",
  notes = paste0("Descriptive: ten patients. spearman_rho_within_grade residualises ",
                 "both variables on grade. PC signs are arbitrary."))
write_result_table(gp_tbl, "rna_shift_gene_properties", spec)
write_result_table(as.data.frame(dec_tbl), "rna_shift_by_length_decile", spec)
write_result_table(as.data.frame(dec_ex_tbl), "rna_shift_by_exonic_length_decile", spec)
write_result_table(axes_tbl, "rna_shift_patient_axes", spec)
write_result_table(assoc_tbl, "rna_shift_axis_associations", spec)
write_result_table(sg_tbl, "rna_shift_signatures", spec, software_packages = c("fgsea", "msigdbr"))
write_result_table(loo, "rna_shift_leave_one_out", spec, software_packages = c("edgeR", "fgsea"))

message("\n--- gene properties ---"); print(gp_tbl, row.names = FALSE)
message("\n--- strongest patient-axis associations ---")
print(assoc_tbl |> dplyr::filter(axis == "pc1") |> group_by(modality, cell_type) |>
        slice_max(abs_rho, n = 3) |> as.data.frame(), row.names = FALSE)
message("\n--- signatures ---"); print(sg_tbl, row.names = FALSE)
message("\n--- leave one patient out ---"); print(loo, row.names = FALSE)
