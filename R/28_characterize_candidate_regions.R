# =============================================================================
# 28_characterize_candidate_regions.R
#
# Purpose:          Examine each differentially accessible region without
#                   building a story around it: patient by patient, against the
#                   expression of its gene, in an independent tumor cohort,
#                   and against prostate tumor regulatory annotation.
# Inputs:           results/_objects/multiome_final.rds
#                   results/tables/robust_differential_peaks.csv
#                   results/tables/{de,da}_pseudobulk_<celltype>.csv
#                   data/validation/GSE171559/  (Eksi et al. 2021, hg19, 5-kb bins)
#                   data/validation/tcga/atac/  (TCGA-PRAD ATAC, hg38, 26 tumors)
#                   data/validation/tcga/TCGA_PRAD_HiSeqV2.gz + metadata and clinical
#                   data/validation/GSE130408/candidate_region_signal.tsv
#                     (tumor ChIP-seq signal, fetched by R/tools/fetch_prostate_chip_signal.R)
#                   data/validation/ucsc/hg38ToHg19.over.chain.gz
# Outputs:          results/tables/candidate_region_patient_values.csv
#                   results/tables/candidate_region_rna_concordance.csv
#                   results/tables/candidate_region_external_accessibility.csv
#                   results/tables/candidate_region_tcga_accessibility.csv
#                   results/tables/candidate_region_tcga_patient_values.csv
#                   results/tables/candidate_gene_tcga_expression.csv
#                   results/tables/candidate_region_chip_annotation.csv
# Statistical unit: patient
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# THE EXTERNAL TEST IS PRESPECIFIED
#   Only the six regions are tested, each in the direction observed here. Eksi
#   et al. compared tumors of primary Gleason pattern 3 with pattern 4 or 5;
#   a 4+3 tumor has primary pattern 4 and a 3+4 tumor primary pattern 3, so
#   the contrasts align. Their data are single-cell ATAC from whole tumors,
#   released as 5-kb bins on hg19, so each region is represented by the bin(s)
#   it falls in, summed over all of a tumor's nuclei. A region specific to a
#   minor compartment (basal, club, endothelial) is diluted by every other cell
#   type in that measurement; a null result there is weak evidence either way.
#
# TWO COHORTS, TWO RESOLUTIONS
#   The TCGA prostate cohort is tested the same way and divides its tumors the same
#   way, but its chromatin is measured on bulk tissue at the regions themselves rather
#   than in 5-kb windows, and its expression cohort is large enough for the exact 3+4
#   against 4+3 contrast this study is about. Bulk tissue dilutes a compartment-specific
#   difference in both, so agreement is informative and disagreement is weak evidence.
#
# ANNOTATION, NOT INTERPRETATION
#   Tumor ChIP-seq signal at each region is expressed as a percentile against
#   100 random promoters (for promoter regions) or 100 random distal peaks
#   (otherwise), per track, then summarized per mark. A region is labeled a
#   "regulatory candidate" only if active chromatin (H3K27ac) and at least one
#   prostate lineage factor (AR, FOXA1, HOXB13) are both above the 75th
#   percentile of the reference in most tumors; otherwise it stays a
#   differentially accessible region.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "pseudobulk.R"))

# S4Vectors (with GenomicRanges) masks dplyr verbs; they are called with dplyr::.
suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(Matrix); library(edgeR)
  library(GenomicRanges); library(rtracklayer)
})

PRIMARY_COHORT <- settings$cohorts$primary
FDR_SIG <- settings$statistics$fdr_significant
samples <- read_samples(PRIMARY_COHORT)
cov_all <- grade_covariates(samples)
rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
message(nrow(rob), " candidate regions")

# ---- A. Patient-level accessibility --------------------------------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
disc <- obj[, obj$in_discovery_cohort]; rm(obj)
meta <- disc@meta.data
atac <- GetAssayData(disc, assay = "ATAC", layer = "counts")
rna  <- GetAssayData(disc, assay = "RNA", layer = "counts")
lcpm <- function(counts, features, pb) {
  cnt <- pb$counts[features, pb$n_cells > 0, drop = FALSE]
  cpm(calcNormFactors(DGEList(cnt)), log = TRUE, prior.count = 2)
}

pv <- list(); rc <- list()
for (i in seq_len(nrow(rob))) {
  r <- rob[i, ]
  da <- read.csv(path_tables(paste0("da_pseudobulk_", r$cell_type, ".csv")), stringsAsFactors = FALSE)
  pb_a <- pseudobulk(atac, meta$cell_type_reviewed, meta$sample_id, r$cell_type, rownames(cov_all))
  acc <- lcpm(atac, da$peak, pb_a)[r$peak, ]
  pv[[i]] <- data.frame(peak = r$peak, cell_type = r$cell_type, gene = r$assigned_gene,
                        sample_id = names(acc), log2_cpm = round(acc, 3),
                        n_nuclei = pb_a$n_cells[names(acc)],
                        grade = as.character(cov_all[names(acc), "group"]),
                        age = cov_all[names(acc), "age"],
                        stage = as.character(cov_all[names(acc), "stage"]),
                        race = samples$self_reported_race[match(names(acc), samples$sample_id)])

  # ---- B. Does the gene's expression move with the region? --------------------------
  de <- read.csv(path_tables(paste0("de_pseudobulk_", r$cell_type, ".csv")), stringsAsFactors = FALSE)
  pb_r <- pseudobulk(rna, meta$cell_type_reviewed, meta$sample_id, r$cell_type, rownames(cov_all))
  genes <- unique(trimws(unlist(strsplit(paste(r$promoter_genes, r$assigned_gene, sep = ";"), ";"))))
  genes <- genes[nzchar(genes) & genes != "NA" & genes %in% rownames(pb_r$counts)]
  expr_all <- lcpm(rna, union(de$gene, genes), pb_r)
  # The first promoter gene's expression, patient by patient, beside accessibility.
  pv[[i]]$expression_gene <- if (length(genes)) genes[1] else NA_character_
  pv[[i]]$expression_log2_cpm <- if (length(genes))
    round(unname(expr_all[genes[1], names(acc)]), 3) else NA_real_
  for (g in genes) {
    e <- expr_all[g, names(acc)]
    hit <- de[de$gene == g, ]
    rc[[length(rc) + 1]] <- data.frame(
      peak = r$peak, cell_type = r$cell_type, gene = g,
      gene_tested_in_de = nrow(hit) == 1,
      region_logFC = round(r$logFC_full, 3),
      gene_logFC = if (nrow(hit)) round(hit$logFC, 3) else NA_real_,
      gene_pvalue = if (nrow(hit)) signif(hit$PValue, 3) else NA_real_,
      same_direction = if (nrow(hit)) sign(hit$logFC) == sign(r$logFC_full) else NA,
      spearman_accessibility_vs_expression = round(cor(acc, e, method = "spearman"), 3),
      median_log2_cpm_expression = round(median(e), 2))
  }
}
pv_tbl <- bind_rows(pv); rc_tbl <- bind_rows(rc)
rm(disc, atac, rna); invisible(gc(verbose = FALSE))

# ---- C. Eksi et al. 2021: prespecified test in an independent cohort -------------------------
# Shared by both external chromatin cohorts: how much of a 501 bp region an
# external feature must cover before it is allowed to stand for it.
MIN_OVERLAP <- 100L
chain_file <- tempfile(fileext = ".chain")
writeLines(readLines(gzfile(path_validation("ucsc", "hg38ToHg19.over.chain.gz"))), chain_file)
chain <- import.chain(chain_file)
cand38 <- GRanges(rob$chr, IRanges(rob$start, rob$end), peak = rob$peak)
lifted <- liftOver(cand38, chain)
stopifnot("every candidate lifts to hg19" = all(lengths(lifted) > 0))
cand19 <- unlist(range(lifted)); cand19$peak <- rob$peak

E <- path_validation("GSE171559")
bins <- readLines(gzfile(file.path(E, "GSE171559_prostateATAC.binned.features.txt.gz")))
bins_gr <- GRanges(sub(":.*", "", bins),
                   IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", bins)),
                           as.integer(sub(".*-", "", bins))))
cells <- read.delim(gzfile(file.path(E, "GSE171559_prostateATAC.metaData.txt.gz")),
                    stringsAsFactors = FALSE)
barcodes <- readLines(gzfile(file.path(E, "GSE171559_prostateATAC.barcodes.txt.gz")))
if (identical(barcodes[1], "barcode")) barcodes <- barcodes[-1]
stopifnot(identical(barcodes, cells$barcode))
m <- readMM(gzfile(file.path(E, "GSE171559_prostateATAC.binned.values.mtx.gz")))
m <- as(m, "CsparseMatrix")
stopifnot(nrow(m) == length(barcodes), ncol(m) == length(bins))

tumors <- unique(cells$Sample)
ind <- sparse.model.matrix(~ 0 + factor(cells$Sample, levels = tumors))
colnames(ind) <- tumors
pbE <- t(ind) %*% m                                    # tumors x bins
lib <- rowSums(pbE)
# The same minimum overlap the TCGA branch uses. Without it a bin touching a
# region by a few base pairs is summed at full weight: the PER1 region picked up
# a second 5 kb bin on a 15 bp touch, so 10 kb of genome stood for a 501 bp
# region.
hits <- findOverlaps(cand19, bins_gr, minoverlap = MIN_OVERLAP)
region_counts <- sapply(seq_along(cand19), function(k)
  rowSums(pbE[, subjectHits(hits)[queryHits(hits) == k], drop = FALSE]))
colnames(region_counts) <- rob$peak

# Background bins for the dispersion trend: bins with reasonable total coverage.
# (Requiring coverage in every tumor leaves too few: several tumors contributed
# fewer than 100 nuclei.)
set.seed(PROJECT_SEED)
cov_bins <- which(colSums(pbE) >= 100)
pool <- setdiff(cov_bins, subjectHits(hits))
bg <- pool[sample(length(pool), min(20000, length(pool)))]
message(length(pool), " covered background bins; ", length(bg), " used for dispersion")
bg_counts <- as.matrix(t(pbE[, bg, drop = FALSE]))
rownames(bg_counts) <- paste0("background_bin_", bg)
counts_E <- rbind(bg_counts, t(region_counts))
counts_E <- counts_E[, tumors, drop = FALSE]

score <- cells$GleasonScore[match(tumors, cells$Sample)]
primary_pattern <- as.integer(substr(score, 1, 1))
tinfo <- data.frame(tumor = tumors, gleason_score = score,
                    group = factor(ifelse(primary_pattern >= 4, "primary_4_or_5", "primary_3"),
                                   levels = c("primary_3", "primary_4_or_5")),
                    n_nuclei = as.integer(table(factor(cells$Sample, levels = tumors))))
y <- DGEList(counts_E, lib.size = lib[tumors])
y <- calcNormFactors(y)
design <- model.matrix(~ group, data = tinfo)
y <- estimateDisp(y, design, robust = TRUE)
tt <- topTags(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = 2), n = Inf,
              sort.by = "none")$table
ext <- data.frame(
  peak = rob$peak, cell_type = rob$cell_type, gene = rob$assigned_gene,
  hg19_region = as.character(cand19), n_bins = as.integer(table(factor(queryHits(hits), levels = seq_along(cand19)))),
  logFC_here_4plus3_vs_3plus4 = round(rob$logFC_full, 3),
  logFC_external_pattern4_vs_pattern3 = round(tt[rob$peak, "logFC"], 3),
  pvalue_two_sided = signif(tt[rob$peak, "PValue"], 3))
ext$same_direction <- sign(ext$logFC_external_pattern4_vs_pattern3) == sign(ext$logFC_here_4plus3_vs_3plus4)
ext$pvalue_prespecified_direction <- signif(ifelse(ext$same_direction, ext$pvalue_two_sided / 2,
                                                   1 - ext$pvalue_two_sided / 2), 3)
# Six prespecified regions are six tests. The TCGA branch already adjusts; this
# one did not, and its uncorrected p was the manuscript's headline.
ext$fdr_across_regions <- signif(p.adjust(ext$pvalue_prespecified_direction, "BH"), 3)
ext$n_tumors_pattern3 <- sum(tinfo$group == "primary_3")
ext$n_tumors_pattern4_5 <- sum(tinfo$group == "primary_4_or_5")
ext$bin_background_n <- length(bg)

# WHAT THIS COHORT ACTUALLY CONTRASTS.
#
# Grouping by primary pattern is not the 3+4 against 4+3 comparison this study
# is about: the primary_3 arm is mostly Gleason 3+3 and the primary_4_or_5 arm
# mostly 4+4, so the test is close to Gleason 6 against Gleason 8-9. These
# columns travel with every row so the composition cannot be lost between the
# table and the prose, and the Gleason 7 subset is reported beside it.
comp <- table(tinfo$gleason_score)
ext$external_group_composition <- paste(names(comp), as.integer(comp), sep = "=", collapse = "; ")
ext$n_gleason7_tumors <- sum(tinfo$gleason_score %in% c("3+4", "4+3"))
ext$contrast_is_gleason7 <- FALSE

# The same model restricted to the Gleason 7 tumors, which IS our contrast.
# It is reported whatever it shows; with four 3+4 and one 4+3 tumor it is
# underpowered, and that is the point of reporting it.
g7 <- tinfo$tumor[tinfo$gleason_score %in% c("3+4", "4+3")]
if (length(g7) >= 3 && length(unique(tinfo$gleason_score[tinfo$tumor %in% g7])) == 2) {
  t7 <- tinfo[tinfo$tumor %in% g7, ]
  y7 <- DGEList(counts_E[, g7, drop = FALSE], lib.size = lib[g7])
  y7 <- calcNormFactors(y7)
  d7 <- model.matrix(~ factor(t7$gleason_score, levels = c("3+4", "4+3")))
  y7 <- estimateDisp(y7, d7, robust = TRUE)
  tt7 <- topTags(glmQLFTest(glmQLFit(y7, d7, robust = TRUE), coef = 2), n = Inf,
                 sort.by = "none")$table
  ext$logFC_gleason7_only <- round(tt7[rob$peak, "logFC"], 3)
  ext$pvalue_gleason7_two_sided <- signif(tt7[rob$peak, "PValue"], 3)
  ext$same_direction_gleason7 <- sign(ext$logFC_gleason7_only) == sign(ext$logFC_here_4plus3_vs_3plus4)
  ext$n_gleason7_3plus4 <- sum(t7$gleason_score == "3+4")
  ext$n_gleason7_4plus3 <- sum(t7$gleason_score == "4+3")
} else {
  ext$logFC_gleason7_only <- NA_real_; ext$pvalue_gleason7_two_sided <- NA_real_
  ext$same_direction_gleason7 <- NA; ext$n_gleason7_3plus4 <- NA_integer_
  ext$n_gleason7_4plus3 <- NA_integer_
}

# ---- D. TCGA-PRAD bulk chromatin: the same test at base-pair resolution --------------
# The TCGA prostate ATAC cohort contains one 4+3 tumor, so the exact contrast cannot
# be run there. Its grades divide the same way Eksi et al. do - by primary pattern -
# and its peaks are hg38 and 501 bp wide, so each region is tested where it lies
# rather than in a 5-kb window.
TC <- path_validation("tcga", "atac")
# MIN_OVERLAP is defined once, above, and applies to both external cohorts.
MATCH_POOL  <- 500L        # peaks of similar accessibility each region is compared with
N_NULL      <- 10000L

tm <- read.delim(gzfile(file.path(TC, "PRAD_raw_counts.txt.gz")), check.names = FALSE)
tcnt <- as.matrix(tm[, -(1:5)]); rownames(tcnt) <- tm$name
idmap <- read.delim(gzfile(file.path(TC, "TCGA_identifier_mapping.txt.gz")), stringsAsFactors = FALSE)
case <- setNames(idmap$Case_ID, gsub("-", "_", idmap$bam_prefix))[colnames(tcnt)]
stopifnot("every ATAC column maps to a TCGA case" = !anyNA(case))
# Technical replicates are separate reactions on one nuclei suspension, not repeat
# sampling of the tumor, so they are summed into one library per man.
tpat <- factor(substr(case, 1, 12))
tind <- model.matrix(~ 0 + tpat); colnames(tind) <- levels(tpat)
tpb <- tcnt %*% tind
message(nrow(tpb), " TCGA peaks x ", ncol(tpb), " tumors")

tmeta <- read.delim(path_validation("tcga", "TCGA_PRAD_metadata.tsv"), stringsAsFactors = FALSE)
ti <- match(colnames(tpb), tmeta$patient_id)
stopifnot("every ATAC tumor has a recorded Gleason pattern" = !anyNA(ti))
tinfo_tcga <- data.frame(
  patient = colnames(tpb), gleason = tmeta$gleason_detail[ti],
  race = tmeta$race[ti],
  group = factor(ifelse(tmeta$primary_pattern[ti] >= 4, "primary_4_or_5", "primary_3"),
                 levels = c("primary_3", "primary_4_or_5")))

# Each region is represented by the TCGA peak that covers most of it.
tgr <- GRanges(tm$seqnames, IRanges(tm$start, tm$end))
thits <- findOverlaps(cand38, tgr)
tov <- width(pintersect(cand38[queryHits(thits)], tgr[subjectHits(thits)]))
best <- vapply(seq_along(cand38), function(k) {
  i <- which(queryHits(thits) == k)
  if (!length(i) || max(tov[i]) < MIN_OVERLAP) NA_integer_ else subjectHits(thits)[i[which.max(tov[i])]]
}, integer(1))
overlap_bp <- vapply(seq_along(cand38), function(k) {
  i <- which(queryHits(thits) == k); if (length(i)) as.integer(max(tov[i])) else 0L }, integer(1))
tcga_peak <- tm$name[best]
stopifnot("every region is covered by a TCGA peak" = !anyNA(tcga_peak))

tdesign <- model.matrix(~ group, data = tinfo_tcga)
ty <- DGEList(tpb)
tkeep <- filterByExpr(ty, tdesign) | rownames(ty) %in% tcga_peak
ty <- calcNormFactors(ty[tkeep, , keep.lib.sizes = FALSE])
ty <- estimateDisp(ty, tdesign, robust = TRUE)
tt_t <- topTags(glmQLFTest(glmQLFit(ty, tdesign, robust = TRUE), coef = 2), n = Inf,
                sort.by = "none")$table
tcga <- data.frame(
  peak = rob$peak, cell_type = rob$cell_type, gene = rob$assigned_gene,
  tcga_peak = tcga_peak, overlap_bp = overlap_bp,
  logFC_here_4plus3_vs_3plus4 = round(rob$logFC_full, 3),
  logFC_tcga_pattern4_vs_pattern3 = round(tt_t[tcga_peak, "logFC"], 3),
  pvalue_two_sided = signif(tt_t[tcga_peak, "PValue"], 3))
tcga$same_direction <- sign(tcga$logFC_tcga_pattern4_vs_pattern3) ==
  sign(tcga$logFC_here_4plus3_vs_3plus4)
tcga$pvalue_prespecified_direction <- signif(ifelse(tcga$same_direction,
  tcga$pvalue_two_sided / 2, 1 - tcga$pvalue_two_sided / 2), 3)
tcga$fdr_across_regions <- signif(p.adjust(tcga$pvalue_prespecified_direction, "BH"), 3)

# Is agreeing in five of six directions more than this cohort gives any six regions?
# Each region is replaced by a peak of similar accessibility and the count repeated.
tacc <- rowMeans(cpm(ty, log = TRUE, prior.count = 2))
cand_row <- match(tcga_peak, rownames(ty))
pools <- lapply(cand_row, function(k) {
  d <- abs(tacc - tacc[k]); d[cand_row] <- Inf; order(d)[seq_len(MATCH_POOL)] })
set.seed(PROJECT_SEED)
obs_conc <- sum(tcga$same_direction)
null_conc <- replicate(N_NULL, sum(vapply(seq_along(pools), function(k)
  sign(tt_t$logFC[pools[[k]][sample.int(MATCH_POOL, 1)]]) ==
    sign(tcga$logFC_here_4plus3_vs_3plus4[k]), logical(1))))
tcga$n_regions_same_direction <- obs_conc
tcga$concordance_binomial_p <- signif(binom.test(obs_conc, nrow(tcga), 0.5, "greater")$p.value, 3)
tcga$concordance_matched_null_p <- signif((1 + sum(null_conc >= obs_conc)) / (1 + N_NULL), 3)
tcga$n_tumors_pattern3 <- sum(tinfo_tcga$group == "primary_3")
tcga$n_tumors_pattern4_5 <- sum(tinfo_tcga$group == "primary_4_or_5")

tcga_pv <- data.frame(
  peak = rep(rob$peak, each = ncol(ty)), cell_type = rep(rob$cell_type, each = ncol(ty)),
  tcga_peak = rep(tcga_peak, each = ncol(ty)),
  patient = rep(tinfo_tcga$patient, nrow(rob)),
  gleason = rep(tinfo_tcga$gleason, nrow(rob)),
  group = rep(as.character(tinfo_tcga$group), nrow(rob)),
  race = rep(tinfo_tcga$race, nrow(rob)),
  log2_cpm = round(as.vector(t(cpm(ty, log = TRUE, prior.count = 2)[tcga_peak, ])), 3))

# ---- E. TCGA-PRAD expression in the exact 3+4 against 4+3 contrast --------------------
# The expression cohort is large enough for the contrast this study is about, and old
# enough that a few symbols differ; ADIRF-AS1 has no entry, so its sense partner
# stands in for the locus and is labeled as such.
# TWO DIFFERENT THINGS, KEPT APART.
#
#   SUBSTITUTION is our choice: ADIRF-AS1 is not on the platform at all, so its
#   sense partner ADIRF stands in for the locus. That is a different gene and is
#   labeled as such wherever it appears.
#   NOMENCLATURE is not a choice: ADIRF was called C10orf116 when this matrix was
#   deposited. Matching on the current symbol alone would report the gene as
#   absent from the cohort, which is indistinguishable in a results table from a
#   gene that was tested and found null.
#
# The substitution is declared here; the nomenclature is resolved against HGNC's
# own record of previous and alias symbols, which also refuses any name that is
# now another gene's approved symbol (R/tools/gene_aliases.R).
SENSE_PARTNER <- c("ADIRF-AS1" = "ADIRF")
source(file.path(.r, "R", "tools", "gene_aliases.R"))
xpr <- read.delim(gzfile(path_validation("tcga", "TCGA_PRAD_HiSeqV2.gz")),
                  row.names = 1, check.names = FALSE)
# TUMORS ONLY.
#
# A TCGA barcode's 14th-15th characters are the sample type: "01" primary
# tumor, "11" solid tissue normal. The metadata carries one row per SAMPLE and
# inherits the patient's Gleason score, so adjacent-normal prostate is graded by
# the tumor beside it and, without this filter, enters the comparison as a
# tumor: 31 (3+4) and 22 (4+3) of them. Those normals also make ~40 men
# contribute two correlated samples, which breaks the independence the Wilcoxon
# test and the linear model below both assume. ADIRF is higher in normal than in
# tumor tissue, and the normals are unevenly split between the arms, so their
# inclusion moves the result in the direction the analysis is testing for.
tumor_only <- substr(tmeta$sample_id, 14, 15) == "01"
xm <- tmeta[tumor_only & tmeta$sample_id %in% colnames(xpr) &
              tmeta$gleason_detail %in% c("3+4", "4+3"), ]
stopifnot(!anyDuplicated(xm$patient_id))   # one sample per man, after the filter
clin <- read.delim(path_validation("tcga", "TCGA_PRAD_clinical.tsv"), stringsAsFactors = FALSE)
ci <- match(xm$sample_id, clin$sampleID)
xm$age <- clin$age_at_initial_pathologic_diagnosis[ci]
xm$stage_T3 <- grepl("^T[34]", clin$pathologic_T[ci])
xm <- xm[!is.na(xm$age) & !is.na(xm$stage_T3), ]
xgrp <- factor(xm$gleason_detail, levels = c("3+4", "4+3"))
message(nrow(xm), " Gleason 7 tumors with expression, age and stage: ",
        sum(xgrp == "3+4"), " 3+4, ", sum(xgrp == "4+3"), " 4+3")

# One gene list, fixed before the cohort is touched: every gene at a candidate region
# (in the direction that region moved) and every gene significant in the discovery
# comparison (in the direction it moved).
de_sig <- bind_rows(lapply(list.files(path_tables(), "^de_pseudobulk_.*csv$"), function(f) {
  d <- read.csv(path_tables(f), stringsAsFactors = FALSE)
  d$cell_type <- gsub("^de_pseudobulk_|\\.csv$", "", f)
  d[d$FDR < FDR_SIG, c("gene", "cell_type", "logFC")] }))
targets_e <- bind_rows(
  bind_rows(lapply(seq_len(nrow(rob)), function(i) {
    g <- unique(trimws(unlist(strsplit(paste(rob$promoter_genes[i], rob$assigned_gene[i],
                                             sep = ";"), ";"))))
    g <- g[nzchar(g) & g != "NA" & !grepl("^RP11-", g)]
    data.frame(gene = g, source = "candidate region", peak = rob$peak[i],
               cell_type = rob$cell_type[i], logFC_here = rob$logFC_full[i]) })),
  data.frame(gene = de_sig$gene, source = "differential gene", peak = NA_character_,
             cell_type = de_sig$cell_type, logFC_here = de_sig$logFC))
# Step 1: the declared substitution (a different gene, our choice).
targets_e$gene_measured <- ifelse(targets_e$gene %in% names(SENSE_PARTNER),
                                  SENSE_PARTNER[targets_e$gene], targets_e$gene)
# Step 2: that gene's name in THIS matrix's nomenclature.
.names <- hgnc_name_table(load_hgnc())
.res <- resolve_symbols(unique(targets_e$gene_measured), rownames(xpr), .names)
targets_e$hiseq_symbol <- .res$matched_name[match(targets_e$gene_measured, .res$gene)]
targets_e$symbol_match_type <- .res$match_type[match(targets_e$gene_measured, .res$gene)]
targets_e$tested <- !is.na(targets_e$hiseq_symbol)
for (i in which(targets_e$symbol_match_type != "current"))
  message("  ", targets_e$gene_measured[i], " matched as ", targets_e$hiseq_symbol[i],
          " (", targets_e$symbol_match_type[i], ")")

tcga_expr <- bind_rows(lapply(seq_len(nrow(targets_e)), function(i) {
  r <- targets_e[i, ]
  out <- data.frame(gene = r$gene, gene_measured = r$gene_measured,
                    hiseq_symbol = r$hiseq_symbol,
                    # A DIFFERENT gene stood in (our choice, declared above) ...
                    symbol_substituted = r$gene != r$gene_measured,
                    # ... versus the SAME gene under an older name (HGNC's record).
                    symbol_match_type = r$symbol_match_type,
                    source = r$source, peak = r$peak,
                    cell_type = r$cell_type, logFC_here = round(r$logFC_here, 3),
                    expected_in_4plus3 = ifelse(r$logFC_here > 0, "higher", "lower"),
                    tested_in_tcga = r$tested)
  if (!r$tested) return(out)
  v <- as.numeric(xpr[r$hiseq_symbol, xm$sample_id])
  alt <- if (r$logFC_here > 0) "less" else "greater"   # levels are 3+4 then 4+3
  model <- lm(v ~ xgrp + xm$age + xm$stage_T3)
  fit <- summary(model)$coefficients
  ci <- confint(model, "xgrp4+3", level = 0.95)
  out$n_3plus4 <- sum(xgrp == "3+4"); out$n_4plus3 <- sum(xgrp == "4+3")
  out$median_3plus4 <- round(median(v[xgrp == "3+4"]), 3)
  out$median_4plus3 <- round(median(v[xgrp == "4+3"]), 3)
  out$difference_4plus3_minus_3plus4 <- round(out$median_4plus3 - out$median_3plus4, 3)
  out$same_direction <- (out$difference_4plus3_minus_3plus4 > 0) == (r$logFC_here > 0)
  out$wilcoxon_p_two_sided <- signif(wilcox.test(v ~ xgrp)$p.value, 3)
  out$wilcoxon_p_prespecified_direction <-
    signif(wilcox.test(v ~ xgrp, alternative = alt)$p.value, 3)
  out$age_stage_adjusted_coefficient <- round(fit["xgrp4+3", "Estimate"], 3)
  out$age_stage_adjusted_p <- signif(fit["xgrp4+3", "Pr(>|t|)"], 3)
  out$age_stage_adjusted_ci_low <- round(ci[1], 3)
  out$age_stage_adjusted_ci_high <- round(ci[2], 3)

  # THE SAME TEST IN BLACK MEN ALONE.
  #
  # This cohort is ~15 per cent Black; ours is predominantly African-American, so
  # a result that holds only in the majority stratum is not race-matched
  # support for it. The stratified test is reported whatever it shows, and its n
  # travels with it because it is small enough that the n is the main caveat.
  blk <- xm$race %in% "Black"
  out$n_black <- sum(blk)
  if (sum(blk) >= 10 && length(unique(xgrp[blk])) == 2) {
    out$median_difference_black <-
      round(median(v[blk & xgrp == "4+3"]) - median(v[blk & xgrp == "3+4"]), 3)
    out$wilcoxon_p_black_prespecified <-
      signif(wilcox.test(v[blk] ~ droplevels(xgrp[blk]), alternative = alt)$p.value, 3)
    out$same_direction_black <-
      (out$median_difference_black > 0) == (r$logFC_here > 0)
  } else {
    out$median_difference_black <- NA_real_
    out$wilcoxon_p_black_prespecified <- NA_real_
    out$same_direction_black <- NA
  }
  out }))
tcga_expr$fdr_prespecified <- NA_real_
ok <- which(tcga_expr$tested_in_tcga)
tcga_expr$fdr_prespecified[ok] <-
  signif(p.adjust(tcga_expr$wilcoxon_p_prespecified_direction[ok], "BH"), 3)

# ---- F. Tumor ChIP-seq annotation ---------------------------------------------------------
chip <- read.delim(path_validation("GSE130408", "candidate_region_signal.tsv"), stringsAsFactors = FALSE)
got <- sort(unique(chip$region[chip$context %in% c("promoter", "gene body", "distal")]))
if (!identical(got, sort(rob$peak))) {
  stop("GSE130408 signal was fetched for different regions than the current candidates.\n",
       "  Rerun: Rscript R/tools/fetch_prostate_chip_signal.R", call. = FALSE)
}
ref_for <- function(context) if (context == "promoter") "reference_promoter" else "reference_distal"
ann <- chip |>
  dplyr::filter(region %in% rob$peak) |>
  group_by(gsm, mark, region, context) |>
  summarise(signal = dplyr::first(mean_signal), .groups = "drop") |>
  rowwise() |>
  mutate(percentile = {
    ref <- chip$mean_signal[chip$gsm == gsm & chip$context == ref_for(context)]
    100 * mean(ref <= signal)
  }) |>
  ungroup() |>
  group_by(peak = region, context, mark) |>
  summarise(n_tracks = n(), median_signal = round(median(signal), 3),
            median_percentile_vs_reference = round(median(percentile), 1),
            pct_tracks_above_p75 = round(100 * mean(percentile >= 75), 1), .groups = "drop") |>
  as.data.frame()
calls <- ann |> group_by(peak) |>
  summarise(active = any(mark == "H3K27AC" & pct_tracks_above_p75 > 50),
            lineage_tf = any(mark %in% c("AR", "FOXA1", "HOXB13") & pct_tracks_above_p75 > 50),
            .groups = "drop") |>
  mutate(annotation = ifelse(active & lineage_tf, "regulatory candidate",
                             "differentially accessible region"))
ann <- left_join(ann, calls[, c("peak", "annotation")], by = "peak")

# ---- Write --------------------------------------------------------------------------------------
spec <- register_analysis(
  analysis_id = "CAND_regions", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "compartment of each region",
  method = "Patient-level accessibility and expression of the six robust regions",
  model = "none", inference = "descriptive")
write_result_table(pv_tbl, "candidate_region_patient_values", spec)
write_result_table(rc_tbl, "candidate_region_rna_concordance", spec)

# ---- How cleanly does each region separate the two grades? -------------------
# The differential test reports a fold change and an FDR across a whole
# compartment. Neither says whether the men actually fall into two groups, and
# that is what a reader of a ten-patient study wants to know. Two plainer
# numbers: how many of the 25 cross-grade patient pairs run the expected way,
# and where the grade split sits among all 126 balanced divisions of the same
# ten men - the null used throughout this paper. Expression is the gene already
# tracked beside each region in pv_tbl, so no gene is chosen here.
PARTS <- local({
  i <- combn(10, 5, simplify = FALSE)
  i[vapply(i, function(x) 1 %in% x, logical(1))]        # C(10,5)/2 = 126
})
sep_one <- function(x, is_4plus3) {
  if (anyNA(x) || length(x) != 10) return(c(NA_real_, NA_integer_, NA_real_))
  obs <- mean(x[!is_4plus3]) - mean(x[is_4plus3])
  null <- vapply(PARTS, function(i) { h <- rep(FALSE, 10); h[i] <- TRUE
                                      mean(x[h]) - mean(x[!h]) }, numeric(1))
  c(round(obs, 3), sum(outer(x[!is_4plus3], x[is_4plus3], ">")),
    round((1 + sum(abs(null) >= abs(obs))) / (1 + length(null)), 4))
}
sep <- do.call(rbind, lapply(split(pv_tbl, pv_tbl$peak), function(d) {
  d <- d[d$grade %in% c("gleason_3plus4", "gleason_4plus3"), ]
  d <- d[order(d$sample_id), ]
  g <- d$grade == "gleason_4plus3"
  a <- sep_one(d$log2_cpm, g); e <- sep_one(d$expression_log2_cpm, g)
  data.frame(peak = d$peak[1], cell_type = d$cell_type[1],
             expression_gene = d$expression_gene[1],
             accessibility_difference = a[1], accessibility_concordant_pairs = a[2],
             accessibility_p_exact = a[3],
             expression_difference = e[1], expression_concordant_pairs = e[2],
             expression_p_exact = e[3], stringsAsFactors = FALSE)
}))
spec_sep <- register_analysis(
  analysis_id = "CAND_grade_separation", cohort = PRIMARY_COHORT,
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = 5, n_group2 = 5, cell_population = "compartment of each region",
  method = paste("Concordant cross-grade patient pairs out of 25, and the exact P of the",
                 "grade split among all 126 balanced divisions of the ten patients"),
  model = "none", inference = "inferential",
  notes = paste("One prespecified gene per region, the one already tracked beside it.",
                "Not corrected across the transcriptome; the compartment-wide test is",
                "reported separately."))
write_result_table(sep, "candidate_region_grade_separation", spec_sep)

spec_e <- register_analysis(
  analysis_id = "CAND_external_accessibility", cohort = "GSE171559 (Eksi et al. 2021)",
  comparison = "primary Gleason pattern 4 or 5 vs pattern 3",
  group1_label = "primary_3", group2_label = "primary_4_or_5",
  n_group1 = sum(tinfo$group == "primary_3"), n_group2 = sum(tinfo$group == "primary_4_or_5"),
  cell_population = "all nuclei per tumor (5-kb bins, hg19)",
  method = paste0("edgeR QL on tumor-level bin counts (six lifted regions plus ",
                  length(bg), " background bins for dispersion); one-sided p in the ",
                  "direction observed in this cohort"),
  model = "~ primary pattern", inference = "inferential",
  notes = "Prespecified: only the six regions, only their observed direction.")
write_result_table(ext, "candidate_region_external_accessibility", spec_e,
                   inputs = file.path(E, "GSE171559_prostateATAC.binned.values.mtx.gz"),
                   software_packages = c("edgeR", "rtracklayer"))

spec_t <- register_analysis(
  analysis_id = "CAND_tcga_accessibility", cohort = "TCGA-PRAD ATAC (Corces et al. 2018)",
  comparison = "primary Gleason pattern 4 or 5 vs pattern 3",
  group1_label = "primary_3", group2_label = "primary_4_or_5",
  n_group1 = sum(tinfo_tcga$group == "primary_3"),
  n_group2 = sum(tinfo_tcga$group == "primary_4_or_5"),
  cell_population = "bulk tumor tissue (501-bp peaks, hg38)",
  method = paste0("edgeR QL on tumor-level counts in the TCGA prostate peak set, ",
                  "technical replicates summed; each region represented by the peak ",
                  "covering most of it (at least ", MIN_OVERLAP, " bp); one-sided p in ",
                  "the direction observed in this cohort; direction agreement compared ",
                  "with ", N_NULL, " sets of accessibility-matched peaks"),
  model = "~ primary pattern", inference = "inferential",
  notes = paste0("The TCGA prostate ATAC cohort holds one 4+3 tumor, so the exact ",
                 "contrast cannot be run there; grades are divided by primary pattern, ",
                 "as in the Eksi comparison."))
write_result_table(tcga, "candidate_region_tcga_accessibility", spec_t,
                   inputs = file.path(TC, "PRAD_raw_counts.txt.gz"),
                   software_packages = "edgeR")
write_result_table(tcga_pv, "candidate_region_tcga_patient_values", spec_t)

spec_x <- register_analysis(
  analysis_id = "CAND_tcga_expression", cohort = "TCGA-PRAD expression (UCSC Xena)",
  comparison = "gleason_4plus3 vs gleason_3plus4",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = sum(xgrp == "3+4"), n_group2 = sum(xgrp == "4+3"),
  cell_population = "bulk tumor tissue",
  method = paste0("Wilcoxon rank-sum test on log2 RSEM expression, one-sided in the ",
                  "direction observed here, and a linear model with age and stage T3 or ",
                  "T4 as covariates; the gene list is every gene at a candidate region ",
                  "and every gene significant in the discovery comparison"),
  model = "expression ~ grade + age + stage", inference = "inferential",
  notes = paste0("Directions are prespecified: a region gene is expected to follow its ",
                 "region, a differential gene its own estimate. ADIRF-AS1 has no entry ",
                 "in this matrix, so its sense partner ADIRF - carried there under ",
                 "its older symbol C10orf116 - stands in for the locus."))
write_result_table(tcga_expr, "candidate_gene_tcga_expression", spec_x,
                   inputs = path_validation("tcga", "TCGA_PRAD_HiSeqV2.gz"))

spec_c <- register_analysis(
  analysis_id = "CAND_chip_annotation", cohort = "GSE130408 (Baca et al. 2022)",
  cell_population = "primary prostate tumors (bulk ChIP-seq)",
  method = paste0("Mean signal per region as a percentile of 100 reference promoters ",
                  "or distal peaks per track; summarized per mark"),
  model = "none", inference = "descriptive")
write_result_table(ann, "candidate_region_chip_annotation", spec_c,
                   inputs = path_validation("GSE130408", "candidate_region_signal.tsv"))

message("\n--- external accessibility (Eksi) ---"); print(ext, row.names = FALSE)
message("\n--- external accessibility (TCGA-PRAD) ---")
print(tcga[, c("gene", "logFC_here_4plus3_vs_3plus4", "logFC_tcga_pattern4_vs_pattern3",
               "same_direction", "pvalue_prespecified_direction")], row.names = FALSE)
message("\n--- external expression (TCGA-PRAD, 3+4 vs 4+3) ---")
print(tcga_expr[tcga_expr$tested_in_tcga,
                c("gene", "source", "expected_in_4plus3", "difference_4plus3_minus_3plus4",
                  "wilcoxon_p_prespecified_direction", "age_stage_adjusted_p")],
      row.names = FALSE)
message("\n--- expression concordance ---"); print(rc_tbl, row.names = FALSE)
message("\n--- ChIP annotation ---"); print(ann, row.names = FALSE)
