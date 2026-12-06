# =============================================================================
# 44_discriminate_grade.R
#
# Purpose:          Ask how well the candidate genes separate Gleason 3+4 from
#                   4+3 as a pathologist assigned them, rather than how well
#                   they predict recurrence. The outcome arm (R/43) answered the
#                   prognostic question across three cohorts and the answer was
#                   no. This asks the question the chromatin result actually
#                   supports: the step is at the 3+4 / 4+3 boundary (R/39), so
#                   the testable claim is that expression reports that boundary.
# Inputs:           results/tables/robust_differential_peaks.csv            (R/23)
#                   data/validation/tcga/TCGA_PRAD_HiSeqV2.gz + metadata
#                   data/validation/rayford2021_GSE169038/GSE169038_series_matrix.txt.gz
#                   data/validation/long2014_GSE54460/GSE54460_FPKM.txt.gz
# Outputs:          results/tables/grade_discrimination.csv
#                   results/tables/grade_discrimination_null.csv
# Statistical unit: PATIENT
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-05
#
# WHY DISCRIMINATION AND NOT PROGNOSIS
#   3+4 against 4+3 is the grading call that decides management, and it is made
#   by eye. A molecular correlate of that boundary is useful whether or not it
#   predicts recurrence, and this cohort's own result is about the boundary.
#
# WHAT IS PRESPECIFIED
#   ADIRF is the anchor, named before anything was computed, because it is the
#   gene R/39 leaves standing. Every gene's direction comes from logFC_full as
#   in R/39 and R/43: lower in 4+3 means higher expression should call 3+4. The
#   composite is the same unweighted direction-oriented mean of z-scores used
#   in R/43. None of these is fitted.
#
# WHAT IS FITTED, AND HOW IT IS KEPT HONEST
#   One logistic model on all seven genes, fitted in two cohorts and scored in
#   the third, for each of the three rotations. A cohort never contributes to
#   the model that scores it. A fitted AUC in the cohort it was fitted in is
#   not reported, because it would only measure the fit.
#
# THE NULL
#   An AUC above 0.5 means little on its own: many genes track grade. Each
#   cohort therefore gets a null of random genes matched on expression level,
#   and the candidates are read against that distribution rather than against
#   0.5. This is the same idea as the patient-partition null in R/25.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "tools", "gene_aliases.R"))
suppressPackageStartupMessages({ library(dplyr) })
PRIMARY_COHORT <- settings$cohorts$primary

N_BOOT <- 2000L
N_NULL <- 1000L
ANCHOR <- "ADIRF"

# ---- directions, exactly as R/39 and R/43 fix them --------------------------
rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
targets_tbl <- do.call(rbind, lapply(seq_len(nrow(rob)), function(i) {
  g <- strsplit(rob$assigned_gene[i], ";")[[1]]
  data.frame(gene = g, logFC_here = rob$logFC_full[i], stringsAsFactors = FALSE)
}))
targets_tbl$symbol_used <- ifelse(targets_tbl$gene == "ADIRF-AS1", "ADIRF", targets_tbl$gene)
targets_tbl <- targets_tbl[!duplicated(targets_tbl$symbol_used), ]
# 4+3 is the worse grade. A gene MORE accessible in 4+3 should be HIGHER in 4+3.
targets_tbl$higher_in_4plus3 <- targets_tbl$logFC_here > 0
name_tbl <- hgnc_name_table(load_hgnc())

# ---- AUC, and the bootstrap interval around it ------------------------------
# AUC is the Mann-Whitney statistic: the chance that a randomly chosen 4+3
# tumor scores above a randomly chosen 3+4 one. Oriented so that the
# prespecified direction is the one that scores above 0.5.
auc_of <- function(x, is4plus3, higher_in_4plus3 = TRUE) {
  ok <- !is.na(x) & !is.na(is4plus3); x <- x[ok]; g <- is4plus3[ok]
  if (length(unique(g)) < 2) return(NA_real_)
  if (!higher_in_4plus3) x <- -x
  r <- rank(x)
  n1 <- sum(g); n0 <- sum(!g)
  (sum(r[g]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
auc_ci <- function(x, g, dir4) {
  a <- auc_of(x, g, dir4)
  if (is.na(a)) return(c(a, NA, NA))
  b <- replicate(N_BOOT, {
    i <- sample(length(x), length(x), replace = TRUE)
    auc_of(x[i], g[i], dir4)
  })
  c(a, unname(stats::quantile(b, c(0.025, 0.975), na.rm = TRUE)))
}

# ---- the three cohorts, each as a matrix and a grade vector -----------------
message("Loading cohorts ...")
coh <- list()

# TCGA-PRAD. Grade from the patterns, before any join (see R/43).
tc_dir <- path_validation("tcga")
tc_meta <- read.delim(file.path(tc_dir, "TCGA_PRAD_metadata.tsv"), stringsAsFactors = FALSE)
tc_mat  <- as.matrix(read.delim(gzfile(file.path(tc_dir, "TCGA_PRAD_HiSeqV2.gz")),
                                row.names = 1, check.names = FALSE))
keep <- substr(tc_meta$sample_id, 14, 15) == "01" & tc_meta$sample_id %in% colnames(tc_mat)
tc_meta <- tc_meta[keep, ]; tc_meta <- tc_meta[!duplicated(tc_meta$patient_id), ]
pp <- suppressWarnings(as.numeric(tc_meta$primary_pattern))
ss <- suppressWarnings(as.numeric(tc_meta$secondary_pattern))
g7 <- (pp == 3 & ss == 4) | (pp == 4 & ss == 3)
coh$`TCGA-PRAD` <- list(mat = tc_mat[, tc_meta$sample_id[which(g7)], drop = FALSE],
                        is4 = (pp == 4 & ss == 3)[which(g7)], unit = "log2 expression")

# Rayford 2021. The full probeset matrix, so the null can be drawn from it.
ray_dir <- path_validation("rayford2021_GSE169038")
mat_file <- file.path(ray_dir, "GSE169038_series_matrix.txt.gz")
con <- gzfile(mat_file, "r"); hdr <- list()
repeat {
  l <- readLines(con, 1); if (!length(l) || grepl("^!series_matrix_table_begin", l)) break
  hdr[[length(hdr) + 1L]] <- l
}
field <- function(key) {
  i <- grep(key, hdr, ignore.case = TRUE)[1]
  v <- strsplit(hdr[[i]], "\t")[[1]][-1]
  sub(".*: ", "", gsub('"', "", v))
}
ray_meta <- data.frame(primary = field("primary gleason"), secondary = field("secondary gleason"),
                       stringsAsFactors = FALSE)
ray_all <- read.delim(con, row.names = 1, check.names = FALSE)
close(con)
ray_all <- as.matrix(ray_all[, !is.na(colnames(ray_all)), drop = FALSE])
rg <- paste0(ray_meta$primary, "+", ray_meta$secondary)
k <- rg %in% c("3+4", "4+3")
coh$`Rayford 2021` <- list(mat = ray_all[, which(k), drop = FALSE],
                           is4 = rg[k] == "4+3", unit = "array log intensity")

# Long 2014. Clinical rows sit above the gene rows in the same file.
long_file <- file.path(path_validation("long2014_GSE54460"), "GSE54460_FPKM.txt.gz")
raw <- readLines(gzfile(long_file))
lab <- vapply(raw, function(l) strsplit(l, "\t")[[1]][1], character(1), USE.NAMES = FALSE)
srow <- function(k) strsplit(raw[k], "\t")[[1]]
crow <- function(nm) { i <- which(lab == nm)[1]; stopifnot(!is.na(i)); srow(i)[-(1:2)] }
# The patterns are packed into one field, "34" or "43", exactly as R/43 reads it.
gl <- crow("Gleason Score")
lgrade <- ifelse(substr(gl, 1, 2) == "34", "3+4",
          ifelse(substr(gl, 1, 2) == "43", "4+3", NA_character_))
lgrade[!gl %in% c("347", "437")] <- NA          # Gleason 7 only, as R/43 restricts it
# The clinical rows carry a non-numeric label; the gene rows begin after the
# last of them, and their symbol is the SECOND field, not the first.
first_gene <- max(which(is.na(suppressWarnings(as.numeric(lab))))) + 1L
gsym <- vapply(raw[first_gene:length(raw)], function(l) strsplit(l, "\t")[[1]][2],
               character(1), USE.NAMES = FALSE)
lmat <- do.call(rbind, lapply(first_gene:length(raw), function(k)
  log2(suppressWarnings(as.numeric(srow(k)[-(1:2)])) + 1)))
rownames(lmat) <- gsym
lg7 <- !is.na(lgrade)
coh$`Long 2014` <- list(mat = lmat[, which(lg7), drop = FALSE],
                        is4 = lgrade[which(lg7)] == "4+3", unit = "log2 FPKM")

for (nm in names(coh))
  message(sprintf("  %-14s %4d men (%d 3+4 / %d 4+3), %d features",
                  nm, length(coh[[nm]]$is4), sum(!coh[[nm]]$is4), sum(coh[[nm]]$is4),
                  nrow(coh[[nm]]$mat)))

# ---- resolve each candidate in each cohort ----------------------------------
rows <- list(); add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
probes <- read.csv(proj_path("metadata", "gpl5175_candidate_probes.csv"), stringsAsFactors = FALSE)

gene_vec <- function(cn, sym) {
  m <- coh[[cn]]$mat
  if (cn == "Rayford 2021") {
    pr <- intersect(as.character(probes$probeset_id[probes$gene == sym]), rownames(m))
    if (!length(pr)) return(NULL)
    return(colMeans(m[pr, , drop = FALSE], na.rm = TRUE))
  }
  r <- resolve_symbols(sym, rownames(m), name_tbl)$matched_name[1]
  if (is.na(r)) return(NULL)
  as.numeric(m[r, ])
}

set.seed(PROJECT_SEED)
scores <- list()
for (cn in names(coh)) {
  is4 <- coh[[cn]]$is4
  zs <- list()
  for (sym in targets_tbl$symbol_used) {
    v <- gene_vec(cn, sym); if (is.null(v)) next
    dir4 <- targets_tbl$higher_in_4plus3[targets_tbl$symbol_used == sym]
    a <- auc_ci(v, is4, dir4)
    add(external_cohort = cn, n = length(is4), n_3plus4 = sum(!is4), n_4plus3 = sum(is4),
        term = sym, term_kind = "candidate gene", prespecified = sym == ANCHOR,
        higher_in_4plus3 = dir4, unit = coh[[cn]]$unit,
        auc = round(a[1], 3), ci_low = round(a[2], 3), ci_high = round(a[3], 3))
    z <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
    zs[[sym]] <- if (dir4) z else -z
  }
  comp <- rowMeans(do.call(cbind, zs), na.rm = TRUE)
  scores[[cn]] <- list(comp = comp, zs = zs)
  a <- auc_ci(comp, is4, TRUE)
  add(external_cohort = cn, n = length(is4), n_3plus4 = sum(!is4), n_4plus3 = sum(is4),
      term = paste0("composite of ", length(zs), " genes"),
      term_kind = "prespecified composite", prespecified = TRUE,
      higher_in_4plus3 = TRUE, unit = "SD",
      auc = round(a[1], 3), ci_low = round(a[2], 3), ci_high = round(a[3], 3))
}

# ---- the null: random genes matched on expression level ---------------------
# Matched because a gene that is barely detected cannot separate anything, so an
# unmatched null would be too easy to beat.
null_rows <- list()
for (cn in names(coh)) {
  m <- coh[[cn]]$mat; is4 <- coh[[cn]]$is4
  mu <- rowMeans(m, na.rm = TRUE)
  usable <- which(is.finite(mu) & apply(m, 1, function(r) stats::sd(r, na.rm = TRUE) > 0))
  anchor_v <- gene_vec(cn, ANCHOR)
  bands <- cut(mu[usable], stats::quantile(mu[usable], seq(0, 1, 0.1), na.rm = TRUE),
               include.lowest = TRUE)
  band_of <- function(v) {
    cut(mean(v, na.rm = TRUE), stats::quantile(mu[usable], seq(0, 1, 0.1), na.rm = TRUE),
        include.lowest = TRUE)
  }
  draw_null <- function(v, nrep) {
    pool <- usable[bands == band_of(v)]
    pool <- pool[is.finite(pool)]
    if (length(pool) < 20) pool <- usable
    vapply(sample(pool, min(nrep, length(pool))), function(i)
      max(auc_of(as.numeric(m[i, ]), is4, TRUE), auc_of(as.numeric(m[i, ]), is4, FALSE)),
      numeric(1))
  }
  for (what in c(ANCHOR, "composite")) {
    v <- if (what == ANCHOR) anchor_v else scores[[cn]]$comp
    if (is.null(v)) next
    obs <- auc_of(v, is4,
                  if (what == ANCHOR) targets_tbl$higher_in_4plus3[targets_tbl$symbol_used == ANCHOR] else TRUE)
    nd <- draw_null(v, N_NULL)
    p <- (1 + sum(nd >= obs)) / (1 + length(nd))
    null_rows[[length(null_rows) + 1L]] <- data.frame(
      external_cohort = cn, term = what, n_null_genes = length(nd),
      auc = round(obs, 3), null_median = round(stats::median(nd), 3),
      null_p95 = round(unname(stats::quantile(nd, 0.95)), 3),
      empirical_p = signif(p, 3), stringsAsFactors = FALSE)
  }
}
null_tbl <- do.call(rbind, null_rows)

# ---- the fitted model, never scored in a cohort it saw ----------------------
common <- Reduce(intersect, lapply(names(coh), function(cn) names(scores[[cn]]$zs)))
message("genes present in all three cohorts: ", paste(common, collapse = ", "))
for (test_cn in names(coh)) {
  train <- setdiff(names(coh), test_cn)
  dtr <- do.call(rbind, lapply(train, function(cn) {
    d <- as.data.frame(do.call(cbind, scores[[cn]]$zs[common]))
    d$y <- as.integer(coh[[cn]]$is4); d
  }))
  dte <- as.data.frame(do.call(cbind, scores[[test_cn]]$zs[common]))
  fit <- suppressWarnings(stats::glm(y ~ ., data = dtr, family = stats::binomial()))
  pred <- as.numeric(stats::predict(fit, newdata = dte, type = "link"))
  a <- auc_ci(pred, coh[[test_cn]]$is4, TRUE)
  add(external_cohort = test_cn, n = length(coh[[test_cn]]$is4),
      n_3plus4 = sum(!coh[[test_cn]]$is4), n_4plus3 = sum(coh[[test_cn]]$is4),
      term = paste0("fitted on ", paste(train, collapse = " + ")),
      term_kind = "externally validated model", prespecified = FALSE,
      higher_in_4plus3 = TRUE, unit = "model score",
      auc = round(a[1], 3), ci_low = round(a[2], 3), ci_high = round(a[3], 3))
}

out <- bind_rows(rows)
spec <- register_analysis(
  analysis_id = "GRADE_discrimination", cohort = PRIMARY_COHORT,
  comparison = "Gleason 3+4 vs 4+3 as assigned by pathology (external cohorts)",
  group1_label = "gleason_3plus4", group2_label = "gleason_4plus3",
  n_group1 = NA, n_group2 = NA, cell_population = "bulk tumor tissue (external)",
  method = paste("Area under the ROC curve for separating 3+4 from 4+3, with a",
                 N_BOOT, "resample bootstrap interval. Direction prespecified from",
                 "logFC_full. ADIRF is the prespecified anchor. The composite is the",
                 "unweighted direction-oriented mean of z-scores used in R/43. The",
                 "fitted model is logistic on the genes common to all three cohorts,",
                 "trained on two and scored on the third, never on a cohort it saw."),
  model = "none for the prespecified rows; logistic for the externally validated model",
  inference = "inferential",
  notes = paste("Asks whether the candidates report the grading boundary itself,",
                "which is the claim the accessibility result supports, rather than",
                "recurrence, which R/43 tested and did not find."))
write_result_table(out, "grade_discrimination", spec,
                   inputs = c(path_tables("robust_differential_peaks.csv"), mat_file, long_file))
spec_n <- register_analysis(
  analysis_id = "GRADE_discrimination_null", cohort = PRIMARY_COHORT,
  comparison = "candidate AUC against random genes matched on expression level",
  group1_label = NA, group2_label = NA, n_group1 = NA, n_group2 = NA,
  cell_population = "bulk tumor tissue (external)",
  method = paste(N_NULL, "random genes drawn from the same expression decile, each",
                 "given its better orientation, so the null is the best a comparable",
                 "gene achieves by chance."),
  model = "none", inference = "inferential",
  notes = "An AUC above 0.5 is not evidence on its own; this is what it is read against.")
write_result_table(null_tbl, "grade_discrimination_null", spec_n,
                   inputs = path_tables("robust_differential_peaks.csv"))

message("\n--- AUC for separating 3+4 from 4+3 ---")
for (i in seq_len(nrow(out))) with(out[i, ],
  message(sprintf("  %-13s %-28s AUC %.3f (%.3f-%.3f)", external_cohort, term, auc, ci_low, ci_high)))
message("\n--- against random genes matched on expression ---")
for (i in seq_len(nrow(null_tbl))) with(null_tbl[i, ],
  message(sprintf("  %-13s %-10s AUC %.3f vs null median %.3f, 95th %.3f, P = %s",
                  external_cohort, term, auc, null_median, null_p95, empirical_p)))
