# =============================================================================
# 39_validate_candidates_external_expression.R
#
# Purpose:          Test the candidate regions' genes between Gleason 3+4 and
#                   4+3 in external cohorts that record the two patterns
#                   SEPARATELY, and — where the cohort records self-reported race — in
#                   African-American men specifically.
# Inputs:           results/tables/robust_differential_peaks.csv            (R/23)
#                   data/validation/rayford2021_GSE169038/GSE169038_series_matrix.txt.gz
#                   data/validation/long2014_GSE54460/GSE54460_FPKM.txt.gz
#                   metadata/gpl5175_candidate_probes.csv
# Outputs:          results/tables/candidate_gene_external_expression.csv
# Statistical unit: PATIENT
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-20
#
# WHY THESE TWO COHORTS
#   The TCGA validation in R/28 has two weaknesses this addresses. It is 15 per
#   cent Black, while this study is predominantly African-American; and it is one
#   platform. Rayford 2021 (GSE169038) records primary AND secondary Gleason per
#   man and is 51 per cent African-American - 460 men in the 3+4 against 4+3
#   contrast, against 42 in TCGA. Long 2014 (GSE54460) is RNA-seq rather than an
#   array, so a result holding in both is not a platform artefact.
#
# WHAT THIS CANNOT DO
#   Expression is not accessibility. No prostate chromatin cohort anywhere has
#   both Gleason patterns in usable numbers (the one open-chromatin cohort with
#   pattern-level labels, GSE65478, has no 4+3 primary tumor at all), so the
#   external arm of this study is indirect by necessity, not by choice.
#
#   Direction is prespecified from our own accessibility result, and the one-sided
#   P is only halved when the external effect agrees with it; a disagreeing result
#   gets 1 - p/2, so a wrong-direction finding can never be read as support.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary
suppressPackageStartupMessages({ library(dplyr) })

rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)

# One gene list, fixed before either cohort is touched, with the direction our
# accessibility result predicts for each.
targets_tbl <- bind_rows(lapply(seq_len(nrow(rob)), function(i) {
  g <- trimws(strsplit(rob$assigned_gene[i], ";")[[1]])
  g <- g[!grepl("^RP11-", g)]                       # unnamed clone-based loci
  data.frame(gene = g, peak = rob$peak[i], cell_type = rob$cell_type[i],
             logFC_here = rob$logFC_full[i], stringsAsFactors = FALSE)
}))
# ADIRF-AS1 is not measured by either platform; its sense partner stands in, as
# in R/28, and is labeled as a substitution wherever it appears.
targets_tbl$symbol_used <- ifelse(targets_tbl$gene == "ADIRF-AS1", "ADIRF", targets_tbl$gene)
targets_tbl$symbol_substituted <- targets_tbl$symbol_used != targets_tbl$gene
targets_tbl <- targets_tbl[!duplicated(targets_tbl$symbol_used), ]
message(nrow(targets_tbl), " genes to test: ", paste(targets_tbl$symbol_used, collapse = ", "))

# One test, written once, used for every cohort and stratum.
test_gene <- function(v, grp, logFC_here, external_cohort, gene, stratum, extra = list()) {
  keep <- !is.na(v) & !is.na(grp)
  v <- v[keep]; grp <- droplevels(factor(grp[keep], levels = c("3+4", "4+3")))
  if (nlevels(grp) < 2 || min(table(grp)) < 3) return(NULL)
  alt <- if (logFC_here > 0) "less" else "greater"   # levels are 3+4 then 4+3
  two <- suppressWarnings(wilcox.test(v ~ grp)$p.value)
  one <- suppressWarnings(wilcox.test(v ~ grp, alternative = alt)$p.value)
  d <- median(v[grp == "4+3"]) - median(v[grp == "3+4"])
  data.frame(external_cohort = external_cohort, stratum = stratum, gene = gene,
             n_3plus4 = sum(grp == "3+4"), n_4plus3 = sum(grp == "4+3"),
             median_3plus4 = round(median(v[grp == "3+4"]), 3),
             median_4plus3 = round(median(v[grp == "4+3"]), 3),
             difference_4plus3_minus_3plus4 = round(d, 3),
             same_direction_as_accessibility = (d > 0) == (logFC_here > 0),
             wilcoxon_p_two_sided = signif(two, 3),
             wilcoxon_p_prespecified_direction = signif(one, 3),
             stringsAsFactors = FALSE) |> cbind(as.data.frame(extra))
}

res <- list()

# ---- A. Rayford 2021, GSE169038 ---------------------------------------------
# 1,152 men, 51 per cent African-American, primary and secondary Gleason recorded
# separately. Affymetrix Human Exon 1.0 ST; the probesets for our genes were
# taken from the platform's own annotation and are listed in metadata/.
ray_dir <- path_validation("rayford2021_GSE169038")
mat_file <- file.path(ray_dir, "GSE169038_series_matrix.txt.gz")

con <- gzfile(mat_file, "r"); hdr <- list()
repeat {
  l <- readLines(con, 1)
  if (!length(l) || grepl("^!series_matrix_table_begin", l)) break
  if (grepl("^!Sample_characteristics_ch1", l)) hdr[[length(hdr) + 1L]] <- strsplit(l, "\t")[[1]][-1]
}
close(con)
field <- function(key) {
  i <- which(vapply(hdr, function(x) any(grepl(key, x, fixed = TRUE)), logical(1)))[1]
  stopifnot(!is.na(i))
  gsub("\"", "", sub(paste0(".*", key, ": "), "", hdr[[i]]))
}
ray_meta <- data.frame(primary = field("primary gleason"), secondary = field("secondary gleason"),
                       race = field("race"), stringsAsFactors = FALSE)
ray_meta$gleason <- paste0(ray_meta$primary, "+", ray_meta$secondary)
ray_meta$grp <- ifelse(ray_meta$gleason %in% c("3+4", "4+3"), ray_meta$gleason, NA_character_)
message("GSE169038: ", sum(ray_meta$grp == "3+4", na.rm = TRUE), " 3+4, ",
        sum(ray_meta$grp == "4+3", na.rm = TRUE), " 4+3; African-American ",
        sum(ray_meta$race == "African American" & !is.na(ray_meta$grp)))

probes <- read.csv(proj_path("metadata", "gpl5175_candidate_probes.csv"), stringsAsFactors = FALSE)
want <- as.character(probes$probeset_id)
expr <- read.delim(mat_file, comment.char = "!", row.names = 1, check.names = FALSE)
stopifnot(ncol(expr) == nrow(ray_meta))
expr <- expr[rownames(expr) %in% want, , drop = FALSE]
message("  ", nrow(expr), " of ", length(want), " probesets present")

for (i in seq_len(nrow(targets_tbl))) {
  sym <- targets_tbl$symbol_used[i]
  pid <- as.character(probes$probeset_id[probes$gene == sym])
  pid <- pid[pid %in% rownames(expr)]
  if (!length(pid)) next
  # Several transcript clusters for one gene are averaged, on the array's own
  # log scale, before any test is run.
  v <- colMeans(expr[pid, , drop = FALSE])
  note <- paste(na.omit(probes$note[probes$gene == sym & probes$note != ""]), collapse = "; ")
  ex <- list(n_probesets = length(pid), platform = "Affymetrix Human Exon 1.0 ST",
             probe_note = note, symbol_substituted = targets_tbl$symbol_substituted[i],
             gene_in_our_data = targets_tbl$gene[i])
  res[[length(res) + 1L]] <- test_gene(v, ray_meta$grp, targets_tbl$logFC_here[i],
                                       "Rayford 2021 (GSE169038)", sym, "all men", ex)
  for (rc in c("African American", "White (Non-Hispanic)")) {
    k <- ray_meta$race == rc
    res[[length(res) + 1L]] <- test_gene(v[k], ray_meta$grp[k], targets_tbl$logFC_here[i],
                                         "Rayford 2021 (GSE169038)", sym, rc, ex)
  }
}

# ---- B. Long 2014, GSE54460 --------------------------------------------------
# RNA-seq, so a result that holds here is not a property of one array platform.
# The file carries clinical rows above the gene rows; both are read from it.
long_file <- file.path(path_validation("long2014_GSE54460"), "GSE54460_FPKM.txt.gz")
raw <- readLines(gzfile(long_file))
split_row <- function(k) strsplit(raw[k], "\t")[[1]]
label <- vapply(raw, function(l) strsplit(l, "\t")[[1]][1], character(1), USE.NAMES = FALSE)
gl_row <- which(label == "Gleason Score")[1]
rc_row <- which(label == "race")[1]
stopifnot(!is.na(gl_row), !is.na(rc_row))
gl <- split_row(gl_row)[-(1:2)]; rc <- split_row(rc_row)[-(1:2)]
# "347" means 3+4=7; "437" means 4+3=7.
long_grp <- ifelse(substr(gl, 1, 2) == "34", "3+4", ifelse(substr(gl, 1, 2) == "43", "4+3", NA))
long_grp[!gl %in% c("347", "437")] <- NA
message("GSE54460: ", sum(long_grp == "3+4", na.rm = TRUE), " 3+4, ",
        sum(long_grp == "4+3", na.rm = TRUE), " 4+3")

first_gene <- max(which(is.na(suppressWarnings(as.numeric(label))))) + 1L
gene_sym <- vapply(raw[first_gene:length(raw)], function(l) strsplit(l, "\t")[[1]][2],
                   character(1), USE.NAMES = FALSE)

# THE COHORT IS NAMED IN 2014 NOMENCLATURE.
#
# ADIRF is C10orf116 in this table and absent under its current symbol, so
# matching on the modern name alone would drop the one gene the external arm
# rests on. Each symbol is resolved against the names HGNC records for it, and
# how the match was made travels into the output.
source(file.path(.r, "R", "tools", "gene_aliases.R"))
name_tbl <- hgnc_name_table(load_hgnc())
long_map <- resolve_symbols(targets_tbl$symbol_used, gene_sym, name_tbl)
message("GSE54460 symbol resolution:")
for (j in seq_len(nrow(long_map)))
  message(sprintf("  %-10s -> %-12s (%s)", long_map$gene[j],
                  ifelse(is.na(long_map$matched_name[j]), "not present", long_map$matched_name[j]),
                  long_map$match_type[j]))

for (i in seq_len(nrow(targets_tbl))) {
  sym <- targets_tbl$symbol_used[i]
  mrow <- long_map[long_map$gene == sym, ]
  if (!nrow(mrow) || is.na(mrow$matched_name[1])) next
  k <- which(gene_sym == mrow$matched_name[1])
  if (!length(k)) next
  v <- as.numeric(split_row(first_gene + k[1] - 1L)[-(1:2)])
  v <- log2(v + 1)                                   # FPKM, logged for the rank test
  ex <- list(n_probesets = 1L, platform = "RNA-seq (FPKM)",
             probe_note = paste0("matched as ", mrow$matched_name[1], " (", mrow$match_type[1], ")"),
             symbol_substituted = targets_tbl$symbol_substituted[i],
             gene_in_our_data = targets_tbl$gene[i])
  res[[length(res) + 1L]] <- test_gene(v, long_grp, targets_tbl$logFC_here[i],
                                       "Long 2014 (GSE54460)", sym, "all men", ex)
  for (rc_lab in c("B", "W")) {
    kk <- rc == rc_lab
    res[[length(res) + 1L]] <- test_gene(v[kk], long_grp[kk], targets_tbl$logFC_here[i],
                                         "Long 2014 (GSE54460)",
                                         sym, c(B = "African American", W = "White")[[rc_lab]], ex)
  }
}

# ---- C. Does the grade effect DIFFER by self-reported race? ------------------
# RACE HERE IS SELF-REPORTED, IN THIS COHORT AND IN THE EXTERNAL ONE. No genetic
# ancestry is inferred anywhere in this study, so no claim is made about it.
#
# Comparing the two strata by which one reached significance is the error where
# "significant here, not there" is read as a difference. The difference has to be
# tested directly, so the grade-by-race interaction is fitted in the one cohort
# large enough to carry it, and reported whatever it shows.
inter <- list()
k2 <- ray_meta$race %in% c("African American", "White (Non-Hispanic)") & !is.na(ray_meta$grp)
for (i in seq_len(nrow(targets_tbl))) {
  sym <- targets_tbl$symbol_used[i]
  pid <- as.character(probes$probeset_id[probes$gene == sym])
  pid <- pid[pid %in% rownames(expr)]
  if (!length(pid)) next
  v <- colMeans(expr[pid, , drop = FALSE])
  d <- data.frame(v = v[k2],
                  grade = factor(ray_meta$grp[k2], levels = c("3+4", "4+3")),
                  race = factor(ifelse(ray_meta$race[k2] == "African American", "AA", "EA"),
                                levels = c("EA", "AA")))
  fit <- summary(lm(v ~ grade * race, data = d))$coefficients
  row <- grep("^grade4\\+3:raceAA$", rownames(fit))
  inter[[length(inter) + 1L]] <- data.frame(
    external_cohort = "Rayford 2021 (GSE169038)", stratum = "race interaction", gene = sym,
    n_3plus4 = sum(d$grade == "3+4"), n_4plus3 = sum(d$grade == "4+3"),
    median_3plus4 = NA_real_, median_4plus3 = NA_real_,
    difference_4plus3_minus_3plus4 = round(fit[row, "Estimate"], 3),
    same_direction_as_accessibility = NA,
    wilcoxon_p_two_sided = signif(fit[row, "Pr(>|t|)"], 3),
    wilcoxon_p_prespecified_direction = NA_real_,
    n_probesets = length(pid), platform = "Affymetrix Human Exon 1.0 ST",
    probe_note = "grade-by-race interaction term, two-sided; self-reported race, no inferred ancestry",
    symbol_substituted = targets_tbl$symbol_substituted[i],
    gene_in_our_data = targets_tbl$gene[i], stringsAsFactors = FALSE)
}
res <- c(res, inter)

out <- bind_rows(res)
# Correction is within cohort and stratum: the genes are the family, and the
# strata are not independent tests of one another.
# The interaction rows have no prespecified direction (a difference between two
# strata has no predicted sign), so they are corrected on their two-sided P.
out <- out |> group_by(external_cohort, stratum) |>
  mutate(fdr_within_stratum = signif(p.adjust(
    ifelse(is.na(wilcoxon_p_prespecified_direction),
           wilcoxon_p_two_sided, wilcoxon_p_prespecified_direction), "BH"), 3)) |>
  ungroup() |> arrange(external_cohort, stratum, gene)

spec <- register_analysis(
  analysis_id     = "EXT_expression_validation",
  cohort          = PRIMARY_COHORT,
  comparison      = "gleason_4plus3 vs gleason_3plus4 (external cohorts)",
  group1_label    = "gleason_3plus4", group2_label = "gleason_4plus3",
  cell_population = "bulk tumor tissue (external)",
  method = paste("Wilcoxon rank-sum on external expression for the candidate genes,",
                 "in the direction prespecified by our accessibility result;",
                 "BH within cohort and stratum. Rayford 2021 probesets averaged per gene."),
  model = "none (rank test); self-reported race handled by stratification, not adjustment",
  covariates = "none",
  inference = "inferential",
  notes = paste("Expression is not accessibility. No prostate chromatin cohort has",
                "both Gleason patterns in usable numbers, so this arm is indirect."))

# ---- The candidate genes across the whole Gleason spectrum -------------------
# The contrast above asks only whether 3+4 differs from 4+3. It cannot say
# whether that difference is part of a gradient running the length of the grade
# scale - in which case it is a general grade effect - or a step confined to the
# boundary that decides management. Grade groups are ordered, so the question is
# answered by the profile, not by one comparison. No gene is selected here: all
# of targets_tbl is reported, in both cohorts that record ordered grade.
grade_group <- function(p, s) ifelse(p + s <= 6, 1L,
                             ifelse(p == 3 & s == 4, 2L,
                             ifelse(p == 4 & s == 3, 3L,
                             ifelse(p + s == 8, 4L,
                             ifelse(p + s >= 9, 5L, NA_integer_)))))
GG_LAB <- c("GG1 (3+3)", "GG2 (3+4)", "GG3 (4+3)", "GG4 (8)", "GG5 (9-10)")

# TCGA. Tumors only and symbols resolved against HGNC, for the reasons R/28
# sets out at length; that script owns the rationale, this one reuses the rule.
source(file.path(.r, "R", "tools", "gene_aliases.R"))
tmat <- read.delim(gzfile(path_validation("tcga", "TCGA_PRAD_HiSeqV2.gz")),
                   row.names = 1, check.names = FALSE)
tmeta <- read.delim(path_validation("tcga", "TCGA_PRAD_metadata.tsv"), stringsAsFactors = FALSE)
tkeep <- substr(tmeta$sample_id, 14, 15) == "01" & tmeta$sample_id %in% colnames(tmat)
tmeta <- tmeta[tkeep, ]
tgg <- grade_group(tmeta$primary_pattern, tmeta$secondary_pattern)
tsym <- resolve_symbols(targets_tbl$symbol_used, rownames(tmat),
                        hgnc_name_table(load_hgnc()))

# Rayford, from the patterns already parsed above.
rgg <- grade_group(suppressWarnings(as.numeric(ray_meta$primary)),
                   suppressWarnings(as.numeric(ray_meta$secondary)))

spectrum_one <- function(v, gg, cohort, gene) {
  ok <- !is.na(gg) & !is.na(v); v <- v[ok]; gg <- gg[ok]
  if (length(unique(gg)) < 5) return(NULL)
  med <- vapply(1:5, function(k) median(v[gg == k]), numeric(1))
  n   <- vapply(1:5, function(k) sum(gg == k), integer(1))
  # Bootstrap interval on each median, so the figure is drawn from this table
  # rather than by re-reading the cohorts.
  ci <- vapply(1:5, function(k) {
    x <- v[gg == k]
    b <- replicate(2000, median(sample(x, length(x), replace = TRUE)))
    unname(stats::quantile(b, c(0.025, 0.975))) }, numeric(2))
  stp <- vapply(1:4, function(k)
    stats::wilcox.test(v[gg == k], v[gg == k + 1])$p.value, numeric(1))
  ct <- suppressWarnings(stats::cor.test(gg, v, method = "spearman"))
  # Each step in units of the gene's own spread across tumors in this cohort.
  # The two cohorts are different platforms and the genes sit at different
  # expression levels, so raw steps compare neither across genes nor across
  # cohorts; dividing by the gene's MAD over all graded samples makes both
  # comparisons legitimate. Scaling by the spread of the five medians instead
  # would divide each gene by the very quantity being compared, and would make
  # a flat gene with a tiny spread look like a large mover.
  # Benjamini-Hochberg across the four transitions. The four are fixed by the
  # grade ordering and are the whole family for this gene in this cohort, so
  # the correction is within gene and cohort, not across genes: the seven
  # candidates were selected upstream and each is its own hypothesis here.
  qs <- signif(stats::p.adjust(stp, method = "BH"), 3)
  smad <- stats::mad(v)
  sd_steps <- if (smad > 0) round(diff(med) / smad, 3) else rep(NA_real_, 4)
  data.frame(external_cohort = cohort, gene = gene,
             n_GG1 = n[1], n_GG2 = n[2], n_GG3 = n[3], n_GG4 = n[4], n_GG5 = n[5],
             median_GG1 = round(med[1], 3), median_GG2 = round(med[2], 3),
             median_GG3 = round(med[3], 3), median_GG4 = round(med[4], 3),
             median_GG5 = round(med[5], 3),
             lo_GG1 = round(ci[1,1],3), lo_GG2 = round(ci[1,2],3), lo_GG3 = round(ci[1,3],3),
             lo_GG4 = round(ci[1,4],3), lo_GG5 = round(ci[1,5],3),
             hi_GG1 = round(ci[2,1],3), hi_GG2 = round(ci[2,2],3), hi_GG3 = round(ci[2,3],3),
             hi_GG4 = round(ci[2,4],3), hi_GG5 = round(ci[2,5],3),
             p_GG1_GG2 = signif(stp[1], 3), p_GG2_GG3 = signif(stp[2], 3),
             p_GG3_GG4 = signif(stp[3], 3), p_GG4_GG5 = signif(stp[4], 3),
             q_GG1_GG2 = qs[1], q_GG2_GG3 = qs[2],
             q_GG3_GG4 = qs[3], q_GG4_GG5 = qs[4],
             step_GG2_GG3 = round(med[3] - med[2], 3),
             mad_all = round(smad, 4),
             step_mad_GG1_GG2 = sd_steps[1], step_mad_GG2_GG3 = sd_steps[2],
             step_mad_GG3_GG4 = sd_steps[3], step_mad_GG4_GG5 = sd_steps[4],
             largest_step_is_GG2_GG3 = which.max(abs(diff(med))) == 2L,
             spearman_rho = round(unname(ct$estimate), 3),
             spearman_p = signif(ct$p.value, 3), stringsAsFactors = FALSE)
}
spec_rows <- list()
for (i in seq_len(nrow(targets_tbl))) {
  g <- targets_tbl$symbol_used[i]
  r <- tsym$matched_name[match(g, tsym$gene)]
  if (length(r) == 1L && !is.na(r)) spec_rows[[length(spec_rows) + 1L]] <-
    spectrum_one(as.numeric(tmat[r, tmeta$sample_id]), tgg, "TCGA-PRAD", g)
  pr <- intersect(as.character(probes$probeset_id[probes$gene == g]), rownames(expr))
  if (length(pr)) spec_rows[[length(spec_rows) + 1L]] <-
    spectrum_one(as.numeric(colMeans(expr[pr, , drop = FALSE], na.rm = TRUE)), rgg,
                 "Rayford 2021 (GSE169038)", g)
}
spectrum <- do.call(rbind, spec_rows)
# A second, stricter correction over the whole panel - every gene, transition
# and cohort at once. The within-gene family above is the prespecified one; this
# one answers the reader who treats the panel as a single screen, and is
# reported alongside it rather than instead of it.
local({
  pk <- paste0("p_", c("GG1_GG2", "GG2_GG3", "GG3_GG4", "GG4_GG5"))
  qa <- matrix(stats::p.adjust(as.vector(as.matrix(spectrum[, pk])), method = "BH"),
               nrow = nrow(spectrum))
  for (j in seq_along(pk))
    spectrum[[sub("^p_", "q_panel_", pk[j])]] <<- signif(qa[, j], 3)
})
spec_sp <- register_analysis(
  analysis_id = "CAND_grade_spectrum", cohort = PRIMARY_COHORT,
  comparison = "ordered Gleason grade group (GG1-GG5)",
  group1_label = NA, group2_label = NA, n_group1 = NA, n_group2 = NA,
  cell_population = "bulk tumor tissue (external)",
  method = paste("Median per grade group, Wilcoxon between adjacent groups, and",
                 "Spearman against ordered grade. Four adjacent comparisons per",
                 "cohort, fixed by the ordering, not searched."),
  model = "none", inference = "inferential",
  notes = paste("Asks whether the 3+4 against 4+3 difference is a step at that",
                "boundary or part of a gradient across the grade scale."))
write_result_table(spectrum, "candidate_gene_grade_spectrum", spec_sp,
                   inputs = c(path_validation("tcga", "TCGA_PRAD_HiSeqV2.gz"), mat_file))

write_result_table(out, "candidate_gene_external_expression", spec,
                   inputs = c(path_tables("robust_differential_peaks.csv"), mat_file, long_file,
                              proj_path("metadata", "gpl5175_candidate_probes.csv")))

for (co in unique(out$external_cohort)) {
  message("\n", co)
  o <- out[out$external_cohort == co, ]
  for (j in seq_len(nrow(o)))
    message(sprintf("  %-22s %-22s n=%3d/%3d  diff %+7.3f  %-5s p1=%.4f fdr=%.3f",
                    o$stratum[j], o$gene[j], o$n_3plus4[j], o$n_4plus3[j],
                    o$difference_4plus3_minus_3plus4[j],
                    ifelse(o$same_direction_as_accessibility[j], "agree", "OPP"),
                    o$wilcoxon_p_prespecified_direction[j],
                    o$fdr_within_stratum[j]))
}
