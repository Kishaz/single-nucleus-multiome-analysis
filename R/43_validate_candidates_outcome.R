# =============================================================================
# 43_validate_candidates_outcome.R
#
# Purpose:          Ask whether the candidate regions' genes carry prognostic
#                   information in external cohorts: biochemical recurrence in
#                   Long 2014, and Decipher risk group in Rayford 2021. The
#                   direction each gene must move is fixed in advance by our own
#                   accessibility result, so nothing here is fitted to outcome.
# Inputs:           results/tables/robust_differential_peaks.csv            (R/23)
#                   data/validation/long2014_GSE54460/GSE54460_FPKM.txt.gz
#                   data/validation/rayford2021_GSE169038/GSE169038_series_matrix.txt.gz
#                   metadata/gpl5175_candidate_probes.csv
# Outputs:          results/tables/candidate_outcome_association.csv
#                   results/tables/outcome_survival_curves.csv
# Statistical unit: PATIENT
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-26
#
# WHY AN OUTCOME ARM AT ALL
#   The study's own contrast, 3+4 against 4+3, is a grading distinction whose
#   clinical weight is established elsewhere. Long 2014 (GSE54460) carries
#   biochemical recurrence for 106 men with primary and secondary Gleason
#   recorded separately, so the grade contrast we study can be shown to separate
#   outcome in an independent cohort, and the candidate genes can be asked
#   whether they move with outcome in the direction our chromatin result
#   predicts. Rayford 2021 (GSE169038) adds Decipher risk group in 902 men,
#   half of them African-American, which is the larger cohort but a risk
#   classifier rather than an observed event.
#
# WHAT THIS IS NOT
#   This is NOT a predictor and no signature is trained here. Six regions found
#   in ten men cannot yield a prognostic model, and any attempt to fit one on
#   these data would be overfitting wearing a survival curve. Every test below
#   is a single prespecified question: does this gene move with outcome in the
#   direction the accessibility result already predicted?
#
#   Direction is prespecified from logFC_full, exactly as in R/39. 4+3 is the
#   worse grade, so a region MORE accessible in 4+3 predicts HIGHER risk, and a
#   region less accessible in 4+3 predicts lower risk. The one-sided P is only
#   small when the external effect agrees; a disagreeing result returns a P
#   above 0.5 and can never be read as support.
#
#   The composite score is an unweighted mean of z-scores, oriented by the
#   prespecified directions. No coefficient is estimated from outcome, so it is
#   a summary of the prespecified hypothesis, not a fitted classifier.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

PRIMARY_COHORT <- settings$cohorts$primary
suppressPackageStartupMessages({ library(dplyr); library(survival) })

# ---- The gene list and its prespecified directions, as in R/39 ---------------
rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
targets_tbl <- bind_rows(lapply(seq_len(nrow(rob)), function(i) {
  g <- trimws(strsplit(rob$assigned_gene[i], ";")[[1]])
  g <- g[!grepl("^RP11-", g)]
  data.frame(gene = g, peak = rob$peak[i], cell_type = rob$cell_type[i],
             logFC_here = rob$logFC_full[i], stringsAsFactors = FALSE)
}))
targets_tbl$symbol_used <- ifelse(targets_tbl$gene == "ADIRF-AS1", "ADIRF", targets_tbl$gene)
targets_tbl$symbol_substituted <- targets_tbl$symbol_used != targets_tbl$gene
targets_tbl <- targets_tbl[!duplicated(targets_tbl$symbol_used), ]
# 4+3 is the worse grade: more accessible there predicts higher risk.
targets_tbl$predicts_higher_risk <- targets_tbl$logFC_here > 0
message(nrow(targets_tbl), " genes: ",
        paste(sprintf("%s(%s)", targets_tbl$symbol_used,
                      ifelse(targets_tbl$predicts_higher_risk, "risk+", "risk-")), collapse = ", "))

# One-sided P in the prespecified direction. Agreement makes it small;
# disagreement returns a P above 0.5, never support.
one_sided <- function(z, predicts_higher_risk) {
  if (is.na(z)) return(NA_real_)
  pnorm(z, lower.tail = !predicts_higher_risk)
}

res <- list()
add <- function(...) res[[length(res) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)

# A Cox fit for one term, with everything else in the formula treated as nuisance.
cox_term <- function(dat, term, predicts_higher_risk, covars = character()) {
  f <- stats::as.formula(paste("Surv(time, event) ~", paste(c(term, covars), collapse = " + ")))
  d <- dat[stats::complete.cases(dat[, c("time", "event", term, covars), drop = FALSE]), ]
  d <- d[d$time > 0, , drop = FALSE]
  if (nrow(d) < 10 || sum(d$event) < 5 || length(unique(d[[term]])) < 2)
    return(list(n = nrow(d), events = sum(d$event), hr = NA_real_, lo = NA_real_,
                hi = NA_real_, z = NA_real_, p_two = NA_real_, p_dir = NA_real_))
  fit <- survival::coxph(f, data = d)
  s <- summary(fit)$coefficients
  ci <- summary(fit)$conf.int
  # the term of interest is the first row; covariates follow
  z <- s[1, "z"]
  list(n = nrow(d), events = sum(d$event),
       hr = unname(ci[1, "exp(coef)"]), lo = unname(ci[1, "lower .95"]),
       hi = unname(ci[1, "upper .95"]), z = unname(z),
       p_two = unname(s[1, "Pr(>|z|)"]), p_dir = one_sided(z, predicts_higher_risk))
}

# Patient-level ADIRF held back for the threshold scan in section G. Collected
# as each cohort is fitted rather than rebuilt afterwards, so the scan sees
# exactly the rows the Cox model saw: same exclusions, same complete cases.
SCAN_GENE <- "ADIRF"
scan_dat <- list()
keep_for_scan <- function(cohort, stratum, sym, d) {
  if (!identical(sym, SCAN_GENE) || !identical(stratum, "Gleason 7")) return(invisible(NULL))
  k <- d[stats::complete.cases(d[, c("time", "event", "x")]) & d$time > 0,
         c("time", "event", "x"), drop = FALSE]
  scan_dat[[cohort]] <<- k
  invisible(NULL)
}

# =============================================================================
# A. Long 2014 (GSE54460) - biochemical recurrence
# =============================================================================
# The FPKM file carries the clinical rows above the gene rows, so outcome and
# expression come from one file and cannot be mismatched by a separate join.
long_file <- file.path(path_validation("long2014_GSE54460"), "GSE54460_FPKM.txt.gz")
raw <- readLines(gzfile(long_file))
label <- vapply(raw, function(l) strsplit(l, "\t")[[1]][1], character(1), USE.NAMES = FALSE)
split_row <- function(k) strsplit(raw[k], "\t")[[1]]
crow <- function(nm) {
  i <- which(label == nm)[1]; stopifnot(!is.na(i)); split_row(i)[-(1:2)]
}

gl  <- crow("Gleason Score")
bcr <- suppressWarnings(as.integer(crow("BCR")))
t2b <- suppressWarnings(as.numeric(crow("Months to BCR")))
fu  <- suppressWarnings(as.numeric(crow("Months total F/U")))

lng <- data.frame(
  # time to the event, or to the end of follow-up when censored
  time  = ifelse(!is.na(bcr) & bcr == 1L, t2b, fu),
  event = bcr,
  grade = ifelse(substr(gl, 1, 2) == "34", "3+4",
                 ifelse(substr(gl, 1, 2) == "43", "4+3", NA_character_)),
  age   = suppressWarnings(as.numeric(crow("age"))),
  pT3   = as.integer(grepl("^pT3", crow("pstage"))),
  psa   = suppressWarnings(as.numeric(crow("prepsa"))),
  race  = unname(c(B = "African American", W = "White")[crow("race")]),
  stringsAsFactors = FALSE)
lng$grade[!gl %in% c("347", "437")] <- NA
lng$log_psa <- log2(lng$psa + 1)
lng$is_4plus3 <- as.integer(lng$grade == "4+3")

message("GSE54460: ", nrow(lng), " men, ", sum(lng$event == 1, na.rm = TRUE), " BCR events; ",
        "Gleason 7: ", sum(lng$grade == "3+4", na.rm = TRUE), " 3+4 / ",
        sum(lng$grade == "4+3", na.rm = TRUE), " 4+3")

# Gene rows, with the 2014 nomenclature resolved exactly as in R/39.
first_gene <- max(which(is.na(suppressWarnings(as.numeric(label))))) + 1L
gene_sym <- vapply(raw[first_gene:length(raw)], function(l) strsplit(l, "\t")[[1]][2],
                   character(1), USE.NAMES = FALSE)
source(file.path(.r, "R", "tools", "gene_aliases.R"))
name_tbl <- hgnc_name_table(load_hgnc())
long_map <- resolve_symbols(targets_tbl$symbol_used, gene_sym, name_tbl)

long_expr <- list()
for (i in seq_len(nrow(targets_tbl))) {
  sym <- targets_tbl$symbol_used[i]
  mrow <- long_map[long_map$gene == sym, ]
  if (!nrow(mrow) || is.na(mrow$matched_name[1])) next
  k <- which(gene_sym == mrow$matched_name[1])
  if (!length(k)) next
  long_expr[[sym]] <- log2(as.numeric(split_row(first_gene + k[1] - 1L)[-(1:2)]) + 1)
}
message("GSE54460 genes resolved: ", paste(names(long_expr), collapse = ", "))

# Gleason 7 is the primary stratum because it is the contrast this study makes.
STRATA <- list(
  list(tag = "Gleason 7", keep = function(d) !is.na(d$grade)),
  list(tag = "all men",   keep = function(d) rep(TRUE, nrow(d))))

for (st in STRATA) {
  idx <- st$keep(lng)
  d0 <- lng[idx, , drop = FALSE]

  # ---- the anchor: does the grade contrast itself separate outcome? ----------
  # Prespecified: 4+3 is the worse grade, so higher risk.
  if (st$tag == "Gleason 7") {
    r <- cox_term(d0, "is_4plus3", TRUE)
    add(external_cohort = "Long 2014 (GSE54460)", endpoint = "biochemical recurrence",
        stratum = st$tag, term = "Gleason 4+3 vs 3+4", term_kind = "grade anchor",
        adjustment = "none", predicts_higher_risk = TRUE,
        n = r$n, n_events = r$events, effect = round(r$hr, 3),
        ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
        effect_measure = "hazard ratio",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
    r <- cox_term(d0, "is_4plus3", TRUE, c("age", "pT3", "log_psa"))
    add(external_cohort = "Long 2014 (GSE54460)", endpoint = "biochemical recurrence",
        stratum = st$tag, term = "Gleason 4+3 vs 3+4", term_kind = "grade anchor",
        adjustment = "age + pT3 + log2 prePSA", predicts_higher_risk = TRUE,
        n = r$n, n_events = r$events, effect = round(r$hr, 3),
        ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
        effect_measure = "hazard ratio",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
  }

  # ---- each candidate gene, in its prespecified direction -------------------
  for (sym in names(long_expr)) {
    tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
    d <- d0; d$x <- long_expr[[sym]][idx]
    keep_for_scan("Long 2014 (GSE54460)", st$tag, sym, d)
    for (adj in list(list(lab = "none", cv = character()),
                     list(lab = "age + pT3 + log2 prePSA", cv = c("age", "pT3", "log_psa")))) {
      r <- cox_term(d, "x", tt$predicts_higher_risk, adj$cv)
      add(external_cohort = "Long 2014 (GSE54460)", endpoint = "biochemical recurrence",
          stratum = st$tag, term = sym, term_kind = "candidate gene",
          adjustment = adj$lab, predicts_higher_risk = tt$predicts_higher_risk,
          n = r$n, n_events = r$events, effect = round(r$hr, 3),
          ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
          effect_measure = "hazard ratio per log2 FPKM",
          p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
    }
  }

  # ---- the prespecified composite -------------------------------------------
  # Each gene is z-scored and flipped so that HIGH always means the direction
  # our chromatin result predicts is worse. Nothing is weighted by outcome.
  z <- vapply(names(long_expr), function(sym) {
    tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
    v <- long_expr[[sym]][idx]
    v <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
    if (tt$predicts_higher_risk) v else -v
  }, numeric(sum(idx)))
  d <- d0; d$x <- rowMeans(z, na.rm = TRUE)
  for (adj in list(list(lab = "none", cv = character()),
                   list(lab = "age + pT3 + log2 prePSA", cv = c("age", "pT3", "log_psa")))) {
    r <- cox_term(d, "x", TRUE, adj$cv)
    add(external_cohort = "Long 2014 (GSE54460)", endpoint = "biochemical recurrence",
        stratum = st$tag, term = paste0("composite of ", ncol(z), " genes"),
        term_kind = "prespecified composite", adjustment = adj$lab,
        predicts_higher_risk = TRUE,
        n = r$n, n_events = r$events, effect = round(r$hr, 3),
        ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
        effect_measure = "hazard ratio per SD",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
  }
  if (st$tag == "Gleason 7") lng_g7 <- d   # kept for the curves below
}

# ---- Race strata, descriptive only ------------------------------------------
# Eighteen African-American men with Gleason 7 cannot support a subgroup claim;
# these rows exist so the reader can see the numbers rather than infer them.
for (rc in c("African American", "White")) {
  d <- lng_g7[!is.na(lng_g7$race) & lng_g7$race == rc, , drop = FALSE]
  r <- cox_term(d, "x", TRUE)
  add(external_cohort = "Long 2014 (GSE54460)", endpoint = "biochemical recurrence",
      stratum = paste0("Gleason 7, ", rc), term = "composite", term_kind = "descriptive subgroup",
      adjustment = "none", predicts_higher_risk = TRUE,
      n = r$n, n_events = r$events, effect = round(r$hr, 3),
      ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
      effect_measure = "hazard ratio per SD",
      p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
}

# =============================================================================
# B. Rayford 2021 (GSE169038) - Decipher risk group
# =============================================================================
# 902 men, about half African-American, primary and secondary Gleason recorded
# separately. Decipher risk is an ordered classifier, not an observed event, so
# the test is a rank correlation with the ordered group, one-sided in the
# prespecified direction.
ray_dir  <- path_validation("rayford2021_GSE169038")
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
                       race = field("race"), decipher = field("decipher risk group"),
                       stringsAsFactors = FALSE)
ray_meta$gleason <- paste0(ray_meta$primary, "+", ray_meta$secondary)
ray_meta$grp <- ifelse(ray_meta$gleason %in% c("3+4", "4+3"), ray_meta$gleason, NA_character_)
ray_meta$risk <- match(ray_meta$decipher, c("Lower", "Average", "Higher"))
message("GSE169038 Decipher: ", paste(names(table(ray_meta$decipher)),
                                      table(ray_meta$decipher), collapse = ", "))

probes <- read.csv(proj_path("metadata", "gpl5175_candidate_probes.csv"), stringsAsFactors = FALSE)
expr <- read.delim(mat_file, comment.char = "!", row.names = 1, check.names = FALSE)
expr <- expr[rownames(expr) %in% as.character(probes$probeset_id), , drop = FALSE]
stopifnot(ncol(expr) == nrow(ray_meta))

# A rank correlation, one-sided in the prespecified direction, converted through
# its own z so the same convention applies as for the Cox fits.
rank_term <- function(x, risk, predicts_higher_risk) {
  ok <- !is.na(x) & !is.na(risk)
  if (sum(ok) < 20) return(list(n = sum(ok), rho = NA_real_, p_two = NA_real_, p_dir = NA_real_))
  ct <- suppressWarnings(stats::cor.test(x[ok], risk[ok], method = "spearman"))
  n <- sum(ok); rho <- unname(ct$estimate)
  z <- rho * sqrt(n - 1)
  list(n = n, rho = rho, p_two = ct$p.value, p_dir = one_sided(z, predicts_higher_risk))
}

ray_strata <- list(
  list(tag = "Gleason 7", keep = !is.na(ray_meta$grp)),
  list(tag = "all men",   keep = rep(TRUE, nrow(ray_meta))),
  list(tag = "Gleason 7, African American",
       keep = !is.na(ray_meta$grp) & ray_meta$race == "African American"),
  list(tag = "Gleason 7, White (Non-Hispanic)",
       keep = !is.na(ray_meta$grp) & ray_meta$race == "White (Non-Hispanic)"))

ray_z <- list()
for (i in seq_len(nrow(targets_tbl))) {
  sym <- targets_tbl$symbol_used[i]
  pid <- as.character(probes$probeset_id[probes$gene == sym])
  pid <- pid[pid %in% rownames(expr)]
  if (!length(pid)) next
  v <- colMeans(expr[pid, , drop = FALSE])   # transcript clusters averaged first
  ray_z[[sym]] <- v
  for (st in ray_strata) {
    r <- rank_term(v[st$keep], ray_meta$risk[st$keep], targets_tbl$predicts_higher_risk[i])
    add(external_cohort = "Rayford 2021 (GSE169038)", endpoint = "Decipher risk group",
        stratum = st$tag, term = sym, term_kind = "candidate gene", adjustment = "none",
        predicts_higher_risk = targets_tbl$predicts_higher_risk[i],
        n = r$n, n_events = NA_integer_, effect = round(r$rho, 3),
        ci_low = NA_real_, ci_high = NA_real_,
        effect_measure = "Spearman rho with ordered risk",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
  }
}

# the same unweighted composite, oriented the same way
if (length(ray_z)) {
  zm <- vapply(names(ray_z), function(sym) {
    tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
    v <- ray_z[[sym]]
    v <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
    if (tt$predicts_higher_risk) v else -v
  }, numeric(nrow(ray_meta)))
  comp <- rowMeans(zm, na.rm = TRUE)
  for (st in ray_strata) {
    r <- rank_term(comp[st$keep], ray_meta$risk[st$keep], TRUE)
    add(external_cohort = "Rayford 2021 (GSE169038)", endpoint = "Decipher risk group",
        stratum = st$tag, term = paste0("composite of ", ncol(zm), " genes"),
        term_kind = "prespecified composite", adjustment = "none", predicts_higher_risk = TRUE,
        n = r$n, n_events = NA_integer_, effect = round(r$rho, 3),
        ci_low = NA_real_, ci_high = NA_real_,
        effect_measure = "Spearman rho with ordered risk",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
  }
}

# =============================================================================
# C. TCGA-PRAD - biochemical recurrence
# =============================================================================
# The third cohort carrying an observed event rather than a risk classifier.
# It is the largest of the three, and the weakest coded: the curated
# biochemical_recurrence flag and days_to_first_biochemical_recurrence
# disagree for 47 men, 42 of them flagged NO while carrying a recurrence date.
# Which rule is used changes the number of events by most of a half, so both
# are run and both are reported. A conclusion that depends on the coding rule
# is not a conclusion.
#
#   curated flag  event = flag YES with a date; everyone else censored at last
#                 follow-up. Conservative, and treats a recurrence date under a
#                 NO flag as a data-entry artefact.
#   any date      event = any man with a recurrence date, whatever the flag.
#                 Treats the date as the record of fact.
#
# Direction, strata, covariates, the one-sided test and the family the FDR is
# taken over are all exactly as in Long above: nothing about this cohort is
# fitted, and no cut-point is searched. A dichotomised "high against low" split
# at a cut-point chosen to maximise separation is how the same question is
# usually asked online, and it is not asked that way here.
tcga_dir <- path_validation("tcga")
tc_meta <- read.delim(file.path(tcga_dir, "TCGA_PRAD_metadata.tsv"), stringsAsFactors = FALSE)
tc_clin <- read.delim(file.path(tcga_dir, "TCGA_PRAD_clinical.tsv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
tc_mat  <- read.delim(gzfile(file.path(tcga_dir, "TCGA_PRAD_HiSeqV2.gz")),
                      row.names = 1, check.names = FALSE)

# Primary tumors only, one sample per man, matched to expression.
tc_meta <- tc_meta[substr(tc_meta$sample_id, 14, 15) == "01" &
                     tc_meta$sample_id %in% colnames(tc_mat), ]
tc_meta <- tc_meta[!duplicated(tc_meta$patient_id), ]
tc_clin$patient_id <- tc_clin$bcr_patient_barcode

.num <- function(x) suppressWarnings(as.numeric(x))
# Grade is taken from the patterns BEFORE the join. Both files carry
# primary_pattern and secondary_pattern, so merge() renames them and a column
# read afterwards is silently the wrong one, or missing. It is also taken from
# the patterns rather than the metadata's own grouping label, which reads
# Favorable / Aggressive and would call a 3+4 tumor favorable by a convention
# this analysis does not need to inherit.
local({
  pp <- .num(tc_meta$primary_pattern); ss <- .num(tc_meta$secondary_pattern)
  tc_meta$is_4plus3 <<- pp == 4 & ss == 3
  tc_meta$grade     <<- ifelse((pp == 3 & ss == 4) | (pp == 4 & ss == 3),
                               "Gleason 7", NA_character_)
})
stopifnot(sum(!is.na(tc_meta$grade)) > 100)
tcg <- merge(tc_meta, tc_clin, by = "patient_id", all.x = TRUE)
tcg$bcr_days  <- .num(tcg$days_to_first_biochemical_recurrence)
tcg$fu_days   <- .num(tcg$days_to_last_followup)
tcg$age       <- .num(tcg$age_at_initial_pathologic_diagnosis)
tcg$pT3       <- grepl("^T[34]", tcg$pathologic_T)
tcg$log_psa   <- log2(.num(tcg$psa_value) + 0.1)


EVENT_RULES <- list(
  list(tag = "curated flag", is_event = function(d) !is.na(d$bcr_days) & d$biochemical_recurrence == "YES"),
  list(tag = "any recurrence date", is_event = function(d) !is.na(d$bcr_days)))

tc_sym <- resolve_symbols(targets_tbl$symbol_used, rownames(tc_mat), name_tbl)
tc_expr <- list()
for (sym in targets_tbl$symbol_used) {
  r <- tc_sym$matched_name[match(sym, tc_sym$gene)]
  if (length(r) == 1L && !is.na(r)) tc_expr[[sym]] <- as.numeric(tc_mat[r, tcg$sample_id])
}
message("TCGA-PRAD genes resolved: ", paste(names(tc_expr), collapse = ", "))

for (rule in EVENT_RULES) {
  ev <- rule$is_event(tcg)
  tcb <- tcg
  tcb$event <- as.integer(ev)
  tcb$time  <- ifelse(ev, tcb$bcr_days, tcb$fu_days)
  ok <- !is.na(tcb$time) & tcb$time > 0
  endpoint_lab <- paste0("biochemical recurrence (", rule$tag, ")")

  for (st in STRATA) {
    idx <- ok & st$keep(tcb)
    d0 <- tcb[idx, , drop = FALSE]

    if (st$tag == "Gleason 7") {
      for (adj in list(list(lab = "none", cv = character()),
                       list(lab = "age + pT3 + log2 prePSA", cv = c("age", "pT3", "log_psa")))) {
        r <- cox_term(d0, "is_4plus3", TRUE, adj$cv)
        add(external_cohort = "TCGA-PRAD", endpoint = endpoint_lab, stratum = st$tag,
            term = "Gleason 4+3 vs 3+4", term_kind = "grade anchor", adjustment = adj$lab,
            predicts_higher_risk = TRUE, n = r$n, n_events = r$events,
            effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
            effect_measure = "hazard ratio",
            p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
      }
    }

    for (sym in names(tc_expr)) {
      tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
      d <- d0; d$x <- tc_expr[[sym]][idx]
      # the curated-flag rule only, which is the one the pooling uses
      if (identical(rule$tag, "curated flag")) keep_for_scan("TCGA-PRAD", st$tag, sym, d)
      for (adj in list(list(lab = "none", cv = character()),
                       list(lab = "age + pT3 + log2 prePSA", cv = c("age", "pT3", "log_psa")))) {
        r <- cox_term(d, "x", tt$predicts_higher_risk, adj$cv)
        add(external_cohort = "TCGA-PRAD", endpoint = endpoint_lab, stratum = st$tag,
            term = sym, term_kind = "candidate gene", adjustment = adj$lab,
            predicts_higher_risk = tt$predicts_higher_risk, n = r$n, n_events = r$events,
            effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
            effect_measure = "hazard ratio per log2 expression unit",
            p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
      }
    }

    z <- vapply(names(tc_expr), function(sym) {
      tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
      v <- tc_expr[[sym]][idx]
      v <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
      if (tt$predicts_higher_risk) v else -v
    }, numeric(sum(idx)))
    d <- d0; d$x <- rowMeans(z, na.rm = TRUE)
    for (adj in list(list(lab = "none", cv = character()),
                     list(lab = "age + pT3 + log2 prePSA", cv = c("age", "pT3", "log_psa")))) {
      r <- cox_term(d, "x", TRUE, adj$cv)
      add(external_cohort = "TCGA-PRAD", endpoint = endpoint_lab, stratum = st$tag,
          term = paste0("composite of ", ncol(z), " genes"),
          term_kind = "prespecified composite", adjustment = adj$lab,
          predicts_higher_risk = TRUE, n = r$n, n_events = r$events,
          effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
          effect_measure = "hazard ratio per SD",
          p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
    }
  }
}
# =============================================================================
# D. CamCap - biochemical recurrence, Cambridge and Stockholm
# =============================================================================
# The only public cohorts found that record the two Gleason patterns separately
# AND a time to recurrence, which is what this study's contrast needs. Ross-Adams
# 2015 reports them as a discovery and a validation series on one platform; they
# are kept apart here for the same reason, so each is an independent test rather
# than one pooled result with a batch effect inside it.
#
# Cambridge carries benign samples and castration-resistant tumors alongside the
# prostatectomy series; only primary tumors enter. Stockholm records no age, so
# the adjusted model is stage and PSA in both, which keeps the two comparable.
cam_dir <- path_validation("camcap_GSE70768_GSE70769")
cam_annot <- read.delim(gzfile(file.path(cam_dir, "GPL10558.annot.gz")),
                        skip = which(readLines(gzfile(file.path(cam_dir, "GPL10558.annot.gz")), 40) ==
                                       "!platform_table_begin"),
                        stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
cam_probe <- function(sym) cam_annot$ID[cam_annot[["Gene symbol"]] %in% sym]

read_camcap <- function(acc) {
  f <- file.path(cam_dir, paste0(acc, "_series_matrix.txt.gz"))
  con <- gzfile(f, "r"); hdr <- list()
  repeat {
    l <- readLines(con, 1)
    if (!length(l) || grepl("^!series_matrix_table_begin", l)) break
    hdr[[length(hdr) + 1L]] <- l
  }
  # The characteristic rows are NOT aligned across samples in these series: one
  # row carries "tumor gleason" for 125 of them and "tumor %" for the other 74.
  # Reading a field by its row position therefore mixes two fields together
  # without any error, so each sample is read as its own set of key-value pairs.
  chars <- hdr[vapply(hdr, function(l) grepl("^!Sample_characteristics", l), logical(1))]
  cells <- lapply(chars, function(l) gsub('"', "", strsplit(l, "\t")[[1]][-1]))
  nsamp <- max(vapply(cells, length, integer(1)))
  pick <- function(key) {
    vapply(seq_len(nsamp), function(j) {
      v <- vapply(cells, function(r) if (j <= length(r)) r[j] else NA_character_, character(1))
      hit <- grep(paste0("^\\s*", key), v, ignore.case = TRUE)
      if (!length(hit)) NA_character_ else trimws(sub("^[^:]*:\\s*", "", v[hit[1]]))
    }, character(1))
  }
  ttl <- gsub('"', "", strsplit(hdr[[grep("^!Sample_title", hdr)[1]]], "\t")[[1]][-1])
  x <- read.delim(con, row.names = 1, check.names = FALSE); close(con)
  x <- as.matrix(x[, !is.na(colnames(x)), drop = FALSE])
  # BRITISH SPELLING ON PURPOSE. These two strings are matched against the GEO
  # series matrix, where the submitters wrote "tumour gleason" and "sample
  # type: Tumour" - 125 samples each in GSE70768. They are their field names,
  # not our prose, and Americanising them matches nothing: the cohort parses to
  # zero rows and the step dies in $<-.data.frame. It did, on 2026-10-20.
  gl  <- pick("tumour gleason")
  bcr <- toupper(substr(pick("biochemical relapse"), 1, 1))
  t2b <- suppressWarnings(as.numeric(pick("time to bcr")))
  fu  <- suppressWarnings(as.numeric(pick("total follow up")))
  psa <- suppressWarnings(as.numeric(pick("psa at diag")))
  pst <- pick("pathology stage")
  typ <- pick("sample type")
  d <- data.frame(
    title = ttl,
    # Stockholm records no sample type because every sample is a tumor; the
    # field comes back all-NA there rather than absent, so test the contents.
    is_tumor = if (any(!is.na(typ))) grepl("tumour", typ, ignore.case = TRUE) else TRUE,
    is_crpc = grepl("CRPC|castrate", ttl, ignore.case = TRUE),
    grade = ifelse(grepl("^7=3\\+4", gl), "3+4", ifelse(grepl("^7=4\\+3", gl), "4+3", NA_character_)),
    event = ifelse(bcr %in% c("Y", "N"), as.integer(bcr == "Y"), NA_integer_),
    t2b = t2b, fu = fu,
    pT3 = as.integer(grepl("T[34]", pst)),
    log_psa = log2(psa + 1), stringsAsFactors = FALSE)
  d$time <- ifelse(!is.na(d$event) & d$event == 1L, d$t2b, d$fu)
  d$is_4plus3 <- as.integer(d$grade == "4+3")
  keep <- d$is_tumor & !d$is_crpc & !is.na(d$time) & d$time > 0 & !is.na(d$event)
  list(d = d[keep, , drop = FALSE], mat = x[, keep, drop = FALSE])
}

for (acc in c("GSE70768", "GSE70769")) {
  cc <- read_camcap(acc)
  lab <- paste0("CamCap ", ifelse(acc == "GSE70768", "Cambridge", "Stockholm"), " (", acc, ")")
  message(lab, ": ", nrow(cc$d), " men, ", sum(cc$d$event), " BCR events; Gleason 7: ",
          sum(cc$d$grade == "3+4", na.rm = TRUE), " 3+4 / ",
          sum(cc$d$grade == "4+3", na.rm = TRUE), " 4+3")

  cam_expr <- list()
  for (sym in targets_tbl$symbol_used) {
    pr <- intersect(cam_probe(sym), rownames(cc$mat))
    if (length(pr)) cam_expr[[sym]] <- colMeans(cc$mat[pr, , drop = FALSE], na.rm = TRUE)
  }

  for (st in STRATA) {
    idx <- st$keep(cc$d)
    d0 <- cc$d[idx, , drop = FALSE]
    ADJ <- list(list(lab = "none", cv = character()),
                list(lab = "pT3 + log2 prePSA", cv = c("pT3", "log_psa")))

    if (st$tag == "Gleason 7") {
      for (adj in ADJ) {
        r <- cox_term(d0, "is_4plus3", TRUE, adj$cv)
        add(external_cohort = lab, endpoint = "biochemical recurrence", stratum = st$tag,
            term = "Gleason 4+3 vs 3+4", term_kind = "grade anchor", adjustment = adj$lab,
            predicts_higher_risk = TRUE, n = r$n, n_events = r$events,
            effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
            effect_measure = "hazard ratio",
            p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
      }
    }

    for (sym in names(cam_expr)) {
      tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
      d <- d0; d$x <- cam_expr[[sym]][idx]
      keep_for_scan(lab, st$tag, sym, d)
      for (adj in ADJ) {
        r <- cox_term(d, "x", tt$predicts_higher_risk, adj$cv)
        add(external_cohort = lab, endpoint = "biochemical recurrence", stratum = st$tag,
            term = sym, term_kind = "candidate gene", adjustment = adj$lab,
            predicts_higher_risk = tt$predicts_higher_risk, n = r$n, n_events = r$events,
            effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
            effect_measure = "hazard ratio per log2 array unit",
            p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
      }
    }

    z <- vapply(names(cam_expr), function(sym) {
      tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
      v <- cam_expr[[sym]][idx]
      v <- (v - mean(v, na.rm = TRUE)) / stats::sd(v, na.rm = TRUE)
      if (tt$predicts_higher_risk) v else -v
    }, numeric(sum(idx)))
    d <- d0; d$x <- rowMeans(z, na.rm = TRUE)
    for (adj in ADJ) {
      r <- cox_term(d, "x", TRUE, adj$cv)
      add(external_cohort = lab, endpoint = "biochemical recurrence", stratum = st$tag,
          term = paste0("composite of ", ncol(z), " genes"),
          term_kind = "prespecified composite", adjustment = adj$lab,
          predicts_higher_risk = TRUE, n = r$n, n_events = r$events,
          effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
          effect_measure = "hazard ratio per SD",
          p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
    }
  }
}
# =============================================================================
# E. TCGA-PRAD - progression-free survival
# =============================================================================
# A different endpoint from the recurrence arm above, and a better-curated one.
# TCGA's own biochemical-recurrence fields disagree with each other for 47 men
# (section C); progression-free survival comes from the Pan-Cancer Clinical
# Data Resource, which curates it centrally and is the endpoint that resource
# recommends for prostate. 96 events with complete follow-up, against 15 within
# Gleason 7 for recurrence.
#
# ADIRF is modelled CONTINUOUSLY here. A high-against-low split needs a
# threshold, and scanning thresholds on these data makes 26 of 81 of them
# "significant"; the median split, which is the one a reader would choose in
# advance, returns P = 0.39. The continuous model asks the question without a
# threshold to choose, and the curves drawn from it are predictions of that
# model at three expression levels, not observed curves of three groups.
#
# Both the unadjusted and the Gleason-adjusted model are reported, because the
# difference between them is the finding: the association is grade's.
cdr_f <- file.path(path_validation("tcga"), "TCGA_CDR_survival.tsv")
cdr <- read.delim(cdr_f, stringsAsFactors = FALSE, check.names = FALSE)
cdr <- cdr[cdr[["cancer type abbreviation"]] == "PRAD", ]
cdr$patient_id <- substr(cdr$sample, 1, 12)

pf <- merge(tc_meta[, c("patient_id", "sample_id", "is_4plus3", "grade")],
            cdr[, c("patient_id", "PFI", "PFI.time")], by = "patient_id")
pf$event <- suppressWarnings(as.numeric(pf$PFI))
pf$time  <- suppressWarnings(as.numeric(pf$PFI.time)) / 30.44
.cl <- tc_clin[match(pf$patient_id, tc_clin$patient_id), ]
pf$gleason_score <- .num(.cl$gleason_score)
pf$age     <- .num(.cl$age_at_initial_pathologic_diagnosis)
pf$pT3     <- grepl("^T[34]", .cl$pathologic_T)
pf$log_psa <- log2(.num(.cl$psa_value) + 0.1)
pf <- pf[!is.na(pf$time) & pf$time > 0 & !is.na(pf$event), ]
message("TCGA-PRAD progression-free survival: ", nrow(pf), " men, ", sum(pf$event), " events")

PF_ADJ <- list(list(lab = "none", cv = character()),
               list(lab = "Gleason score", cv = "gleason_score"),
               list(lab = "Gleason score + pT3 + age + log2 prePSA",
                    cv = c("gleason_score", "pT3", "age", "log_psa")))
for (st in STRATA) {
  idx <- st$keep(pf)
  d0 <- pf[idx, , drop = FALSE]
  if (st$tag == "Gleason 7") {
    r <- cox_term(d0, "is_4plus3", TRUE)
    add(external_cohort = "TCGA-PRAD", endpoint = "progression-free survival",
        stratum = st$tag, term = "Gleason 4+3 vs 3+4", term_kind = "grade anchor",
        adjustment = "none", predicts_higher_risk = TRUE, n = r$n, n_events = r$events,
        effect = round(r$hr, 3), ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
        effect_measure = "hazard ratio",
        p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
  }
  for (sym in names(tc_expr)) {
    tt <- targets_tbl[targets_tbl$symbol_used == sym, ]
    d <- d0; d$x <- tc_expr[[sym]][match(d0$sample_id, tcg$sample_id)]
    for (adj in PF_ADJ) {
      r <- cox_term(d, "x", tt$predicts_higher_risk, adj$cv)
      add(external_cohort = "TCGA-PRAD", endpoint = "progression-free survival",
          stratum = st$tag, term = sym, term_kind = "candidate gene",
          adjustment = adj$lab, predicts_higher_risk = tt$predicts_higher_risk,
          n = r$n, n_events = r$events, effect = round(r$hr, 3),
          ci_low = round(r$lo, 3), ci_high = round(r$hi, 3),
          effect_measure = "hazard ratio per log2 expression unit",
          p_two_sided = signif(r$p_two, 3), p_prespecified_direction = signif(r$p_dir, 3))
    }
  }
}

# ---- curves for the figure: predictions of the continuous model --------------
# survfit() on a fitted Cox model at three expression levels. These are the
# model's predictions, not Kaplan-Meier estimates of three observed groups, and
# the legend says so. The three percentiles choose where to draw, not what to test.
pf_fig <- pf[!is.na(pf$gleason_score), ]
pf_fig$adirf <- tc_expr[["ADIRF"]][match(pf_fig$sample_id, tcg$sample_id)]
pf_fig <- pf_fig[!is.na(pf_fig$adirf), ]
PF_Q <- stats::quantile(pf_fig$adirf, c(0.10, 0.50, 0.90))
PF_LAB <- c("10th percentile", "median", "90th percentile")
pf_curve <- function(fit, nd, model_lab) {
  s <- survival::survfit(fit, newdata = nd)
  do.call(rbind, lapply(seq_len(nrow(nd)), function(i) data.frame(
    curve = paste0("ADIRF and progression, ", model_lab), group = PF_LAB[i],
    time_months = s$time, survival = round(s$surv[, i], 4),
    n_risk = NA_integer_, n_event = NA_integer_,
    ci_low = NA_real_, ci_high = NA_real_, stringsAsFactors = FALSE)))
}
pf_f1 <- survival::coxph(Surv(time, event) ~ adirf, data = pf_fig)
pf_f2 <- survival::coxph(Surv(time, event) ~ adirf + gleason_score, data = pf_fig)
# ---- what a threshold-based analysis would have produced ---------------------
# Every threshold between the 10th and 90th percentile, so the paper can say how
# many of them separate the groups rather than assert that searching inflates
# significance. This is the analysis the online tools run by default.
pf_scan <- do.call(rbind, lapply(seq(0.10, 0.90, by = 0.01), function(q) {
  cut <- stats::quantile(pf_fig$adirf, q)
  g <- pf_fig$adirf > cut
  if (min(sum(g), sum(!g)) < 20) return(NULL)
  s <- summary(survival::coxph(Surv(time, event) ~ g, data = cbind(pf_fig, g = g)))
  # The interval travels with the estimate. Figure 6d annotates the hazard
  # ratio with it, because the house style keeps bare P values off the plot
  # and every other annotated effect in the paper is written HR (low-high).
  data.frame(percentile = q, cutpoint = round(unname(cut), 4),
             n_high = sum(g), n_low = sum(!g),
             hazard_ratio = round(unname(s$conf.int[1, "exp(coef)"]), 3),
             ci_low  = round(unname(s$conf.int[1, "lower .95"]), 3),
             ci_high = round(unname(s$conf.int[1, "upper .95"]), 3),
             p_two_sided = signif(unname(s$coefficients[1, "Pr(>|z|)"]), 3),
             stringsAsFactors = FALSE)
}))
message("  thresholds scanned: ", nrow(pf_scan), "; significant at P<0.05: ",
        sum(pf_scan$p_two_sided < 0.05))
spec_scan <- register_analysis(
  analysis_id = "OUTCOME_cutpoint_sensitivity", cohort = PRIMARY_COHORT,
  comparison = "ADIRF high vs low against progression, at every threshold",
  group1_label = NA, group2_label = NA, n_group1 = NA, n_group2 = NA,
  cell_population = "bulk tumor tissue (external)",
  method = paste("Cox model of a high-against-low split at each percentile from",
                 "the 10th to the 90th, requiring at least 20 men on each side.",
                 "Reported so the dependence on the threshold can be read off",
                 "rather than asserted; the paper's own test is continuous."),
  model = "Surv(time, event) ~ high", inference = "descriptive",
  notes = "Not a result. The count of thresholds reaching P < 0.05 is the point.")
write_result_table(pf_scan, "adirf_cutpoint_sensitivity", spec_scan, inputs = cdr_f)

# Held here and appended where the curve list is built, further down.
pf_curves <- list(
  pf_curve(pf_f1, data.frame(adirf = PF_Q), "unadjusted"),
  pf_curve(pf_f2, data.frame(adirf = PF_Q,
                             gleason_score = stats::median(pf_fig$gleason_score)),
           "adjusted for Gleason score"))
# =============================================================================
# Correction, and the curves the figure needs
# =============================================================================
out <- bind_rows(res)
# The candidate genes are the family. The grade anchor is not one of them, the
# composite is a summary of them, and the descriptive subgroups make no claim,
# so none of those enter the correction.
out <- out |> group_by(external_cohort, endpoint, stratum, adjustment) |>
  # p.adjust() counts NAs in n, so the gene rows are corrected among themselves
  # rather than handed a vector padded with the rows that make no claim.
  mutate(fdr_across_genes = {
    v <- rep(NA_real_, dplyr::n())
    k <- term_kind == "candidate gene" & !is.na(p_prespecified_direction)
    if (any(k)) v[k] <- signif(p.adjust(p_prespecified_direction[k], "BH"), 3)
    v
  }) |>
  ungroup() |>
  arrange(external_cohort, endpoint, stratum, adjustment, term_kind, term)

spec <- register_analysis(
  analysis_id     = "OUTCOME_candidate_validation",
  cohort          = PRIMARY_COHORT,
  comparison      = "candidate genes against outcome in external cohorts",
  group1_label    = "gleason_3plus4", group2_label = "gleason_4plus3",
  cell_population = "bulk tumor tissue (external)",
  method = paste("Cox proportional hazards for biochemical recurrence (Long 2014)",
                 "and Spearman rank correlation with ordered Decipher risk group",
                 "(Rayford 2021); direction prespecified from logFC_full as in R/39;",
                 "BH across the candidate genes within cohort, endpoint, stratum and",
                 "adjustment. The composite is an unweighted mean of direction-oriented",
                 "z-scores and is not fitted to outcome."),
  model = paste("Surv(time, event) ~ term (+ age + pT3 + log2 prePSA);",
                "self-reported race handled by stratification, not adjustment"),
  covariates = "none, and age + pT3 + log2 prePSA as a sensitivity",
  inference = "inferential",
  notes = paste("NOT a prognostic model. Six regions from ten men cannot train one.",
                "Each row is one prespecified directional question. Decipher risk is a",
                "classifier, not an observed event. Subgroup rows by race are",
                "descriptive: 18 African-American men with Gleason 7 carry no power."))

write_result_table(out, "candidate_outcome_association", spec,
                   inputs = c(path_tables("robust_differential_peaks.csv"), long_file, mat_file,
                              proj_path("metadata", "gpl5175_candidate_probes.csv")))

# =============================================================================
# F. Pooling the recurrence cohorts
# =============================================================================
# Four independent cohorts now carry biochemical recurrence: Long, TCGA and the
# two CamCap series. None is large. A gene with a real but modest effect would
# be non-significant in each and consistent across all of them, which is exactly
# what a fixed-effect pool is for.
#
# WHAT IS PRESPECIFIED AND WHAT IS NOT. The direction of every gene comes from
# our own accessibility result, as everywhere else, and the correction is across
# the seven genes. The decision to pool, however, was taken after seeing that no
# single cohort reached significance, and the write-up says so. I-squared is
# reported so a reader can see whether the cohorts actually agree rather than
# taking the pooled estimate on trust.
#
# TCGA contributes its curated-flag recurrence rows, not the inclusive ones, so
# each cohort enters once; the inclusive rule is a sensitivity analysis and both
# give the same ordering.
meta_rows <- local({
  src <- out[out$term_kind == "candidate gene" & out$adjustment == "none" &
             out$endpoint %in% c("biochemical recurrence",
                                 "biochemical recurrence (curated flag)") &
             !is.na(out$effect) & out$ci_low > 0 & is.finite(out$ci_high), ]
  do.call(rbind, lapply(c("Gleason 7", "all men"), function(st) {
    s <- src[src$stratum == st, ]
    r <- do.call(rbind, lapply(sort(unique(s$term)), function(g) {
      q <- s[s$term == g, ]
      b <- log(q$effect); se <- (log(q$ci_high) - log(q$ci_low)) / (2 * stats::qnorm(0.975))
      ok <- is.finite(b) & is.finite(se) & se > 0 & se < 3
      if (sum(ok) < 2) return(NULL)
      b <- b[ok]; se <- se[ok]; w <- 1 / se^2
      bm <- sum(w * b) / sum(w); sem <- sqrt(1 / sum(w))
      Q  <- sum(w * (b - bm)^2)
      data.frame(stratum = st, term = g, n_cohorts = sum(ok),
                 n_total = sum(q$n[ok]), n_events_total = sum(q$n_events[ok]),
                 predicts_higher_risk = q$predicts_higher_risk[1],
                 hazard_ratio = round(exp(bm), 3),
                 ci_low = round(exp(bm - stats::qnorm(0.975) * sem), 3),
                 ci_high = round(exp(bm + stats::qnorm(0.975) * sem), 3),
                 i_squared = round(max(0, 100 * (Q - (sum(ok) - 1)) / Q)),
                 p_prespecified_direction =
                   signif(stats::pnorm(bm / sem, lower.tail = !q$predicts_higher_risk[1]), 3),
                 stringsAsFactors = FALSE)
    }))
    r$fdr_across_genes <- signif(stats::p.adjust(r$p_prespecified_direction, "BH"), 3)
    r
  }))
})
spec_m <- register_analysis(
  analysis_id = "OUTCOME_meta", cohort = PRIMARY_COHORT,
  comparison = "candidate genes against biochemical recurrence, four cohorts pooled",
  group1_label = NA, group2_label = NA, n_group1 = NA, n_group2 = NA,
  cell_population = "bulk tumor tissue (external)",
  method = paste("Fixed-effect inverse-variance pooling of the unadjusted hazard",
                 "ratios from Long 2014, TCGA-PRAD and the two CamCap series, on",
                 "the log scale, with Benjamini-Hochberg across the seven genes.",
                 "Direction prespecified from logFC_full; the decision to pool was",
                 "not, and is reported as such."),
  model = "fixed-effect inverse-variance", inference = "inferential",
  notes = paste("I-squared is reported beside every estimate so agreement between",
                "cohorts can be read rather than assumed."))
write_result_table(meta_rows, "candidate_outcome_meta", spec_m,
                   inputs = path_tables("robust_differential_peaks.csv"))
message("pooled across cohorts; strongest in Gleason 7: ",
        with(meta_rows[meta_rows$stratum == "Gleason 7", ],
             paste0(term[which.min(p_prespecified_direction)], " HR ",
                    hazard_ratio[which.min(p_prespecified_direction)],
                    ", FDR ", fdr_across_genes[which.min(p_prespecified_direction)])))
# =============================================================================
# G. ADIRF against recurrence at every threshold, and at one chosen in advance
# =============================================================================
# Section C says a cut-point chosen to maximise separation is not how this
# analysis asks the question. That still holds. What follows is the principled
# form of the same question, for one gene, and it exists because the continuous
# test can be the wrong shape: a hazard ratio per log2 unit assumes risk changes
# steadily across the range, and averages away an effect that sits in one tail.
#
# Two things are reported, and only the second carries a P value needing no
# apology.
#
#   the scan     every threshold from the 10th to the 90th percentile, taken
#                WITHIN each cohort, because the four sit on different platforms
#                and one absolute cut-point would mean four different things.
#                The smallest P over the grid is not a P value, it is the
#                minimum of many correlated tests. It is corrected by permuting
#                expression within cohort and rebuilding the entire scan, so the
#                null is drawn from the same search.
#
#   the tertile  the bottom third against the rest, split within cohort, the
#                cohorts stratified rather than merged. One test, no search.
#                The conventional split, not the best one in the scan.
#
# POST HOC. The continuous test was prespecified; this was not. The direction is
# still the accessibility result's: lower ADIRF is the risk direction, so the
# bottom third is tested for HIGHER risk. Nothing here changes the primary
# analysis, and the manuscript says which is which.
SCAN_GRID    <- seq(0.10, 0.90, by = 0.02)
SCAN_PERMS   <- 1000
SCAN_MIN_SIDE <- 20

# The pooled log hazard ratio for a high-against-low split at one percentile.
# NULL when fewer than two cohorts can carry the split, which is what makes the
# permuted scans comparable: they are allowed to lose thresholds the same way.
scan_at <- function(dl, q) {
  est <- lapply(dl, function(d) {
    cutv <- stats::quantile(d$x, q, na.rm = TRUE)
    hi <- d$x > cutv
    if (min(sum(hi), sum(!hi)) < SCAN_MIN_SIDE) return(NULL)
    if (sum(d$event[hi]) < 1L || sum(d$event[!hi]) < 1L) return(NULL)
    f <- try(survival::coxph(Surv(time, event) ~ hi, data = cbind(d, hi = hi)), silent = TRUE)
    if (inherits(f, "try-error")) return(NULL)
    s <- summary(f)$coefficients
    b <- unname(s[1, "coef"]); se <- unname(s[1, "se(coef)"])
    if (!is.finite(b) || !is.finite(se) || se <= 0 || se > 3) return(NULL)
    c(b = b, se = se, n = nrow(d), ev = sum(d$event))
  })
  est <- do.call(rbind, est[!vapply(est, is.null, logical(1))])
  if (is.null(est) || nrow(est) < 2L) return(NULL)
  w <- 1 / est[, "se"]^2
  bm <- sum(w * est[, "b"]) / sum(w); sem <- sqrt(1 / sum(w))
  list(b = bm, se = sem, z = bm / sem, n = sum(est[, "n"]),
       ev = sum(est[, "ev"]), k = nrow(est))
}

stopifnot(length(scan_dat) == 4L)
message("\nADIRF threshold scan: ", length(scan_dat), " cohorts, ",
        sum(vapply(scan_dat, nrow, integer(1))), " men, ",
        sum(vapply(scan_dat, function(d) sum(d$event), numeric(1))), " events")

scan_obs <- do.call(rbind, lapply(SCAN_GRID, function(q) {
  r <- scan_at(scan_dat, q); if (is.null(r)) return(NULL)
  data.frame(percentile = q, n_cohorts = r$k, n = r$n, n_events = r$ev,
             hazard_ratio = round(exp(r$b), 3),
             ci_low  = round(exp(r$b - stats::qnorm(0.975) * r$se), 3),
             ci_high = round(exp(r$b + stats::qnorm(0.975) * r$se), 3),
             p_two_sided = signif(2 * stats::pnorm(-abs(r$z)), 3),
             stringsAsFactors = FALSE)
}))

# The correction. Expression is permuted within cohort, which breaks its link to
# outcome while leaving every censoring pattern and cohort size as observed.
set.seed(PROJECT_SEED)
obs_min  <- min(scan_obs$p_two_sided)
perm_min <- vapply(seq_len(SCAN_PERMS), function(i) {
  dl <- lapply(scan_dat, function(d) { d$x <- sample(d$x); d })
  ps <- vapply(SCAN_GRID, function(q) {
    r <- scan_at(dl, q); if (is.null(r)) NA_real_ else 2 * stats::pnorm(-abs(r$z))
  }, numeric(1))
  if (all(is.na(ps))) NA_real_ else min(ps, na.rm = TRUE)
}, numeric(1))
n_perm_ok <- sum(!is.na(perm_min))
p_scan_corrected <- (1 + sum(perm_min <= obs_min, na.rm = TRUE)) / (1 + n_perm_ok)
message("  thresholds ", nrow(scan_obs), "; P<0.05 at ", sum(scan_obs$p_two_sided < 0.05),
        "; smallest P ", signif(obs_min, 3), " at the ",
        round(100 * scan_obs$percentile[which.min(scan_obs$p_two_sided)]), "th percentile",
        "; permutation-corrected P ", signif(p_scan_corrected, 3),
        " over ", n_perm_ok, " permutations")

scan_obs$p_scan_corrected <- c(signif(p_scan_corrected, 4),
                               rep(NA_real_, nrow(scan_obs) - 1L))
spec_scan7 <- register_analysis(
  analysis_id = "OUTCOME_adirf_threshold_scan", cohort = PRIMARY_COHORT,
  comparison = "ADIRF high against low at every threshold, four recurrence cohorts pooled",
  group1_label = "bottom of the split", group2_label = "top of the split",
  n_group1 = NA, n_group2 = NA, cell_population = "bulk tumor tissue (external)",
  method = paste("Cox model of a high-against-low split at each percentile from the 10th",
                 "to the 90th in steps of two, the split taken within each cohort and the",
                 "log hazard ratios pooled by inverse variance. At least 20 men and one",
                 "event on each side of a split for a cohort to contribute, and at least",
                 "two cohorts for a threshold to be reported. The smallest P across the",
                 "grid is corrected by permuting expression within cohort and rebuilding",
                 "the whole scan; the corrected value is on the first row."),
  model = "Surv(time, event) ~ high, pooled across cohorts", covariates = "none",
  inference = "inferential",
  notes = paste("Post hoc. The prespecified test is the continuous one in",
                "candidate_outcome_association.csv."))
write_result_table(scan_obs, "adirf_threshold_scan", spec_scan7,
                   inputs = c(long_file, path_tables("robust_differential_peaks.csv")))

# The one test that needed no search: the bottom third against the rest.
scan_pool <- do.call(rbind, lapply(names(scan_dat), function(nm) {
  d <- scan_dat[[nm]]
  d$cohort <- nm
  d$adirf_group <- ifelse(d$x <= stats::quantile(d$x, 1/3, na.rm = TRUE),
                          "bottom third", "upper two thirds")
  d
}))
ter_fit <- survival::coxph(
  Surv(time, event) ~ I(adirf_group == "bottom third") + strata(cohort), data = scan_pool)
ter_s  <- summary(ter_fit)$coefficients
ter_ci <- summary(ter_fit)$conf.int
ter <- data.frame(
  split = "bottom third against the upper two thirds, within cohort",
  n = nrow(scan_pool), n_events = sum(scan_pool$event),
  n_bottom = sum(scan_pool$adirf_group == "bottom third"),
  n_events_bottom = sum(scan_pool$event[scan_pool$adirf_group == "bottom third"]),
  hazard_ratio = round(unname(ter_ci[1, "exp(coef)"]), 3),
  ci_low = round(unname(ter_ci[1, "lower .95"]), 3),
  ci_high = round(unname(ter_ci[1, "upper .95"]), 3),
  p_two_sided = signif(unname(ter_s[1, "Pr(>|z|)"]), 3),
  # the bottom third is the direction the accessibility result predicts to carry
  # the higher risk, so the one-sided test is taken in that direction
  p_prespecified_direction = signif(one_sided(unname(ter_s[1, "z"]), TRUE), 3),
  stringsAsFactors = FALSE)
message("  bottom third vs rest, stratified by cohort: HR ", ter$hazard_ratio,
        " (", ter$ci_low, "-", ter$ci_high, "), p_dir ", ter$p_prespecified_direction)

spec_ter <- register_analysis(
  analysis_id = "OUTCOME_adirf_tertile", cohort = PRIMARY_COHORT,
  comparison = "ADIRF bottom third against the rest, biochemical recurrence",
  group1_label = "bottom third", group2_label = "upper two thirds",
  n_group1 = ter$n_bottom, n_group2 = ter$n - ter$n_bottom,
  cell_population = "bulk tumor tissue (external)",
  method = paste("Cox model of the bottom third of ADIRF expression against the upper",
                 "two thirds, the split taken within each cohort and the cohorts entered",
                 "as strata so each keeps its own baseline hazard. One test at a",
                 "conventional split, not a threshold chosen from the scan. One-sided in",
                 "the direction the accessibility result predicts."),
  model = "Surv(time, event) ~ bottom third + strata(cohort)", covariates = "none",
  inference = "inferential",
  notes = "Post hoc. The prespecified test is the continuous one.")
write_result_table(ter, "adirf_tertile_recurrence", spec_ter,
                   inputs = c(long_file, path_tables("robust_differential_peaks.csv")))

# ---- Survival curves, tabulated so the figure never refits a model ----------
curves <- list()
km_rows <- function(fit, label, group_names) {
  s <- summary(fit, censored = TRUE)
  strata <- if (is.null(s$strata)) rep(group_names[1], length(s$time)) else as.character(s$strata)
  d <- data.frame(curve = label, group = strata, time_months = s$time,
                  survival = round(s$surv, 4), n_risk = s$n.risk, n_event = s$n.event,
                  ci_low = round(s$lower, 4), ci_high = round(s$upper, 4),
                  stringsAsFactors = FALSE)
  # Every curve starts at the origin: at time zero no one has had the event.
  # survfit() tabulates from the first time a man was seen, so without this the
  # step begins at whatever that happened to be - 0.76 months for one of the
  # ADIRF groups, 1.6 and 2.3 for the two grade groups - and a plot with a
  # break at 0 drops it, because 0 falls outside the data it was given.
  origin <- do.call(rbind, lapply(split(d, d$group), function(g) {
    o <- g[1, , drop = FALSE]
    o$time_months <- 0; o$survival <- 1; o$n_event <- 0L
    o$n_risk <- max(g$n_risk, na.rm = TRUE); o$ci_low <- 1; o$ci_high <- 1
    o
  }))
  d <- rbind(origin, d)
  d[order(d$group, d$time_months), , drop = FALSE]
}
g7 <- lng_g7[stats::complete.cases(lng_g7[, c("time", "event")]) & lng_g7$time > 0, ]
curves[[1]] <- km_rows(survival::survfit(Surv(time, event) ~ grade, data = g7),
                       "Gleason 4+3 vs 3+4", "Gleason 7")
# the composite split at its median, which is a display choice, not a fitted cut
g7$composite_group <- ifelse(g7$x >= stats::median(g7$x, na.rm = TRUE),
                             "high composite", "low composite")
curves[[2]] <- km_rows(survival::survfit(Surv(time, event) ~ composite_group, data = g7),
                       "Composite, median split", "Gleason 7")
curves[[3]] <- km_rows(survival::survfit(Surv(time, event) ~ adirf_group, data = scan_pool),
                       "ADIRF bottom third vs rest", "Gleason 7")

# Observed Kaplan-Meier for a high-against-low split of ADIRF, in the same TCGA
# men as the model curves above. The model curves answer the test that was run;
# this answers the question a reader asks, which is what two groups of men
# actually did. Two splits are tabulated and neither was searched for: the
# median, which is the conventional choice, and the lower tertile. The hazard
# ratio and P for each are already in adirf_cutpoint_sensitivity.csv at the
# matching percentile, so the figure never refits anything.
pf_km <- function(q, lab) {
  d <- pf_fig
  d$grp <- ifelse(d$adirf > stats::quantile(d$adirf, q, na.rm = TRUE),
                  "high ADIRF", "low ADIRF")
  km_rows(survival::survfit(Surv(time, event) ~ grp, data = d),
          paste0("ADIRF high vs low, ", lab), "all men")
}
curves[[4]] <- pf_km(0.50, "median split")
curves[[5]] <- pf_km(1/3,  "lower tertile")
curves <- c(curves, pf_curves)
cur <- bind_rows(curves)
cur$group <- sub("^[a-z_]+=", "", cur$group)

spec_c <- register_analysis(
  analysis_id     = "OUTCOME_survival_curves",
  cohort          = PRIMARY_COHORT,
  comparison      = "biochemical recurrence by grade and by composite score",
  group1_label    = "gleason_3plus4", group2_label = "gleason_4plus3",
  cell_population = "bulk tumor tissue (external)",
  method = paste("Kaplan-Meier estimates tabulated for plotting. The composite is",
                 "split at its median within Gleason 7, which is a display choice",
                 "made after no model fitting and carries no P value of its own."),
  model = "Surv(time, event) ~ group", covariates = "none", inference = "descriptive",
  notes = "Curve points only; the tests live in candidate_outcome_association.csv.")
write_result_table(cur, "outcome_survival_curves", spec_c,
                   inputs = c(long_file, path_tables("robust_differential_peaks.csv")))

# ---- What the run said ------------------------------------------------------
message("\n", strrep("-", 78))
for (co in unique(out$external_cohort)) {
  o <- out[out$external_cohort == co & out$stratum == "Gleason 7" & out$adjustment == "none", ]
  message(co, " - Gleason 7, unadjusted")
  for (j in seq_len(nrow(o)))
    message(sprintf("  %-26s %-22s n=%3s ev=%3s  %7s [%s, %s]  p_dir=%s fdr=%s",
                    o$term[j], o$term_kind[j], o$n[j], ifelse(is.na(o$n_events[j]), "-", o$n_events[j]),
                    o$effect[j], o$ci_low[j], o$ci_high[j],
                    o$p_prespecified_direction[j], ifelse(is.na(o$fdr_across_genes[j]), "-",
                                                          o$fdr_across_genes[j])))
}
