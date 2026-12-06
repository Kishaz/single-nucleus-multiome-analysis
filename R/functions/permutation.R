# =============================================================================
# permutation.R — the analysis of one relabeled split of the patients
#
# Purpose:          Used by R/25 for every balanced split. Kept apart from the
#                   script so that the split cache is keyed on this code only.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# `d` carries everything the analysis needs (built once in R/25): per-patient
# covariates, per-compartment pseudobulk and feature sets, chromVAR z-scores,
# gene-set collections and the settings. Nothing is read from the global
# environment, so what a split computes is determined by its arguments.
# =============================================================================

#' Analyze one split.
#'
#' @param members patients labeled like 4+3 (the second group)
#' @param pool    all patients in the comparison; the rest are labeled like 3+4
#' @param d       the shared inputs (see R/25)
#' @param what    which modalities to analyze
#' @return long data frame: modality, cell_type, statistic, value
analyse_split <- function(members, pool, d, what = c("rna", "atac", "motif")) {
  cov <- d$clin[pool, c("age", "stage"), drop = FALSE]
  cov$group <- factor(ifelse(pool %in% members, "gleason_4plus3", "gleason_3plus4"),
                      levels = GRADE_LEVELS)
  out <- list()
  for (ct in d$inferential) {
    if ("rna" %in% what && !is.null(d$feat_rna[[ct]])) {
      f <- fit_edger(d$pb_rna[[ct]], cov, features = d$feat_rna[[ct]], id_col = "gene",
                     sort_by = "none")
      if (!is.null(f)) {
        st <- rank_statistic(f$table, d$ranking, exclude_pattern = d$mt_pattern, id_col = "gene")
        set.seed(d$seed)
        gs <- dplyr::bind_rows(lapply(names(d$collections), function(nm)
          fgsea::fgseaMultilevel(d$collections[[nm]], st, minSize = d$min_size,
                                 maxSize = d$max_size, nproc = 1)))
        b <- direction_balance(gs, d$fdr)
        out[[length(out) + 1]] <- data.frame(
          modality = "RNA", cell_type = ct,
          statistic = c("n_fdr05", "n_nominal_p01", "n_sig_sets", "pct_sets_up_3plus4"),
          value = c(sum(f$table$FDR < d$fdr), sum(f$table$PValue < 0.01),
                    b$n_sig_sets, b$pct_up_3plus4))
      }
    }
    if ("atac" %in% what && !is.null(d$feat_atac[[ct]])) {
      f <- fit_edger(d$pb_atac[[ct]], cov, features = d$feat_atac[[ct]], id_col = "peak",
                     sort_by = "none")
      if (!is.null(f)) {
        sig <- f$table$FDR < d$fdr
        out[[length(out) + 1]] <- data.frame(
          modality = "ATAC", cell_type = ct,
          statistic = c("n_fdr05", "n_nominal_p01", "min_fdr", "pct_sig_open_3plus4"),
          value = c(sum(sig), sum(f$table$PValue < 0.01), min(f$table$FDR),
                    if (any(sig)) 100 * mean(f$table$logFC[sig] < 0) else NA_real_))
      }
    }
    if ("motif" %in% what) {
      sel <- which(d$z_ct == ct & d$z_sample %in% pool)
      pm <- d$zmat[, sel, drop = FALSE]
      colnames(pm) <- d$z_sample[sel]
      pm <- pm[, pool[pool %in% colnames(pm)], drop = FALSE]
      pm <- pm[rowSums(is.finite(pm)) == ncol(pm), , drop = FALSE]
      if (ncol(pm) == length(pool)) {
        design <- model.matrix(~ group, data = cov[colnames(pm), , drop = FALSE])
        tt <- limma::topTable(limma::eBayes(limma::lmFit(pm, design), trend = TRUE, robust = TRUE),
                              coef = 2, number = Inf, sort.by = "none")
        out[[length(out) + 1]] <- data.frame(
          modality = "motif", cell_type = ct,
          statistic = c("n_fdr05", "n_nominal_p01", "min_fdr"),
          value = c(sum(tt$adj.P.Val < d$fdr), sum(tt$P.Value < 0.01), min(tt$adj.P.Val)))
      }
    }
  }
  dplyr::bind_rows(out)
}
