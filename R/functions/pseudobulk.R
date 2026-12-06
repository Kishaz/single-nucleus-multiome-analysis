# =============================================================================
# pseudobulk.R — patient-level aggregation and the models every comparison uses
#
# Purpose:          One implementation of pseudobulk counting, the edgeR
#                   quasi-likelihood fit, the gene ranking for pathway analysis
#                   and the pathway direction summary.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY THIS FILE EXISTS
#   Expression, pathways, accessibility, leave-one-out, the reanalyses of the
#   shift, adjustment for age and stage, the exhaustive permutation of patient
#   labels and the detection limits only mean something if they fit EXACTLY
#   the model the primary comparison fits, so the model lives here and nowhere
#   else.
#
# CONVENTIONS
#   Samples are patients. `covariates` is a data frame with one row per
#   patient, row names = sample IDs, and a factor `group` whose second level
#   is the contrast of interest (4+3 relative to 3+4 for the grade
#   comparison). Additional columns are available to the formula.
# =============================================================================

GRADE_LEVELS <- c("gleason_3plus4", "gleason_4plus3")

#' Sum raw counts within patient for one cell type.
#'
#' @param counts     features x nuclei count matrix (sparse is fine)
#' @param cell_type  per-nucleus cell-type label
#' @param sample_id  per-nucleus patient ID
#' @param ct         the cell type to aggregate
#' @param patients   patient IDs, in the column order wanted
#' @return list(counts = features x patients matrix, n_cells = named integer)
pseudobulk <- function(counts, cell_type, sample_id, ct, patients) {
  idx <- which(cell_type == ct & sample_id %in% patients)
  if (!length(idx)) return(NULL)
  sp <- factor(sample_id[idx], levels = patients)
  ind <- Matrix::sparse.model.matrix(~ 0 + sp)
  colnames(ind) <- levels(sp)
  list(counts = as.matrix(counts[, idx, drop = FALSE] %*% ind),
       n_cells = setNames(as.integer(table(sp)), levels(sp)))
}

#' The patient-level edgeR quasi-likelihood test.
#'
#' @param pb         output of pseudobulk()
#' @param covariates data frame, one row per patient (row names = IDs), with a
#'                   factor `group`; other columns may appear in `formula`
#' @param formula    model formula
#' @param test       covariate whose coefficient is tested: "group" (the
#'                   default, e.g. 4+3 relative to 3+4) or a continuous column
#'                   such as "age"
#' @param features   NULL to choose features with filterByExpr, or a fixed
#'                   feature set (leave-one-out re-fits must test exactly the
#'                   features of the full fit)
#' @param id_col     name of the identifier column added to the table
#' @param sort_by    passed to topTags
#' @param min_per_group minimum patients per group, else NULL is returned
#' @return list(table, y, n_features, bcv, n_group) or NULL
fit_edger <- function(pb, covariates, formula = ~ group, features = NULL,
                      id_col = "feature", sort_by = "PValue", min_per_group = 3,
                      test = "group") {
  cnt <- pb$counts[, pb$n_cells > 0, drop = FALSE]
  cnt <- cnt[, colnames(cnt) %in% rownames(covariates), drop = FALSE]
  if (!is.null(features)) {
    cnt <- cnt[intersect(features, rownames(cnt)), , drop = FALSE]
    cnt <- cnt[, colSums(cnt) > 0, drop = FALSE]
  }
  cv <- covariates[colnames(cnt), , drop = FALSE]
  cv$group <- droplevels(cv$group)
  n_group <- table(cv$group)
  if (length(n_group) < 2 || any(n_group < min_per_group)) return(NULL)

  design <- model.matrix(formula, data = cv)
  coef <- grep(paste0("^", test), colnames(design))
  stopifnot(length(coef) == 1)
  y <- edgeR::DGEList(counts = cnt, group = cv$group)
  if (is.null(features)) {
    keep <- edgeR::filterByExpr(y, design = design)
    y <- y[keep, , keep.lib.sizes = FALSE]
  }
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = coef), n = Inf, sort.by = sort_by)$table
  tt[[id_col]] <- rownames(tt)
  list(table = tt, y = y, n_features = nrow(y), bcv = sqrt(y$common.dispersion),
       n_group = setNames(as.integer(n_group), names(n_group)))
}

#' Per-patient covariates for a set of patients, with `group` as the factor.
grade_covariates <- function(samples, patients = samples$sample_id) {
  s <- samples[match(patients, samples$sample_id), , drop = FALSE]
  data.frame(group = factor(s$gleason_group, levels = GRADE_LEVELS),
             age = s$age,
             stage = factor(ifelse(grepl("^T2", s$pathologic_t_stage), "T2", "T3"),
                            levels = c("T2", "T3")),
             row.names = s$sample_id, stringsAsFactors = FALSE)
}

#' The statistic genes are ranked by for pathway analysis.
#'
#' signed_sqrt_F  sign(logFC) * sqrt(F): the signed quasi-likelihood test
#'                statistic (1 df), the primary ranking.
#' signed_log10_p sign(logFC) * -log10(p): the sensitivity analysis. With robust quasi-likelihood the prior
#'                degrees of freedom differ between genes, so the two rankings
#'                are close but not identical.
rank_statistic <- function(tt, method = c("signed_sqrt_F", "signed_log10_p"),
                           exclude_pattern = NULL, id_col = "gene") {
  method <- match.arg(method)
  if (!is.null(exclude_pattern)) tt <- tt[!grepl(exclude_pattern, tt[[id_col]]), ]
  # Unnamed Ensembl IDs cannot map to gene sets and only dilute the ranking.
  tt <- tt[!grepl("^ENSG[0-9]+$", tt[[id_col]]), ]
  tt <- tt[!is.na(tt$PValue) & !is.na(tt$logFC), ]
  stat <- switch(method,
    signed_sqrt_F  = sign(tt$logFC) * sqrt(tt$F),
    signed_log10_p = sign(tt$logFC) * -log10(tt$PValue))
  names(stat) <- tt[[id_col]]
  stat <- stat[!duplicated(names(stat))]
  sort(stat, decreasing = TRUE)
}

#' Ranked gene-set enrichment over several collections.
#'
#' @param collapse  also mark non-redundant sets (slow; not needed for the
#'                  permutation null)
run_gsea <- function(stat, collections, min_size, max_size, fdr, seed, collapse = TRUE) {
  out <- list()
  for (nm in names(collections)) {
    set.seed(seed)
    r <- fgsea::fgseaMultilevel(pathways = collections[[nm]], stats = stat,
                                minSize = min_size, maxSize = max_size, eps = 0, nproc = 1)
    if (!nrow(r)) next
    r$collection <- nm
    if (collapse) {
      sig <- r$pathway[r$padj < fdr]
      main <- if (length(sig) > 1) {
        set.seed(seed)
        fgsea::collapsePathways(r[r$padj < fdr][order(pval)], collections[[nm]],
                                stat)$mainPathways
      } else sig
      r$is_main_pathway <- r$pathway %in% main
    }
    out[[nm]] <- r
  }
  if (!length(out)) return(NULL)
  dplyr::bind_rows(out)
}

#' Direction balance of significant gene sets: the confound guard.
#'
#' A real grade difference moves some programmes up and some down; a global
#' technical shift moves nearly all of them one way. `pct_up_3plus4` is the
#' share of significant sets enriched in 3+4 (negative NES).
direction_balance <- function(res, fdr) {
  sig <- res[!is.na(res$padj) & res$padj < fdr, ]
  data.frame(n_sig_sets = nrow(sig),
             n_up_4plus3 = sum(sig$NES > 0), n_up_3plus4 = sum(sig$NES < 0),
             pct_up_3plus4 = if (nrow(sig)) round(100 * mean(sig$NES < 0), 1) else NA_real_)
}

#' MSigDB collections used throughout, loaded once.
load_gene_set_collections <- function() {
  get_sets <- function(coll, sub = NULL) {
    d <- if (is.null(sub)) msigdbr::msigdbr(species = "Homo sapiens", collection = coll)
         else msigdbr::msigdbr(species = "Homo sapiens", collection = coll, subcollection = sub)
    split(d$gene_symbol, d$gs_name)
  }
  list(HALLMARK = get_sets("H"),
       REACTOME = get_sets("C2", "CP:REACTOME"),
       GO_BP    = get_sets("C5", "GO:BP"))
}
