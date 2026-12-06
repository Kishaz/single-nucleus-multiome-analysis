# =============================================================================
# 17_define_cell_states.R
# Purpose:          Define cell states that a reader can trust, by
#                   rules fixed in advance and without knowing any man's grade.
# Inputs:           results/_objects/multiome_final.rds
#                   results/qc/_decontx_cache/<fingerprint>/<ID>.rds (corrected counts)
#                   config/analysis_settings.yml (immune_substates or tissue_states)
# Outputs:          results/investigations/{immune_substate,tissue_state}_assignments.csv
#                   results/investigations/{immune_substate,tissue_state}_clusters.csv
#                   results/investigations/{immune_substate,tissue_state}_markers.csv
#                   results/investigations/{immune_substate,tissue_state}_definitions.csv
# Statistical unit: nuclei for the clustering; PATIENT for markers and support
# Author:           Samuel Mwamburi
# WHY
#   A state that is compared between grades has to be a real, repeatable
#   population first, found in the data rather than assumed.
# THE RULES (settings: immune_substates)
#   States are discovered, not predetermined. A cluster becomes a state only if
#   it is stable when a fifth of the nuclei are left out, has enough nuclei,
#   comes from at least five men with no man supplying more than half, carries
#   its own markers that rise in most of those men, and is not ambient RNA or
#   doublets from another lineage. It is named by its top markers. Published
#   states are consulted only afterwards, to describe what was found. The
#   resolution is the one giving the most such clusters.
# BLIND TO GRADE
#   Only grade-free metadata is kept after loading, and the script stops if a
#   grade column is present. R/18 reads the frozen states and tests them.
# RULE SETS
#   Run once per rule set in the settings (STATE_SET), writing to
#   results/investigations/:
#   immune_substates (T cells, myeloid cells)
#     immune_substate_assignments.csv
#     immune_substate_clusters.csv
#     immune_substate_markers.csv
#     immune_substate_definitions.csv
#   tissue_states (luminal epithelium, fibroblasts, endothelium)
#     tissue_state_assignments.csv
#     tissue_state_clusters.csv
#     tissue_state_markers.csv
#     tissue_state_definitions.csv
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
dir.create(path_investigations(), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(edgeR); library(harmony)
})

# Which rule set: immune_substates (the default) or tissue_states, both in
# settings; the same code runs either, so the two analyses cannot drift apart.
STATE_SET <- Sys.getenv("STATE_SET", "immune_substates")
CFG <- settings[[STATE_SET]]  # settings-scan: ignore; declared by step(env =)
if (is.null(CFG)) stop("No settings block named ", STATE_SET, call. = FALSE)
PREFIX <- CFG$output_prefix
out_name <- function(x) paste0(PREFIX, "_", x)
PRIMARY_COHORT <- settings$cohorts$primary
COMPARTMENTS <- CFG$compartments

# ---- Load, keeping nothing that encodes grade ------------------------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
obj <- obj[, obj$in_discovery_cohort]
KEEP_META <- c("sample_id", "barcode", "cell_type_reviewed", "decontx_contamination",
               "rna_doublet_score", "atac_doublet_score", "doublet_consensus")
meta_all <- obj@meta.data[, KEEP_META]
stopifnot("grade must not be visible here" =
            !any(grepl("gleason|grade|pattern4|stage|bcr|psa", names(meta_all), ignore.case = TRUE)))
patients <- sort(unique(meta_all$sample_id))
message(length(patients), " men; ", nrow(meta_all), " nuclei")

# Each gene's home compartment: where in the atlas its mean expression is highest.
# A gene at home outside a compartment's lineage family is a candidate ambient or
# doublet gene for that compartment.
raw <- GetAssayData(obj, assay = "RNA", layer = "counts")
ct_all <- meta_all$cell_type_reviewed
cpm_ct <- sapply(sort(unique(ct_all)), function(ct) {
  s <- Matrix::rowSums(raw[, ct_all == ct, drop = FALSE]); s / sum(s) * 1e6 })
home <- setNames(colnames(cpm_ct)[max.col(cpm_ct, ties.method = "first")], rownames(cpm_ct))
home[Matrix::rowSums(raw) == 0] <- NA
stopifnot(all(COMPARTMENTS %in% names(CFG$lineage_family)))
outside_family <- function(ct) names(which(!is.na(home) & !home %in% CFG$lineage_family[[ct]]))

imm_cells <- colnames(obj)[ct_all %in% COMPARTMENTS]
# Chromatin at each gene: ATAC peak counts over the gene body +/- 2 kb. (The
# GENEACT assay holds only the 55 annotation genes, too few to test markers.)
atac <- GetAssayData(obj, assay = "ATAC", layer = "counts")[, imm_cells]
peak_gr <- Signac::StringToGRanges(rownames(atac))
gene_gr <- gene_ranges_hg38()
gene_gr <- gene_gr[!is.na(gene_gr$gene_name) & !duplicated(gene_gr$gene_name)] + 2000
ov <- GenomicRanges::findOverlaps(peak_gr, gene_gr)
peak_to_gene <- Matrix::sparseMatrix(i = S4Vectors::subjectHits(ov), j = S4Vectors::queryHits(ov), x = 1,
                                     dims = c(length(gene_gr), length(peak_gr)),
                                     dimnames = list(gene_gr$gene_name, NULL))
geneact <- peak_to_gene %*% atac
atac_total <- Matrix::colSums(atac)
rm(atac, peak_to_gene)
meta <- meta_all[imm_cells, ]
meta$cell <- imm_cells
rm(obj, raw); invisible(gc(verbose = FALSE))

# ---- DecontX-corrected counts for the immune nuclei ------------------------------------
stopifnot(identical(CFG$counts, "decontx"))
dec_list <- lapply(patients, function(id) {
  m <- readRDS(file.path(decontx_cache_dir(), paste0(id, ".rds")))$decont_counts
  want <- meta$barcode[meta$sample_id == id]
  stopifnot(all(want %in% colnames(m)))
  m <- m[, want, drop = FALSE]; colnames(m) <- paste0(id, "_", want); m
})
genes <- Reduce(intersect, lapply(dec_list, rownames))
dec <- round(do.call(cbind, lapply(dec_list, function(m) m[genes, , drop = FALSE])))
rm(dec_list); invisible(gc(verbose = FALSE))
stopifnot(setequal(colnames(dec), meta$cell))
dec <- dec[, meta$cell]

# ---- Helpers ------------------------------------------------------------------------------
jaccard_best <- function(ref, alt) {
  # For each reference cluster, its best Jaccard match among the alternative clusters.
  vapply(split(names(ref), ref), function(a) {
    max(vapply(split(names(alt), alt), function(b)
      length(intersect(a, b)) / length(union(a, b)), numeric(1)))
  }, numeric(1))
}

# Markers of one cluster against the rest of its compartment, paired within man.
cluster_markers <- function(counts, cl, k, men_of) {
  inside <- cl == k
  men <- names(which(table(men_of[inside]) >= CFG$min_nuclei_per_patient &
                     table(men_of[!inside])[names(table(men_of[inside]))] >= CFG$min_nuclei_per_patient))
  if (length(men) < 3) return(NULL)
  cols <- list()
  for (m in men) for (side in c("in", "out")) {
    sel <- men_of == m & (if (side == "in") inside else !inside)
    cols[[paste(m, side, sep = "|")]] <- Matrix::rowSums(counts[, sel, drop = FALSE])
  }
  pb <- do.call(cbind, cols)
  man <- factor(sub("\\|.*", "", colnames(pb))); side <- factor(sub(".*\\|", "", colnames(pb)),
                                                                 levels = c("out", "in"))
  y <- DGEList(pb); keep <- filterByExpr(y, group = side); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  design <- model.matrix(~ man + side)
  fit <- glmQLFit(estimateDisp(y, design), design)
  tt <- topTags(glmQLFTest(fit, coef = "sidein"), n = Inf)$table
  lc <- cpm(y, log = TRUE, prior.count = 1)
  per_man <- sapply(men, function(m) lc[, paste(m, "in", sep = "|")] - lc[, paste(m, "out", sep = "|")])
  tt$gene <- rownames(tt)
  tt$fraction_men_up <- rowMeans(per_man[tt$gene, , drop = FALSE] > 0)
  tt$n_men <- length(men)
  tt$home_compartment <- home[tt$gene]
  tt
}

name_cluster <- function(mk, universe, refs) {
  hits <- mk$gene
  res <- do.call(rbind, lapply(names(refs), function(s) {
    g <- intersect(refs[[s]], universe); ov <- intersect(g, hits)
    data.frame(state = s, overlap = length(ov), genes = paste(ov, collapse = ";"),
               p = if (length(g)) phyper(length(ov) - 1, length(g), length(universe) - length(g),
                                        length(hits), lower.tail = FALSE) else 1)
  }))
  res$fdr <- p.adjust(res$p, "BH")
  res[order(res$p), ]
}

# ---- Cluster each compartment and judge every cluster at every resolution --------------
all_clusters <- list(); final_assign <- list(); final_markers <- list(); final_defs <- list()
for (ct in COMPARTMENTS) {
  message("\n==== ", ct)
  cells <- meta$cell[meta$cell_type_reviewed == ct]
  counts <- dec[, cells]
  counts <- counts[Matrix::rowSums(counts) > 0, ]
  men_of <- setNames(meta$sample_id[match(cells, meta$cell)], cells)
  so <- CreateSeuratObject(counts, meta.data = data.frame(sample_id = men_of, row.names = cells))
  so <- NormalizeData(so, verbose = FALSE)
  so <- FindVariableFeatures(so, nfeatures = 5000, verbose = FALSE)
  hv <- VariableFeatures(so)
  drop <- grepl("^MT-|^RP[SL][0-9]", hv) |
          (isTRUE(CFG$exclude_non_immune_genes) & hv %in% outside_family(ct))
  hv <- head(hv[!drop], CFG$n_variable_genes)
  message(sum(drop), " variable genes excluded (mitochondrial, ribosomal, other lineages)")
  set.seed(PROJECT_SEED)
  so <- ScaleData(so, features = hv, verbose = FALSE)
  so <- RunPCA(so, features = hv, npcs = 30, verbose = FALSE, seed.use = PROJECT_SEED)
  so <- RunHarmony(so, group.by.vars = "sample_id", reduction = "pca",
                   reduction.save = "harmony", verbose = FALSE)
  dims <- seq_len(CFG$n_components)
  emb <- Embeddings(so, "harmony")[, dims]
  so <- FindNeighbors(so, reduction = "harmony", dims = dims, verbose = FALSE)
  so <- RunUMAP(so, reduction = "harmony", dims = dims, verbose = FALSE, seed.use = PROJECT_SEED)
  cl_by_res <- lapply(setNames(CFG$resolutions, CFG$resolutions), function(r) {
    x <- FindClusters(so, resolution = r, random.seed = PROJECT_SEED, verbose = FALSE)$seurat_clusters
    setNames(as.character(x), cells) })

  # Stability: leave out a fifth of the nuclei, rebuild the graph, recluster.
  set.seed(PROJECT_SEED)
  jac <- lapply(cl_by_res, function(x) list())
  for (b in seq_len(CFG$stability$n_subsamples)) {
    keep <- sample(cells, round(CFG$stability$subsample_fraction * length(cells)))
    g <- FindNeighbors(emb[keep, ], verbose = FALSE)$snn
    for (r in names(cl_by_res)) {
      alt <- FindClusters(g, resolution = as.numeric(r), random.seed = PROJECT_SEED,
                          verbose = FALSE)[[1]]
      jac[[r]][[b]] <- jaccard_best(cl_by_res[[r]][keep], setNames(as.character(alt), keep))
    }
  }

  refs <- CFG$annotation_reference[[ct]]
  judged <- list(); mk_store <- list()
  for (r in names(cl_by_res)) {
    cl <- cl_by_res[[r]]
    stab <- sapply(split(unlist(lapply(jac[[r]], function(v) v)),
                         unlist(lapply(jac[[r]], names))), median)
    for (k in sort(unique(cl))) {
      inside <- cl == k
      tp <- table(men_of[inside])
      mk <- cluster_markers(counts, cl, k, men_of)
      sig <- if (is.null(mk)) mk else mk[mk$FDR < CFG$markers$fdr & mk$logFC > CFG$markers$min_log2fc, ]
      cons <- if (is.null(sig)) sig else sig[sig$fraction_men_up >= CFG$markers$consistency_fraction &
                                             !grepl(CFG$markers$exclude_pattern, sig$gene), ]
      top <- if (is.null(cons)) NULL else head(cons[order(-cons$logFC), ], 50)
      non_imm <- if (is.null(top) || !nrow(top)) NA else mean(!is.na(top$home_compartment) &
                                                            !top$home_compartment %in% CFG$lineage_family[[ct]])
      # Description only: the closest published state. It decides nothing.
      nm <- if (is.null(cons) || nrow(cons) < 3) NULL else name_cluster(cons, rownames(mk), refs)
      ann_ok <- !is.null(nm) && nm$fdr[1] < CFG$annotation_fdr
      name_genes <- if (is.null(top)) character() else
        head(top$gene[!grepl(CFG$markers$name_skip_pattern, top$gene)], CFG$markers$n_name_genes)
      row <- data.frame(
        cell_type = ct, resolution = as.numeric(r), cluster = k,
        n_nuclei = sum(inside),
        n_patients = sum(tp >= CFG$min_nuclei_per_patient),
        largest_patient_share = round(max(tp) / sum(tp), 3),
        median_jaccard = round(unname(stab[k]), 3),
        n_markers = if (is.null(sig)) 0L else nrow(sig),
        n_consistent_markers = if (is.null(cons)) 0L else nrow(cons),
        non_immune_marker_fraction = round(non_imm, 3),
        mean_decontx_contamination = round(mean(meta$decontx_contamination[match(cells[inside], meta$cell)]), 3),
        state_name = if (length(name_genes)) paste(name_genes, collapse = "/") else NA_character_,
        closest_published_state = if (ann_ok) nm$state[1] else NA_character_,
        closest_published_fdr = if (is.null(nm)) NA_real_ else signif(nm$fdr[1], 3),
        closest_published_genes = if (is.null(nm)) NA_character_ else nm$genes[1],
        second_published_state = if (!is.null(nm) && nm$fdr[2] < CFG$annotation_fdr) nm$state[2] else NA_character_,
        top_markers = if (is.null(top)) NA_character_ else paste(head(top$gene, 12), collapse = ";"),
        stringsAsFactors = FALSE)
      fails <- c(
        stability = is.na(row$median_jaccard) || row$median_jaccard < CFG$stability$min_median_jaccard,
        size = row$n_nuclei < CFG$min_nuclei,
        patients = row$n_patients < CFG$min_patients,
        one_man = row$largest_patient_share > CFG$max_patient_share,
        markers = row$n_consistent_markers < CFG$markers$min_consistent_markers,
        other_lineage = is.na(non_imm) || non_imm > CFG$max_non_immune_marker_fraction)
      row$fails <- if (any(fails)) paste(names(fails)[fails], collapse = ";") else ""
      row$passes <- !any(fails)
      judged[[length(judged) + 1]] <- row
      mk_store[[paste(r, k)]] <- cons
    }
  }
  judged <- bind_rows(judged)
  n_pass <- tapply(judged$passes, judged$resolution, sum)
  chosen <- min(as.numeric(names(n_pass))[n_pass == max(n_pass)])
  message("passing clusters by resolution: ", paste(names(n_pass), n_pass, sep = "=", collapse = " "),
          "  -> chosen ", chosen)
  judged$chosen_resolution <- judged$resolution == chosen
  all_clusters[[ct]] <- judged

  # ---- The states at the chosen resolution --------------------------------------------
  fin <- judged[judged$resolution == chosen, ]
  cl <- cl_by_res[[as.character(chosen)]]
  # Every passing cluster is its own state, named by its markers.
  stopifnot(!anyNA(fin$state_name[fin$passes]), !anyDuplicated(fin$state_name[fin$passes]))
  state_of <- setNames(ifelse(fin$passes, fin$state_name, "unresolved"), fin$cluster)
  st <- unname(state_of[cl])
  # Chromatin support: gene activity of each state's consistent markers, in vs out, per man.
  ga <- geneact[, cells]
  defs <- list()
  for (s in setdiff(unique(st), "unresolved")) {
    ks <- fin$cluster[fin$passes & fin$state_name == s]
    mk <- bind_rows(lapply(ks, function(k) mk_store[[paste(chosen, k)]])) |>
      group_by(gene) |> slice_max(logFC, n = 1, with_ties = FALSE) |> ungroup()
    g <- intersect(mk$gene, rownames(ga))
    inside <- st == s
    men <- names(which(table(men_of[inside]) >= CFG$min_nuclei_per_patient))
    d <- sapply(men, function(m) {
      a <- Matrix::rowSums(ga[g, men_of == m & inside, drop = FALSE])
      o <- Matrix::rowSums(ga[g, men_of == m & !inside, drop = FALSE])
      # Normalized to all of the nuclei's ATAC counts, not only those near genes.
      log2((a + 0.5) / sum(atac_total[cells][men_of == m & inside]) * 1e6) -
        log2((o + 0.5) / sum(atac_total[cells][men_of == m & !inside]) * 1e6) })
    per_gene <- if (length(g) && length(men)) rowMeans(matrix(d, nrow = length(g))) else numeric(0)
    sign_p <- if (length(per_gene) >= 3) binom.test(sum(per_gene > 0), length(per_gene), 0.5,
                                                   alternative = "greater")$p.value else NA_real_
    tp <- table(men_of[inside])
    defs[[s]] <- data.frame(
      cell_type = ct, state = s, cluster = ks,
      resolution = chosen, n_nuclei = sum(inside), n_patients = sum(tp >= CFG$min_nuclei_per_patient),
      largest_patient_share = round(max(tp) / sum(tp), 3),
      median_jaccard = min(fin$median_jaccard[fin$cluster %in% ks]),
      n_consistent_markers = nrow(mk),
      top_markers = paste(head(mk$gene[order(-mk$logFC)], 15), collapse = ";"),
      closest_published_state = fin$closest_published_state[fin$cluster == ks],
      closest_published_fdr = fin$closest_published_fdr[fin$cluster == ks],
      closest_published_genes = fin$closest_published_genes[fin$cluster == ks],
      chromatin_markers_tested = length(g),
      chromatin_fraction_markers_up = round(mean(per_gene > 0), 3),
      chromatin_sign_test_p = signif(sign_p, 3),
      chromatin_support = ifelse(is.na(sign_p), "not testable",
                                 ifelse(sign_p < 0.05, "supported", "not supported")),
      stringsAsFactors = FALSE)
    final_markers[[paste(ct, s)]] <- mk |> mutate(cell_type = ct, state = s) |>
      select(cell_type, state, gene, logFC, FDR, fraction_men_up, n_men, home_compartment)
  }
  final_defs[[ct]] <- bind_rows(defs)
  um <- Embeddings(so, "umap")
  final_assign[[ct]] <- data.frame(cell = cells, sample_id = unname(men_of), cell_type = ct,
                                   cluster = unname(cl), state = st,
                                   umap_1 = um[cells, 1], umap_2 = um[cells, 2])
  message("states: ", paste(names(table(st)), table(st), sep = "=", collapse = ", "))
}

clusters_tbl <- bind_rows(all_clusters)
assign_tbl <- bind_rows(final_assign)
markers_tbl <- bind_rows(final_markers)
defs_tbl <- bind_rows(final_defs)

message("\n--- every cluster at the chosen resolution ---")
print(clusters_tbl[clusters_tbl$chosen_resolution,
                   c("cell_type", "cluster", "n_nuclei", "n_patients", "largest_patient_share",
                     "median_jaccard", "n_consistent_markers", "non_immune_marker_fraction",
                     "state_name", "closest_published_state", "fails")], row.names = FALSE)
message("\n--- states ---")
print(defs_tbl[, c("cell_type", "state", "n_nuclei", "n_patients", "median_jaccard",
                   "n_consistent_markers", "chromatin_support", "closest_published_state",
                   "top_markers")], row.names = FALSE)

spec <- register_analysis(
  analysis_id = paste0("I7a_", STATE_SET), cohort = PRIMARY_COHORT,
  comparison = "none (defined without grade)",
  cell_population = CFG$population_label,
  method = paste0("DecontX-corrected counts; ", CFG$n_variable_genes, " variable genes excluding ",
                  "mitochondrial, ribosomal and other-lineage genes; Harmony on patient; ",
                  CFG$n_components, " components; Louvain at resolutions ",
                  paste(range(CFG$resolutions), collapse = "-"), "; stability from ",
                  CFG$stability$n_subsamples, " subsamples of ", 100 * CFG$stability$subsample_fraction,
                  "% of nuclei; markers by edgeR paired within man; states named by their own ",
                  "top markers, with the closest published state as description only"),
  model = "~ man + in_cluster (markers)", inference = "descriptive",
  notes = paste0("Grade-free metadata only. Rules: settings ", STATE_SET, ", committed before the run."))
write_result_table(assign_tbl, out_name("assignments"), spec, dir = path_investigations(),
                   software_packages = c("Seurat", "harmony", "edgeR"))
write_result_table(clusters_tbl, out_name("clusters"), spec, dir = path_investigations())
write_result_table(markers_tbl, out_name("markers"), spec, dir = path_investigations())
write_result_table(defs_tbl, out_name("definitions"), spec, dir = path_investigations())
