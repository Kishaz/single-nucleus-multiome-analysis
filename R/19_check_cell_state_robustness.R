# =============================================================================
# 19_check_cell_state_robustness.R
# Purpose:          Check that the frozen cell states do not depend
#                   on arbitrary settings or on any one man.
# Inputs:           results/_objects/multiome_final.rds
#                   results/qc/_decontx_cache/<fingerprint>/<ID>.rds (corrected counts)
#                   results/investigations/{immune_substate,tissue_state}_assignments.csv (R/17)
#                   results/investigations/{immune_substate,tissue_state}_clusters.csv (R/17)
# Outputs:          results/investigations/{immune_substate,tissue_state}_robustness.csv
#                   results/investigations/{immune_substate,tissue_state}_robustness_summary.csv
# Statistical unit: nuclei (clustering); the leave-one-out runs are per man
# Author:           Samuel Mwamburi
# THE CHECK (settings: immune_substates$robustness, committed before this ran)
#   The clustering of R/17 is rebuilt with one setting changed (random seed,
#   number of components, number of variable genes) and with each man left out
#   in turn. A frozen state is recovered in a rerun if a cluster there, at any
#   resolution in the grid, matches it with Jaccard >= recovered_jaccard; it is
#   robust if recovered in at least min_fraction_recovered of the setting
#   variants and of the leave-one-out runs.
#   The unchanged settings are run first and must reproduce the frozen states
#   exactly, so the rebuild is known to be the same computation as R/17.
# BLIND TO GRADE
#   Only grade-free metadata is kept, as in R/17.
# RULE SETS
#   Run once per rule set in the settings (STATE_SET), writing to
#   results/investigations/:
#   immune_substates (T cells, myeloid cells)
#     immune_substate_robustness.csv
#     immune_substate_robustness_summary.csv
#   tissue_states (luminal epithelium, fibroblasts, endothelium)
#     tissue_state_robustness.csv
#     tissue_state_robustness_summary.csv
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
dir.create(path_investigations(), recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Matrix); library(harmony)
})

# Which rule set: immune_substates (the default) or tissue_states, both in
# settings; the same code runs either, so the two analyses cannot drift apart.
STATE_SET <- Sys.getenv("STATE_SET", "immune_substates")
CFG <- settings[[STATE_SET]]  # settings-scan: ignore; declared by step(env =)
if (is.null(CFG)) stop("No settings block named ", STATE_SET, call. = FALSE)
PREFIX <- CFG$output_prefix
out_name <- function(x) paste0(PREFIX, "_", x)
ROB <- CFG$robustness
PRIMARY_COHORT <- settings$cohorts$primary

frozen <- read.csv(path_investigations(paste0(out_name("assignments"), ".csv")), stringsAsFactors = FALSE)
judged <- read.csv(path_investigations(paste0(out_name("clusters"), ".csv")), stringsAsFactors = FALSE)
chosen_res <- judged |> filter(chosen_resolution) |> distinct(cell_type, resolution)
chosen_res <- setNames(chosen_res$resolution, chosen_res$cell_type)

# ---- Load exactly as R/17, keeping nothing that encodes grade ---------------------------
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
obj <- obj[, obj$in_discovery_cohort]
meta_all <- obj@meta.data[, c("sample_id", "barcode", "cell_type_reviewed")]
stopifnot("grade must not be visible here" =
            !any(grepl("gleason|grade|pattern4|stage|bcr|psa", names(meta_all), ignore.case = TRUE)))
patients <- sort(unique(meta_all$sample_id))
raw <- GetAssayData(obj, assay = "RNA", layer = "counts")
ct_all <- meta_all$cell_type_reviewed
cpm_ct <- sapply(sort(unique(ct_all)), function(ct) {
  s <- Matrix::rowSums(raw[, ct_all == ct, drop = FALSE]); s / sum(s) * 1e6 })
home <- setNames(colnames(cpm_ct)[max.col(cpm_ct, ties.method = "first")], rownames(cpm_ct))
home[Matrix::rowSums(raw) == 0] <- NA
stopifnot(all(CFG$compartments %in% names(CFG$lineage_family)))
outside_family <- function(ct) names(which(!is.na(home) & !home %in% CFG$lineage_family[[ct]]))
meta <- meta_all[colnames(obj)[ct_all %in% CFG$compartments], ]
meta$cell <- rownames(meta)
rm(obj, raw); invisible(gc(verbose = FALSE))

dec_list <- lapply(patients, function(id) {
  m <- readRDS(file.path(decontx_cache_dir(), paste0(id, ".rds")))$decont_counts
  want <- meta$barcode[meta$sample_id == id]
  m <- m[, want, drop = FALSE]; colnames(m) <- paste0(id, "_", want); m
})
genes <- Reduce(intersect, lapply(dec_list, rownames))
dec <- round(do.call(cbind, lapply(dec_list, function(m) m[genes, , drop = FALSE])))
rm(dec_list); invisible(gc(verbose = FALSE))
dec <- dec[, meta$cell]

# ---- The R/17 clustering, with its settings as arguments ---------------------------------
cluster_grid <- function(cells, seed, n_components, n_hvg, ct) {
  counts <- dec[, cells]
  counts <- counts[Matrix::rowSums(counts) > 0, ]
  men_of <- setNames(meta$sample_id[match(cells, meta$cell)], cells)
  so <- CreateSeuratObject(counts, meta.data = data.frame(sample_id = men_of, row.names = cells))
  so <- NormalizeData(so, verbose = FALSE)
  so <- FindVariableFeatures(so, nfeatures = 5000, verbose = FALSE)
  hv <- VariableFeatures(so)
  drop <- grepl("^MT-|^RP[SL][0-9]", hv) |
          (isTRUE(CFG$exclude_non_immune_genes) & hv %in% outside_family(ct))
  hv <- head(hv[!drop], n_hvg)
  set.seed(seed)
  so <- ScaleData(so, features = hv, verbose = FALSE)
  so <- RunPCA(so, features = hv, npcs = 30, verbose = FALSE, seed.use = seed)
  so <- RunHarmony(so, group.by.vars = "sample_id", reduction = "pca",
                   reduction.save = "harmony", verbose = FALSE)
  so <- FindNeighbors(so, reduction = "harmony", dims = seq_len(n_components), verbose = FALSE)
  lapply(setNames(CFG$resolutions, CFG$resolutions), function(r) {
    x <- FindClusters(so, resolution = r, random.seed = seed, verbose = FALSE)$seurat_clusters
    setNames(as.character(x), cells) })
}

best_jaccard <- function(state_cells, cl) {
  a <- intersect(state_cells, names(cl))
  max(vapply(split(names(cl), cl), function(b)
    length(intersect(a, b)) / length(union(a, b)), numeric(1)))
}

base <- list(seed = PROJECT_SEED, n_components = CFG$n_components, n_hvg = CFG$n_variable_genes)
variants <- c(
  list(list(kind = "baseline", label = "as frozen", drop_man = NA)),
  lapply(ROB$seeds, function(x) list(kind = "setting", label = paste("seed", x), seed = x, drop_man = NA)),
  lapply(ROB$n_components, function(x) list(kind = "setting", label = paste(x, "components"),
                                             n_components = x, drop_man = NA)),
  lapply(ROB$n_variable_genes, function(x) list(kind = "setting", label = paste(x, "variable genes"),
                                                n_hvg = x, drop_man = NA)),
  if (isTRUE(ROB$leave_one_man_out))
    lapply(patients, function(m) list(kind = "leave_one_out", label = paste("without", m), drop_man = m)))

rows <- list()
for (ct in CFG$compartments) {
  fz <- frozen[frozen$cell_type == ct, ]
  states <- setdiff(unique(fz$state), "unresolved")
  res0 <- as.character(chosen_res[[ct]])
  for (v in variants) {
    p <- modifyList(base, v[intersect(names(v), names(base))])
    cells <- fz$cell[is.na(v$drop_man) | fz$sample_id != v$drop_man]
    grid <- cluster_grid(cells, p$seed, p$n_components, p$n_hvg, ct)
    if (v$kind == "baseline") {
      # The unchanged settings must give back the frozen partition exactly.
      same <- all(vapply(split(fz$cell, fz$cluster), function(a)
        best_jaccard(a, grid[[res0]]) == 1, logical(1)))
      if (!same) stop("The rebuilt clustering does not reproduce the frozen ", ct,
                      " states; the robustness check would not test the same computation.")
      message(ct, ": baseline reproduces the frozen states exactly")
      next
    }
    for (s in states) {
      sc <- fz$cell[fz$state == s & fz$cell %in% cells]
      per_res <- vapply(grid, function(cl) best_jaccard(sc, cl), numeric(1))
      rows[[length(rows) + 1]] <- data.frame(
        cell_type = ct, state = s, kind = v$kind, variant = v$label,
        jaccard_at_frozen_resolution = round(per_res[[res0]], 3),
        best_jaccard_any_resolution = round(max(per_res), 3),
        best_resolution = as.numeric(names(per_res)[which.max(per_res)]),
        recovered = max(per_res) >= ROB$recovered_jaccard, stringsAsFactors = FALSE)
    }
    message(ct, " / ", v$label, " done")
  }
}
rob <- bind_rows(rows)
summary_tbl <- rob |> group_by(cell_type, state) |>
  summarise(fraction_recovered_settings = mean(recovered[kind == "setting"]),
            fraction_recovered_leave_one_out = mean(recovered[kind == "leave_one_out"]),
            median_jaccard_settings = median(best_jaccard_any_resolution[kind == "setting"]),
            median_jaccard_leave_one_out = median(best_jaccard_any_resolution[kind == "leave_one_out"]),
            lowest_jaccard = min(best_jaccard_any_resolution),
            weakest_variant = variant[which.min(best_jaccard_any_resolution)],
            .groups = "drop") |>
  mutate(robust = fraction_recovered_settings >= ROB$min_fraction_recovered &
                  fraction_recovered_leave_one_out >= ROB$min_fraction_recovered)

message("\n--- robustness of the frozen states ---")
print(as.data.frame(summary_tbl), row.names = FALSE)

spec <- register_analysis(
  analysis_id = paste0("I7c_", PREFIX, "_robustness"), cohort = PRIMARY_COHORT,
  comparison = "none (defined without grade)", cell_population = CFG$population_label,
  method = paste0("R/17 clustering rebuilt with seeds ", paste(ROB$seeds, collapse = "/"), ", ",
                  paste(ROB$n_components, collapse = "/"), " components, ",
                  paste(ROB$n_variable_genes, collapse = "/"), " variable genes, and each man left out; ",
                  "a state is recovered if a cluster at any resolution matches it with Jaccard >= ",
                  ROB$recovered_jaccard, "; robust if recovered in >= ",
                  100 * ROB$min_fraction_recovered, "% of setting and of leave-one-out runs"),
  model = "none", inference = "descriptive",
  notes = "The unchanged settings reproduce the frozen states exactly before any variant is run.")
write_result_table(rob, out_name("robustness"), spec, dir = path_investigations(),
                   software_packages = c("Seurat", "harmony"))
write_result_table(as.data.frame(summary_tbl), out_name("robustness_summary"), spec,
                   dir = path_investigations())
