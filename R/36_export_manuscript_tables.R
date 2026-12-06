# =============================================================================
# 36_export_manuscript_tables.R — the manuscript's tables and the supplementary tables
#
# Purpose:  Write manuscript/tools/tables.json for build_docx.js. Every cell is
#           read from a results table; nothing is typed in.
# Inputs:   the results tables named below (each written by a pipeline step)
# Outputs:  manuscript/tools/tables.json
# =============================================================================
.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "paths.R"))
source(file.path(.r, "R", "functions", "display_items.R"))

lab <- c(luminal_epithelial_KLK3 = "Luminal (KLK3)", basal_epithelial = "Basal",
         club_epithelial = "Club", fibroblast = "Fibroblast", endothelial = "Endothelial",
         myeloid = "Myeloid", t_cell = "T cell", b_cell = "B cell")
grp <- c(gleason_3plus4 = "3+4", gleason_4plus3 = "4+3", gleason_4plus5 = "4+5")
ord <- function(x) order(as.integer(sub("TU", "", x)))
num <- function(x) format(x, big.mark = ",", trim = TRUE)
f1  <- function(x) sprintf("%.1f", x)
out <- list()

# Table 1: the cohort as R/01 describes it (race as self-reported).
s <- read.csv(path_tables("cohort_patient_characteristics.csv"), stringsAsFactors = FALSE)
s <- s[ord(s$sample_id), ]
# Race is self-reported, and every stratified analysis is stratified on that.
# Study role is not a column: only one tumor is atlas-only, and the caption
# names it. A column whose value is the same for ten of eleven rows spends
# width to say almost nothing.
out[["tab:cohort"]] <- list(
  header = c("Patient", "Age", "Self-reported race",
             "Gleason", "Grade group", "pT", "pN"),
  rows = lapply(seq_len(nrow(s)), function(i) with(s[i, ], c(
    sample_id, age, self_reported_race,
    gleason,
    grade_group, pathologic_t_stage, ifelse(is.na(pathologic_n_stage), "n/a", pathologic_n_stage)))))
g <- setNames(s$gleason_group, s$sample_id)

a <- read.csv(path_tables("cell_type_annotation.csv"), stringsAsFactors = FALSE)
w <- xtabs(n ~ sample_id + cell_type_reviewed, a); w <- w[ord(rownames(w)), names(lab)]
rows <- lapply(rownames(w), function(p) c(p, grp[[g[[p]]]], num(as.integer(w[p, ])), num(sum(w[p, ]))))
rows[[length(rows) + 1]] <- c("Total", "", num(as.integer(colSums(w))), num(sum(w)))
out[["stab:atlas_composition"]] <- list(header = c("Patient", "Grade", unname(lab), "Total"), rows = rows)

r <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
r <- r[order(r$FDR_full), ]
# A region takes the name of the gene nearest it, which is not necessarily a gene
# that is switched on in the cell type the region was called in: MMRN2, NTNG2 and
# SLC2A8 are not. Reported per gene, in the order the Gene column lists them, so
# the table cannot imply a function the expression data do not support. "No"
# covers both failing the expression filter and being absent from the expression
# annotation, which is the case for the unnamed antisense transcript.
conc <- read.csv(path_tables("candidate_region_rna_concordance.csv"), stringsAsFactors = FALSE)
expressed_here <- function(pk, ct, genes) paste(vapply(genes, function(g) {
  hit <- conc$gene_tested_in_de[conc$peak == pk & conc$cell_type == ct & conc$gene == g]
  if (length(hit) == 1L && isTRUE(as.logical(hit))) "Yes" else "No"
}, character(1)), collapse = ", ")
# How a gene is NAMED in this table, which is not how the analysis records it.
# The analysis assigns the luminal 10q23 region to the antisense transcript
# ADIRF-AS1, because that is what this cohort's RNA annotation carries at the
# locus; the paper names the locus ADIRF throughout, which is what the external
# cohorts measure and what Figure 2d explains. The author set the table to read
# ADIRF on 15 November 2026. The label is applied here, in the one place both
# outputs are built from, rather than by hand in manuscript.docx and
# Tables.xlsx, where the next build erased it and left the two disagreeing.
# robust_differential_peaks.csv and source_data keep the assignment as the
# analysis made it.
DISPLAY_GENE <- c("ADIRF-AS1" = "ADIRF")
show_gene <- function(g) ifelse(g %in% names(DISPLAY_GENE), DISPLAY_GENE[g], g)
# "Same direction in AA men" was dropped from this table on 15 November 2026 at
# the author's instruction. consistent_in_AA_stratum is still computed and
# still travels in robust_differential_peaks.csv and in source_data; it is only
# no longer a column of the typeset table.
out[["tab:candidate_regions"]] <- list(
  header = c("Cell type", "Region (hg38)", "Gene", "Expressed in that cell type",
             "Context", "log2 FC (4+3 vs 3+4)", "FDR",
             "Leave-one-out range"),
  rows = lapply(seq_len(nrow(r)), function(i) with(r[i, ], c(
    lab[[cell_type]], sub("-", ":", peak),
    paste(show_gene(strsplit(assigned_gene, ";")[[1]]), collapse = ", "),
    expressed_here(peak, cell_type, strsplit(assigned_gene, ";")[[1]]), genomic_context,
    sprintf("%.2f", logFC_full), sprintf("%.3f", FDR_full),
    sprintf("%.2f to %.2f", logFC_min, logFC_max)))))


dc <- read.csv(path_investigations("decontamination_comparison.csv"), stringsAsFactors = FALSE)
dm <- read.csv(path_investigations("depth_matched_comparison.csv"), stringsAsFactors = FALSE)
bm <- read.csv(path_tables("pathway_direction_by_model.csv"), stringsAsFactors = FALSE)
# One chain on the ten men. A share is given only where at least ten gene sets
# are significant (as in Supplementary Figure 19c); the count is always given.
MIN_SETS <- 10
cell <- function(pct, n) if (!length(n) || is.na(n)) "n/a" else
  if (n < MIN_SETS) sprintf("\u2013 (%d)", n) else sprintf("%.0f (%d)", floor(pct + 0.5), n)
stopifnot(isTRUE(all.equal(dc$pct_up_3plus4_raw[match(bm$cell_type[bm$ranking == "grade"], dc$cell_type)],
                           bm$pct_up_3plus4[bm$ranking == "grade"], tolerance = 1e-6)))
cts <- intersect(names(lab), dc$cell_type)
out[["stab:shift_corrections"]] <- list(
  header = c("Cell type", "As analyzed", "+ ambient correction", "+ depth matching",
             "+ age adjustment", "pT3 tumors only"),
  rows = lapply(cts, function(ct) {
    g <- function(r) bm[bm$ranking == r & bm$cell_type == ct, ]
    c(lab[[ct]],
      cell(g("grade")$pct_up_3plus4, g("grade")$n_sig_sets),
      cell(dc$pct_up_3plus4_decont[dc$cell_type == ct], dc$n_sig_sets_decont[dc$cell_type == ct]),
      cell(dm$pct_up_3plus4_depthmatched[dm$cell_type == ct], dm$n_sig_sets_depthmatched[dm$cell_type == ct]),
      cell(g("age_adjusted")$pct_up_3plus4, g("age_adjusted")$n_sig_sets),
      cell(g("T3_only")$pct_up_3plus4, g("T3_only")$n_sig_sets)) }))

# The exact null for Figure 2c: the grade division's count of significant
# features beside the 126 divisions of the same ten men.
ps <- read.csv(path_tables("permutation_summary.csv"), stringsAsFactors = FALSE)
ps <- ps[ps$set == "primary" & ps$statistic == "n_fdr05", ]
mod <- c(RNA = "Genes", ATAC = "Regions", motif = "Motifs")
ps <- ps[order(match(ps$modality, names(mod)), match(ps$cell_type, names(lab))), ]
out[["stab:null_counts"]] <- list(
  header = c("Modality", "Cell type", "Grade division", "Median of all divisions",
             "95th percentile", "Divisions at least as extreme", "Empirical P"),
  rows = lapply(seq_len(nrow(ps)), function(i) with(ps[i, ], c(
    mod[[modality]], lab[[cell_type]], as.character(grade_split_value),
    sprintf("%g", null_median), sprintf("%g", null_q95),
    sprintf("%d of %d", n_splits_at_least_as_extreme, n_splits), sprintf("%.2f", empirical_p)))))
# The exact null for Supplementary Figure 19b: one-sidedness of the pathway result, the share of
# significant gene sets in the majority direction, computed from every division.
st <- read.csv(path_tables("permutation_statistics.csv"), stringsAsFactors = FALSE)
st <- st[st$set == "primary" & st$modality == "RNA" & st$statistic == "pct_sets_up_3plus4" &
           !is.na(st$value), ]
pp <- read.csv(path_tables("permutation_partitions.csv"), stringsAsFactors = FALSE)
st$grade <- pp$is_grade_split[match(st$split, pp$split)]
st$one_sided <- abs(st$value - 50) + 50
cts6 <- intersect(names(lab), unique(st$cell_type))
out[["stab:shift_null"]] <- list(
  header = c("Cell type", "Grade division (%)", "Median of all divisions (%)",
             "95th percentile (%)", "Divisions at least as extreme", "Empirical P"),
  rows = lapply(cts6, function(ct) {
    d <- st[st$cell_type == ct, ]; g <- d$one_sided[d$grade]
    k <- sum(d$one_sided >= g - 1e-9)
    c(lab[[ct]], sprintf("%.1f", g), sprintf("%.1f", median(d$one_sided)),
      sprintf("%.1f", quantile(d$one_sided, 0.95)), sprintf("%d of %d", k, nrow(d)),
      sprintf("%.2f", k / nrow(d)))
  }))
# Three decimals below 0.1, so every value quoted in the text reads the same here.
fp <- function(p) ifelse(p < 0.1, sprintf("%.3f", p), sprintf("%.2f", p))
# The quality thresholds applied to each man, all seven, as R/06 read them.
qt <- read.csv(proj_path("config", "qc_thresholds.csv"), stringsAsFactors = FALSE)
qt <- qt[ord(qt$sample_id), ]
gtab <- setNames(grp[s$gleason_group], s$sample_id)
out[["stab:qc_thresholds"]] <- list(
  header = c("Patient", "Grade", "RNA molecules, minimum", "RNA molecules, maximum",
             "Genes detected, minimum", "Mitochondrial reads, maximum (%)",
             "ATAC fragments, minimum", "TSS enrichment, minimum", "Nucleosome signal, maximum"),
  rows = lapply(seq_len(nrow(qt)), function(i) with(qt[i, ], c(
    sample_id, gtab[[sample_id]], num(minimum_rna_counts), num(maximum_rna_counts),
    num(minimum_rna_features), sprintf("%g", maximum_mitochondrial_percent),
    num(minimum_atac_fragments), sprintf("%g", minimum_tss),
    sprintf("%.2f", maximum_nucleosome_signal)))))
stopifnot(!anyNA(unlist(out[["stab:qc_thresholds"]]$rows)))
# Supplementary Figure 10b: significant gene sets by grade and by age alone.
bm <- read.csv(path_tables("pathway_direction_by_model.csv"), stringsAsFactors = FALSE)
bm_g <- bm[bm$ranking == "grade", ]; bm_a <- bm[bm$ranking == "age_only_older_as_3plus4", ]
cts10 <- intersect(names(lab), bm_g$cell_type)
stopifnot(setequal(cts10, bm_a$cell_type))
out[["stab:gene_sets_grade_age"]] <- list(
  header = c("Cell type", "3+4 vs 4+3: significant sets", "Higher in 3+4", "Higher in 4+3",
             "Higher in 3+4 (%)", "Older vs younger: significant sets", "Higher in older",
             "Higher in younger", "Higher in older (%)"),
  rows = lapply(cts10, function(ct) {
    g <- bm_g[bm_g$cell_type == ct, ]; a <- bm_a[bm_a$cell_type == ct, ]
    stopifnot(g$n_up_3plus4 + g$n_up_4plus3 == g$n_sig_sets, a$n_up_3plus4 + a$n_up_4plus3 == a$n_sig_sets)
    c(sub(" [(]KLK3[)]", "", lab[[ct]]), num(g$n_sig_sets), num(g$n_up_3plus4), num(g$n_up_4plus3),
      f1(g$pct_up_3plus4), num(a$n_sig_sets), num(a$n_up_3plus4), num(a$n_up_4plus3), f1(a$pct_up_3plus4))
  }))
# ---- Supplementary Tables 11-14: immune states (Supplementary Figure 14) -----------------
# The criteria are read from the settings the analysis ran on, so the table
# cannot describe rules other than those applied.
cs <- settings$immune_substates
ct_lab <- c(t_cell = "T cells", myeloid = "Myeloid")
# Labels given after the states were fixed, and the canonical genes behind them.
st_lab <- read.csv(proj_path("config", "immune_state_labels.csv"), stringsAsFactors = FALSE)
# Each label's published sources, as citations the docx builder numbers.
# A label with no published match has no sources, and an empty keys string
# would format as the empty citation "[@]". Such a label is descriptive - the
# compartment and the gene that defines the population - so the column says so.
cite <- function(keys) {
  k <- strsplit(keys, ";")[[1]]
  if (!length(k) || all(!nzchar(k))) return("n/a (descriptive name)")
  paste0("[", paste0("@", k, collapse = "; "), "]")
}
st_src <- setNames(vapply(st_lab$sources, cite, ""), st_lab$state)
st_lab <- setNames(st_lab$label, st_lab$state)
canon <- read.csv(path_investigations("immune_substate_canonical_markers.csv"), stringsAsFactors = FALSE)
canon_txt <- vapply(split(canon, canon$state), function(d)
  paste(sprintf("%s %s vs %s", d$gene, sprintf("%.0f", d$percent_detected_state),
                sprintf("%.0f", d$percent_detected_rest)), collapse = "; "), "")
with_label <- function(state) ifelse(state %in% names(st_lab), paste0(st_lab[state], " (", state, ")"), state)
pc0 <- function(x) sprintf("%.0f", 100 * x)
out[["stab:state_criteria"]] <- list(
  header = c("Step", "Criterion", "Rule"),
  rows = list(
    c("Input", "Counts", "DecontX-corrected RNA counts of the T-cell and myeloid nuclei of the ten men"),
    c("Input", "Genes used",
      sprintf("%s most variable genes, excluding mitochondrial, ribosomal and non-immune genes (highest atlas expression outside T, myeloid and B cells)",
              num(cs$n_variable_genes))),
    c("Input", "Alignment", sprintf("Harmony on patient; %d components", cs$n_components)),
    c("Clustering", "Resolution",
      sprintf("Louvain at %s to %s; the resolution with the most clusters passing every criterion below (ties to the lower)",
              min(unlist(cs$resolutions)), max(unlist(cs$resolutions)))),
    c("Population", "Stable",
      sprintf("Median best-match Jaccard >= %.2f over %d reclusterings of %s%% of nuclei",
              cs$stability$min_median_jaccard, cs$stability$n_subsamples, pc0(cs$stability$subsample_fraction))),
    c("Population", "Large enough", sprintf(">= %d nuclei", cs$min_nuclei)),
    c("Population", "Shared across men", sprintf(">= %d men with >= %d nuclei each", cs$min_patients, cs$min_nuclei_per_patient)),
    c("Population", "Not one man's", sprintf("No man supplies more than %s%% of the nuclei", pc0(cs$max_patient_share))),
    c("Population", "Its own markers",
      sprintf(">= %d genes at FDR < %.2f, log2 fold change > %d against the rest of the compartment (paired within man), higher in >= %s%% of the men; mitochondrial and ribosomal genes not counted",
              cs$markers$min_consistent_markers, cs$markers$fdr, cs$markers$min_log2fc, pc0(cs$markers$consistency_fraction))),
    c("Population", "Not doublets or ambient RNA",
      sprintf("<= %s%% of the top 50 markers most expressed outside the immune compartments", pc0(cs$max_non_immune_marker_fraction))),
    c("Population", "Robust",
      sprintf("Recovered (Jaccard >= %.1f at any resolution) in >= %s%% of reruns with another seed, %s components or %s variable genes, and in >= %s%% of reruns leaving out each man",
              cs$robustness$recovered_jaccard, pc0(cs$robustness$min_fraction_recovered),
              paste(cs$robustness$n_components, collapse = " or "), paste(num(unlist(cs$robustness$n_variable_genes)), collapse = " or "),
              pc0(cs$robustness$min_fraction_recovered))),
    c("Description", "Name", sprintf("The population's top %d markers, skipping unannotated transcripts", cs$markers$n_name_genes)),
    c("Description", "Closest published population",
      sprintf("Hypergeometric overlap of the markers with published populations (FDR < %.2f); describes a population, never decides one", cs$annotation_fdr)),
    c("Description", "Chromatin support", "Accessibility over the markers higher in the population than in the rest, in each man (sign test P < 0.05); reported, not required"),
    c("Comparison", "Grade",
      sprintf("Each man's share of his compartment's nuclei; exact test over the 126 divisions of the ten men, Benjamini-Hochberg within compartment; %s%% interval by inverting the exact test",
              pc0(cs$ci_level))),
    # External replication is a property of the state, so it belongs with the
    # criteria rather than in a table of its own; the per-state result follows.
    c("External", "Found in an independent cohort",
      "The population's markers scored across the tumor cells of an independent prostate cohort; the published label expected to score highest was fixed before scoring, from the markers alone")))

# Each state against that external test, appended to the same table so the
# criteria and the result of applying them are read together.
ext_val <- read.csv(path_investigations("state_external_validation.csv"), stringsAsFactors = FALSE)
ext_val <- ext_val[order(-ext_val$auc_expected_vs_rest), ]
out[["stab:state_criteria"]]$rows <- c(
  out[["stab:state_criteria"]]$rows,
  lapply(seq_len(nrow(ext_val)), function(i) {
    r <- ext_val[i, ]
    c("External result", with_label(r$state),
      sprintf("%s %s (AUC %.2f%s)",
              ifelse(r$top_label_is_expected, "Highest in", "Not highest in; highest in"),
              r$top_scoring_label, r$auc_expected_vs_rest,
              ifelse(isTRUE(r$robust_here), "", "; population not reproducible here")))
  }))
# Every cluster at the chosen resolution and what became of it.
cl <- read.csv(path_investigations("immune_substate_clusters.csv"), stringsAsFactors = FALSE)
cl <- cl[cl$chosen_resolution, ]
rb <- read.csv(path_investigations("immune_substate_robustness_summary.csv"), stringsAsFactors = FALSE)
fail_lab <- c(stability = "unstable", size = "too few nuclei", patients = "too few men",
              one_man = "mostly one man", markers = "too few markers", other_lineage = "doublets or ambient RNA")
cl$outcome <- ifelse(cl$passes,
  ifelse(cl$state_name %in% rb$state[!rb$robust], "Unassigned: not robust", paste("Population:", with_label(cl$state_name))),
  paste("Unassigned:", vapply(strsplit(cl$fails, ";"), function(f) paste(fail_lab[f], collapse = ", "), "")))
stopifnot(all(unlist(strsplit(cl$fails[!cl$passes], ";")) %in% names(fail_lab)))
cl <- cl[order(match(cl$cell_type, names(ct_lab)), -cl$n_nuclei), ]
out[["stab:immune_clusters"]] <- list(
  header = c("Cells", "Cluster", "Nuclei", "Men", "Largest one-man share (%)", "Stability (Jaccard)",
             "Consistent markers", "Non-immune markers (%)", "Outcome"),
  rows = lapply(seq_len(nrow(cl)), function(i) with(cl[i, ], c(
    ct_lab[[cell_type]], cluster, num(n_nuclei), n_patients, pc0(largest_patient_share),
    sprintf("%.2f", median_jaccard), n_consistent_markers,
    ifelse(is.na(non_immune_marker_fraction), "n/a", pc0(non_immune_marker_fraction)), outcome))))
# The states: definition, robustness and markers.
df <- read.csv(path_investigations("immune_substate_definitions.csv"), stringsAsFactors = FALSE)
df <- merge(df, rb, by = c("cell_type", "state"))
df <- df[order(match(df$cell_type, names(ct_lab)), -df$robust, -df$n_nuclei), ]
# Readable names of the published states a state can be described by.
pub_lab <- c(naive_central_memory = "Naive or central memory T", cd8_effector_memory_gzmk = "CD8 effector memory (GZMK)",
  cd8_cytotoxic_effector = "CD8 cytotoxic effector", exhausted_dysfunctional = "Exhausted T",
  regulatory = "Regulatory T", tissue_resident_memory = "Tissue-resident memory T",
  th17_mait = "Th17 or MAIT", follicular_helper = "Follicular helper T", nk = "NK", gamma_delta = "Gamma-delta T",
  proliferating = "Proliferating", interferon_stimulated = "Interferon-stimulated",
  stress_heat_shock = "Stress or heat shock", lipid_associated_trem2 = "Lipid-associated (TREM2)",
  resident_folr2 = "Resident macrophage (FOLR2)", c1q_macrophage = "C1Q macrophage", spp1_macrophage = "SPP1 macrophage",
  antigen_presenting_mhcii = "Antigen-presenting (MHC class II)", classical_monocyte = "Classical monocyte",
  nonclassical_monocyte = "Non-classical monocyte", inflammatory_il1b = "Inflammatory (IL1B)",
  cdc1 = "cDC1", cdc2 = "cDC2", mature_regulatory_dc = "Mature regulatory DC", plasmacytoid_dc = "Plasmacytoid DC",
  mast = "Mast")
stopifnot(all(unlist(lapply(cs$annotation_reference, names)) %in% names(pub_lab)))
n_set <- length(cs$robustness$seeds) + length(cs$robustness$n_components) + length(cs$robustness$n_variable_genes)
out[["stab:immune_states"]] <- list(
  header = c("Cells", "Population", "Label", "Nuclei", "Men", "Stability", "Recovered: settings",
             "Recovered: without each man", "Robust", "Chromatin", "Closest published population",
             "Canonical genes, % of nuclei (population vs rest of compartment)", "Label sources", "Top markers"),
  rows = lapply(seq_len(nrow(df)), function(i) with(df[i, ], c(
    ct_lab[[cell_type]], state, ifelse(state %in% names(st_lab), st_lab[state], "None (not robust)"),
    num(n_nuclei), n_patients, sprintf("%.2f", median_jaccard),
    sprintf("%d of %d", round(fraction_recovered_settings * n_set), n_set),
    sprintf("%d of 10", round(fraction_recovered_leave_one_out * 10)),
    ifelse(robust, "Yes", "No"), ifelse(chromatin_support == "supported", "Supported", "Not supported"),
    ifelse(is.na(closest_published_state), "None", pub_lab[[closest_published_state]]),
    ifelse(state %in% names(canon_txt), canon_txt[state], "n/a"),
    ifelse(state %in% names(st_src), st_src[state], "n/a"),
    paste(head(grep(cs$markers$name_skip_pattern, strsplit(top_markers, ";")[[1]], value = TRUE,
                    invert = TRUE), 10), collapse = ", ")))))
# The grade comparison of every state, the one that is not robust included.
gt14 <- read.csv(path_investigations("immune_substate_grade_tests.csv"), stringsAsFactors = FALSE)
gt14 <- merge(gt14, rb[, c("cell_type", "state", "robust")], by = c("cell_type", "state"))
gt14 <- gt14[order(match(gt14$cell_type, names(ct_lab)), -gt14$robust, gt14$empirical_p), ]
pp <- function(x) sprintf("%+.1f", 100 * x)
out[["stab:immune_state_tests"]] <- list(
  header = c("Cells", "Population", "Robust", "3+4 mean share (%)", "4+3 mean share (%)",
             "Difference, points [95% interval]", "P", "FDR", "P, men with >= 20 nuclei",
             "P, adjusted for age and stage"),
  rows = lapply(seq_len(nrow(gt14)), function(i) with(gt14[i, ], c(
    ct_lab[[cell_type]], with_label(state), ifelse(robust, "Yes", "No"), f1(100 * mean_3plus4), f1(100 * mean_4plus3),
    sprintf("%s [%s to %s]", pp(difference_4plus3_minus_3plus4), pp(ci_low), pp(ci_high)),
    fp(empirical_p), fp(fdr_within_compartment), fp(empirical_p_sensitivity), fp(age_stage_adjusted_p)))))
stopifnot(!anyNA(unlist(out[["stab:immune_state_tests"]]$rows)), !anyNA(unlist(out[["stab:immune_states"]]$rows)))
# ---- Supplementary Table 16: tissue states (Supplementary Figure 18) ----------------------
# Found by the rules of Supplementary Table 11 (tissue_states in the settings
# repeats them), so only what differs is tabulated: every state of the three
# compartments, its label and evidence, robustness and the grade comparison.
ts <- settings$tissue_states
tct_lab <- c(luminal_epithelial_KLK3 = "Luminal epithelium", fibroblast = "Fibroblasts and mural cells",
             endothelial = "Endothelium")
stopifnot(setequal(names(tct_lab), ts$compartments))
tlab <- read.csv(proj_path("config", ts$labels_file), stringsAsFactors = FALSE)
tcanon <- read.csv(path_investigations("tissue_state_canonical_markers.csv"), stringsAsFactors = FALSE)
tcanon_txt <- vapply(split(tcanon, tcanon$state), function(d)
  paste(sprintf("%s %s vs %s", d$gene, sprintf("%.0f", d$percent_detected_state),
                sprintf("%.0f", d$percent_detected_rest)), collapse = "; "), "")
tdf <- read.csv(path_investigations("tissue_state_definitions.csv"), stringsAsFactors = FALSE)
tdf <- merge(tdf, read.csv(path_investigations("tissue_state_robustness_summary.csv"), stringsAsFactors = FALSE),
             by = c("cell_type", "state"))
tdf <- merge(tdf, read.csv(path_investigations("tissue_state_grade_tests.csv"), stringsAsFactors = FALSE)[,
               c("cell_type", "state", "difference_4plus3_minus_3plus4", "ci_low", "ci_high", "empirical_p",
                 "fdr_within_compartment")], by = c("cell_type", "state"))
stopifnot(all(tlab$state %in% tdf$state[tdf$robust]))
tdf <- tdf[order(match(tdf$cell_type, names(tct_lab)), -tdf$robust, -tdf$n_nuclei), ]
tn_set <- length(ts$robustness$seeds) + length(ts$robustness$n_components) + length(ts$robustness$n_variable_genes)
out[["stab:tissue_states"]] <- list(
  header = c("Cells", "Population", "Label", "Nuclei", "Men", "Recovered: settings", "Recovered: without each man",
             "Robust", "Canonical genes, % of nuclei (population vs rest of compartment)", "Label sources",
             "Difference, points [95% interval]", "P", "FDR"),
  rows = lapply(seq_len(nrow(tdf)), function(i) with(tdf[i, ], {
    k <- match(state, tlab$state)
    c(tct_lab[[cell_type]], state,
      if (!is.na(k)) tlab$label[k] else if (robust) "None (no supported label)" else "None (not robust)",
      num(n_nuclei), n_patients,
      sprintf("%d of %d", round(fraction_recovered_settings * tn_set), tn_set),
      sprintf("%d of 10", round(fraction_recovered_leave_one_out * 10)),
      ifelse(robust, "Yes", "No"),
      ifelse(state %in% names(tcanon_txt), tcanon_txt[state], "n/a"),
      if (!is.na(k)) cite(tlab$sources[k]) else "n/a",
      sprintf("%s [%s to %s]", pp(difference_4plus3_minus_3plus4), pp(ci_low), pp(ci_high)),
      fp(empirical_p), fp(fdr_within_compartment)) })))
stopifnot(!anyNA(unlist(out[["stab:tissue_states"]]$rows)))
# Supplementary Table 15: the named signatures of Supplementary Figure 19d.
SIG_LABEL <- c(AGING_UP = "Aging up", AGING_DN = "Aging down", HYPOXIA = "Hypoxia",
               UNFOLDED_PROTEIN_RESPONSE = "Unfolded protein response",
               TNFA_SIGNALING_VIA_NFKB = "TNF-alpha signaling via NF-kB", APOPTOSIS = "Apoptosis",
               OXIDATIVE_PHOSPHORYLATION = "Oxidative phosphorylation")
sgt <- read.csv(path_tables("rna_shift_signatures.csv"), stringsAsFactors = FALSE)
sgt <- sgt[sgt$ranking == "grade", ]
sgt$sig <- SIG_LABEL[sub("^HALLMARK_|^DEMAGALHAES_", "", sgt$signature)]
stopifnot(!anyNA(sgt$sig))
sgt <- sgt[order(match(sgt$sig, SIG_LABEL), match(sgt$cell_type, names(lab))), ]
out[["stab:signatures"]] <- list(
  header = c("Signature", "Cell type", "Genes", "NES (4+3 vs 3+4)", "P", "FDR"),
  rows = lapply(seq_len(nrow(sgt)), function(i) with(sgt[i, ], c(
    sig, sub(" [(]KLK3[)]", "", lab[[cell_type]]), size, sprintf("%+.2f", NES), fp(pval),
    fp(padj_within_ranking)))))
# Figure 6: the grade contrast and the candidate genes against outcome (R/43).
# Only the Gleason 7 stratum, which is the contrast this paper makes; the other
# strata and the descriptive race subgroups stay in the results table.
oc <- read.csv(path_tables("candidate_outcome_association.csv"), stringsAsFactors = FALSE)
oc <- oc[oc$stratum == "Gleason 7", ]
oc <- oc[order(oc$external_cohort, match(oc$term_kind, c("grade anchor", "candidate gene",
                                                         "prespecified composite")),
               oc$term, oc$adjustment), ]
out[["stab:outcome"]] <- list(
  header = c("Cohort", "Endpoint", "Term", "Adjustment", "n (events)",
             "Effect (95% CI)", "P, prespecified direction", "FDR"),
  rows = lapply(seq_len(nrow(oc)), function(i) with(oc[i, ], c(
    sub(" [(].*", "", external_cohort), endpoint, term, adjustment,
    if (is.na(n_events)) format(n, big.mark = ",") else sprintf("%d (%d)", n, n_events),
    if (is.na(ci_low)) sprintf("%.3f", effect) else
      sprintf("%.2f (%.2f to %.2f)", effect, ci_low, ci_high),
    fp(p_prespecified_direction),
    # "n/a", not an em-dash: house style has no em-dashes, including in cells.
    if (is.na(fdr_across_genes)) "n/a" else fp(fdr_across_genes)))))

# Every independent cohort in one place. The sizes were scattered across three
# Methods paragraphs, which made "what did each cohort do?" hard to answer from
# the paper. Counts are read from the analyses that used them, not restated.
sv  <- read.csv(path_investigations("state_external_validation.csv"), stringsAsFactors = FALSE)
ekx <- read.csv(path_tables("candidate_region_external_accessibility.csv"), stringsAsFactors = FALSE)
tca <- read.csv(path_tables("candidate_region_tcga_accessibility.csv"), stringsAsFactors = FALSE)
tce <- read.csv(path_tables("candidate_gene_tcga_expression.csv"), stringsAsFactors = FALSE)
exe <- read.csv(path_tables("candidate_gene_external_expression.csv"), stringsAsFactors = FALSE)
chp <- read.csv(path_tables("candidate_region_chip_annotation.csv"), stringsAsFactors = FALSE)
u   <- function(x) { v <- unique(x[!is.na(x)]); stopifnot(length(v) == 1); v }
ex_n <- function(coh, col) u(exe[[col]][exe$external_cohort == coh & exe$stratum == "all men"])
oc_n <- function(col) u(oc[[col]][oc$term_kind == "grade anchor" &
                                  grepl("Long", oc$external_cohort) &
                                  oc$stratum == "Gleason 7" & oc$adjustment == "none"])
# The two CamCap series, on the same Gleason 7 stratum oc_n() uses for Long.
cam_n <- function(coh, col) u(oc[[col]][grepl(coh, oc$external_cohort) &
                                        oc$stratum == "Gleason 7" & oc$adjustment == "none"])
trk <- unique(chp[, c("mark", "n_tracks")])
# The two spatial cohorts. Their tables name the column "cohort", not
# "external_cohort", which is why the accession guard in check_display_items.R
# never noticed they were missing from this table; that guard now reads both.
spg <- read.csv(path_tables("spatial_grade_spot_counts.csv"), stringsAsFactors = FALSE)
spk <- read.csv(path_tables("spatial_kiviaho_spot_counts.csv"), stringsAsFactors = FALSE)
out[["stab:independent_cohorts"]] <- list(
  header = c("Cohort", "Data", "Samples used", "Grade information", "Used for"),
  rows = list(
    c("Hirz 2023 (GSE181294)", "Single-cell RNA",
      sprintf("%s patients, %s cells", u(sv$n_external_tumors),
              num(sv$n_cells_expected[1] + sv$n_cells_other[1])),
      "Not used", "Cell-population validation"),
    c("Eksi 2021 (GSE171559)", "Single-nucleus ATAC",
      sprintf("%d patients (%d pattern 3, %d pattern 4-5)", u(ekx$n_tumors_pattern3) + u(ekx$n_tumors_pattern4_5),
              u(ekx$n_tumors_pattern3), u(ekx$n_tumors_pattern4_5)),
      sprintf("Dominant pattern; %d Gleason 7", u(ekx$n_gleason7_tumors)),
      "Candidate region accessibility"),
    c("TCGA-PRAD (Corces 2018)", "Bulk ATAC",
      sprintf("%d patients (%d pattern 3, %d pattern 4-5)", u(tca$n_tumors_pattern3) + u(tca$n_tumors_pattern4_5),
              u(tca$n_tumors_pattern3), u(tca$n_tumors_pattern4_5)),
      "Dominant pattern", "Candidate region accessibility"),
    c("TCGA-PRAD", "Bulk RNA",
      sprintf("%d patients (%d of 3+4, %d of 4+3; %d Black)", u(tce$n_3plus4) + u(tce$n_4plus3),
              u(tce$n_3plus4), u(tce$n_4plus3), u(tce$n_black)),
      "Patterns recorded separately",
      "Candidate gene expression; progression-free survival"),
    c("Rayford 2021 (GSE169038)", "Expression array",
      sprintf("%s patients (%s of 3+4, %s of 4+3)",
              num(ex_n("Rayford 2021 (GSE169038)", "n_3plus4") + ex_n("Rayford 2021 (GSE169038)", "n_4plus3")),
              num(ex_n("Rayford 2021 (GSE169038)", "n_3plus4")), num(ex_n("Rayford 2021 (GSE169038)", "n_4plus3"))),
      "Patterns recorded separately", "Candidate gene expression; Decipher risk group"),
    c("Long 2014 (GSE54460)", "Bulk RNA-seq",
      sprintf("%d patients (%d of 3+4, %d of 4+3); %d with follow-up, %d recurrences",
              ex_n("Long 2014 (GSE54460)", "n_3plus4") + ex_n("Long 2014 (GSE54460)", "n_4plus3"),
              ex_n("Long 2014 (GSE54460)", "n_3plus4"), ex_n("Long 2014 (GSE54460)", "n_4plus3"),
              oc_n("n"), oc_n("n_events")),
      "Patterns recorded separately", "Candidate gene expression; biochemical recurrence"),
    c("CamCap Cambridge (GSE70768)", "Expression array",
      sprintf("%d Gleason 7 patients with follow-up, %d recurrences",
              cam_n("Cambridge", "n"), cam_n("Cambridge", "n_events")),
      "Patterns recorded separately", "Biochemical recurrence"),
    c("CamCap Stockholm (GSE70769)", "Expression array",
      sprintf("%d Gleason 7 patients with follow-up, %d recurrences",
              cam_n("Stockholm", "n"), cam_n("Stockholm", "n_events")),
      "Patterns recorded separately", "Biochemical recurrence"),
    c("Baca 2022 (GSE130408)", "ChIP",
      sprintf("%d tracks (%s)", sum(trk$n_tracks),
              paste(sprintf("%d %s", trk$n_tracks, c(AR = "AR", FOXA1 = "FOXA1", H3K27AC = "H3K27ac",
                                                     HOXB13 = "HOXB13")[trk$mark]), collapse = ", ")),
      "Not stratified", "Regulatory annotation"),
    # Both spatial cohorts. A table called "The independent cohorts" that omits
    # them is the first thing a reader checks against the spatial figure.
    # Units are sections and prostates, not men, so they are stated as such.
    c("Erickson 2022 (Mendeley Data)", "Visium spatial",
      sprintf("%d sections, 1 prostate", length(unique(spg$section))),
      "Per-spot consensus grade, two pathologists",
      "Candidate gene across annotated grade"),
    c("Kiviaho 2024 (GSE278936)", "Visium spatial",
      sprintf("%d tumors, %d sections, %s annotated spots",
              length(unique(spk$section)), length(unique(spk$section)),
              num(sum(spk$n_spots))),
      "Per-spot grade annotated for this study",
      "Candidate gene in tumor against benign")))

# ---- where each table is built from -----------------------------------------
# What the legend's "(from ...)" note must say. Declared beside the tables so the
# two cannot drift apart: check_display_items.R fails if a legend names anything
# else, and the loop below fails if a path is not real or is never opened here.
# Eight of these notes had gone wrong before this list existed - Table 1 cited
# the raw metadata rather than the table it is built from, and stab:shift_null
# and stab:program_rows cited the wrong results table entirely.
SOURCE_OF <- list(
  "tab:cohort"                 = "results/tables/cohort_patient_characteristics.csv",
  "tab:candidate_regions"      = c("results/tables/robust_differential_peaks.csv",
                                   "results/tables/candidate_region_rna_concordance.csv"),
  "stab:qc_thresholds"         = "config/qc_thresholds.csv",
  "stab:atlas_composition"     = "results/tables/cell_type_annotation.csv",
  "stab:state_criteria"        = c("config/analysis_settings.yml",
                                   "config/immune_state_labels.csv",
                                   "results/investigations/state_external_validation.csv"),
  "stab:immune_states"         = c("results/investigations/immune_substate_definitions.csv",
                                   "results/investigations/immune_substate_canonical_markers.csv"),
  "stab:immune_clusters"       = c("results/investigations/immune_substate_clusters.csv",
                                   "results/investigations/immune_substate_robustness_summary.csv"),
  "stab:tissue_states"         = c("config/tissue_state_labels.csv",
                                   "results/investigations/tissue_state_definitions.csv",
                                   "results/investigations/tissue_state_canonical_markers.csv",
                                   "results/investigations/tissue_state_robustness_summary.csv",
                                   "results/investigations/tissue_state_grade_tests.csv"),
  "stab:immune_state_tests"    = "results/investigations/immune_substate_grade_tests.csv",
  "stab:null_counts"           = "results/tables/permutation_summary.csv",
  "stab:shift_corrections"     = c("results/investigations/decontamination_comparison.csv",
                                   "results/investigations/depth_matched_comparison.csv",
                                   "results/tables/pathway_direction_by_model.csv"),
  "stab:shift_null"            = c("results/tables/permutation_statistics.csv",
                                   "results/tables/permutation_partitions.csv"),
  "stab:gene_sets_grade_age"   = "results/tables/pathway_direction_by_model.csv",
  "stab:signatures"            = "results/tables/rna_shift_signatures.csv",
  "stab:outcome"               = "results/tables/candidate_outcome_association.csv",
  "stab:independent_cohorts"   = c("results/tables/spatial_grade_spot_counts.csv",
                                   "results/tables/spatial_kiviaho_spot_counts.csv",
                                   "results/investigations/state_external_validation.csv",
                                   "results/tables/candidate_region_external_accessibility.csv",
                                   "results/tables/candidate_region_tcga_accessibility.csv",
                                   "results/tables/candidate_gene_tcga_expression.csv",
                                   "results/tables/candidate_gene_external_expression.csv",
                                   "results/tables/candidate_outcome_association.csv",
                                   "results/tables/candidate_region_chip_annotation.csv"))

# A declared path must be real, and must be one this script opens - either named
# in it, or named in the settings it reads (the two state label files are reached
# through settings$*$labels_file, so their names never appear here as literals).
.opened <- paste(c(readLines(proj_path("R", "36_export_manuscript_tables.R"), warn = FALSE),
                   readLines(proj_path("config", "analysis_settings.yml"), warn = FALSE)),
                 collapse = "\n")
for (.i in names(SOURCE_OF)) for (.p in SOURCE_OF[[.i]]) {
  if (!file.exists(proj_path(.p)))
    stop("source declared for ", .i, " does not exist: ", .p, call. = FALSE)
  if (!grepl(basename(.p), .opened, fixed = TRUE))
    stop("source declared for ", .i, " is never opened here: ", .p, call. = FALSE)
}

# In the order of the registry, which is the order of the paper; every table is
# there, and nothing else.
ids <- display_items()$id[display_items()$kind %in% c("table", "supplementary_table")]
stopifnot(setequal(names(out), ids), setequal(names(SOURCE_OF), ids))
out <- out[ids]
# The source travels with the table, so the checker compares the legend against
# what the table was actually built from rather than against a second list.
for (.i in ids) out[[.i]]$source <- SOURCE_OF[[.i]]

jsonlite::write_json(out, proj_path("manuscript", "tools", "tables.json"), pretty = TRUE)
message("Wrote manuscript/tools/tables.json: ",
        paste(names(out), vapply(out, function(t) length(t$rows), 1L), collapse = ", "))
