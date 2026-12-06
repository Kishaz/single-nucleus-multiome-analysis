# =============================================================================
# 46_validate_candidates_spatial.R
#
# Purpose:          ADIRF by pathologist-annotated grade within one prostate,
#                   in situ, and whether its fall is part of a 10q23 deletion
#                   or specific to the locus; then the same locus in a second,
#                   independently profiled and independently annotated spatial
#                   cohort, where the comparison available is tumor against
#                   benign rather than grade against grade.
# Inputs:           data/validation/erickson2022_svw96g68dv/<section>/
#                     filtered_feature_bc_matrix.h5
#                     <section>_Final_Consensus_Annotations.csv
#                   data/validation/kiviaho2024_GSE278936/
#                     spots/<section>_spots.csv
#                   annotations/kiviaho2024_GSE278936/
#                     spot_annotations.csv  (made for this study)
# Outputs:          results/tables/spatial_grade_spot_counts.csv
#                   results/tables/spatial_candidate_expression.csv
#                   results/tables/spatial_candidate_contrasts.csv
#                   results/tables/spatial_10q23_neighbors.csv
#                   results/tables/spatial_kiviaho_spot_counts.csv
#                   results/tables/spatial_kiviaho_adirf.csv
#                   results/tables/spatial_cohort_depth.csv
# Statistical unit: spot (contrasts); section x label (expression)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-15
#
# WHY
#   Every other test of this locus is on dissociated nuclei or bulk tissue, so
#   none of them sees which glands lose ADIRF. Erickson et al. annotated every
#   55-um Visium spot of one prostate to a consensus of two pathologists, which
#   makes grade a label on tissue rather than a property of a patient. It also
#   carries the 10q23 neighborhood, so the deletion question R/45 asks of our
#   own nuclei can be asked again of someone else's tissue.
#
# METHOD
#   Six sections of Patient 1. Spots with at least 500 UMI and one of the four
#   kept labels: Benign, GG1 (pattern 3 only), GG2 (3+4), GG4 (pattern 4,
#   nearly all cribriform). Per spot, log2(counts per 10,000 + 1) for ADIRF and
#   KLK3, and three scores as the mean of per-gene z-scores across all kept
#   spots: HALLMARK_ANDROGEN_RESPONSE, epithelial (KRT8, KRT18, EPCAM) and
#   smooth muscle (ACTA2, MYH11, DES, CNN1, TAGLN).
#
#   Contrasts are ordinary least squares on spots with the epithelial and
#   smooth-muscle scores as covariates, because a 55-um spot mixes glands with
#   stroma and stroma expresses ADIRF. Within-section contrasts carry the
#   evidence; a contrast pooled across sections also carries section as a
#   factor. A contrast where one label occupies only one section is NOT
#   ESTIMABLE once section is in the model, and is dropped rather than
#   reported: that is why there is no pooled GG4 against GG1 row.
#
#   For the 10q23 question, pseudobulk counts per 10,000 for 21 genes in
#   chromosomal order across the region, by label within each section, against
#   the benign glands of the same section. A deletion lowers the neighbors
#   together; an event at the locus does not.
#
# LIMITS
#   ONE patient. Spots are not independent, so no P value here is inferential
#   and all are marked descriptive. Labels are Grade Groups of regions, not of
#   individual glands, and GG2 regions contain both patterns. GG1 and GG4 never
#   share a section, so pattern 3 and pattern 4 are never compared side by side
#   within one section; the within-section evidence is GG2 against GG4. The GG1
#   focus is a separate tumor lacking the 8p and 16q losses of every other
#   clone, so GG1 against GG4 compares two unrelated foci. ADIRF-AS1 is not
#   captured by 3' polyA Visium, so only the sense gene is measured.
#
# PORTED FROM
#   Grants/DuBose_2026/analysis/erickson_gleason/02_adirf_by_grade.py (plan
#   fixed in its header before any expression value was read, 2026-10-07) and
#   03_posthoc_10q23_neighbors.py (post hoc, added after the ADIRF result).
#   Checked value for value against both before this step was added: the 13
#   section x label cells, all 92 neighbor ratios and the 36 estimable
#   contrasts all reproduce.
#
#   TWO DELIBERATE DIFFERENCES. The source reported GG4 against GG1 pooled
#   across sections; that contrast is not estimable, because GG1 appears only
#   in H1_2 and GG4 never does, and it came out as 5e11. It is dropped here.
#   The source also ran four pooled contrasts but five per section; GG2 against
#   Benign is added to the pooled set so that the two are the same, which is
#   estimable and within the ordering the source's plan prespecified.
#
#   The ratio to benign is given twice because the proposal's figure and its
#   written results used different conventions: log2_ratio_to_benign carries
#   the pseudocount, log2_ratio_to_benign_unshrunk is the plain ratio and is
#   what the figure plotted.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({
  library(dplyr); library(Matrix); library(hdf5r); library(msigdbr)
})

DATA     <- path_validation("erickson2022_svw96g68dv")
MIN_UMI  <- 500L
MIN_SPOTS <- 20L          # a section x label cell smaller than this is not reported
PSEUDO   <- 0.05          # on counts per 10,000, for the ratio to benign

# "GG4 Cribriform" is pattern 4 and is 4,575 of the 4,605 GG4 spots; it is
# folded in rather than reported apart. Every other label is dropped.
LABEL_MAP <- c(Benign = "Benign", GG1 = "GG1", GG2 = "GG2",
               GG4 = "GG4", `GG4 Cribriform` = "GG4")
LABELS <- c("Benign", "GG1", "GG2", "GG4")

EPITHELIAL   <- c("KRT8", "KRT18", "EPCAM")
SMOOTHMUSCLE <- c("ACTA2", "MYH11", "DES", "CNN1", "TAGLN")
AR_RESPONSE  <- local({
  h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  sort(unique(h$gene_symbol[h$gs_name == "HALLMARK_ANDROGEN_RESPONSE"]))
})
SCORES <- list(AR_response = AR_RESPONSE, epithelial = EPITHELIAL,
               smooth_muscle = SMOOTHMUSCLE)

# 10q23 in chromosomal order with ADIRF in the middle, then the off-locus
# controls.
#
# MSMB was removed on 2026-10-20: it is not a null control. Analysis E measured
# it falling 3.177 log2 in tumor epithelium, further than ADIRF itself, which
# is what a secretory luminal gene does when the luminal programme is lost.
# Standing in a list labeled "control" it would read as a gene expected not to
# move, and a reader comparing it with ADIRF would draw the opposite conclusion
# to the right one. That it falls is a real observation about the luminal
# programme and is kept in the history at commit 84e0c41; it is not evidence
# about the locus, which is what these controls are for.
# Corrected on 2026-10-20: the last four were not in chromosomal order. The list
# read ... RNLS, LIPA, IFIT3, FAS, ACTA2 while the coordinates run RNLS 88.27,
# ACTA2 88.94, FAS 88.99, LIPA 89.21, IFIT3 89.33, so Figure 7c presented four
# genes out of order on an axis that says they are ordered. The first seventeen
# were right. Nothing about the result changes - all four sit over a megabase
# from ADIRF - but the axis now means what it claims.
#
# hg38 start, Mb, from EnsDb.Hsapiens.v86 via gene_ranges_hg38(): GRID1 85.60,
# WAPL 86.44, OPN4 86.66, LDB3 86.67, BMPR1A 86.76, MMRN2 86.94, SNCG 86.96,
# ADIRF 86.97, GLUD1 87.05, SHLD2 87.09, NUTM2D 87.36, MINPP1 87.51,
# PAPSS2 87.66, ATAD1 87.75, KLLN 87.86, PTEN 87.86, RNLS 88.27, ACTA2 88.94,
# FAS 88.99, LIPA 89.21, IFIT3 89.33. SHLD2 is FAM35A in that annotation.
NEIGHBORS <- c("GRID1", "WAPL", "OPN4", "LDB3", "BMPR1A", "MMRN2", "SNCG",
                "ADIRF", "GLUD1", "SHLD2", "NUTM2D", "MINPP1", "PAPSS2",
                "ATAD1", "KLLN", "PTEN", "RNLS", "ACTA2", "FAS", "LIPA", "IFIT3")
CONTROLS   <- c("KLK3", "KRT8", "AMACR")
MIN_BENIGN <- 0.15        # a gene below this in benign glands is not ratioed

# ---- read the sections ------------------------------------------------------
read_section <- function(sec) {
  h5  <- file.path(DATA, sec, "filtered_feature_bc_matrix.h5")
  ann <- file.path(DATA, sec, paste0(sec, "_Final_Consensus_Annotations.csv"))
  f <- hdf5r::H5File$new(h5, mode = "r"); on.exit(f$close_all())
  m <- f[["matrix"]]
  counts <- Matrix::sparseMatrix(i = m[["indices"]]$read() + 1L,
                                 p = m[["indptr"]]$read(),
                                 x = as.numeric(m[["data"]]$read()),
                                 dims = m[["shape"]]$read(),
                                 dimnames = list(m[["features"]][["name"]]$read(),
                                                 m[["barcodes"]]$read()),
                                 index1 = TRUE)
  a <- read.csv(ann, stringsAsFactors = FALSE)
  list(counts = counts, label = setNames(unname(LABEL_MAP[a$Final_Annotations]), a$Barcode))
}

sections <- sort(list.dirs(DATA, full.names = FALSE, recursive = FALSE))
spots <- list(); pseudo <- list()
for (sec in sections) {
  s <- read_section(sec)
  umi <- Matrix::colSums(s$counts)
  lab <- unname(s$label[colnames(s$counts)])
  keep <- umi >= MIN_UMI & !is.na(lab)
  cpm4 <- Matrix::t(Matrix::t(s$counts) / pmax(umi, 1)) * 1e4   # counts per 10,000

  genes <- sort(unique(c("ADIRF", "KLK3", unlist(SCORES, use.names = FALSE))))
  genes <- intersect(genes, rownames(s$counts))
  d <- as.data.frame(as.matrix(Matrix::t(log2(cpm4[genes, keep, drop = FALSE] + 1))))
  d$section <- sec; d$label <- lab[keep]; d$umi <- umi[keep]
  d$ADIRF_counts <- as.numeric(s$counts["ADIRF", keep])
  spots[[sec]] <- d

  # pseudobulk for the neighbor question: summed counts over the spots of a
  # label, as a share of their total, per 10,000
  for (L in LABELS) {
    i <- which(keep & lab == L)
    if (length(i) < MIN_SPOTS) next
    g <- intersect(c(NEIGHBORS, CONTROLS), rownames(s$counts))
    pseudo[[paste(sec, L)]] <- data.frame(
      section = sec, label = L, n_spots = length(i), gene = g,
      cp10k = as.numeric(Matrix::rowSums(s$counts[g, i, drop = FALSE])) /
              sum(umi[i]) * 1e4,
      stringsAsFactors = FALSE)
  }
  message("  ", sec, ": ", sum(keep), " spots kept of ", length(umi))
}
M <- dplyr::bind_rows(spots)

# scores are z-scored across every kept spot of every section, as one pool
for (k in names(SCORES)) {
  g <- intersect(SCORES[[k]], names(M))
  g <- g[vapply(g, function(x) stats::sd(M[[x]]) > 0, logical(1))]
  M[[k]] <- rowMeans(scale(M[, g, drop = FALSE]))
}
M$label <- factor(M$label, levels = LABELS)

# ---- how many spots of each label, in which section -------------------------
counts_tbl <- M |>
  dplyr::count(section, label, name = "n_spots") |>
  dplyr::mutate(label = as.character(label)) |>
  dplyr::arrange(section, label)

# ---- expression by section and label ----------------------------------------
expression_tbl <- M |>
  dplyr::group_by(section, label) |>
  dplyr::summarise(n_spots = dplyr::n(),
                   dplyr::across(c(ADIRF, KLK3, AR_response, epithelial, smooth_muscle),
                                 \(x) round(mean(x), 3)),
                   adirf_detected_pct = round(100 * mean(ADIRF_counts > 0), 1),
                   .groups = "drop") |>
  dplyr::filter(n_spots >= MIN_SPOTS) |>
  dplyr::mutate(label = as.character(label))

# ---- contrasts --------------------------------------------------------------
# A contrast is reported only where both labels have enough spots AND the term
# is estimable: with section in the model, a label confined to one section
# cannot be separated from that section.
contrast_one <- function(d, hi, lo, y, where) {
  d <- d[d$label %in% c(hi, lo), ]
  if (!nrow(d)) return(NULL)
  d$is_hi <- as.integer(d$label == hi)
  n_hi <- sum(d$is_hi); n_lo <- nrow(d) - n_hi
  if (min(n_hi, n_lo) < MIN_SPOTS) return(NULL)
  pooled <- where == "all sections" && dplyr::n_distinct(d$section) > 1
  if (pooled && any(tapply(d$is_hi, d$section, function(v) length(unique(v))) == 1 &
                    tapply(d$is_hi, d$section, length) > 0) &&
      dplyr::n_distinct(d$section[d$is_hi == 1]) +
      dplyr::n_distinct(d$section[d$is_hi == 0]) ==
      dplyr::n_distinct(d$section)) {
    # no section holds both labels: is_hi is a relabeling of section
    return(NULL)
  }
  form <- stats::as.formula(paste(y, "~ is_hi + epithelial + smooth_muscle",
                                  if (pooled) "+ factor(section)" else ""))
  fit <- stats::lm(form, data = d)
  if (is.na(stats::coef(fit)[["is_hi"]])) return(NULL)
  sdy <- stats::sd(M[[y]])
  data.frame(measure = y, contrast = paste(hi, "vs", lo), where = where,
             n_hi = n_hi, n_lo = n_lo,
             diff_sd = round((mean(d[[y]][d$is_hi == 1]) - mean(d[[y]][d$is_hi == 0])) / sdy, 3),
             diff_sd_adjusted = round(stats::coef(fit)[["is_hi"]] / sdy, 3),
             p_descriptive = signif(summary(fit)$coefficients["is_hi", 4], 3),
             stringsAsFactors = FALSE)
}
PAIRS <- list(c("GG4", "GG1"), c("GG4", "GG2"), c("GG2", "Benign"),
              c("GG1", "Benign"), c("GG4", "Benign"))
contrasts_tbl <- dplyr::bind_rows(lapply(c("ADIRF", "AR_response", "KLK3"), function(y)
  dplyr::bind_rows(
    lapply(PAIRS, function(p) contrast_one(M, p[1], p[2], y, "all sections")),
    lapply(sections, function(s)
      dplyr::bind_rows(lapply(PAIRS, function(p)
        contrast_one(M[M$section == s, ], p[1], p[2], y, s)))))))

# ---- 10q23 neighbors against the benign glands of the same section ---------
P <- dplyr::bind_rows(pseudo)
benign <- P |> dplyr::filter(label == "Benign") |>
  dplyr::select(section, gene, benign_cp10k = cp10k)
neighbors_tbl <- P |>
  dplyr::filter(label != "Benign") |>
  dplyr::inner_join(benign, by = c("section", "gene")) |>
  dplyr::filter(benign_cp10k > MIN_BENIGN) |>
  dplyr::mutate(
    gene_order = match(gene, c(NEIGHBORS, CONTROLS)),
    role = ifelse(gene %in% CONTROLS, "luminal control", "10q23"),
    cp10k = round(cp10k, 3), benign_cp10k = round(benign_cp10k, 3),
    log2_ratio_to_benign = round(log2((cp10k + PSEUDO) / (benign_cp10k + PSEUDO)), 3),
    log2_ratio_to_benign_unshrunk =
      ifelse(cp10k > 0, round(log2(cp10k / benign_cp10k), 3), NA_real_)) |>
  dplyr::arrange(section, label, gene_order) |>
  dplyr::select(section, label, n_spots, gene, gene_order, role, cp10k,
                benign_cp10k, log2_ratio_to_benign, log2_ratio_to_benign_unshrunk)

# ---- write ------------------------------------------------------------------
spec <- register_analysis(
  analysis_id = "SPATIAL_candidate_grade",
  cohort = "erickson2022_patient1",
  comparison = "pathologist-annotated grade group within one prostate",
  cell_population = "Visium spots, 55 um, about 5-10 cells",
  method = paste0(
    "Erickson et al. 2022 (doi:10.17632/svw96g68dv.5), six sections of one ",
    "prostate, every spot annotated to a consensus by two pathologists. Spots with ",
    ">= ", MIN_UMI, " UMI and a label of Benign, GG1, GG2 or GG4 (GG4 Cribriform folded ",
    "into GG4). Per spot log2(counts per 10,000 + 1); scores are the mean of per-gene ",
    "z-scores over all kept spots. Contrasts are least squares on spots with the ",
    "epithelial and smooth-muscle scores as covariates, and section as a factor when ",
    "pooled; a contrast whose labels never share a section is not estimable and is not ",
    "reported. Neighbor ratios are pseudobulk counts per 10,000 against the benign ",
    "glands of the same section, pseudocount ", PSEUDO),
  model = "lm(y ~ label + epithelial + smooth_muscle [+ section])",
  covariates = "epithelial score; smooth-muscle score; section",
  inference = "descriptive",
  notes = paste0("ONE patient; spots are not independent, so every P value is ",
                 "descriptive. GG1 and GG4 never share a section and the GG1 focus is a ",
                 "separate clone, so pattern 3 and pattern 4 are not compared within a ",
                 "section. ADIRF-AS1 is not captured by 3' polyA Visium."))

write_result_table(counts_tbl, "spatial_grade_spot_counts", spec,
                   software_packages = c("hdf5r", "Matrix"))
write_result_table(expression_tbl, "spatial_candidate_expression", spec,
                   software_packages = c("hdf5r", "Matrix", "msigdbr"))
write_result_table(contrasts_tbl, "spatial_candidate_contrasts", spec,
                   software_packages = c("hdf5r", "Matrix", "msigdbr"))
write_result_table(neighbors_tbl, "spatial_10q23_neighbors", spec,
                   software_packages = c("hdf5r", "Matrix"))

message("spatial validation: ", nrow(M), " spots over ", length(sections), " sections; ",
        nrow(contrasts_tbl), " contrasts, ", nrow(neighbors_tbl), " neighbor ratios")

# =============================================================================
# SECOND SPATIAL COHORT: Kiviaho et al. 2024, GSE278936
#
# WHY A SECOND COHORT IS HERE AND NOT IN A SCRIPT OF ITS OWN
#   This script is "the locus in annotated tissue". A second annotated cohort
#   is the same question asked of different tissue, and splitting it into
#   another script would let the two drift in their spot filter, their
#   smooth-muscle adjustment or their tumour vocabulary. It gets its own
#   analysis_id because the cohort and the annotation are different, and its
#   own tables because the two cohorts answer different questions: Erickson
#   carries grade groups 1, 2 and 4 within one prostate, this one carries
#   tumour against benign in three prostates.
#
# WHAT THE ANNOTATION IS, AND WHOSE IT IS
#   The deposit carries no per-spot pathology. Every spot used here was
#   annotated FOR THIS STUDY, across the whole of each section, by one
#   uropathologist reading the hematoxylin and eosin image alone, blinded to
#   section identity and with no expression data visible. The annotation is
#   ours; the tissue and the sequencing are theirs.
#
# WHAT IT CANNOT DO
#   The whole-section annotation returned no pure pattern-3 area in any
#   section. Grade groups 2 and 3 are mixtures of patterns by definition, so
#   this cohort speaks to tumour against benign and NOT to 3+4 against 4+3.
#   The counts table below is what makes that checkable rather than asserted.
# =============================================================================

KIV_DIR      <- path_validation("kiviaho2024_GSE278936")
KIV_SECTIONS <- c("TRNA_14", "TRNA_1", "TRNA_2")
KIV_MIN_SIDE <- 10L   # spots needed on each side before a section is modelled

# The tumour vocabulary is READ from the one file that defines it, the way R/52
# reads the neighbour list from here, so the maps and this table cannot disagree
# about what counts as tumour.
KIV_TUMOR_CLASSES <- local({
  f <- proj_path("R", "tools", "spatial_map_core.R")
  for (e in parse(f))
    if (is.call(e) && length(e) >= 2 && is.name(e[[1]]) &&
        as.character(e[[1]]) %in% c("<-", "=") && identical(e[[2]], as.name("KIV_TUMOUR")))
      return(eval(e[[3]]))
  stop("spatial_map_core.R no longer defines KIV_TUMOUR")
})

kiv_spots <- do.call(rbind, lapply(KIV_SECTIONS, function(s) {
  sp <- read.csv(file.path(KIV_DIR, "spots", paste0(s, "_spots.csv")),
                 stringsAsFactors = FALSE)
  sp[sp$in_tissue == 1 & sp$total_umi >= MIN_UMI, ]
}))
kiv_ann <- read.csv(path_annotations("kiviaho2024_GSE278936", "spot_annotations.csv"),
                    stringsAsFactors = FALSE)
K <- merge(kiv_spots, kiv_ann[, c("section", "barcode", "class")],
           by = c("section", "barcode"))
stopifnot("the staged Kiviaho sections changed" =
            setequal(unique(K$section), KIV_SECTIONS),
          "a Kiviaho class is outside the vocabulary" =
            all(K$class %in% c("Benign", KIV_TUMOR_CLASSES)))

# ADIRF is expressed in smooth muscle as well as epithelium, so a contrast
# between two epithelial compartments holds muscle content constant or it
# measures how much stroma each region happens to contain. Three markers,
# averaged, is the same adjustment the Erickson contrasts make with a score.
K$muscle <- (K$acta2_per10k + K$tagln_per10k + K$myl9_per10k) / 3
K$la     <- log2(K$adirf_per10k + 1)
K$lmus   <- log2(K$muscle + 1)
K$grp    <- factor(ifelse(K$class == "Benign", "Benign", "Tumor"),
                   levels = c("Benign", "Tumor"))

# ---- counts, so "no pattern 3" is checkable --------------------------------
kiv_counts_tbl <- as.data.frame(table(section = K$section, class = K$class),
                                stringsAsFactors = FALSE)
names(kiv_counts_tbl)[3] <- "n_spots"
kiv_counts_tbl <- kiv_counts_tbl[kiv_counts_tbl$n_spots > 0, ]
kiv_counts_tbl$pattern <- ifelse(
  kiv_counts_tbl$class == "Benign", "benign",
  ifelse(kiv_counts_tbl$class %in% c("GG1", "Pattern 3"), "pattern 3 only",
         ifelse(kiv_counts_tbl$class %in% c("GG4", "GG4 Cribriform", "Pattern 4"),
                "pattern 4 only", "mixture of patterns")))
kiv_counts_tbl <- kiv_counts_tbl[order(kiv_counts_tbl$section, kiv_counts_tbl$class), ]
row.names(kiv_counts_tbl) <- NULL

# ---- tumour against benign, within section ---------------------------------
kiv_fit <- function(x) {
  nb <- sum(x$grp == "Benign"); nt <- sum(x$grp == "Tumor")
  med <- function(i) round(median(x$adirf_per10k[i]), 3)
  base <- data.frame(section = x$section[1], n_benign = nb, n_tumor = nt,
                     median_umi = median(x$total_umi),
                     median_adirf_benign = med(x$grp == "Benign"),
                     median_adirf_tumor  = med(x$grp == "Tumor"),
                     zero_frac_benign = round(mean(x$adirf_per10k[x$grp == "Benign"] == 0), 3),
                     zero_frac_tumor  = round(mean(x$adirf_per10k[x$grp == "Tumor"] == 0), 3),
                     stringsAsFactors = FALSE)
  # A section with no benign epithelium has nothing to compare its tumour
  # against. It is reported as not estimable rather than dropped: dropping it
  # would make the cohort a selection of the sections that answered.
  if (nb < KIV_MIN_SIDE || nt < KIV_MIN_SIDE)
    return(cbind(base, estimable = FALSE, log2_diff_adjusted = NA_real_,
                 fold_vs_benign = NA_real_, fold_lo = NA_real_, fold_hi = NA_real_))
  co <- summary(lm(la ~ lmus + grp, data = x))$coefficients["grpTumor", ]
  cbind(base, estimable = TRUE,
        log2_diff_adjusted = round(co[1], 3),
        fold_vs_benign = round(2^co[1], 3),
        fold_lo = round(2^(co[1] - 1.96 * co[2]), 3),
        fold_hi = round(2^(co[1] + 1.96 * co[2]), 3))
}
kiv_tbl <- do.call(rbind, lapply(KIV_SECTIONS, function(s) kiv_fit(K[K$section == s, ])))
row.names(kiv_tbl) <- NULL

# ---- depth, because the obvious objection is that this cohort is shallower --
# It is not: the median spot here carries MORE unique molecules than in
# Erickson, so a lower ADIRF here cannot be read as a depth artifact.
# `dataset`, not `cohort`: write_result_table() stamps a provenance column named
# cohort on every row, so a column of that name here is silently overwritten by
# the spec's cohort and both rows came out labelled kiviaho.
kiv_depth_tbl <- rbind(
  data.frame(dataset = "erickson2022_svw96g68dv", n_sections = length(sections),
             n_spots = nrow(M), median_umi = median(M$umi),
             median_adirf_benign = round(median(2^M$ADIRF[M$label == "Benign"] - 1), 3),
             median_adirf_tumor  = round(median(2^M$ADIRF[M$label != "Benign"] - 1), 3),
             stringsAsFactors = FALSE),
  data.frame(dataset = "kiviaho2024_GSE278936", n_sections = length(KIV_SECTIONS),
             n_spots = nrow(K), median_umi = median(K$total_umi),
             median_adirf_benign = round(median(K$adirf_per10k[K$grp == "Benign"]), 3),
             median_adirf_tumor  = round(median(K$adirf_per10k[K$grp == "Tumor"]), 3),
             stringsAsFactors = FALSE))

kiv_spec <- register_analysis(
  analysis_id = "SPATIAL_second_cohort_tumor_benign",
  cohort = "kiviaho2024_GSE278936",
  comparison = "annotated tumor against annotated benign within section",
  cell_population = "Visium spots, 55 um, about 5-10 cells",
  method = paste0(
    "Kiviaho et al. 2024 (GSE278936), three treatment-naive primary prostate ",
    "tumors. The deposit carries no per-spot pathology: every spot was annotated ",
    "for this study across the whole of each section by one uropathologist from ",
    "the hematoxylin and eosin image alone, blinded to section identity and with ",
    "no expression data visible. Spots with >= ", MIN_UMI, " UMI and an annotation. ",
    "Tumor is every annotated grade-group class; benign is annotated benign gland. ",
    "Per spot log2(counts per 10,000 + 1) for ADIRF against log2 of the mean of ",
    "ACTA2, TAGLN and MYL9 counts per 10,000, by least squares within section. ",
    "A section with fewer than ", KIV_MIN_SIDE, " spots on either side is reported ",
    "as not estimable rather than dropped"),
  model = "lm(log2(ADIRF + 1) ~ log2(smooth_muscle + 1) + group), within section",
  covariates = "smooth-muscle content",
  inference = "descriptive",
  notes = paste0("Spots within a section are not independent, so these are ",
                 "descriptive. The whole-section annotation returned no pure ",
                 "pattern-3 area, and grade groups 2 and 3 are mixtures of patterns ",
                 "by definition, so this cohort does not test 3+4 against 4+3."))

write_result_table(kiv_counts_tbl, "spatial_kiviaho_spot_counts", kiv_spec)
write_result_table(kiv_tbl, "spatial_kiviaho_adirf", kiv_spec)
write_result_table(kiv_depth_tbl, "spatial_cohort_depth", kiv_spec)

message("second spatial cohort: ", nrow(K), " annotated spots over ",
        length(KIV_SECTIONS), " sections; ", sum(kiv_tbl$estimable),
        " sections estimable")
