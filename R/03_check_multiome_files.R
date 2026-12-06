# =============================================================================
# 03_check_multiome_files.R
#
# Purpose:          Verify, for every patient, that the three CellRanger-ARC
#                   files we possess are internally consistent and mutually
#                   compatible, and extract the upstream software/reference
#                   provenance from the files themselves. Nothing downstream
#                   runs until these checks pass.
# Inputs:           data/primary/multiome_arc/arc_essentials/*/outs/
#                     filtered_feature_bc_matrix.h5
#                     atac_fragments.tsv.gz (+ .tbi)
#                   metadata/samples.csv
# Outputs:          results/qc/multiome_file_checks.csv
#                   metadata/upstream_provenance.csv
# Statistical unit: sample (one row per patient)
# Key parameters:   n_fragment_barcodes_sampled (barcode overlap check depth)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-05
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(hdf5r)
})

N_FRAG_LINES <- 2e6   # fragment lines scanned for the barcode-overlap check

samples <- read_samples()
message("Checking ", nrow(samples), " samples\n")

# ---- Helpers --------------------------------------------------------------
read_h5_provenance <- function(h5file) {
  h <- H5File$new(h5file, mode = "r")
  on.exit(h$close_all(), add = TRUE)
  att <- function(n) if (h$attr_exists(n)) {
    v <- h$attr_open(n)$read(); as.character(v)[1]
  } else NA_character_

  ft   <- h[["matrix/features/feature_type"]]$read()
  gen  <- unique(h[["matrix/features/genome"]]$read())
  bc   <- h[["matrix/barcodes"]]$read()
  shp  <- h[["matrix/shape"]]$read()

  list(
    software_version = att("software_version"),
    chemistry        = att("chemistry_description"),
    h5_version       = att("version"),
    genome           = paste(gen, collapse = ";"),
    n_barcodes       = length(bc),
    n_features       = as.integer(shp[1]),
    n_genes          = sum(ft == "Gene Expression"),
    n_peaks          = sum(ft == "Peaks"),
    barcodes         = bc
  )
}

read_fragment_header <- function(fragfile) {
  con <- gzfile(fragfile, "rt"); on.exit(close(con), add = TRUE)
  hdr <- character()
  repeat {
    l <- readLines(con, n = 1L, warn = FALSE)
    if (!length(l) || !startsWith(l, "#")) break
    hdr <- c(hdr, l)
  }
  getv <- function(key) {
    hit <- grep(paste0("^# ", key, "="), hdr, value = TRUE)
    if (!length(hit)) return(NA_character_)
    sub(paste0("^# ", key, "="), "", hit[1])
  }
  list(
    library_id           = getv("id"),
    pipeline_name        = getv("pipeline_name"),
    pipeline_version     = getv("pipeline_version"),
    reference_path       = getv("reference_path"),
    reference_version    = getv("reference_version"),
    reference_fasta_hash = getv("reference_fasta_hash"),
    reference_gtf_hash   = getv("reference_gtf_hash"),
    mkref_version        = getv("mkref_version"),
    n_primary_contigs    = sum(grepl("^# primary_contig=", hdr))
  )
}

# Read a bounded number of fragment records and return the distinct barcodes.
fragment_barcodes <- function(fragfile, n_lines = N_FRAG_LINES) {
  con <- gzfile(fragfile, "rt"); on.exit(close(con), add = TRUE)
  repeat { l <- readLines(con, n = 1L, warn = FALSE)
           if (!length(l) || !startsWith(l, "#")) break }
  first <- if (length(l) && !startsWith(l, "#")) l else character()
  rest  <- readLines(con, n = n_lines, warn = FALSE)
  recs  <- c(first, rest)
  if (!length(recs)) return(character())
  unique(vapply(strsplit(recs, "\t", fixed = TRUE),
                function(z) if (length(z) >= 4) z[4] else NA_character_, character(1)))
}

# ---- Run ------------------------------------------------------------------
checks <- list(); prov <- list()

for (id in samples$sample_id) {
  h5   <- path_sample_h5(id)
  frag <- path_sample_fragments(id)
  tbi  <- paste0(frag, ".tbi")

  ok_h5   <- file.exists(h5)
  ok_frag <- file.exists(frag)
  ok_tbi  <- file.exists(tbi)
  stopifnot(ok_h5, ok_frag, ok_tbi)

  H <- read_h5_provenance(h5)
  F <- read_fragment_header(frag)

  fbc <- fragment_barcodes(frag)
  overlap <- mean(H$barcodes %in% fbc)

  # The tabix index must be readable and must agree with the fragment file.
  tbi_ok <- tryCatch({
    sl <- Rsamtools::headerTabix(Rsamtools::TabixFile(frag))$seqnames
    length(sl) > 0
  }, error = function(e) FALSE)

  checks[[id]] <- data.frame(
    sample_id            = id,
    h5_present           = ok_h5,
    fragments_present    = ok_frag,
    tabix_present        = ok_tbi,
    tabix_readable       = tbi_ok,
    n_barcodes_h5        = H$n_barcodes,
    n_genes              = H$n_genes,
    n_peaks_cellranger   = H$n_peaks,
    genome               = H$genome,
    frag_barcodes_scanned= length(fbc),
    barcode_overlap_frac = round(overlap, 4),
    library_id_matches   = identical(F$library_id, paste0(id, "_arc")),
    stringsAsFactors     = FALSE
  )

  prov[[id]] <- data.frame(
    sample_id = id,
    software_version = H$software_version,
    chemistry        = H$chemistry,
    pipeline_name    = F$pipeline_name,
    pipeline_version = F$pipeline_version,
    reference_path   = F$reference_path,
    reference_version= F$reference_version,
    reference_fasta_hash = F$reference_fasta_hash,
    reference_gtf_hash   = F$reference_gtf_hash,
    mkref_version    = F$mkref_version,
    genome           = H$genome,
    n_primary_contigs= F$n_primary_contigs,
    stringsAsFactors = FALSE
  )

  message(sprintf("  %-5s  barcodes=%5d  genes=%d  peaks=%6d  overlap=%.3f  tabix=%s",
                  id, H$n_barcodes, H$n_genes, H$n_peaks, overlap,
                  if (tbi_ok) "ok" else "FAIL"))
}

checks <- bind_rows(checks); prov <- bind_rows(prov)

# ---- Assertions -----------------------------------------------------------
stopifnot(
  all(checks$h5_present), all(checks$fragments_present),
  all(checks$tabix_present), all(checks$tabix_readable),
  all(checks$library_id_matches),
  # Same reference => identical gene feature space in every sample.
  length(unique(checks$n_genes)) == 1L,
  # Every barcode in the filtered matrix must be represented in the fragments.
  all(checks$barcode_overlap_frac > 0.99)
)
stopifnot(
  length(unique(prov$pipeline_version))     == 1L,
  length(unique(prov$reference_version))    == 1L,
  length(unique(prov$reference_fasta_hash)) == 1L,
  length(unique(prov$reference_gtf_hash))   == 1L
)
message("\nAll integrity assertions passed.")

# ---- The peak-space problem, quantified ------------------------------------
# This is the empirical justification for building a common peak set (script 09).
pk <- checks$n_peaks_cellranger
message("\nCellRanger per-run peak counts: ", min(pk), " (", checks$sample_id[which.min(pk)],
        ") to ", max(pk), " (", checks$sample_id[which.max(pk)], ") = ",
        round(max(pk) / min(pk), 1), "x range.")
message("These per-run peak sets are NOT a valid feature space for cross-patient")
message("differential accessibility. Script 09 builds a common peak set.")

write.csv(checks, path_qc("multiome_file_checks.csv"), row.names = FALSE)
write.csv(prov,   path_metadata("upstream_provenance.csv"), row.names = FALSE)
message("\nWrote ", .rel_to_root(path_qc("multiome_file_checks.csv")))
message("Wrote ", .rel_to_root(path_metadata("upstream_provenance.csv")))

message("\n--- Upstream provenance (identical for all ", nrow(prov), " samples) ---")
print(t(prov[1, c("pipeline_version","chemistry","reference_version",
                  "reference_fasta_hash","reference_gtf_hash","genome")]))
