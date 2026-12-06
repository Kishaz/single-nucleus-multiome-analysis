# =============================================================================
# fetch_prostate_chip_signal.R — read tumor ChIP-seq signal at the candidate
#                                regions from GSE130408, once
#
# Purpose:          Annotate the differential regions with H3K27ac, AR, FOXA1
#                   and HOXB13 signal in 76 primary prostate tumor tracks
#                   (GEO GSE130408; the publication GEO links to the series is
#                   Baca et al., Nat Genet 2022), without downloading them.
# Inputs:           results/tables/robust_differential_peaks.csv (the regions)
#                   data/validation/ucsc/hg38ToHg19.over.chain.gz
#                   76 remote bigWig files on the NCBI GEO FTP (hg19)
# Outputs:          data/validation/GSE130408/candidate_region_signal.tsv
#                   data/validation/GSE130408/candidate_region_signal.prov.json
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-17
#
# WHY A TOOL, NOT A PIPELINE STEP
#   The pipeline must never depend on the network. This reads only the bytes
#   covering the queried regions (bigWig range requests; no track is stored) and
#   writes a small local table, which R/28 reads. R/28 refuses the table if its
#   regions are not the current candidates, so a stale fetch cannot be used.
#
# WHAT IS MEASURED, PER TRACK
#   Mean signal over each candidate region (lifted to hg19), and over two
#   reference sets shared by all tracks: 400 promoters and 400 non-promoter
#   regions, both drawn from the cohort's own common peak set. A promoter region
#   is judged against promoters, since promoters carry H3K27ac as a class.
#
#   THE REFERENCES ARE ACCESSIBLE REGIONS, NOT RANDOM ONES
#   The promoter reference used to be 100 promoters sampled from all genes.
#   Most gene promoters are closed in prostate, while every candidate is a peak
#   called in this tissue, so that comparison asked whether an active promoter
#   looks more marked than a typical inactive one - which it does, for every
#   mark, regardless of biology. Against promoters that are open here, the
#   counts above the 95th percentile fall from 5/6 to 3/6 for AR and from 4/6
#   to 1/6 for H3K27ac, and LNPEP stops meeting the regulatory-candidate rule.
#   The distal reference was already drawn from the peak set; the promoter one
#   now matches it. 400 rather than 100 so a percentile point is worth 0.25%.
#
# RUNNING IT
#   Rscript R/tools/fetch_prostate_chip_signal.R
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))
suppressPackageStartupMessages({
  library(rtracklayer); library(GenomicRanges); library(parallel)
})

OUT <- path_validation("GSE130408")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
# import.chain() cannot read gzip, so the chain is decompressed to a temp file.
chain_file <- tempfile(fileext = ".chain")
writeLines(readLines(gzfile(path_validation("ucsc", "hg38ToHg19.over.chain.gz"))), chain_file)
chain <- import.chain(chain_file)

# ---- Regions ------------------------------------------------------------------------
rob <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE)
cand38 <- GRanges(rob$chr, IRanges(rob$start, rob$end), region = rob$peak,
                  cell_type = rob$cell_type, context = rob$genomic_context)
lift <- function(gr) {
  l <- liftOver(gr, chain)
  ok <- lengths(l) > 0
  out <- unlist(range(l[ok]))
  mcols(out) <- mcols(gr)[ok, , drop = FALSE]
  out
}
cand19 <- lift(cand38)
stopifnot("every candidate lifts to hg19" = length(cand19) == length(cand38))

N_REF <- 400
set.seed(PROJECT_SEED)
common <- readRDS(path_results("tracks", "common_peak_set.rds"))
all_prom <- GenomicRanges::promoters(gene_ranges_hg38(), upstream = 2000, downstream = 200)
prom38 <- all_prom[as.character(seqnames(all_prom)) %in% paste0("chr", 1:22)]
# Accessible in this cohort, which is what every candidate is by construction.
prom38 <- unique(prom38[overlapsAny(prom38, common)])
prom38 <- prom38[sample(length(prom38), N_REF)]
prom38 <- GenomicRanges::resize(prom38, width = median(width(cand38)), fix = "center")
mcols(prom38) <- data.frame(region = paste0("promoter_", seq_along(prom38)),
                            cell_type = NA, context = "reference_promoter")
far <- common[!overlapsAny(common, all_prom)]
far <- far[as.character(seqnames(far)) %in% paste0("chr", 1:22)]
far <- granges(far[sample(length(far), N_REF)])
mcols(far) <- data.frame(region = paste0("distal_", seq_along(far)),
                         cell_type = NA, context = "reference_distal")
queries <- c(cand19, lift(prom38), lift(far))
message(length(queries), " regions per track (", length(cand19), " candidates)")

# ---- Tracks ----------------------------------------------------------------------------
samples_list <- read.delim(path_validation("GSE130408", "tumor_chip_samples.tsv"),
                           header = FALSE, col.names = c("gsm", "title"))
url_for <- function(gsm, title) {
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/samples/%snnn/%s/suppl/%s_%s.bw",
          substr(gsm, 1, 7), gsm, gsm, title)
}
read_track <- function(i) {
  u <- url_for(samples_list$gsm[i], samples_list$title[i])
  s <- tryCatch(summary(BigWigFile(u), which = queries, type = "mean", defaultValue = 0),
                error = function(e) e)
  if (inherits(s, "error")) {
    return(data.frame(gsm = samples_list$gsm[i], title = samples_list$title[i],
                      region = NA, context = NA, cell_type = NA, mean_signal = NA,
                      error = conditionMessage(s)))
  }
  data.frame(gsm = samples_list$gsm[i], title = samples_list$title[i],
             region = queries$region, context = queries$context,
             cell_type = queries$cell_type, mean_signal = unlist(s)$score, error = NA)
}
res <- do.call(rbind, mclapply(seq_len(nrow(samples_list)), read_track, mc.cores = 6))
res$mark <- toupper(sub("_.*$", "", res$title))
if (any(!is.na(res$error))) {
  message("Tracks that could not be read: ",
          paste(unique(res$title[!is.na(res$error)]), collapse = ", "))
}
write.table(res, file.path(OUT, "candidate_region_signal.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)
jsonlite::write_json(list(
  source = "GEO GSE130408 (linked publication: Baca et al. 2022, doi:10.1038/s41588-022-01168-y), per-sample bigWig, hg19",
  tracks = nrow(samples_list), marks = as.list(table(res$mark[!duplicated(res$gsm)])),
  candidate_regions_hg38 = rob$peak, liftover_chain = "UCSC hg38ToHg19.over.chain.gz",
  reference_sets = "100 random promoters (TSS -2000/+200), 100 random distal common peaks; seed PROJECT_SEED",
  rtracklayer = as.character(packageVersion("rtracklayer")),
  fetched_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
  script = "R/tools/fetch_prostate_chip_signal.R", git_commit = git_commit()),
  file.path(OUT, "candidate_region_signal.prov.json"), auto_unbox = TRUE, pretty = TRUE)
message("Wrote ", .rel_to_root(file.path(OUT, "candidate_region_signal.tsv")))
