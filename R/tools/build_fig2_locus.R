# =============================================================================
# build_fig2_locus.R — Figure 2c: the ADIRF locus, 3+4 against 4+3
#
# Purpose:          The hero panel. Depth-normalized ATAC coverage over the
#                   ADIRF locus in luminal nuclei, one track per grade, with
#                   the gene model and the common peak set beneath and the
#                   differential peak accented.
# Inputs:           results/_objects/multiome_final.rds (ATAC assay, fragments)
#                   results/tracks/common_peak_set.rds
#                   results/tables/robust_differential_peaks.csv
# Outputs:          results/figures/panels/fig2c_locus.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-27
#
# This panel is Figure 5 (fig:candidate_regions) panel (c). Its file name comes from the registry
# via panel_file(), so the figure can be renumbered by reordering
# config/display_items.csv and nothing here has to change.

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
source(file.path(.r, "R", "tools", "fig2_common.R"))
FIG_ID <- "fig:candidate_regions"   # this figure replaces R/35's Figure 5
suppressPackageStartupMessages({
  library(dplyr); library(Seurat); library(Signac); library(GenomicRanges)
  library(IRanges); library(Rsamtools); library(ggplot2); library(patchwork); library(ggtext)
})

# Type, raised to Figure 2's size. Two things make this panel unlike the rest.
#
#   WHERE it is raised. theme_publication() and the helpers borrowed from R/35
#   are closures over globalenv, so they read the PT_ globals from THERE, not
#   from this script's frame. A local assign() works only while this file runs
#   at top level; captured by build_figure2.R it left panel c's type at the
#   raw 10 pt against 16.5 px everywhere else in the figure. The globals are
#   raised in globalenv and put back by restore_pt_globals() as soon as the
#   panel exists - they must NOT stay raised, or a builder that runs after this
#   one computes its own sizes from an already-raised PT_BASE and prints at
#   twice the boost.
#
#   BY HOW MUCH. Every other panel is authored at PT x BOOST/PANEL_TYPE_SCALE
#   and then scaled back down by save_panel's scale_panel_type(). That scaling
#   cannot reach inside a wrap_elements(), and locus_panel() returns one, so
#   this panel is raised by BOOST alone and lands at the same printed size.
BOOST <- FIG2_BOOST   # set in fig2_common.R, for all six panels at once
TYPE  <- BOOST / PANEL_TYPE_SCALE      # kept for the panel's own explicit sizes
PT_GLOBALS <- c("PT_BASE", "PT_ANNOT", "PT_AXIS_TEXT", "PT_AXIS_TITLE")
.pt_saved  <- mget(PT_GLOBALS, envir = globalenv())
restore_pt_globals <- function() list2env(.pt_saved, envir = globalenv())
for (.nm in PT_GLOBALS)
  assign(.nm, .pt_saved[[.nm]] * BOOST, envir = globalenv())

PRIMARY_COHORT <- settings$cohorts$primary
obj <- readRDS(path_results("_objects", "multiome_final.rds"))
DefaultAssay(obj) <- "ATAC"
obj <- obj[, obj$in_discovery_cohort]
peaks_all <- readRDS(path_results("tracks", "common_peak_set.rds"))
annot <- Annotation(obj[["ATAC"]])

# ---- borrow the track helpers from R/35, rather than restate them ----------
WANT <- c("FLANK", "NBIN", "region_coverage", "gene_track", "peak_track", "locus_panel")
# The helpers land in THIS environment, named, rather than in globalenv():
#   - globalenv() would make the borrowed closures blind to `sel` below as soon
#     as the script is run anywhere but the top level, e.g. captured by
#     build_figure2.R, which failed with "object 'sel' not found";
#   - bare exists() reads parent.frame(), so vapply(WANT, exists, logical(1))
#     silently reported every helper missing inside a function. Naming the
#     environment makes the check mean what it says wherever this runs.
BORROW_ENV <- environment()
for (.e in parse(file.path(.r, "R", "35_build_figures.R")))
  if (is.call(.e) && length(.e) >= 3 && as.character(.e[[1]]) %in% c("<-", "=") &&
      is.name(.e[[2]]) && as.character(.e[[2]]) %in% WANT)
    eval(.e, envir = BORROW_ENV)
missing <- WANT[!vapply(WANT, exists, logical(1), envir = BORROW_ENV, inherits = FALSE)]
stopifnot("R/35 no longer defines the track helpers this panel borrows" = !length(missing))

# gene_track() used to override axis.text.y wholesale and so dropped the right
# margin theme_bw gives it: the gene names butted against the panel and the
# left end of a gene's own intron line touched its last glyph (ADIRF-AS1 by
# 1.4 pt). That was fixed in R/35 itself, where every figure drawing a gene
# track gets it, so nothing is overridden here. The checkers are what hold it:
# a regression shows up as "labels crossed by a line".

# ---- just the one locus ----------------------------------------------------
sel <- read.csv(path_tables("robust_differential_peaks.csv"), stringsAsFactors = FALSE) |>
  filter(peak == HERO_PEAK)
stopifnot("the ADIRF region is not in robust_differential_peaks.csv" = nrow(sel) == 1)
sel$assigned_gene <- HERO_GENE          # the locus is named for the expressed gene
message("    locus: ", sel$peak, "  ", sel$cell_type, "  ", sel$assigned_gene)

gv    <- setNames(as.character(obj$gleason_group), colnames(obj))
gcols <- pal_gleason()[c("gleason_3plus4", "gleason_4plus3")]
p <- locus_panel(1, gv, gcols)
stopifnot("locus_panel returned nothing" = !is.null(p))

save_panel(p, panel_file(FIG_ID, "c", "locus"), width_mm = 172, height_mm = 124,
           max_width_mm = 200, max_height_mm = 160)
restore_pt_globals()   # see the note on PT_GLOBALS above: leaving them raised
                       # double-boosts every builder that runs after this one
