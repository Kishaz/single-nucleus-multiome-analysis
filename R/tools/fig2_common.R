# =============================================================================
# fig2_common.R — names and constants shared by every Figure 2 panel
#
# Author:        Samuel Mwamburi
# Last reviewed: 2026-10-27
#
# WHY THE chr10 PEAK IS LABELLED "ADIRF"
#   The region is annotated in the tables by the genes that sit under it
#   (candidate_region_patient_values gives "ADIRF-AS1;MMRN2;RP11-96C23.15"),
#   and the concordance table happens to carry ADIRF-AS1 because that
#   transcript had the smaller P. ADIRF is the gene the locus is named for and
#   the one that is actually expressed: in our own luminal pseudobulk it sits
#   at logCPM 5.31 against 0.97 for the antisense transcript, roughly twenty
#   times the abundance, and it moves the same way by nearly the same amount
#   (logFC -3.20 vs -3.92). The external cohorts measure ADIRF, not the
#   antisense. So every panel says ADIRF.
#
#   ONE EXCEPTION, and it matters: a panel that plots the transcript WE
#   measured must name the transcript we measured. Where a number comes from
#   the ADIRF-AS1 row - the accessibility-versus-expression correlation of
#   0.842 the draft reports is one - the label stays ADIRF-AS1, because
#   relabelling it would state that a different transcript was quantified.
#   Use adirf_label() to make that choice explicit at the point of use.
# =============================================================================

# TYPE SIZE. One knob for the whole figure.
#
# Figure 2 is authored at about twice the page and reduced when it is placed,
# so its type lands smaller than it is drawn: the page scale is the placed
# width over FIG_W in R/56_build_candidate_region_figure.R. Every panel
# multiplies the PT_ sizes by this before drawing, so raising it here raises
# the type of all six panels together and nothing else moves.
#
# It was 1.65, which put the tick labels near 8 pt on the page. The figure now
# matches the page's shape as well (see SIZE in R/56), and at 1.80 the tick
# labels land near 9.8 pt, the smallest label near 7.4 pt, with the type one
# clear step larger and the drawing correspondingly tighter. Raising it further
# starts to crowd panel c, whose gene track has the least slack.
#
# build_fig2_partition.R keeps its own 1.65: it draws a supplementary panel on
# its own canvas and is not reduced the same way.
FIG2_BOOST <- 1.80

HERO_PEAK <- "chr10-86971048-86971548"
HERO_GENE <- "ADIRF"

#' Display name for a candidate region, by peak.
#' The locus is named for ADIRF; everything else keeps its own gene symbol.
peak_gene_label <- function(peak, fallback) {
  out <- fallback
  out[peak == HERO_PEAK] <- HERO_GENE
  out
}

#' Name for a measurement of the transcript, where the transcript matters.
#' what = "locus" for chromatin and for the external cohorts' ADIRF;
#' what = "antisense" for a value computed from our ADIRF-AS1 row.
adirf_label <- function(what = c("locus", "antisense")) {
  switch(match.arg(what), locus = "ADIRF", antisense = "ADIRF-AS1")
}
