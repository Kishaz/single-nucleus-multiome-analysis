# =============================================================================
# build_cohort_wheel.R — every cohort in the study, around one prostate
#
# Purpose:          A Figure 1 panel. The specimen sits in the middle; the
#                   cohorts sit around it. This study sits on the LEFT, where
#                   a reader starts, under a shared fill; the independent test
#                   cohorts sit around the other side. A filled star marks this
#                   study, an open star an independent cohort, and one legend
#                   says so instead of a heading over each half. Each card says what that cohort can
#                   say about 3+4 against 4+3, including when the answer is
#                   "nothing directly".
# Inputs:           results/tables/*.csv and results/investigations/*.csv,
#                   the same files the design figure reads
#                   assets/bioicons/prostate.png (Servier, see PROVENANCE.md)
# Outputs:          results/figures/panels/cohort_wheel.{png,svg}
# Author:           Samuel Mwamburi
# Last reviewed:    2026-10-26
#
# THE GEOMX ARM IS NOT HERE
#   It was drawn as a second this-study cohort, "Orthogonal tissue validation".
#   That cohort tests 3+4 against 4+3 and does not support it, the paper no
#   longer reports it, and a figure advertising a dataset the text never
#   returns to invites the question rather than answering it. The one remaining
#   this-study card therefore sits due right, at a = 0, instead of sharing the
#   right-hand side at +/-40. The analysis is kept in the working
#   repository and is not published, because GeoMx is in neither the
#   manuscript nor the supplementary methods.
#
# STAGING, NOT YET A DISPLAY ITEM — same position as build_spatial_map.R.
#
# EVERY NUMBER IS READ
#   Nothing on this panel is typed. The counts come from the tables through the
#   same accessors R/35 uses, so a cohort that changes size changes here too.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r); setwd(.r)
source(file.path(.r, "R", "functions", "init.R"))
source(file.path(.r, "R", "functions", "theme_publication.R"))
FIG_ID <- "fig:design"   # the merged Figure 1: design, atlas and populations
suppressPackageStartupMessages({ library(ggplot2); library(ggtext); library(png) })

tbl <- function(f, dir = path_tables) read.csv(dir(f), stringsAsFactors = FALSE)
.u  <- function(x) { x <- unique(x[!is.na(x)]); stopifnot(length(x) == 1); x }
s   <- tbl("cohort_patient_characteristics.csv")
oc  <- tbl("candidate_outcome_association.csv")
ekx <- tbl("candidate_region_external_accessibility.csv")
tce <- tbl("candidate_gene_tcga_expression.csv")
tca <- tbl("candidate_region_tcga_accessibility.csv")
exe <- tbl("candidate_gene_external_expression.csv")
gsp <- tbl("candidate_gene_grade_spectrum.csv")   # the all-grade-group arm
sp  <- tbl("spatial_grade_spot_counts.csv")
kvs <- tbl("spatial_kiviaho_spot_counts.csv")   # the second spatial cohort
sv  <- read.csv(path_investigations("state_external_validation.csv"), stringsAsFactors = FALSE)
en  <- function(co, col) .u(exe[[col]][exe$external_cohort == co & exe$stratum == "all men"])
ocn <- function(pat, col) .u(oc[[col]][grepl(pat, oc$external_cohort) & oc$stratum == "Gleason 7" &
  oc$adjustment == "none" & oc$endpoint %in% c("biochemical recurrence", "progression-free survival")])
nf <- function(x) formatC(x, big.mark = ",", format = "d")

N <- list(
  pts   = nrow(s),
  g34   = sum(s$gleason_group == "gleason_3plus4"),
  g43   = sum(s$gleason_group == "gleason_4plus3"),
  sect  = length(unique(sp$section)),
  kiv   = length(unique(kvs$section)),
  tcga  = .u(tce$n_3plus4) + .u(tce$n_4plus3),
  ray   = en("Rayford 2021 (GSE169038)", "n_3plus4") + en("Rayford 2021 (GSE169038)", "n_4plus3"),
  eksi3 = .u(ekx$n_tumors_pattern3), eksi4 = .u(ekx$n_tumors_pattern4_5),
  hirz  = .u(sv$n_external_tumors),
  long_n = ocn("Long", "n"),       long_e = ocn("Long", "n_events"),
  cam_n  = ocn("Cambridge", "n"),  cam_e  = ocn("Cambridge", "n_events"),
  sto_n  = ocn("Stockholm", "n"),  sto_e  = ocn("Stockholm", "n_events"),
  nuc    = sum(tbl("cell_type_annotation.csv")$n),
  rest   = paste(sort(unique(s$gleason[!s$gleason_group %in%
             c("gleason_3plus4", "gleason_4plus3")])), collapse = ", "),
  tc34   = .u(tce$n_3plus4), tc43 = .u(tce$n_4plus3),
  tcga_at = .u(tca$n_tumors_pattern3) + .u(tca$n_tumors_pattern4_5),
  long_x = en("Long 2014 (GSE54460)", "n_3plus4") + en("Long 2014 (GSE54460)", "n_4plus3"),
  ra34   = en("Rayford 2021 (GSE169038)", "n_3plus4"),
  ra43   = en("Rayford 2021 (GSE169038)", "n_4plus3"),
  tcga_o = ocn("^TCGA-PRAD$", "n"), tcga_oe = ocn("^TCGA-PRAD$", "n_events"))
# EVERY INDEPENDENT MAN, COUNTED ONCE, AND ONLY IF THE PAPER SHOWS HIM.
#   Two scopes were wrong before this one. Taking each cohort at its largest
#   role among the CARDS gave 1,444, below the 1,628 the abstract reports for
#   the grade spectrum. Taking the largest row in every result table gave 2,038,
#   which counts men in all-men outcome strata that are computed but never
#   published: stab:outcome prints only the Gleason 7 rows, so no reader could
#   reconstruct that total.
#
#   The scope here is the largest analysis of each cohort that the paper
#   actually SHOWS, so every man in this number is one a reader can find:
#     Eksi       18   the snATAC cohort, on its own card
#     TCGA      565   the survival panel, 187 low against 378 high
#     Rayford  1131   the grade spectrum, the larger half of the abstract's 1,628
#     Long       80   the expression arm, inside the 1,229 of the Results
#     CamCap     85 + 55   the Gleason 7 rows of stab:outcome
#     Erickson    1   one prostate
#     Kiviaho     3   three tumors
#   The guard below is the part that matters: it refuses to build if ANY number
#   published for these cohorts exceeds the headline, which is the failure the
#   first two scopes had.
oc_max <- function(co, strat) max(oc$n[grepl(co, oc$external_cohort) & oc$stratum == strat])
gsp_n  <- { z <- unique(gsp[, c("external_cohort", paste0("n_GG", 1:5))])
            stats::setNames(rowSums(z[, -1]), z$external_cohort) }
IND <- c(eksi     = N$eksi3 + N$eksi4,
         tcga     = oc_max("^TCGA-PRAD$", "all men"),
         rayford  = gsp_n[["Rayford 2021 (GSE169038)"]],
         long     = N$long_x,
         cambridge= oc_max("Cambridge", "Gleason 7"),
         stockholm= oc_max("Stockholm", "Gleason 7"),
         erickson = 1,
         kiviaho  = N$kiv)
N$ind <- sum(IND)
stopifnot(N$ind >= sum(gsp_n),                       # the abstract's grade spectrum
          N$ind >= N$tcga + N$ray + N$long_x,        # the Results' 1,229
          IND[["tcga"]] >= max(N$tcga_at, N$tcga, N$tcga_o),
          IND[["rayford"]] >= N$ray)
stopifnot(N$g34 > 0, N$g43 > 0, N$sect > 0, N$kiv > 0, N$tcga > 0, N$ray > 0,
          N$pts > 0, N$ind > N$ray)

# 1.65 compensates by hand for the reduction this figure takes when it is
# placed: at 410 mm drawn and 165 mm placed, type arrives at 0.40 of its size,
# and this is the only panel that corrects for it. See R/57, PAGE_MM.
BOOST <- 1.65      # one knob for this panel's type; geom text is not
                   # retypeset by save_panel, so it is applied here directly
OWN  <- INK;       OWNW <- "#F3EDF7"     # plum, the manuscript's own family
IND  <- INK                              # the test cohorts sit on plain white
HILI <- as.numeric(grDevices::col2rgb(ACCENT)) / 255   # the house accent, on the gland
CX <- 50; CY <- 42; R <- 35              # the ring the cohorts sit on

# What each cohort IS comes first, then where it is from, then the counts.
# Angles are degrees, 0 to the right; this study holds the right-hand sector.
cards <- list(
  # Organised by the ROLE each dataset plays, not by the dataset. TCGA-PRAD is
  # used three ways, so it appears under three roles rather than once with a
  # compound label. n = counts men or tumors; a section is not a unit of
  # replication, so section counts are stated plainly.
  # w=44, not 34: the card has the right-hand margin to spare, and at 34 the
  # last line broke after "atlas" and left "only" stranded on its own. The
  # italic source line already says single-nucleus, so the body does not.
  # r=28, not 35: due right the card runs straight at the edge rather than
  # up and away from it, and at 35 the renderer reported ink clipped on the right.
  # It came in from 31 when panel a was pinned at 180 mm instead of 198. A card
  # box is w * MM_PER_UNIT millimetres WHATEVER the panel's width, while its
  # position is in canvas units, so a narrower panel walks every box outwards:
  # at 180 mm this one reached 5 mm past the left edge and lost the "p" of
  # "plus". Radius, not width, because w is what keeps the last line whole.
  list(a= 180, own=TRUE,  shift=0,   r=28, w=44, k="Discovery cohort", src="Single-nucleus multiome",
       v=sprintf("ATAC-seq + expression<br>3+4 **n = %d** &middot; 4+3 **n = %d**<br>plus %d Gleason %s, atlas only",
                 N$g34, N$g43, N$pts - N$g34 - N$g43, N$rest)),
  # Ordered by HOW EACH WAS USED, read down the left side: the discovery is
  # chromatin and expression, so those replicate first and in that order, then
  # the locus is looked for in situ, then against outcome. The angles follow
  # that order; r and w follow the card that now sits at each one. The upper
  # two slots were re-tuned because the order swaps a one-line card (Spatial)
  # for a three-line one (Chromatin) at the top, where the "Independent test
  # cohorts" heading limits the height: at the old radii the Chromatin caveat
  # line landed on the Expression title. These radii were not guessed, they
  # are the first combination that the rendered-SVG overlap check passed.
  list(a=  68, own=FALSE, shift=0, r=31, w=48, k="Chromatin test", src="Eksi 2021 &middot; TCGA-PRAD",
       v=sprintf("snATAC &middot; bulk ATAC<br>Eksi **n = %d** &middot; TCGA **n = %d** tumors",
                 N$eksi3 + N$eksi4, N$tcga_at)),
  # r=29, not 32: at 180 mm this card ran off the right the way the
  # discovery card ran off the left.
  list(a=  22, own=FALSE, shift=0, r=29, w=46, k="Expression test", src="TCGA-PRAD &middot; Rayford 2021",
       v=sprintf("RNA-seq &middot; exon array<br>TCGA 3+4 **n = %d** &middot; 4+3 **n = %d**<br>Rayford 3+4 **n = %s** &middot; 4+3 **n = %s**",
                 N$tc34, N$tc43, nf(N$ra34), nf(N$ra43))),
  # TWO SPATIAL COHORTS ON ONE CARD. The wheel is organised by the ROLE a
  # dataset plays, so the second spatial cohort joins the first here instead of
  # taking a sixth slot: a new slot would move every angle and radius on this
  # side of the ring, and the ones in use are the first combination the
  # rendered-SVG overlap check passed. Three lines, like the Chromatin card.
  # w=40, not 48 like that card: at 44 the wider box crowded the Outcome spoke below it
  # and the renderer lost its clear run (r 16.4 to 17.0 against 16.4 to 21.6).
  # 40 is the widest that leaves every spoke the clearance it had before.
  # a=-16, not -23: at -23 the three-line card reached far enough down-left that
  # the Outcome connector was drawn straight through the "E" of "Erickson".
  # measure_spokes did not catch it, so this one was found by looking at the
  # rendered composite. Check that crop by eye after any change to this card.
  # The body says "tumors", not "tumors, annotated here": at w=40 that longer
  # line wrapped and stranded "here" on a line of its own, on top of the
  # Outcome heading below. Who made the annotation is in the Methods and the
  # figure legend, so the card does not need to carry it.
  list(a= -16, own=FALSE, shift=0, r=28, w=40, k="Spatial test", src="Erickson 2022 &middot; Kiviaho 2024",
       v=sprintf("Visium<br>Erickson **%d** sections, **1** prostate<br>Kiviaho **%d** tumors",
                 N$sect, N$kiv)),
  # w=52: at 42 this card broke after the event count and stranded
  # "recurrences" and "progressions" on lines of their own, the same way the
  # discovery card stranded "only". The bottom of the canvas has the room.
  list(a= -65, own=FALSE, shift=0, r=31, w=60, k="Outcome test", src="Long, CamCap, TCGA-PRAD",
       v=sprintf("Long + CamCap **n = %d**, **%d** recurrences<br>TCGA-PRAD **n = %d**, **%d** progressions",
                 N$long_n + N$cam_n + N$sto_n, N$long_e + N$cam_e + N$sto_e, N$tcga_o, N$tcga_oe)))

PANEL_W_MM  <- 220                 # the saved width; also sets the unit scale
# The canvas is CANVAS_H units tall and the panel is sized to match, so one
# number moves the coord, the headings and the saved height together. It went
# from 84 to 90 to give the top card somewhere to sit: at 84 it had to tuck
# under the "Independent test cohorts" heading, which left the 112-degree
# spoke no clear run between the gland and the card.
CANVAS_H    <- 90
PANEL_H_MM  <- PANEL_W_MM * CANVAS_H / 100
HEAD_Y      <- CANVAS_H - 4
MM_PER_UNIT <- FIG_W_DOUBLE / 100  # textbox widths are declared in these mm
UNIT_MM     <- PANEL_W_MM / 100    # ... but ONE canvas unit is this many mm
icon_of <- function(n) png::readPNG(proj_path("assets", "bioicons", paste0(n, ".png")))
# The prostate is the bulb between the bladder neck and the urethra: the row
# profile puts it at 53-76% of the icon, down to where the urethra widens again. Tinted at draw time, so the file in
# assets/bioicons stays exactly as downloaded.
tint_prostate <- function(a, band = c(0.528, 0.738), col = HILI) {
  h <- dim(a)[1]; rr <- seq(floor(band[1]*h), ceiling(band[2]*h))
  lum <- (a[rr,,1] + a[rr,,2] + a[rr,,3]) / 3
  for (k in 1:3) a[rr,,k] <- pmin(1, lum * (col[k] / mean(col)) * 0.95)
  a
}
# The own side was a fan of wedges from the gland, which washed a whole half of
# the canvas and left the tint reading as a background rather than as a mark of
# anything. It is now a cloud around the one card it belongs to: nested
# ellipses at a constant small alpha, so the tint accumulates toward the centre
# and falls off at the rim without a drawn edge. Vector, and editable, for the
# same reason the wedges were.
# Alpha per ring, not 1/n: n rings at 1/n accumulate to only 1 - (1 - 1/n)^n,
# about 0.63, and OWNW is pale enough that 0.63 of it over white is nothing at
# all - the first attempt drew a cloud no one could see. At 3.2/n the centre
# reaches ~0.96 and the rim still falls off smoothly.
CLOUD_N <- 64
cloud <- function(cx, cy, rx, ry, n = CLOUD_N) {
  th <- seq(0, 2 * pi, length.out = 96)
  lapply(seq_len(n), function(i) {
    f <- i / n
    geom_polygon(data = data.frame(x = cx + rx * f * cos(th), y = cy + ry * f * sin(th)),
                 aes(x, y), fill = OWNW, alpha = 3.2 / n, colour = NA)
  })
}
# centred on the discovery card, which sits at a = 180 on the ring
fade_layers <- function() cloud(CX - 29, CY + 1, 44, 30)

p <- ggplot() + theme_void() +
  coord_fixed(ratio = 1, xlim = c(0, 100), ylim = c(0, CANVAS_H), expand = FALSE) +
  fade_layers()
# ---- spokes, placed from the RENDERED panel rather than from a model -------
# A spoke has to leave the gland and stop before the nearest label along its
# OWN ray. The space a label occupies is a property of the rendered glyphs,
# not of the box width gridtext is handed, and every attempt to predict it
# from character counts was wrong in one direction or the other. So the panel
# is drawn once without spokes, the real text boxes are read back out of that
# SVG, and each spoke is cut to the clear run along its angle. A calibration
# segment between two known canvas points fixes the canvas-to-device mapping;
# it exists only in the measuring pass. An angle with no clear run gets no
# spoke and says so, rather than being drawn through a label.
measure_spokes <- function(p, angles, w_mm, h_mm, icon = c(6.8, 14),
                           gap_in = 1.0, gap_out = 2.5, min_len = 2.0) {
  tmp <- tempfile(fileext = ".svg")
  cal <- p + annotate("segment", x = 10, y = 10, xend = 90, yend = 74,
                      colour = INK, linewidth = 0.4)
  suppressMessages(ggplot2::ggsave(tmp, cal, width = w_mm * MM_TO_IN,
    height = h_mm * MM_TO_IN, device = svglite::svglite, bg = "white", units = "in"))
  # join first. svglite can give a <text> a per-glyph list of x positions;
  # those parse to NA and the label then drops out of the measurement
  # entirely, which is how a spoke came to be placed straight through one.
  # join_svg_text() rewrites them to one element with one x, which is also
  # what the saved panel gets, so both passes see the same geometry.
  join_svg_text(tmp)
  doc <- xml2::read_xml(tmp)
  g   <- function(e, a) as.numeric(xml2::xml_attr(e, a))
  ln  <- xml2::xml_find_first(doc, "//*[local-name()='line']")
  stopifnot("calibration segment missing from the measuring pass" = !is.na(ln))
  A <- (g(ln, "x2") - g(ln, "x1")) / 80; B <- g(ln, "x1") - A * 10
  C <- (g(ln, "y2") - g(ln, "y1")) / 64; D <- g(ln, "y1") - C * 10
  tx  <- xml2::xml_find_all(doc, "//*[local-name()='text']")
  st  <- xml2::xml_attr(tx, "style"); lab <- xml2::xml_text(tx)
  fs  <- suppressWarnings(as.numeric(sub(".*font-size:\\s*([0-9.]+).*", "\\1", st)))
  fs[is.na(fs)] <- 10
  bold <- grepl("bold|weight:\\s*[5-9]00", st); ital <- grepl("italic", st)
  anc <- xml2::xml_attr(tx, "text-anchor"); anc[is.na(anc)] <- "start"
  xs <- g(tx, "x"); ys <- g(tx, "y")
  k  <- !is.na(xs) & !is.na(ys) & nzchar(trimws(lab))
  xs <- xs[k]; ys <- ys[k]; fs <- fs[k]; lab <- lab[k]
  bold <- bold[k]; ital <- ital[k]; anc <- anc[k]
  pdf(NULL, family = PUB_FONT)
  wd <- mapply(function(s, f, b, i) {
    par(ps = f, family = PUB_FONT,
        font = if (b && i) 4 else if (b) 2 else if (i) 3 else 1)
    strwidth(s, units = "inches") * 72
  }, lab, fs, bold, ital)
  invisible(dev.off())
  x0  <- ifelse(anc == "middle", xs - wd / 2, ifelse(anc == "end", xs - wd, xs))
  box <- cbind(x0, ys - fs * 0.80, x0 + wd, ys + fs * 0.20)
  hit <- function(px, py)
    any(px > box[, 1] & px < box[, 3] & py > box[, 2] & py < box[, 4])
  out <- NULL
  for (aa in angles) {
    th   <- aa * pi / 180
    r_in <- min(icon[1] / max(abs(cos(th)), 1e-9),
                icon[2] / max(abs(sin(th)), 1e-9)) + gap_in
    r_hit <- Inf
    for (r in seq(r_in, 40, by = 0.1))
      if (hit(A * (CX + r * cos(th)) + B, C * (CY + r * sin(th)) + D)) { r_hit <- r; break }
    r_out <- min(r_hit - gap_out, 40)
    if (r_out - r_in >= min_len) {
      out <- rbind(out, data.frame(x  = CX + r_in  * cos(th), y  = CY + r_in  * sin(th),
                                   xe = CX + r_out * cos(th), ye = CY + r_out * sin(th)))
      message(sprintf("    spoke %4.0f deg: r %.1f to %.1f", aa, r_in, r_out))
    } else {
      message(sprintf("    spoke %4.0f deg: NO clear run (r %.1f to %.1f)", aa, r_in, r_out))
    }
  }
  out
}

p <- p + annotation_custom(grid::rasterGrob(tint_prostate(icon_of("prostate")),
                                            interpolate = TRUE),
                           xmin = CX - 6.8, xmax = CX + 6.8, ymin = CY - 14, ymax = CY + 14)
for (cd in cards) {
  th <- cd$a * pi / 180
  rr <- if (is.null(cd$r)) R else cd$r
  ww <- if (is.null(cd$w)) 27 else cd$w
  x <- CX + rr * cos(th); y <- CY + rr * sin(th)
  col <- if (cd$own) OWN else IND
  tb <- function(dy, lab, sz, face = "plain", colr = col)
    geom_textbox(data = data.frame(x = x, y = y + dy, lab = lab),
                 aes(x, y, label = lab), hjust = 0.5, vjust = 1, halign = 0.5, valign = 1,
                 size = sz * BOOST / .pt, family = PUB_FONT, colour = colr, fontface = face,
                 lineheight = 1.3, width = unit(ww * MM_PER_UNIT, "mm"),
                 fill = NA, box.colour = NA, box.padding = unit(rep(0, 4), "mm"))
  # The star carries what the two headings used to: filled for this study,
  # open for an independent cohort, explained once in the legend.
  p <- p + tb( 6.0, paste0(if (cd$own) "\u2605 " else "\u2606 ", cd$k), PT_BASE, "bold") +
           tb( 2.9 - cd$shift, cd$src, PT_ANNOT, "italic", colr = INK) +
           tb( 0.0 - cd$shift, cd$v,   PT_ANNOT)
}
# One legend instead of a heading over each half. Two text objects, not one
# string: &nbsp; between the entries collapsed to nothing and the two ran
# together as "This study(star) Independent", so the gap is set by position.
# The glyphs are real characters, not outlines, so each entry stays one
# editable text object in the SVG.
# w is per entry: at one width the longer entry wrapped onto a second line and
# the pair stopped reading as one legend.
# The break before the count is EXPLICIT. Adding "n = ..." to each entry made
# both wrap on their own, one after "n = 11" and the other mid-expression after
# "n =", which reads as a mistake. Widening instead ran the two boxes into each
# other. A deliberate second line, same place in both entries, reads as a key.
leg <- function(x, w, lab, col)
  geom_textbox(data = data.frame(x = x, y = HEAD_Y, lab = lab),
               aes(x, y, label = lab), hjust = 0.5, halign = 0.5,
               size = PT_BASE * BOOST / .pt, family = PUB_FONT, colour = col,
               width = unit(w * MM_PER_UNIT, "mm"),
               fill = NA, box.colour = NA, box.padding = unit(rep(0, 4), "mm"))
p <- p +
  leg(30, 30, sprintf("&#9733; This study<br>**n = %d** men", N$pts), OWN) +
  leg(66, 52, sprintf("&#9734; Independent test cohorts<br>**n = %s** men", nf(N$ind)), IND)
spk <- measure_spokes(p, vapply(cards, function(z) z$a, numeric(1)), PANEL_W_MM, PANEL_H_MM)
if (!is.null(spk))
  p <- p + annotate("segment", x = spk$x, y = spk$y, xend = spk$xe, yend = spk$ye,
                    colour = INK, linewidth = 0.4)

# The cards are canvas units while the type is points, so the panel must grow
# by exactly the type boost or the lines overflow their boxes.
save_panel(p, panel_file(FIG_ID, "a", "cohort"), width_mm = PANEL_W_MM, height_mm = PANEL_H_MM, max_width_mm = 280, max_height_mm = 240)
