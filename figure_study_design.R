# Figure 1 of version 12: study design and selection of the experiments. Base R only, no data files:
# every number in the drawing is a number of the text (Methods and Results), checked there.
# usage: Rscript figure_study_design.R   -> paper/fig121_en.pdf and paper/fig121_en.png
a <- commandArgs(FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
radice <- if (length(f)) dirname(normalizePath(f)) else getwd()
O <- file.path(radice, "paper")
blu <- "#1F5FA8"; ara <- "#D97A00"; ver <- "#2E7D32"; gri <- "grey35"
W <- 7.5; H <- 6.42; lh <- 0.165; pad <- 0.09; gap <- 0.30

riga <- function(x, y, s, font = 1, col = "black", cex = 1) text(x, y, s, adj = c(0, 0.5), font = font, col = col, cex = cex)
# a box with a bold title, plain lines below, and a small label that sits on the top border
blocco <- function(x0, x1, top, titolo, righe = character(0), tag = NULL, tagcol = gri, bordo = "grey45", lwd = 1, lty = 1, n = NULL, forti = integer(0)) {
  if (is.null(n)) n <- 1 + length(righe)
  h <- n * lh + 2 * pad
  rect(x0, top - h, x1, top, col = "white", border = bordo, lwd = lwd, lty = lty)
  if (!is.null(tag)) {
    w <- strwidth(tag, font = 2, cex = 0.78)
    rect(x0 + 0.08, top - 0.06, x0 + 0.20 + w, top + 0.06, col = "white", border = NA)
    text(x0 + 0.14, top, tag, adj = c(0, 0.5), font = 2, col = tagcol, cex = 0.78)
  }
  y <- top - pad - lh / 2
  riga(x0 + 0.10, y, titolo, 2)
  for (i in seq_along(righe)) riga(x0 + 0.10, y - i * lh, righe[i], font = if (i %in% forti) 2 else 1)
  invisible(top - h)
}
freccia <- function(x0, y0, x1, y1, etichetta = NULL) {
  arrows(x0, y0, x1, y1, length = 0.07, angle = 25, lwd = 1.3, col = "grey25")
  if (!is.null(etichetta)) text(max(x0, x1) + 0.09, (y0 + y1) / 2, etichetta, adj = c(0, 0.5), font = 3, col = "grey30", cex = 0.88)
}

fig1 <- function() {
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", lend = 1); plot.new(); plot.window(xlim = c(0, W), ylim = c(0, H))
  L <- 0.10; R <- W - 0.10; M <- 4.90; D <- 0.42      # left and right edges, right edge of the left column, width of the side arrow
  xc <- (L + M) / 2
  y <- H - 0.12

  ## 1. the measure
  y <- blocco(L, R, y, "Signature of MBNL activity: 32 exons",
              c("Built on the muscle of 44 patients with myotonic dystrophy and 11 controls, and on cells with MBNL1 and MBNL2 depleted.",
                "Validated on 21 experiments with a known loss of MBNL, and on cells in which MBNL1 was induced at six doses."),
              tag = "MEASURE")
  freccia(xc, y, xc, y - gap, "used as a screen"); y <- y - gap

  ## 2. discovery
  y <- blocco(L, R, y, "Screen of the experiments published until 2019",
              c("316,449 RNA-seq samples from 8,677 studies; 100,225 treated-versus-control comparisons with enough reads.",
                "Silencing EWSR1::FLI1 in Ewing sarcoma cells moved the signature toward the adult pattern (four independent studies)."),
              tag = "DISCOVERY", tagcol = ara, bordo = ara, lwd = 1.4)
  freccia(xc, y, xc, y - gap, "suggested"); y <- y - gap

  ## 3. hypothesis, and the patient tumors on the side
  yC <- y
  y <- blocco(L, M, yC, "The EWSR1 fusion holds the cells in the fetal splicing state of MBNL loss",
              c("Prediction 1: silencing the fusion moves the signature toward the adult pattern.",
                "Prediction 2: expressing the fusion in normal cells moves it toward the fetal pattern."),
              tag = "HYPOTHESIS", tagcol = "black", bordo = "black", lwd = 2)
  blocco(M + D, R, yC, "Patient tumors", c("Five sarcoma datasets: signature", "score versus MBNL1 expression."),
         tag = "PATIENTS", tagcol = ver, bordo = ver, lwd = 1.4)
  freccia(M, (yC + y) / 2, M + D, (yC + y) / 2)
  freccia(xc, y, xc, y - gap, "tested on experiments made by other laboratories"); y <- y - gap

  ## 4. validation: the collection, and what was set aside
  yD <- y
  y <- blocco(L, M, yD, "Systematic collection of the published experiments",
              c("GEO, SRA and ENA, closed on 30 November 2026: 3,382 series or studies found.",
                "Kept: fusion silenced or expressed, with at least two treated and two",
                "control samples of the same cell line. Decision for each study: Table S7."),
              tag = "VALIDATION", tagcol = blu, bordo = blu, lwd = 1.4)
  blocco(M + D, R, yD, "Set aside", c("6 experiments: too few reads", "on the signature exons.", "2 studies: reads not public."),
         bordo = "grey50", lty = 2)
  freccia(M, (yD + y) / 2, M + D, (yD + y) / 2)

  ## 5. the experiments that were measured
  x0 <- c(L, 2.80, 4.32, 6.03); x1 <- c(2.70, 4.22, 5.93, R); xm <- x1 - 0.22   # arrows land to the right of the labels
  gE <- 0.42; yh <- y - 0.17; yE <- y - gE
  segments(xc, y, xc, yh, lwd = 1.3, col = "grey25"); segments(xm[1], yh, xm[4], yh, lwd = 1.3, col = "grey25")
  for (k in 1:4) freccia(xm[k], yh, xm[k], yE)
  n <- 6
  blocco(x0[1], x1[1], yE, "Ewing sarcoma, fusion silenced",
         c("EWSR1::FLI1 or EWSR1::ERG:", "47 experiments, 37 studies.", "After 2019: 37 experiments, 28 studies,",
           "12 cell lines (not in the screen).", "Until 2019: 10 experiments, 9 studies."),
         tag = "PREDICTION 1", tagcol = blu, bordo = blu, lwd = 1.4, n = n, forti = 3:4)
  blocco(x0[2], x1[2], yE, "Fusion expressed", c("EWSR1::FLI1 in cells", "that lack it:", "9 experiments,", "7 studies."),
         tag = "PREDICTION 2", tagcol = blu, bordo = blu, lwd = 1.4, n = n)
  blocco(x0[3], x1[3], yE, "DSRCT, EWSR1::WT1", c("Silenced: 8 experiments.", "Expressed in normal", "cells: 6 experiments.", "4 studies."),
         tag = "PREDICTIONS 1 AND 2", tagcol = blu, bordo = blu, lwd = 1.4, n = n)
  yb <- blocco(x0[4], x1[4], yE, "Nine other fusions", c("Silenced:", "43 experiments,", "35 studies."),
               tag = "SPECIFICITY", tagcol = gri, n = n)

  ## 6. what was measured in each experiment
  yF <- yb - gap
  for (k in 1:4) freccia(xm[k], yb, xm[k], yF)
  blocco(L, R, yF, "Measured in every experiment, treated versus control samples",
         "Shift of the signature (S); expression of MBNL1 and MBNL2; amount of the fusion transcript.")
}

pdf(file.path(O, "fig121_en.pdf"), width = W, height = H, pointsize = 9); fig1(); dev.off()
png(file.path(O, "fig121_en.png"), width = W, height = H, units = "in", res = 220, pointsize = 9); fig1(); dev.off()
cat("figure written in", O, "- R", as.character(getRversion()), "\n")
