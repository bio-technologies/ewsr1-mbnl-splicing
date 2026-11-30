# Figures of the manuscript, base R graphics. Input: paper/figR/*.csv (written by figure_data.py).
# usage: Rscript figure_mbnl_and_tumors.R        -> paper/fig21_en.pdf ... fig24_en.pdf (and .png)
a <- commandArgs(FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
radice <- if (length(f)) dirname(normalizePath(f)) else getwd()
I <- file.path(radice, "paper", "figR"); O <- file.path(radice, "paper")
blu <- "#1F5FA8"; ros <- "#C0392B"; gri <- "grey45"; ver <- "#2E7D32"; ara <- "#D97A00"
set.seed(1)
apri <- function(nome, w, h) {
  list(pdf = function() pdf(file.path(O, paste0(nome, ".pdf")), width = w, height = h),
       png = function() png(file.path(O, paste0(nome, ".png")), width = w, height = h, units = "in", res = 200))
}
disegna <- function(nome, w, h, fun) for (d in apri(nome, w, h)) { d(); fun(); dev.off() }
pannello <- function(l, linea = 0.6) mtext(l, side = 3, line = linea, at = grconvertX(0.02, "nfc", "user"), font = 2, cex = 1.1)

## Figure 1: splicing shift in all comparisons (A) and against the amount of fusion transcript removed (B)
fig1 <- function() {
  x <- read.csv(file.path(I, "axis.csv")); d <- read.csv(file.path(I, "dose.csv"))
  layout(matrix(1:2, 1), widths = c(1.6, 1)); par(mar = c(4.2, 15, 2.2, 0.8), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  g <- unique(x[, c("ordine", "gruppo")]); n <- nrow(g); x$y <- n + 1 - x$ordine
  plot(NA, xlim = c(-1.9, 2.2), ylim = c(0.5, n + 0.5), yaxt = "n", xlab = "Splicing shift (S)", ylab = "", bty = "l")
  abline(v = 0, col = "grey40"); abline(v = 1, lty = 2, col = "grey60")
  colp <- ifelse(x$S < -0.1, blu, ifelse(x$S > 0.1, ros, gri))
  points(x$S, x$y + runif(nrow(x), -0.16, 0.16), pch = 21, bg = colp, col = "white", cex = 1.25)
  med <- tapply(x$S, x$y, median); segments(med, as.numeric(names(med)) - 0.32, med, as.numeric(names(med)) + 0.32, lwd = 2.2)
  nn <- table(x$ordine); axis(2, at = n + 1 - g$ordine, labels = paste0(g$gruppo, " (", nn[as.character(g$ordine)], ")"), tick = FALSE)
  mtext("adult splicing", side = 3, adj = 0, line = 0.1, cex = 0.7, col = "grey35"); mtext("MBNL loss", side = 3, adj = 1, line = 0.1, cex = 0.7, col = "grey35")
  pannello("A")
  par(mar = c(4.2, 4.2, 2.2, 0.8))
  e <- d[d$tumore == "Ewing", ]; s <- d[d$tumore == "DSRCT", ]
  plot(NA, xlim = range(d$K) + c(-0.2, 0.2), ylim = range(d$S) + c(-0.1, 0.25), xlab = expression("Change in fusion transcript (" * log[2] * ")"), ylab = "Splicing shift (S)", bty = "l")
  abline(h = 0, v = 0, col = "grey70")
  points(e$K, e$S, pch = ifelse(e$K < 0, 21, 1), bg = blu, col = ifelse(e$K < 0, "white", blu), cex = 1.5, lwd = 1.3)
  points(s$K, s$S, pch = 22, bg = ara, col = "white", cex = 1.5)
  r <- cor(e$K, e$S, method = "spearman")
  legend("topleft", bty = "n", cex = 0.85, pch = c(21, 22), pt.bg = c(blu, ara), col = "white", pt.cex = 1.4,
         legend = c(sprintf("Ewing sarcoma (rho = %.2f)", r), "DSRCT"))
  pannello("B")
}

## Figure 2: MBNL2 and MBNL1 expression changes (A) and calibration of the signature (B)
fig2 <- function() {
  m <- read.csv(file.path(I, "mbnl.csv")); td <- read.csv(file.path(I, "tar_doses.csv")); tc <- read.csv(file.path(I, "tar_comparisons.csv")); p <- read.csv(file.path(I, "tar_par.csv"))
  layout(matrix(1:2, 1), widths = c(1.15, 1)); par(mar = c(5, 4.2, 2.2, 0.8), mgp = c(2.4, 0.7, 0), las = 1, cex = 0.8)
  m$x <- m$ordine + ifelse(m$gene == "MBNL2", -0.18, 0.18)
  plot(NA, xlim = c(0.5, 4.5), ylim = range(m$log2) + c(-0.1, 0.5), xaxt = "n", xlab = "", ylab = expression("Expression change (" * log[2] * ")"), bty = "l")
  abline(h = 0, col = "grey40")
  points(m$x + runif(nrow(m), -0.08, 0.08), m$log2, pch = 21, bg = ifelse(m$gene == "MBNL2", blu, ara), col = "white", cex = 1.15)
  med <- tapply(m$log2, m$x, median); xs <- as.numeric(names(med)); segments(xs - 0.14, med, xs + 0.14, med, lwd = 2.2)
  g <- unique(m[, c("ordine", "gruppo")]); nn <- tapply(m$log2[m$gene == "MBNL2"], m$ordine[m$gene == "MBNL2"], length)
  axis(1, at = g$ordine, labels = paste0(g$gruppo, "\n(n = ", nn, ")"), tick = FALSE, padj = 0.6, cex.axis = 0.82)
  legend("topright", bty = "n", pch = 21, pt.bg = c(blu, ara), col = "white", pt.cex = 1.4, legend = c("MBNL2", "MBNL1"), text.font = 3)
  pannello("A")
  plot(NA, xlim = c(-0.45, 3.4), ylim = c(-2, 0.4), xlab = expression("Increase in MBNL1 (" * log[2] * ")"), ylab = "Splicing shift (S)", bty = "l")
  rect(p$lo, -3, p$hi, 1, col = "grey93", border = NA); abline(h = 0, v = 0, col = "grey70"); box(bty = "l")
  abline(0, p$k, lwd = 2)
  points(td$dM, td$S, pch = 21, bg = "white", cex = 1.6, lwd = 1.5)
  for (q in list(c("Ewing", blu), c("DSRCT", ara))) {
    v <- tc[tc$gruppo == q[1], ]; points(v$MBNL1, v$S, pch = 16, col = adjustcolor(q[2], 0.35), cex = 0.9)
    xm <- median(v$MBNL1); sm <- median(v$S); arrows(xm, p$k * xm, xm, sm, length = 0.07, col = q[2], lwd = 2)
    points(xm, sm, pch = 23, bg = q[2], col = "white", cex = 2.2)
    text(3.4, ifelse(q[1] == "Ewing", 0.17, 0.32), sprintf("%s: %d%% explained by MBNL1", ifelse(q[1] == "Ewing", "Ewing sarcoma", "DSRCT"), round(100 * median(v$quota_spiegata))), adj = 1, col = q[2], cex = 0.85)
  }
  legend("bottomleft", bty = "n", cex = 0.8, pch = c(21, NA), lty = c(NA, 1), lwd = c(1.5, 2), pt.bg = "white", pt.cex = 1.4,
         legend = c("MBNL1 induced in HEK293 (doses)", sprintf("calibration: %.2f per doubling", p$k)))
  pannello("B")
}

## Figure 3: signature score against MBNL1 expression in five collections of tumors
fig3 <- function() {
  t <- read.csv(file.path(I, "tumors.csv"), stringsAsFactors = FALSE)
  layout(matrix(1:6, 2, byrow = TRUE)); par(mar = c(4, 4, 2.6, 0.8), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.72)
  ct <- c(EWS = blu, RMS = ara, OS = ver)
  for (i in sort(unique(t$ordine))) {
    v <- t[t$ordine == i, ]; r <- cor(v$MBNL1, v$punteggio, method = "spearman")
    col <- if (any(nzchar(v$tipo))) { k <- ifelse(grepl("EW", v$tipo), blu, ifelse(grepl("OS", v$tipo), ver, ara)); k } else blu
    plot(v$MBNL1, v$punteggio, pch = 21, bg = adjustcolor(col, 0.75), col = "white", cex = 1.2, bty = "l",
         xlab = expression(italic(MBNL1) * " expression (" * log[2] * ")"), ylab = "Signature score")
    abline(lm(punteggio ~ MBNL1, v), col = "grey30", lty = 2)
    title(main = sprintf("%s\nn = %d, rho = %.2f", v$raccolta[1], nrow(v), r), cex.main = 0.95, font.main = 1, line = 0.5)
    if (any(nzchar(v$tipo))) legend("topright", bty = "n", cex = 0.8, pch = 21, pt.cex = 1.3, pt.bg = c(ara, blu, ver), col = "white", legend = c("rhabdomyosarcoma", "Ewing sarcoma", "osteosarcoma"))
    pannello(LETTERS[i], 1.2)
  }
}

## Figure 4: every gene against the signature score
fig4 <- function() {
  g <- read.csv(file.path(I, "genes.csv"), row.names = 1)
  tit <- c(A_DSRCT = "DSRCT, patient tumors", B_topo = "Pediatric sarcomas, xenografts", C_TCGA = "Adult sarcomas (TCGA)", D_linee = "Cancer cell lines")
  layout(matrix(1:4, 1)); par(mar = c(4.2, 3.8, 2.6, 0.6), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.7)
  for (i in seq_along(tit)) {
    v <- g[[names(tit)[i]]]; names(v) <- rownames(g); v <- v[!is.na(v)]
    h <- hist(v, breaks = seq(-1, 1, 0.04), col = "grey82", border = "white", main = "", xlab = "Correlation with signature score", ylab = if (i == 1) "Genes" else "", xlim = c(-1, 1))
    for (q in list(c("MBNL1", blu), c("MBNL2", ara))) {
      abline(v = v[q[1]], col = q[2], lwd = 2)
      text(1, max(h$counts) * ifelse(q[1] == "MBNL1", 0.97, 0.87), sprintf("%s: rank %d", q[1], rank(v)[q[1]]), col = q[2], adj = 1, cex = 0.85, font = 3)
    }
    title(main = sprintf("%s\n%s genes", tit[i], format(length(v), big.mark = ",")), cex.main = 0.95, font.main = 1, line = 0.5)
    pannello(LETTERS[i], 1.2)
  }
}

disegna("fig21_en", 9, 4.2, fig1); disegna("fig22_en", 9, 4.2, fig2); disegna("fig23_en", 9, 6, fig3); disegna("fig24_en", 10, 3.2, fig4)
cat("figures written in", O, "- R", as.character(getRversion()), "\n")
