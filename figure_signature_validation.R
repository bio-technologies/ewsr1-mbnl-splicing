# New figures of the fifth draft, base R graphics. Input: paper/figR/*.csv (written by figure_data_signature.py and figure_data.py).
# usage: Rscript figure_signature_validation.R   -> paper/fig51_en (signature measures MBNL), fig52_en (fusion silencing), fig53_en (specificity); .pdf and .png
a <- commandArgs(FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
radice <- if (length(f)) dirname(normalizePath(f)) else getwd()
I <- file.path(radice, "paper", "figR"); O <- file.path(radice, "paper")
blu <- "#1F5FA8"; ros <- "#C0392B"; gri <- "grey45"; ver <- "#2E7D32"; ara <- "#D97A00"
disegna <- function(nome, w, h, fun) {
  pdf(file.path(O, paste0(nome, ".pdf")), width = w, height = h); set.seed(1); fun(); dev.off()
  png(file.path(O, paste0(nome, ".png")), width = w, height = h, units = "in", res = 200); set.seed(1); fun(); dev.off()
}
pannello <- function(l, linea = 0.6) mtext(l, side = 3, line = linea, at = grconvertX(0.02, "nfc", "user"), font = 2, cex = 1.1)
# horizontal strip chart: one row per group, one dot per comparison, vertical bar = median
striscia <- function(x, xlim, xlab, col, sinistra = "adult splicing", destra = "MBNL loss", mediane = TRUE) {
  g <- unique(x[, c("ordine", "gruppo")]); n <- nrow(g); x$y <- n + 1 - x$ordine
  plot(NA, xlim = xlim, ylim = c(0.5, n + 0.5), yaxt = "n", xlab = xlab, ylab = "", bty = "l")
  abline(v = 0, col = "grey40")
  points(x$S, x$y + runif(nrow(x), -0.16, 0.16), pch = 21, bg = col, col = "white", cex = 1.25)
  if (mediane) { med <- tapply(x$S, x$y, median); nn <- tapply(x$S, x$y, length); k <- nn >= 2
    segments(med[k], as.numeric(names(med))[k] - 0.32, med[k], as.numeric(names(med))[k] + 0.32, lwd = 2.2) }
  nn <- table(x$ordine); axis(2, at = n + 1 - g$ordine, labels = paste0(g$gruppo, " (", nn[as.character(g$ordine)], ")"), tick = FALSE)
  mtext(sinistra, side = 3, adj = 0, line = 0.1, cex = 0.7, col = "grey35"); mtext(destra, side = 3, adj = 1, line = 0.1, cex = 0.7, col = "grey35")
  invisible(x)
}

## Figure 1: the signature measures MBNL activity
fig1 <- function() {
  x <- read.csv(file.path(I, "known.csv")); d <- read.csv(file.path(I, "doses18.csv")); s <- read.csv(file.path(I, "specificity.csv"))
  layout(matrix(1:3, 1), widths = c(1.5, 1, 1)); par(mar = c(4.2, 14.5, 2.4, 0.8), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  striscia(x, c(-0.4, 2.2), "Splicing shift (S)", ros); abline(v = 1, lty = 2, col = "grey60")
  pannello("A")
  par(mar = c(4.2, 4.2, 2.4, 0.8))
  dd <- sort(unique(d$dose)); d$x <- match(d$dose, dd)
  plot(NA, xlim = c(0.6, length(dd) + 0.4), ylim = range(d$pannello_rmats) + c(-0.03, 0.05), xaxt = "n", xlab = "Doxycycline inducing MBNL1 (ng/mL)", ylab = "Signature score", bty = "l")
  axis(1, at = seq_along(dd), labels = dd, cex.axis = 0.85)
  points(d$x + runif(nrow(d), -0.1, 0.1), d$pannello_rmats, pch = 21, bg = blu, col = "white", cex = 1.4)
  med <- tapply(d$pannello_rmats, d$x, median); lines(as.numeric(names(med)), med, col = "grey30", lwd = 1.5)
  text(length(dd) + 0.3, max(d$pannello_rmats) + 0.035, sprintf("rho = %.2f", cor(d$dose, d$pannello_rmats, method = "spearman")), adj = 1, cex = 0.9)
  pannello("B")
  n <- table(s$ordine); et <- c("Signature\nexons", "Other MBNL-\nresponsive", "Control\nexons")
  plot(NA, xlim = c(0.5, 3.5), ylim = c(0, 105), xaxt = "n", xlab = "", ylab = "Sensitivity to MBNL1 (percentile among all exons)", bty = "l")
  abline(h = 50, lty = 2, col = "grey60")
  colg <- c(blu, ara, gri)
  for (i in 1:3) { v <- s$pct[s$ordine == i]
    points(i + runif(length(v), -0.22, 0.22), v, pch = 21, bg = adjustcolor(colg[i], if (i == 3) 0.25 else 0.85), col = if (i == 3) NA else "white", cex = if (i == 3) 0.55 else 1.15)
    segments(i - 0.3, median(v), i + 0.3, median(v), lwd = 2.4); text(i + 0.33, median(v), sprintf("%.0f", median(v)), adj = 0, cex = 0.85, xpd = NA) }
  for (i in 1:3) axis(1, at = i, labels = paste0(et[i], "\n(n = ", formatC(as.integer(n[i]), big.mark = ",", format = "d"), ")"), tick = FALSE, padj = 0.75, cex.axis = 0.8)
  pannello("C")
}

## Figure 2: silencing the fusion returns the signature to adult splicing
fig2 <- function() {
  x <- read.csv(file.path(I, "asse5.csv")); d <- read.csv(file.path(I, "dose.csv"))
  layout(matrix(1:2, 1), widths = c(1.85, 1)); par(mar = c(4.2, 20, 2.4, 0.8), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  striscia(x, c(-1.9, 0.7), "Splicing shift (S)", ifelse(x$S < 0, blu, ros))
  pannello("A")
  par(mar = c(4.2, 4.2, 2.4, 0.8))
  e <- d[d$tumore == "Ewing", ]; s <- d[d$tumore == "DSRCT", ]
  plot(NA, xlim = range(d$K) + c(-0.2, 0.2), ylim = range(d$S) + c(-0.1, 0.5), xlab = expression("Change in fusion transcript (" * log[2] * ")"), ylab = "Splicing shift (S)", bty = "l")
  abline(h = 0, v = 0, col = "grey70")
  points(e$K, e$S, pch = ifelse(e$K < 0, 21, 1), bg = blu, col = ifelse(e$K < 0, "white", blu), cex = 1.5, lwd = 1.3)
  points(s$K, s$S, pch = 22, bg = ara, col = "white", cex = 1.5)
  legend("topleft", bty = "n", cex = 0.85, pch = c(21, 22), pt.bg = c(blu, ara), col = "white", pt.cex = 1.4,
         legend = c(sprintf("Ewing sarcoma (rho = %.2f)", cor(e$K, e$S, method = "spearman")), "DSRCT"))
  pannello("B")
}

## Figure 3: the effect is specific to the EWSR1 fusions of Ewing sarcoma and DSRCT
fig3 <- function() {
  x <- read.csv(file.path(I, "specificity_fus.csv"), stringsAsFactors = FALSE)
  cl <- c("EWSR1, small round cell" = blu, "other sarcomas" = ara, "leukemia and carcinoma" = ver, "control" = gri)
  par(mar = c(4.2, 21, 2.4, 9.5), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  x <- striscia(x, c(-1.9, 0.5), "Splicing shift (S) when the fusion is silenced", cl[x$classe], destra = "")
  n <- max(x$y); g <- unique(x[, c("y", "classe")]); b <- which(diff(match(g$classe[order(-g$y)], names(cl))) != 0)
  abline(h = n + 0.5 - b, col = "grey85")
  legend(par("usr")[2] + 0.05, n + 0.4, xpd = NA, bty = "n", cex = 0.85, pch = 21, pt.bg = cl, col = "white", pt.cex = 1.4,
         legend = c("EWSR1 fusions of\nsmall round cell tumors", "other sarcoma fusions", "leukemia and\ncarcinoma fusions", "no fusion"), y.intersp = 1.7)
}

disegna("fig51_en", 10.5, 3.7, fig1); disegna("fig52_en", 10, 3.3, fig2); disegna("fig53_en", 9.5, 4.6, fig3)
cat("figures written in", O, "- R", as.character(getRversion()), "\n")
