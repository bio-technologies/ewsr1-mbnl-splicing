# Figures redrawn with all public experiments (search of 29-30 November 2026). Base R only.
# usage: Rscript figure_fusion_silencing.R   -> paper/fig112_en (fusion silencing and expression), fig113_en (other fusion oncogenes); .pdf and .png
a <- commandArgs(FALSE); f <- sub("--file=", "", a[grep("--file=", a)])
radice <- if (length(f)) dirname(normalizePath(f)) else getwd()
I <- file.path(radice, "paper", "figR"); O <- file.path(radice, "paper")
blu <- "#1F5FA8"; ros <- "#C0392B"; gri <- "grey45"; ver <- "#2E7D32"; ara <- "#D97A00"
disegna <- function(nome, w, h, fun) {
  pdf(file.path(O, paste0(nome, ".pdf")), width = w, height = h); set.seed(1); fun(); dev.off()
  png(file.path(O, paste0(nome, ".png")), width = w, height = h, units = "in", res = 200); set.seed(1); fun(); dev.off()
}
pannello <- function(l, linea = 0.6) mtext(l, side = 3, line = linea, at = grconvertX(0.02, "nfc", "user"), font = 2, cex = 1.1)
# horizontal strip chart: one row per group, one dot per experiment, vertical bar = median; open dots where pieno == 0
striscia <- function(x, xlim, xlab, col, pieno = rep(1, nrow(x)), sinistra = "adult splicing", destra = "MBNL loss") {
  g <- unique(x[, c("ordine", "gruppo")]); n <- nrow(g); x$y <- n + 1 - x$ordine
  plot(NA, xlim = xlim, ylim = c(0.5, n + 0.5), yaxt = "n", xlab = xlab, ylab = "", bty = "l")
  abline(v = 0, col = "grey40")
  yy <- x$y + runif(nrow(x), -0.2, 0.2)
  points(x$S, yy, pch = ifelse(pieno == 1, 21, 1), bg = col, col = ifelse(pieno == 1, "white", col), cex = 1.2, lwd = 1.2)
  med <- tapply(x$S, x$y, median); nn <- tapply(x$S, x$y, length); k <- nn >= 2
  segments(med[k], as.numeric(names(med))[k] - 0.34, med[k], as.numeric(names(med))[k] + 0.34, lwd = 2.2)
  nn <- table(x$ordine); axis(2, at = n + 1 - g$ordine, labels = paste0(g$gruppo, " (", nn[as.character(g$ordine)], ")"), tick = FALSE)
  mtext(sinistra, side = 3, adj = 0, line = 0.1, cex = 0.7, col = "grey35"); mtext(destra, side = 3, adj = 1, line = 0.1, cex = 0.7, col = "grey35")
  invisible(x)
}

## Figure 2: silencing the fusion returns the signature to adult splicing
fig2 <- function() {
  x <- read.csv(file.path(I, "asse11.csv")); d <- read.csv(file.path(I, "dose11.csv"))
  layout(matrix(1:2, 1), widths = c(1.9, 1)); par(mar = c(4.2, 22, 2.4, 0.8), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  striscia(x, c(-1.95, 0.7), "Splicing shift (S)", ifelse(x$S < 0, blu, ros), pieno = x$valido)
  pannello("A")
  par(mar = c(4.2, 4.2, 2.4, 0.8))
  e <- d[d$tumore == "Ewing" & d$rna == 1, ]; o <- d[d$tumore == "Ewing" & d$rna == 0, ]; s <- d[d$tumore == "DSRCT", ]
  plot(NA, xlim = range(d$K) + c(-0.3, 0.3), ylim = range(d$S) + c(-0.1, 0.75), xlab = expression("Change in fusion transcript (" * log[2] * ")"), ylab = "Splicing shift (S)", bty = "l")
  abline(h = 0, v = 0, col = "grey70")
  points(o$K, o$S, pch = 24, bg = "grey75", col = "white", cex = 1.2)
  points(e$K, e$S, pch = 21, bg = blu, col = "white", cex = 1.4)
  points(s$K, s$S, pch = 22, bg = ara, col = "white", cex = 1.4)
  legend("topleft", bty = "n", cex = 0.8, pch = c(21, 24, 22), pt.bg = c(blu, "grey75", ara), col = "white", pt.cex = 1.3,
         legend = c(sprintf("Ewing sarcoma, siRNA or shRNA (rho = %.2f)", cor(e$K, e$S, method = "spearman")), "Ewing sarcoma, CRISPR or protein degradation", "DSRCT"))
  pannello("B")
}

## Figure 3: the other fusion oncogenes
fig3 <- function() {
  x <- read.csv(file.path(I, "specificity_fus11.csv"), stringsAsFactors = FALSE)
  cl <- c("EWSR1, small round cell" = blu, "other sarcomas" = ara, "leukemia and carcinoma" = ver, "control" = gri)
  par(mar = c(4.2, 21.5, 2.4, 9.5), mgp = c(2.3, 0.7, 0), las = 1, cex = 0.8)
  x <- striscia(x, c(-1.95, 0.5), "Splicing shift (S) when the fusion is silenced", cl[x$classe], destra = "")
  n <- max(x$y); g <- unique(x[, c("y", "classe")]); b <- which(diff(match(g$classe[order(-g$y)], names(cl))) != 0)
  abline(h = n + 0.5 - b, col = "grey85")
  legend(par("usr")[2] + 0.05, n + 0.4, xpd = NA, bty = "n", cex = 0.85, pch = 21, pt.bg = cl, col = "white", pt.cex = 1.4,
         legend = c("EWSR1 fusions of\nsmall round cell tumors", "other sarcoma fusions", "leukemia and\ncarcinoma fusions", "no fusion"), y.intersp = 1.7)
}

disegna("fig112_en", 11, 3.9, fig2); disegna("fig113_en", 9.5, 4.8, fig3)
cat("figures written in", O, "- R", as.character(getRversion()), "\n")
