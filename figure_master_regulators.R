.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Figure of the master regulators (test GS2): position of each splicing regulator in the three conditions. -> paper/fig26_en.pdf/.png
O <- paste0(RADICE, "master_regulators/")
P <- list(c("Ewing_spento", "Ewing sarcoma, fusion off"), c("DSRCT_spento", "DSRCT, fusion off"), c("DSRCT_acceso", "Mesothelial cells, fusion on"))
col <- c(MBNL1 = "firebrick3", MBNL2 = "darkorange2", CELF1 = "steelblue4")
dis <- function() { par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.6, 1), mgp = c(2.4, 0.7, 0), las = 1)
  for (k in 1:3) { T <- read.delim(paste0(O, "mra_", P[[k]][1], ".tsv")); T <- T[order(-T$z), ]; n <- nrow(T)
    plot(seq_len(n), T$z, pch = 16, cex = 0.5, col = "grey70", xlab = "Splicing regulators, ranked", ylab = "Network activity (combined NES)", main = P[[k]][2], cex.main = 1, bty = "l"); abline(h = 0, lty = 3)
    L <- do.call(rbind, lapply(names(col), function(g) { i <- which(T$regolatore == g); if (!length(i)) return(NULL); data.frame(g = g, i = i, z = T$z[i]) }))
    L$lato <- ifelse(L$i < 0.15 * n, 4, ifelse(L$i > 0.85 * n, 2, 3)); L$y <- L$z; passo <- 0.07 * diff(par("usr")[3:4])   # in the middle of the curve: label above
    # labels on the same side that are too close: they are moved apart vertically, the point stays where it is
    for (s in unique(L$lato)) { j <- which(L$lato == s); j <- j[order(-L$z[j])]
      if (length(j) > 1) for (a in 2:length(j)) if (L$y[j[a - 1]] - L$y[j[a]] < passo) { m <- (L$y[j[a - 1]] + L$y[j[a]]) / 2; L$y[j[a - 1]] <- m + passo / 2; L$y[j[a]] <- m - passo / 2 } }
    for (r in seq_len(nrow(L))) { g <- L$g[r]; points(L$i[r], L$z[r], pch = 16, cex = 1.5, col = col[g])
      text(L$i[r], L$y[r], sprintf("%s (%d/%d)", g, L$i[r], n), pos = L$lato[r], col = col[g], cex = 0.85, font = 3, offset = 0.6) }
    mtext(LETTERS[k], side = 3, adj = -0.2, line = 1, font = 2, cex = 1.2) } }
pdf(paste0(RADICE, "paper/fig26_en.pdf"), width = 11, height = 3.9); dis(); invisible(dev.off())
png(paste0(RADICE, "paper/fig26_en.png"), width = 11, height = 3.9, units = "in", res = 200); dis(); invisible(dev.off())
