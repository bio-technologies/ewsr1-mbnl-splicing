.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Test GS3 (rule in the work log, 26/11/2026): survival of Ewing sarcoma patients split at the median of MBNL2 and MBNL1.
# Four cohorts of pilot 23 (A primary tumors only). -> master_regulators/survival.log, paper/fig25_en.pdf/.png
suppressMessages(library(survival)); S <- paste0(RADICE, "survival/"); O <- paste0(RADICE, "master_regulators/"); sink(paste0(O, "survival.log"), split = TRUE)
leggi <- function(n) { z <- as.matrix(read.delim(gzfile(paste0(S, n, "_z.tsv.gz")), row.names = 1, check.names = FALSE)); cl <- read.delim(paste0(S, n, "_clin.tsv"), row.names = 1, check.names = FALSE)
  if (n == "A") cl <- cl[cl$primario == 1, ]; list(z = z[, rownames(cl)], cl = cl) }
R <- lapply(c(A = "A", B = "B", C = "C", D = "D"), leggi); nomi <- c(A = "GSE17679", B = "GSE63155", C = "GSE63156", D = "ICGC")
TUT <- list()
for (g in c("MBNL2", "MBNL1")) {
  cat("\n===", g, "===\n"); zz <- c(); d <- NULL
  for (n in names(R)) { r <- R[[n]]; x <- r$z[g, ]; alto <- as.integer(x > median(x)); t <- r$cl$os_t; e <- r$cl$os_ev
    f <- coxph(Surv(t, e) ~ alto); b <- coef(f); se <- sqrt(f$var[1]); zz <- c(zz, b / se); k <- survfit(Surv(t, e) ~ alto); s5 <- summary(k, times = 60, extend = TRUE)$surv
    cat(sprintf("%s (%s): %d pazienti, %d decessi | alto contro basso: rischio x%.2f [%.2f; %.2f], p di Wald %.3f | vivi a 5 anni: basso %.0f%%, alto %.0f%%\n", n, nomi[n], length(t), sum(e), exp(b), exp(b - 1.96 * se), exp(b + 1.96 * se), 2 * pnorm(-abs(b / se)), 100 * s5[1], 100 * s5[2]))
    d <- rbind(d, data.frame(t = t, e = e, alto = alto, racc = n)) }
  z <- sum(zz) / sqrt(length(zz)); lr <- survdiff(Surv(t, e) ~ alto + strata(racc), data = d); f <- coxph(Surv(t, e) ~ alto + strata(racc), data = d); k <- survfit(Surv(t, e) ~ alto, data = d); s5 <- summary(k, times = 60, extend = TRUE)$surv
  cat(sprintf("insieme: %d pazienti, %d decessi | Stouffer z %.2f, p %.4f | log-rank stratificato p %.4f | rischio x%.2f [%.2f; %.2f] | vivi a 5 anni: basso %.0f%%, alto %.0f%%\n", nrow(d), sum(d$e), z, 2 * pnorm(-abs(z)),
              1 - pchisq(lr$chisq, 1), exp(coef(f)), exp(confint(f)[1]), exp(confint(f)[2]), 100 * s5[1], 100 * s5[2]))
  TUT[[g]] <- list(d = d, p = 1 - pchisq(lr$chisq, 1))
}
sink()
disegna <- function() { par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.9)
  for (g in c("MBNL2", "MBNL1")) { d <- TUT[[g]]$d; k <- survfit(Surv(t / 12, e) ~ alto, data = d)
    plot(k, col = c("firebrick3", "steelblue4"), lwd = 2, xlab = "Years", ylab = "Overall survival", xlim = c(0, 12), mark.time = TRUE, bty = "l")
    legend("bottomleft", c(paste0(g, " low (n = ", sum(d$alto == 0), ")"), paste0(g, " high (n = ", sum(d$alto == 1), ")")), col = c("firebrick3", "steelblue4"), lwd = 2, bty = "n", cex = 0.9)
    text(12, 0.97, sprintf("log-rank p = %.3f", TUT[[g]]$p), adj = 1, cex = 0.9); mtext(if (g == "MBNL2") "A" else "B", side = 3, adj = -0.18, line = 0.6, font = 2, cex = 1.3) } }
pdf(paste0(RADICE, "paper/fig25_en.pdf"), width = 9, height = 4.2); disegna(); invisible(dev.off())
png(paste0(RADICE, "paper/fig25_en.png"), width = 9, height = 4.2, units = "in", res = 200); disegna(); invisible(dev.off())
