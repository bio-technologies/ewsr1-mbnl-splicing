.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/"); DATI <- Sys.getenv("FMS_DATI", paste0(RADICE, "dati/"))
# Pilot 23b: confirmation on ICGC BOCA-FR. Rule in the work log (18/11/2026).
suppressMessages(library(survival))
S <- paste0(RADICE, "survival/"); set.seed(2); NPERM <- 5000
leggi <- function(n) { z <- as.matrix(read.delim(gzfile(paste0(S, n, "_z.tsv.gz")), row.names = 1, check.names = FALSE)); cl <- read.delim(paste0(S, n, "_clin.tsv"), row.names = 1, check.names = FALSE); list(z = z[, rownames(cl), drop = FALSE], cl = cl) }
D <- leggi("D"); cat("D: pazienti", nrow(D$cl), "morti", sum(D$cl$os_ev), "| metastatici alla diagnosi", sum(D$cl$meta == 1, na.rm = TRUE), "\n")
v <- function(r, x) if (x %in% colnames(r$cl)) r$cl[[x]] else r$z[x, ]
fit <- function(r, g, cov = NULL, tt = "os_t", ee = "os_ev") {
  d <- data.frame(t = r$cl[[tt]], e = r$cl[[ee]], x = as.numeric(scale(v(r, g))))
  for (cn in cov) d[[cn]] <- if (cn == "sesso") as.numeric(r$cl$sesso == "M") else if (cn == "meta") r$cl$meta else as.numeric(scale(v(r, cn)))
  d <- d[complete.cases(d), ]; f <- suppressWarnings(coxph(Surv(t, e) ~ ., data = d)); c(b = unname(coef(f)[1]), se = unname(sqrt(diag(f$var))[1]), n = nrow(d), ev = sum(d$e))
}
riga <- function(nome, g, verso, cov = NULL, tt = "os_t", ee = "os_ev") { x <- fit(D, g, cov, tt, ee); cat(sprintf("%-44s rischio x%.2f [%.2f; %.2f]  p a una coda %.4f  (n %d, eventi %d)\n", nome, exp(verso * x["b"]), exp(verso * x["b"] - 1.96 * x["se"]), exp(verso * x["b"] + 1.96 * x["se"]), pnorm(verso * x["b"] / x["se"], lower.tail = FALSE), x["n"], x["ev"])); invisible(x) }
cat("\n== Raccolta D (ICGC, Institut Curie), sopravvivenza globale ==\n")
x <- riga("MBNL2, per ogni DS in MENO", "MBNL2", -1)
zo <- -x["b"] / x["se"]; cnt <- 0
for (i in seq_len(NPERM)) { k <- sample(nrow(D$cl)); r <- D; r$cl$os_t <- D$cl$os_t[k]; r$cl$os_ev <- D$cl$os_ev[k]; y <- fit(r, "MBNL2"); cnt <- cnt + ((-y["b"] / y["se"]) >= zo) }
pp <- (cnt + 1) / (NPERM + 1); pa <- pnorm(zo, lower.tail = FALSE)
cat(sprintf("p di permutazione a una coda: %.4f\n", pp))
cat("ESITO 23b:", ifelse(pa < 0.05 && pp < 0.05, "CONFERMATA", "NON CONFERMATA"), "\n\n")
riga("proliferazione, per DS in più", "pro", +1); riga("MYBL2, per DS in più", "MYBL2", +1); riga("MKI67, per DS in più", "MKI67", +1)
riga("MBNL1, per DS in meno", "MBNL1", -1); riga("cellule normali, per DS in meno", "norm", -1)
f <- coxph(Surv(os_t, os_ev) ~ meta, data = D$cl); cat(sprintf("%-44s rischio x%.2f  p %.4f\n", "metastatico alla diagnosi", exp(coef(f)), summary(f)$coefficients[5]))
riga("MBNL2 | proliferazione, cellule normali", "MBNL2", -1, c("pro", "norm")); riga("MBNL2 | MYBL2", "MBNL2", -1, "MYBL2"); riga("MBNL2 | stadio", "MBNL2", -1, "meta"); riga("MBNL2 | stadio, età, sesso", "MBNL2", -1, c("meta", "eta", "sesso")); riga("MBNL2 | stadio, MYBL2", "MBNL2", -1, c("meta", "MYBL2"))
riga("MYBL2 | MBNL2 (per DS in più)", "MYBL2", +1, "MBNL2")
riga("MBNL2, senza eventi (EFS)", "MBNL2", -1, tt = "efs_t", ee = "efs_ev")
cat(sprintf("correlazioni di MBNL2 in D (Spearman): proliferazione %+.2f | MYBL2 %+.2f | cellule normali %+.2f | MBNL1 %+.2f | stadio %+.2f\n", cor(v(D, "MBNL2"), v(D, "pro"), method = "s"), cor(v(D, "MBNL2"), v(D, "MYBL2"), method = "s"), cor(v(D, "MBNL2"), v(D, "norm"), method = "s"), cor(v(D, "MBNL2"), v(D, "MBNL1"), method = "s"), cor(v(D, "MBNL2"), D$cl$meta, method = "s", use = "c")))
d <- data.frame(t = D$cl$os_t, e = D$cl$os_ev, x = v(D, "MBNL2")); d$terz <- cut(rank(d$x) / nrow(d), c(0, 1/3, 2/3, 1), labels = c("basso", "medio", "alto")); d$basso <- d$x < median(d$x)
f <- summary(survfit(Surv(t, e) ~ terz, data = d), times = 60, extend = TRUE); print(data.frame(gruppo = f$strata, n = f$n, vivi_5_anni = round(100 * f$surv)))
f <- summary(survfit(Surv(t, e) ~ basso, data = d), times = 60, extend = TRUE); cat(sprintf("vivi a 5 anni: %.0f%% (MBNL2 sopra la mediana) contro %.0f%% (sotto)\n", 100 * f$surv[1], 100 * f$surv[2]))

cat("\n== Le quattro raccolte insieme (A solo primari) ==\n")
R <- list(A = leggi("A"), B = leggi("B"), C = leggi("C"), D = D); k <- R$A$cl$primario == 1; R$A <- list(z = R$A$z[, k], cl = R$A$cl[k, ])
meta4 <- function(nome, g, verso, cov = NULL, tt = "os_t", ee = "os_ev") {
  M <- t(sapply(R, function(r) { x <- tryCatch({ d <- data.frame(t = r$cl[[tt]], e = r$cl[[ee]], x = as.numeric(scale(v(r, g)))); for (cn in cov) d[[cn]] <- as.numeric(scale(v(r, cn))); f <- suppressWarnings(coxph(Surv(t, e) ~ ., data = d)); c(coef(f)[1], sqrt(diag(f$var))[1]) }, error = function(e) c(NA, NA)); x }))
  w <- 1 / M[, 2]^2; b <- sum(w * M[, 1]) / sum(w); se <- sqrt(1 / sum(w)); Q <- sum(w * (M[, 1] - b)^2)
  cat(sprintf("%-40s %s || insieme x%.2f [%.2f; %.2f] p a una coda %.5f | eterogeneità p %.2f\n", nome, paste(sprintf("%s x%.2f", names(R), exp(verso * M[, 1])), collapse = " | "), exp(verso * b), exp(verso * b - 1.96 * se), exp(verso * b + 1.96 * se), pnorm(verso * b / se, lower.tail = FALSE), 1 - pchisq(Q, 3)))
}
cat("pazienti", sum(sapply(R, function(r) nrow(r$cl))), "morti", sum(sapply(R, function(r) sum(r$cl$os_ev))), "\n")
meta4("MBNL2 (per DS in meno)", "MBNL2", -1); meta4("MBNL2 | proliferazione, cellule normali", "MBNL2", -1, c("pro", "norm")); meta4("MBNL2 | MYBL2", "MBNL2", -1, "MYBL2"); meta4("MBNL2 | MYBL2, proliferazione, normali", "MBNL2", -1, c("MYBL2", "pro", "norm"))
meta4("MBNL1 (per DS in meno)", "MBNL1", -1); meta4("MYBL2 (per DS in più)", "MYBL2", +1); meta4("proliferazione (per DS in più)", "pro", +1); meta4("MBNL2, senza eventi (EFS)", "MBNL2", -1, tt = "efs_t", ee = "efs_ev")
d <- do.call(rbind, lapply(names(R), function(n) { r <- R[[n]]; x <- v(r, "MBNL2"); data.frame(t = r$cl$os_t, e = r$cl$os_ev, terz = cut(rank(x) / length(x), c(0, 1/3, 2/3, 1), labels = c("basso", "medio", "alto")), basso = x < median(x), racc = n) }))
f <- summary(survfit(Surv(t, e) ~ terz, data = d), times = 60, extend = TRUE); print(data.frame(gruppo = f$strata, n = f$n, vivi_5_anni = round(100 * f$surv))); cat("morti per terzile:", paste(names(tapply(d$e, d$terz, sum)), tapply(d$e, d$terz, sum), collapse = " | "), "\n")
f <- summary(survfit(Surv(t, e) ~ basso, data = d), times = 60, extend = TRUE); lr <- survdiff(Surv(t, e) ~ basso + strata(racc), data = d); cat(sprintf("quattro raccolte, vivi a 5 anni: %.0f%% (sopra la mediana, n %d) contro %.0f%% (sotto, n %d); log-rank stratificato p %.4f\n", 100 * f$surv[1], sum(!d$basso), 100 * f$surv[2], sum(d$basso), 1 - pchisq(lr$chisq, 1)))
