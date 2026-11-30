.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/"); DATI <- Sys.getenv("FMS_DATI", paste0(RADICE, "dati/"))
# Pilot 23: MBNL and survival in Ewing patients. Rule in the work log (18/11/2026).
suppressMessages(library(survival))
S <- paste0(RADICE, "survival/"); set.seed(1)
NPERM <- 5000
leggi <- function(n) {
  z <- as.matrix(read.delim(gzfile(paste0(S, n, "_z.tsv.gz")), row.names = 1, check.names = FALSE))
  cl <- read.delim(paste0(S, n, "_clin.tsv"), row.names = 1, check.names = FALSE)
  stopifnot(all(rownames(cl) %in% colnames(z))); list(z = z[, rownames(cl), drop = FALSE], cl = cl)
}
R <- list(A = leggi("A"), B = leggi("B"), C = leggi("C"))
com <- readLines(paste0(S, "common_genes.txt"))
sottoinsieme <- function(r, keep) list(z = r$z[, keep, drop = FALSE], cl = r$cl[keep, , drop = FALSE])
PRIM <- R; PRIM$A <- sottoinsieme(R$A, R$A$cl$primario == 1)          # primary population: in A only primary tumors
cat("popolazione primaria: ", paste(sapply(names(PRIM), function(n) sprintf("%s %d pazienti, %d morti", n, nrow(PRIM[[n]]$cl), sum(PRIM[[n]]$cl$os_ev))), collapse = " | "), "\n")

cox1 <- function(t, e, x, cov = NULL) {            # coefficient and standard error of the first variable
  x <- as.numeric(scale(x)); d <- data.frame(t = t, e = e, x = x)
  if (!is.null(cov)) d <- cbind(d, cov)
  f <- tryCatch(suppressWarnings(coxph(Surv(t, e) ~ ., data = d)), error = function(err) NULL)
  if (is.null(f)) return(c(NA, NA))
  b <- coef(f)[1]; s <- sqrt(diag(f$var))[1]
  if (!is.finite(b) || !is.finite(s) || s <= 0 || abs(b) > 10) return(c(NA, NA))
  c(b, s)
}
meta <- function(M) {                              # M: rows = collections, columns = beta, se
  M <- M[is.finite(M[, 1]) & is.finite(M[, 2]), , drop = FALSE]; if (nrow(M) == 0) return(c(NA, NA, NA))
  w <- 1 / M[, 2]^2; b <- sum(w * M[, 1]) / sum(w); se <- sqrt(1 / sum(w)); c(b, se, b / se)
}
var_di <- function(r, v) if (v %in% colnames(r$cl)) r$cl[[v]] else r$z[v, ]
per_raccolta <- function(P, v, tt = "os_t", ee = "os_ev", cov = NULL) {
  t(sapply(names(P), function(n) { r <- P[[n]]; cv <- if (is.null(cov)) NULL else as.data.frame(lapply(cov, function(k) as.numeric(scale(var_di(r, k))))); cox1(r$cl[[tt]], r$cl[[ee]], var_di(r, v), cv) }))
}
riga <- function(P, v, verso, tt = "os_t", ee = "os_ev", cov = NULL, etichetta = "") {
  M <- per_raccolta(P, v, tt, ee, cov); m <- meta(M)
  # verso = -1: less expression -> more risk (hypothesis on MBNL); +1: more expression -> more risk (proliferation)
  hr <- exp(verso * M[, 1]); p1 <- pnorm(verso * M[, 1] / M[, 2], lower.tail = FALSE)
  cat(sprintf("%-28s", paste(v, etichetta)), paste(sprintf("%s: rischio x%.2f (p %.3f)", rownames(M), hr, p1), collapse = " | "),
      sprintf("|| insieme: x%.2f [%.2f; %.2f], z %+.2f, p a una coda %.4f\n", exp(verso * m[1]), exp(verso * m[1] - 1.96 * m[2]), exp(verso * m[1] + 1.96 * m[2]), verso * m[3], pnorm(verso * m[3], lower.tail = FALSE)))
  invisible(list(M = M, m = m))
}

cat("\n== Sopravvivenza globale, una variabile alla volta (rischio di morte per ogni deviazione standard) ==\n")
cat("(proliferazione, MYBL2, MKI67: per ogni DS in PIU'; MBNL e cellule normali: per ogni DS in MENO)\n")
o <- list()
o$pro   <- riga(PRIM, "pro", +1)
o$MYBL2 <- riga(PRIM, "MYBL2", +1)
o$MKI67 <- riga(PRIM, "MKI67", +1)
o$norm  <- riga(PRIM, "norm", -1)
o$MBNL2 <- riga(PRIM, "MBNL2", -1)
o$MBNL1 <- riga(PRIM, "MBNL1", -1)
o$MBNL3 <- riga(PRIM, "MBNL3", -1)

cat("\n== Permutazioni degli esiti dentro ogni raccolta (", NPERM, ") ==\n")
vars <- c("pro", "MBNL2", "MBNL1"); verso <- c(pro = +1, MBNL2 = -1, MBNL1 = -1)
oss <- sapply(vars, function(v) verso[v] * meta(per_raccolta(PRIM, v))[3])
cnt <- setNames(rep(0, length(vars)), vars)
for (i in seq_len(NPERM)) {
  Pp <- lapply(PRIM, function(r) { k <- sample(nrow(r$cl)); r$cl$os_t <- r$cl$os_t[k]; r$cl$os_ev <- r$cl$os_ev[k]; r })
  zp <- sapply(vars, function(v) verso[v] * meta(per_raccolta(Pp, v))[3])
  cnt <- cnt + (zp >= oss)
}
pperm <- (cnt + 1) / (NPERM + 1); names(pperm) <- vars
for (v in vars) cat(sprintf("%-6s z osservato %+.2f  p di permutazione a una coda %.4f\n", v, oss[v], pperm[v]))

cat("\n== Verdetto secondo la regola ==\n")
valid <- pperm["pro"] < 0.05
cat("Validità (proliferazione predice esito peggiore, p < 0,05):", ifelse(valid, "PASSA", "NON PASSA"), "\n")
for (g in c("MBNL2", "MBNL1")) {
  M <- o[[g]]$M; d <- -M[, 1] / M[, 2]            # positive = expected direction
  nconc <- sum(d > 0, na.rm = TRUE); contro <- any(pnorm(-d, lower.tail = FALSE) < 0.05, na.rm = TRUE)
  vale <- (pperm[g] < 0.025) && nconc >= 2 && !contro
  cat(sprintf("%s: p di permutazione %.4f (soglia 0,025) | raccolte nel verso atteso %d su 3 | raccolta contraria significativa: %s -> %s\n", g, pperm[g], nconc, ifelse(contro, "sì", "no"), ifelse(vale, "VALE", "NON VALE")))
}

cat("\n== Modello con proliferazione e cellule normali tenute ferme (rischio per ogni DS in meno del gene) ==\n")
for (g in c("MBNL2", "MBNL1")) riga(PRIM, g, -1, cov = c("pro", "norm"), etichetta = "| pro, norm")
riga(PRIM, "pro", +1, cov = c("norm"), etichetta = "| norm")
for (g in c("MBNL2", "MBNL1")) riga(PRIM, g, -1, cov = c("pro"), etichetta = "| pro")
for (g in c("MBNL2", "MBNL1")) riga(PRIM, g, -1, cov = c("norm"), etichetta = "| norm")

cat("\n== Secondarie ==\n")
cat("Sopravvivenza libera da eventi:\n"); for (g in c("pro", "MBNL2", "MBNL1")) riga(PRIM, g, ifelse(g == "pro", +1, -1), tt = "efs_t", ee = "efs_ev")
cat("A con tutti i 44 pazienti (anche metastasi e ricadute):\n"); for (g in c("pro", "MBNL2", "MBNL1")) riga(R, g, ifelse(g == "pro", +1, -1))
b <- R$B; cont <- as.numeric(b$cl$contenuto == ">70%"); cat("B, contenuto tumorale >70%:", sum(cont), "su", length(cont), "\n")
for (g in c("MBNL2", "MBNL1")) { x <- cox1(b$cl$os_t, b$cl$os_ev, b$z[g, ], data.frame(cont = cont)); cat(sprintf("B, %s con il contenuto tumorale tenuto fermo: rischio x%.2f per DS in meno (p a una coda %.3f)\n", g, exp(-x[1]), pnorm(-x[1] / x[2], lower.tail = FALSE))) }

cat("\n== Posizione tra tutti i geni comuni alle tre raccolte ==\n")
zc <- sapply(com, function(g) meta(per_raccolta(PRIM, g))[3])
zc <- zc[is.finite(zc)]
cat("geni valutati:", length(zc), "| quota con p a una coda < 0,025 nel verso 'meno gene = più rischio':", round(mean(pnorm(zc) < 0.025), 4), "| nel verso opposto:", round(mean(pnorm(-zc) < 0.025), 4), "\n")
for (g in c("MBNL2", "MBNL1", "MYBL2", "MKI67")) cat(sprintf("%s: z combinato %+.2f, percentile tra i geni (0 = il più protettivo) %.1f\n", g, zc[g], 100 * mean(zc <= zc[g])))
write.table(data.frame(gene = names(zc), z = zc), paste0(S, "all_genes_z.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("i 15 geni più 'protettivi':", paste(names(sort(zc))[1:15], collapse = ", "), "\n")
cat("i 15 geni più 'di rischio':", paste(names(sort(zc, decreasing = TRUE))[1:15], collapse = ", "), "\n")

cat("\n== Descrittivo: vivi a 5 anni, sotto e sopra la mediana (dentro ogni raccolta, poi insieme) ==\n")
for (g in c("MBNL2", "MBNL1", "pro")) {
  d <- do.call(rbind, lapply(names(PRIM), function(n) { r <- PRIM[[n]]; x <- var_di(r, g); data.frame(t = r$cl$os_t, e = r$cl$os_ev, basso = x < median(x), racc = n) }))
  f <- summary(survfit(Surv(t, e) ~ basso, data = d), times = 60, extend = TRUE)
  lr <- survdiff(Surv(t, e) ~ basso + strata(racc), data = d)
  cat(sprintf("%s: vivi a 5 anni %.0f%% (valore alto, n %d) contro %.0f%% (valore basso, n %d); log-rank stratificato p %.3f\n", g, 100 * f$surv[1], sum(!d$basso), 100 * f$surv[2], sum(d$basso), 1 - pchisq(lr$chisq, 1)))
}
saveRDS(list(o = o, pperm = pperm, oss = oss), paste0(S, "result.rds"))
