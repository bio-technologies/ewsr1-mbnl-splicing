.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Test N1 (rule in the work log, 28/11/2026, 23:12): activity of the MBNL1 network in the single tumors, against splicing and survival.
# The network is always applied to tumors different from those it was built on. usage: Rscript mbnl1_network_activity.R  -> screens/mbnl1_network_activity.log
suppressMessages(library(survival)); set.seed(1)
O <- paste0(RADICE, "screens/"); sink(paste0(O, "mbnl1_network_activity.log"), split = TRUE)
NE <- readRDS(paste0(RADICE, "master_regulators/rete_Ewing.rds")); ND <- readRDS(paste0(RADICE, "master_regulators/rete_DSRCT.rds"))
att <- function(Z, net, g) { r <- net[[g]]; w <- r$tfmode * r$likelihood; k <- intersect(names(w), rownames(Z)); k <- setdiff(k, c("MBNL1", "MBNL2", "MBNL3"))
  if (length(k) < 20) return(NULL); a <- colSums(Z[k, , drop = FALSE] * w[k], na.rm = TRUE) / sum(abs(w[k])); attr(a, "n") <- length(k); a }
zz <- function(X) { Z <- t(scale(t(X))); Z[is.finite(rowSums(Z)), , drop = FALSE] }
res <- function(y, C) if (is.null(C)) rank(y) else residuals(lm(rank(y) ~ ., data = as.data.frame(C)))
pc <- function(x, y, C = NULL) cor(res(x, C), res(y, C))
perm <- function(x, y, C = NULL, n = 5000) { o <- pc(x, y, C); rx <- res(x, C); ry <- res(y, C); mean(c(replicate(n, cor(sample(rx), ry)) <= o, TRUE)) }
cat("rete Ewing: bersagli di MBNL1", length(NE$MBNL1$tfmode), ", di MBNL2", length(NE$MBNL2$tfmode), "| rete DSRCT: MBNL1", length(ND$MBNL1$tfmode), ", MBNL2", length(ND$MBNL2$tfmode), "\n")

cat("\n=== (a) SPLICING: punteggio della firma contro attivita' della rete (rete costruita su un'altra raccolta) ===\n")
riga <- function(nome, Z, punt, mb1, tipo = NULL, net) {
  C <- if (is.null(tipo) || length(unique(tipo)) < 2) NULL else model.matrix(~tipo)[, -1, drop = FALSE]
  for (g in c("MBNL1", "MBNL2")) { a <- att(Z, net, g); if (is.null(a)) { cat(nome, g, ": rete troppo piccola\n"); next }
    C2 <- cbind(C, mb1 = rank(mb1))
    cat(sprintf("%-34s rete di %s (%4d bersagli) | punteggio-attivita' %+.3f (p perm. %.4f) | punteggio-espressione MBNL1 %+.3f | attivita' a MBNL1 ferma %+.3f | attivita'-espressione MBNL1 %+.3f\n",
                nome, g, attr(a, "n"), pc(punt, a, C), perm(punt, a, C), pc(punt, mb1, C), pc(punt, a, C2), pc(a, mb1, C))) } }
# Patient DSRCT (Ewing network)
X <- as.matrix(read.delim(gzfile(paste0(RADICE, "master_regulators/dsrct_tum_counts.tsv.gz")), row.names = 1, check.names = FALSE)); X <- X[rowSums(X >= 10) >= ncol(X) * 0.5, ]
L <- log2(t(t(X) / colSums(X)) * 1e6 + 1); E <- read.csv(paste0(RADICE, "dsrct_tumors/result.csv"), row.names = 1, check.names = FALSE); k <- intersect(colnames(L), rownames(E)[is.finite(E$punteggio)])
riga(sprintf("DSRCT dei pazienti (%d tumori)", length(k)), zz(L[, k]), E[k, "punteggio"], L["MBNL1", k], NULL, NE)
pz <- E[k, "paz"]; a <- att(zz(L[, k]), NE, "MBNL1"); cat(sprintf("   un valore per paziente (%d): punteggio-attivita' %+.3f\n", length(unique(pz)), cor(tapply(E[k, "punteggio"], pz, mean), tapply(a, pz, mean), method = "spearman")))
# pediatric sarcomas in the mouse (Ewing network)
C <- read.delim(paste0(RADICE, "stjude/paz_Tumor.tsv"), check.names = FALSE); sy <- C$symbol; C <- as.matrix(C[, -(1:2)]); C <- C[, !(grepl("^SJOS", colnames(C)) & grepl("EWS$", colnames(C)))]
colnames(C) <- sub("\\|.*", "", colnames(C)); C <- rowsum(C, sy); L <- log2(t(t(C) / colSums(C)) * 1e6 + 1); L <- L[apply(L, 1, median) >= 1 & apply(L, 1, sd) > 0, ]
T <- read.csv(paste0(RADICE, "results/pdx_tumors.csv")); T <- T[is.finite(T$punteggio) & T$paz %in% colnames(L), ]
riga(sprintf("sarcomi nel topo (%d pazienti)", nrow(T)), zz(L[, T$paz]), T$punteggio, L["MBNL1", T$paz], T$tipo, NE)
# TCGA adult sarcomas (Ewing network)
S <- read.delim(paste0(RADICE, "tcga_sarcoma/expression.tsv"), row.names = 1, check.names = FALSE); S <- t(as.matrix(S)); tu <- read.delim(paste0(RADICE, "tcga_sarcoma/tumors.tsv"), row.names = 1); ti <- read.delim(paste0(RADICE, "tcga_sarcoma/type.tsv"), row.names = 1)
k <- Reduce(intersect, list(colnames(S), rownames(tu), rownames(ti))); S <- S[apply(S[, k], 1, sd, na.rm = TRUE) > 0, k]; tp <- ti[k, "tipo"]; tp[tp %in% names(which(table(tp) < 20))] <- "altri"
riga(sprintf("sarcomi di adulti TCGA (%d)", length(k)), zz(S), tu[k, "punteggio"], S["MBNL1", ], tp, NE)

cat("\n=== (b) SOPRAVVIVENZA: 4 raccolte di Ewing, attivita' della rete di MBNL costruita sui DSRCT ===\n")
P <- paste0(RADICE, "survival/")
leggi <- function(n) { z <- as.matrix(read.delim(gzfile(paste0(P, n, "_z.tsv.gz")), row.names = 1, check.names = FALSE)); cl <- read.delim(paste0(P, n, "_clin.tsv"), row.names = 1, check.names = FALSE)
  z <- zz(z[, rownames(cl), drop = FALSE]); for (g in c("MBNL1", "MBNL2")) { a <- att(z, ND, g); cl[[paste0("A", g)]] <- as.numeric(a); cl[[paste0("n", g)]] <- attr(a, "n") }; cl }
R <- list(A = leggi("A"), B = leggi("B"), C = leggi("C"), D = leggi("D")); R$A <- R$A[R$A$primario == 1, ]
cat(paste(sapply(names(R), function(n) sprintf("%s: %d malati, %d decessi, bersagli MBNL1 %d, MBNL2 %d", n, nrow(R[[n]]), sum(R[[n]]$os_ev), R[[n]]$nMBNL1[1], R[[n]]$nMBNL2[1])), collapse = " | "), "\n")
cx <- function(d, f) { m <- coxph(as.formula(f), data = d); c(coef(m)[1], sqrt(diag(m$var))[1]) }
meta <- function(M) { w <- 1 / M[, 2]^2; b <- sum(w * M[, 1]) / sum(w); se <- sqrt(1 / sum(w)); c(b, se, b / se) }
rg <- function(et, f) { M <- t(sapply(R, function(d) { for (v in c("pro", "norm", "MBNL2", "MBNL1", "AMBNL1", "AMBNL2")) d[[v]] <- as.numeric(scale(d[[v]])); cx(d, f) })); m <- meta(M)
  cat(sprintf("%-50s", et), paste(sprintf("%s x%.2f", rownames(M), exp(M[, 1])), collapse = " | "),
      sprintf("|| insieme x%.2f [%.2f; %.2f] per ogni DS in piu', p a una coda (meno = piu' rischio) %.4f, sotto 1 in %d su 4\n", exp(m[1]), exp(m[1] - 1.96 * m[2]), exp(m[1] + 1.96 * m[2]), pnorm(m[3]), sum(M[, 1] < 0))) }
rg("attivita' rete MBNL1", "Surv(os_t, os_ev) ~ AMBNL1"); rg("attivita' rete MBNL1 + normali + proliferazione", "Surv(os_t, os_ev) ~ AMBNL1 + norm + pro")
rg("attivita' rete MBNL2", "Surv(os_t, os_ev) ~ AMBNL2"); rg("attivita' rete MBNL2 + normali + proliferazione", "Surv(os_t, os_ev) ~ AMBNL2 + norm + pro")
rg("espressione MBNL1 (riferimento)", "Surv(os_t, os_ev) ~ MBNL1"); rg("espressione MBNL2 (riferimento)", "Surv(os_t, os_ev) ~ MBNL2")
rg("proliferazione (riferimento)", "Surv(os_t, os_ev) ~ pro")
for (n in names(R)) cat(sprintf("   %s: attivita' MBNL1 contro espressione MBNL1 %+.2f, contro proliferazione %+.2f, contro cellule normali %+.2f\n", n,
  cor(R[[n]]$AMBNL1, R[[n]]$MBNL1, method = "spearman"), cor(R[[n]]$AMBNL1, R[[n]]$pro, method = "spearman"), cor(R[[n]]$AMBNL1, R[[n]]$norm, method = "spearman")))
sink()
