.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/"); DATI <- Sys.getenv("FMS_DATI", paste0(RADICE, "dati/"))
# Adult sarcomas (TCGA-SARC): (1) rank of MBNL1 among all genes with the sarcoma type held fixed; (2) test S3, survival.
# Clinical table: the public one of the Broad (see tcga_sarcoma_clinical.R).
# Inputs prepared by tcga_sarcoma_prepare.py: tcga_sarcoma/expression.tsv (tumors x genes, TOIL), tcga_sarcoma/tumors.tsv (id, score, proliferation).
# usage: Rscript tcga_sarcoma_survival.R > tcga_sarcoma/result.log
suppressMessages(library(survival)); set.seed(1)
D <- paste0(RADICE, ""); source(paste0(RADICE, "tcga_sarcoma_clinical.R"))
num <- function(v) suppressWarnings(as.numeric(as.character(v)))
dd <- do.call(pmax, c(lapply(cl[, grep("days_to_death$", cn), drop = FALSE], num), na.rm = TRUE)); df <- do.call(pmax, c(lapply(cl[, grep("days_to_last_followup$", cn), drop = FALSE], num), na.rm = TRUE))
vs <- apply(cl[, grep("vital_status$", cn), drop = FALSE], 1, function(r) any(tolower(as.character(r)) == "dead", na.rm = TRUE))
K <- data.frame(paz = toupper(as.character(cl[["patient.bcr_patient_barcode"]])), isto = as.character(cl[["patient.primary_pathology.histological_type"]]), morto = as.integer(vs | is.finite(dd)), stringsAsFactors = FALSE)
K$giorni <- ifelse(K$morto == 1, dd, df); K$eta <- num(cl[["patient.primary_pathology.age_at_initial_pathologic_diagnosis"]]); K$sesso <- as.character(cl[["patient.gender"]])
Tm <- read.delim(paste0(D, "tcga_sarcoma/tumors.tsv"), stringsAsFactors = FALSE); Tm$paz <- substr(Tm$id, 1, 12); Tm <- Tm[!duplicated(Tm$paz), ]; X <- merge(Tm, K, by = "paz")
tab <- table(X$isto); X$tipo <- ifelse(X$isto %in% names(tab)[tab >= 20], X$isto, "altri"); cat("pazienti con punteggio e tabella clinica:", nrow(X), "\n"); print(table(X$tipo))
# (1) rank of MBNL1 among all genes
E <- as.matrix(read.delim(paste0(D, "tcga_sarcoma/expression.tsv"), row.names = 1, check.names = FALSE)); E <- E[X$id, ]; E <- E[, apply(E, 2, sd) > 0]
pos <- function(idx, cov = NULL, nome) {
  y <- rank(X$punteggio[idx]); R <- apply(E[idx, , drop = FALSE], 2, rank)
  if (!is.null(cov)) { Z <- model.matrix(~ cov); y <- y - Z %*% qr.solve(Z, y); R <- R - Z %*% qr.solve(Z, R) }
  r <- as.numeric(cor(R, y)); names(r) <- colnames(E); o <- sort(r)
  cat(sprintf("%s (%d tumori): MBNL1 %+.3f, posizione %d su %d (%.2f%%) | MBNL2 %+.3f (%.2f%%) | primi: %s\n", nome, sum(idx), r["MBNL1"], sum(r <= r["MBNL1"], na.rm = TRUE), sum(!is.na(r)), 100 * mean(r <= r["MBNL1"], na.rm = TRUE), r["MBNL2"], 100 * mean(r <= r["MBNL2"], na.rm = TRUE), paste(sprintf("%s %+.2f", names(o)[1:8], o[1:8]), collapse = ", ")))
}
tutti <- rep(TRUE, nrow(X)); lms <- grepl("leiomyosarcoma", X$isto)
pos(tutti, NULL, "tutti i sarcomi, semplice"); pos(tutti, factor(X$tipo), "(a) tipo di sarcoma fermo"); pos(lms, NULL, "(b) solo leiomiosarcomi"); pos(!lms, factor(X$tipo[!lms]), "(c) non leiomiosarcomi, tipo fermo")
for (k in names(tab)[tab >= 20]) if (!grepl("leiomyosarcoma", k)) pos(X$isto == k, NULL, paste0("    solo ", k))
# (2) test S3: survival
S <- X[is.finite(X$giorni) & X$giorni > 0 & !is.na(X$eta), ]; cat(sprintf("\nPROVA S3: pazienti %d | decessi %d | osservazione mediana %.0f giorni\n", nrow(S), sum(S$morto), median(S$giorni)))
z <- function(v) as.numeric(scale(v)); S$zs <- z(S$punteggio); S$zm <- -z(S$MBNL1); S$zp <- z(S$pro); S$zm2 <- -z(S$MBNL2)
cox <- function(f) { m <- coxph(as.formula(paste("Surv(giorni, morto) ~", f, "+ eta + sesso + strata(tipo)")), data = S); s <- summary(m)$coefficients[1, ]; c(b = s[["coef"]], z = s[["z"]]) }
perm <- function(f, n = 5000) { o <- cox(f)[["z"]]; S0 <- S; k <- 0
  for (i in 1:n) { for (t in unique(S$tipo)) { j <- which(S$tipo == t); p <- sample(j); S0$giorni[j] <- S$giorni[p]; S0$morto[j] <- S$morto[p] }
    m <- tryCatch(summary(coxph(as.formula(paste("Surv(giorni, morto) ~", f, "+ eta + sesso + strata(tipo)")), data = S0))$coefficients[1, "z"], error = function(e) NA); if (!is.na(m) && m >= o) k <- k + 1 }
  (k + 1) / (n + 1) }
riga <- function(f, nome) { r <- cox(f); m <- coxph(as.formula(paste("Surv(giorni, morto) ~", f, "+ eta + sesso + strata(tipo)")), data = S); ci <- exp(confint(m)[1, ]); p <- perm(f)
  cat(sprintf("%s: rischio x%.2f [%.2f; %.2f] per ogni deviazione standard, z %+.2f, p di permutazione a una coda %.4f\n", nome, exp(r[["b"]]), ci[1], ci[2], r[["z"]], p)); p }
pv <- riga("zp", "validita': proliferazione (piu' alta)"); ps <- riga("zs", "punteggio di montaggio (piu' alto = piu' 'da MBNL basso')"); pm <- riga("zm", "MBNL1 (piu' bassa)"); p2 <- riga("zm2", "MBNL2 (piu' bassa), descrittivo")
cat(sprintf("validita' %s | PROVA S3: %s\n", ifelse(pv < .05, "PASSA", "NON PASSA (non valutabile)"), ifelse(pv >= .05, "NON VALUTABILE", ifelse(min(ps, pm) < .025, "VALE", "NON VALE"))))
m <- coxph(Surv(giorni, morto) ~ zs + zp + eta + sesso + strata(tipo), data = S); print(round(summary(m)$coefficients[1:2, c(1, 2, 4, 5)], 4)); m <- coxph(Surv(giorni, morto) ~ zm + zp + eta + sesso + strata(tipo), data = S); print(round(summary(m)$coefficients[1:2, c(1, 2, 4, 5)], 4))
for (k in names(table(S$tipo))) { q <- S[S$tipo == k, ]; if (sum(q$morto) >= 8) { m1 <- summary(coxph(Surv(giorni, morto) ~ zs, data = q))$coefficients; m2 <- summary(coxph(Surv(giorni, morto) ~ zm, data = q))$coefficients; cat(sprintf("   %s (%d pazienti, %d decessi): punteggio x%.2f (p %.3f) | MBNL1 bassa x%.2f (p %.3f)\n", k, nrow(q), sum(q$morto), m1[1, 2], m1[1, 5], m2[1, 2], m2[1, 5])) } }
