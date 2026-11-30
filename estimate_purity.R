.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# ESTIMATE (Yoshihara 2013) in place of our normal-cell score. Rule in the work log (29/11/2026, 00:10). usage: Rscript estimate_purity.R
suppressMessages(library(estimate)); set.seed(1); O <- paste0(RADICE, "screens/"); sink(paste0(O, "estimate.log"), split = TRUE)
cat("estimate", as.character(packageVersion("estimate")), "\n")
est <- function(L, nome) {   # L: genes x samples, log2
  fi <- paste0(O, "est_", nome, "_in.tsv"); fg <- paste0(O, "est_", nome, ".gct"); fo <- paste0(O, "est_", nome, "_out.gct")
  write.table(data.frame(GeneSymbol = rownames(L), L, check.names = FALSE), fi, sep = "\t", quote = FALSE, row.names = FALSE)
  invisible(capture.output(filterCommonGenes(fi, fg, id = "GeneSymbol"))); invisible(capture.output(estimateScore(fg, fo, platform = "illumina")))
  s <- read.delim(fo, skip = 2, check.names = FALSE); r <- t(s[, -(1:2)]); colnames(r) <- s[, 1]; rownames(r) <- colnames(L); unlink(c(fi, fg)); as.data.frame(r) }
res <- function(y, C) if (is.null(C)) rank(y) else residuals(lm(rank(y) ~ ., data = as.data.frame(C)))
pc <- function(x, y, C = NULL) cor(res(x, C), res(y, C))
perm <- function(x, y, C, lato, n = 10000) { o <- pc(x, y, C); rx <- res(x, C); ry <- res(y, C); v <- replicate(n, cor(sample(rx), ry)); mean(c(if (lato < 0) v <= o else v >= o, TRUE)) }
perpaz <- function(d, v, pz) as.data.frame(lapply(d[v], function(x) tapply(x, pz, mean)))

cat("\n=== DSRCT dei pazienti (57 tumori) ===\n")
X <- as.matrix(read.delim(gzfile(paste0(RADICE, "master_regulators/dsrct_tum_counts.tsv.gz")), row.names = 1, check.names = FALSE)); L <- log2(t(t(X) / colSums(X)) * 1e6 + 1)
V <- read.csv(paste0(RADICE, "dsrct_tumors/test_v.csv"), row.names = 1, check.names = FALSE); k <- intersect(colnames(L), rownames(V)[V$tessuto == "DSRCT" & is.finite(V$punteggio)]); V <- V[k, ]
E <- est(L[, k], "dsrct"); V$stroma <- E$StromalScore; V$imm <- E$ImmuneScore; V$estim <- E$ESTIMATEScore
cat(sprintf("tumori %d | ESTIMATE contro il nostro punteggio di cellule normali: stroma %+.2f, immunitario %+.2f, somma %+.2f\n", nrow(V), cor(V$stroma, V$norm, method = "spearman"), cor(V$imm, V$norm, method = "spearman"), cor(V$estim, V$norm, method = "spearman")))
cat(sprintf("MBNL1 contro stroma %+.2f, immunitario %+.2f | punteggio di splicing contro stroma %+.2f, immunitario %+.2f\n", cor(V$MBNL1, V$stroma, method = "spearman"), cor(V$MBNL1, V$imm, method = "spearman"), cor(V$punteggio, V$stroma, method = "spearman"), cor(V$punteggio, V$imm, method = "spearman")))
C1 <- V[, c("stroma", "imm")]; P <- perpaz(V, c("punteggio", "MBNL1", "att", "stroma", "imm", "pro", "norm"), V$paz)
cat(sprintf("E1 splicing-MBNL1: semplice %+.3f | nostro punteggio fermo %+.3f | stroma e immunitario ESTIMATE fermi %+.3f (p perm. %.4f) | per paziente (%d) %+.3f (p %.4f)\n",
  pc(V$punteggio, V$MBNL1), pc(V$punteggio, V$MBNL1, V["norm"]), pc(V$punteggio, V$MBNL1, C1), perm(V$punteggio, V$MBNL1, C1, -1), nrow(P), pc(P$punteggio, P$MBNL1, P[, c("stroma", "imm")]), perm(P$punteggio, P$MBNL1, P[, c("stroma", "imm")], -1)))
W <- V[is.finite(V$att), ]; C2 <- W[, c("stroma", "imm", "pro")]; PW <- perpaz(W, c("MBNL1", "att", "stroma", "imm", "pro", "punteggio"), W$paz)
cat(sprintf("E2 attivita' della fusione-MBNL1: semplice %+.3f | nostro punteggio e proliferazione fermi %+.3f | stroma, immunitario, proliferazione fermi %+.3f (p perm. %.4f) | per paziente (%d) %+.3f (p %.4f)\n",
  pc(W$att, W$MBNL1), pc(W$att, W$MBNL1, W[, c("norm", "pro")]), pc(W$att, W$MBNL1, C2), perm(W$att, W$MBNL1, C2, -1), nrow(PW), pc(PW$att, PW$MBNL1, PW[, c("stroma", "imm", "pro")]), perm(PW$att, PW$MBNL1, PW[, c("stroma", "imm", "pro")], -1)))
cat(sprintf("   (descrittivo) attivita' della fusione-splicing, stessi fattori fermi: %+.3f | attivita' contro stroma %+.2f, immunitario %+.2f\n", pc(W$att, W$punteggio, C2), cor(W$att, W$stroma, method = "spearman"), cor(W$att, W$imm, method = "spearman")))

cat("\n=== sarcomi di adulti TCGA ===\n")
S <- t(as.matrix(read.delim(paste0(RADICE, "tcga_sarcoma/expression.tsv"), row.names = 1, check.names = FALSE))); tu <- read.delim(paste0(RADICE, "tcga_sarcoma/tumors.tsv"), row.names = 1); ti <- read.delim(paste0(RADICE, "tcga_sarcoma/type.tsv"), row.names = 1)
k <- Reduce(intersect, list(colnames(S), rownames(tu), rownames(ti))); S <- S[, k]; tp <- ti[k, "tipo"]; tp[tp %in% names(which(table(tp) < 20))] <- "altri"
E <- est(S, "sarc"); Ct <- model.matrix(~tp)[, -1, drop = FALSE]; Ce <- cbind(Ct, stroma = E$StromalScore, imm = E$ImmuneScore)
cat(sprintf("E3 tumori %d | splicing-MBNL1: tipo fermo %+.3f | tipo, stroma e immunitario fermi %+.3f (p perm. %.4f) | MBNL1 contro stroma %+.2f, immunitario %+.2f (tipo fermo)\n",
  length(k), pc(tu[k, "punteggio"], tu[k, "MBNL1"], Ct), pc(tu[k, "punteggio"], tu[k, "MBNL1"], Ce), perm(tu[k, "punteggio"], tu[k, "MBNL1"], Ce, -1), pc(tu[k, "MBNL1"], E$StromalScore, Ct), pc(tu[k, "MBNL1"], E$ImmuneScore, Ct)))
sink()
