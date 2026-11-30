.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Test GS (rule in the work log, 26/11/2026). GS1: DESeq2 on each experiment in culture. GS2: corto networks on tumors and master regulator analysis.
# usage: Rscript deseq2_corto_master_regulators.R  -> master_regulators/deseq_mbnl.tsv, master_regulators/deseq_stat.tsv.gz, master_regulators/mra_<tumore>.tsv, master_regulators/result.log
suppressMessages({library(DESeq2); library(corto)})
O <- paste0(RADICE, "master_regulators/"); set.seed(1); sink(paste0(O, "result.log"), split = TRUE)
cat("R", as.character(getRversion()), "| DESeq2", as.character(packageVersion("DESeq2")), "| corto", as.character(packageVersion("corto")), "\n")
C <- as.matrix(read.delim(gzfile(paste0(O, "culture_counts.tsv.gz")), row.names = 1, check.names = FALSE))
D <- read.delim(paste0(O, "culture_design.tsv"), stringsAsFactors = FALSE); D$id <- paste(D$tumore, D$tipo, D$studio, D$confronto, sep = " | ")
ids <- unique(D$id); STAT <- list(); RIG <- list()
cat("\n=== GS1: DESeq2, trattato contro controllo, in ogni confronto ===\n")
for (i in ids) {
  d <- D[D$id == i, ]; d <- d[!duplicated(d$gsm), ]; x <- C[, d$gsm]; x <- x[rowSums(x) >= 10, ]
  cd <- data.frame(g = factor(d$lato, levels = c("controllo", "perdita")), row.names = d$gsm)
  r <- results(DESeq(DESeqDataSetFromMatrix(x, cd, ~g), quiet = TRUE), contrast = c("g", "perdita", "controllo"))
  STAT[[i]] <- setNames(r$stat, rownames(r))
  for (g in c("MBNL1", "MBNL2", "MBNL3")) if (g %in% rownames(r))
    RIG[[length(RIG) + 1]] <- data.frame(tumore = d$tumore[1], tipo = d$tipo[1], studio = d$studio[1], confronto = d$confronto[1], n = paste0(sum(d$lato == "perdita"), "v", sum(d$lato == "controllo")),
                                         gene = g, log2FC = r[g, "log2FoldChange"], padj = r[g, "padj"], base = r[g, "baseMean"])
}
R <- do.call(rbind, RIG); write.table(R, paste0(O, "deseq_mbnl.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (g in c("MBNL2", "MBNL1", "MBNL3")) for (k in list(c("Ewing", "spento"), c("DSRCT", "spento"), c("DSRCT", "acceso"))) {
  s <- R[R$gene == g & R$tumore == k[1] & R$tipo == k[2], ]; su <- if (k[2] == "spento") s$log2FC > 0 else s$log2FC < 0
  cat(sprintf("%s  %s %s: confronti %d | verso atteso %d | verso atteso con padj<0.05: %d | log2FC mediano %+.2f (da %+.2f a %+.2f)\n", g, k[1], k[2], nrow(s), sum(su, na.rm = TRUE),
              sum(su & s$padj < 0.05, na.rm = TRUE), median(s$log2FC, na.rm = TRUE), min(s$log2FC, na.rm = TRUE), max(s$log2FC, na.rm = TRUE)))
}
print(R[R$gene %in% c("MBNL1", "MBNL2"), c("tumore", "tipo", "studio", "confronto", "n", "gene", "log2FC", "padj")], digits = 3, row.names = FALSE)

cat("\n=== GS2: reti corto sui tumori dei pazienti e master regulator ===\n")
reg <- readLines(paste0(O, "regulators.txt"))
rete <- function(file, nome) {
  fr <- paste0(O, "rete_", nome, ".rds"); if (file.exists(fr)) return(readRDS(fr))
  x <- as.matrix(read.delim(gzfile(paste0(O, file)), row.names = 1, check.names = FALSE)); x <- x[rowSums(x >= 10) >= ncol(x) * 0.5, ]
  v <- assay(vst(DESeqDataSetFromMatrix(x, data.frame(a = rep(1, ncol(x)), row.names = colnames(x)), ~1), blind = TRUE))
  cen <- intersect(reg, rownames(v)); cat(nome, ": tumori", ncol(v), "geni", nrow(v), "centroidi", length(cen), "\n")
  n <- corto(v, centroids = cen, nbootstraps = 200, p = 1e-2, nthreads = 6, verbose = FALSE); saveRDS(n, fr); n
}
stouffer <- function(z) sum(z) / sqrt(length(z))
for (tum in c("Ewing", "DSRCT")) {
  n <- rete(if (tum == "Ewing") "icgc_counts.tsv.gz" else "dsrct_tum_counts.tsv.gz", tum)
  gr <- sapply(n, function(r) length(r$tfmode)); n <- n[gr >= 10]; cat(tum, ": regolatori con almeno 10 bersagli:", length(n), "| mediana bersagli", median(gr[gr >= 10]), "\n")
  for (tipo in unique(D$tipo[D$tumore == tum])) {
    ii <- unique(D$id[D$tumore == tum & D$tipo == tipo]); NES <- sapply(ii, function(i) { m <- mra(STAT[[i]][is.finite(STAT[[i]])], regulon = n, minsize = 10, nperm = 1000, nthreads = 6); m$nes[names(n)] })
    rownames(NES) <- names(n); st <- sapply(ii, function(i) D$studio[D$id == i][1])
    perstudio <- sapply(unique(st), function(s) rowMeans(NES[, st == s, drop = FALSE], na.rm = TRUE)); z <- apply(perstudio, 1, function(v) stouffer(v[is.finite(v)]))
    p <- 2 * pnorm(-abs(z)); padj <- p.adjust(p, "BH"); o <- order(-z); T <- data.frame(regolatore = names(z), z = z, padj = padj, positivi = rowSums(NES > 0, na.rm = TRUE), confronti = ncol(NES), bersagli = gr[names(z)])[o, ]
    T$posizione <- seq_len(nrow(T)); write.table(T, paste0(O, "mra_", tum, "_", tipo, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("\n%s, fusione %s (%d confronti, %d studi): regolatori %d; con padj<0.05: %d positivi, %d negativi\n", tum, tipo, ncol(NES), ncol(perstudio), nrow(T), sum(T$padj < 0.05 & T$z > 0), sum(T$padj < 0.05 & T$z < 0)))
    for (g in c("MBNL1", "MBNL2", "MBNL3", "RBFOX2", "QKI", "RBPMS", "CELF1", "PTBP1")) if (g %in% T$regolatore) { r <- T[T$regolatore == g, ]
      cat(sprintf("   %-7s z unito %+6.2f  padj %.3g  posizione %d su %d (%.1f%% dall'alto)  NES positivo in %d su %d  bersagli %d\n", g, r$z, r$padj, r$posizione, nrow(T), 100 * r$posizione / nrow(T), r$positivi, r$confronti, r$bersagli)) }
      else cat("   ", g, ": senza rete (meno di 10 bersagli)\n")
    cat("   primi 12:", paste(head(T$regolatore, 12), collapse = ", "), "\n   ultimi 12:", paste(tail(T$regolatore, 12), collapse = ", "), "\n")
  }
}
sink()
