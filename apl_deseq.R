.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Test APL (rule in the work log, 22:54 of 27/11/2026), part A5: DESeq2 in each experiment with the samples in ARCHS4.
# With one sample per side DESeq2 cannot be used: the log2 ratio of the counts per million is reported (padj missing).
# usage: Rscript apl_deseq.R -> apl/deseq_mbnl.tsv, apl/deseq.log
suppressMessages(library(DESeq2)); O <- paste0(RADICE, "apl/"); sink(paste0(O, "deseq.log"), split = TRUE)
cat("R", as.character(getRversion()), "| DESeq2", as.character(packageVersion("DESeq2")), "\n")
C <- as.matrix(read.delim(gzfile(paste0(O, "expression_culture.tsv.gz")), row.names = 1, check.names = FALSE))
D <- read.delim(paste0(O, "expression_design.tsv"), stringsAsFactors = FALSE); D$id <- paste(D$parte, D$studio, D$confronto, sep = " | ")
GENI <- c("MBNL1", "MBNL2", "MBNL3", "MKI67", "ITGAM", "CEBPE", "RARB", "CD44", "PML", "RARA", "CELF1", "RBFOX2"); RIG <- list()
for (i in unique(D$id)) {
  d <- D[D$id == i, ]; d <- d[!duplicated(d$gsm), ]; x <- C[, d$gsm, drop = FALSE]; x <- x[rowSums(x) >= 10, ]; nt <- sum(d$lato == "trattato"); nc <- sum(d$lato == "controllo")
  if (min(nt, nc) >= 2) {
    cd <- data.frame(g = factor(d$lato, levels = c("controllo", "trattato")), row.names = d$gsm)
    r <- results(DESeq(DESeqDataSetFromMatrix(x, cd, ~g), quiet = TRUE), contrast = c("g", "trattato", "controllo")); lf <- setNames(r$log2FoldChange, rownames(r)); pa <- setNames(r$padj, rownames(r)); met <- "DESeq2"
  } else {
    cpm <- t(t(x) / colSums(x)) * 1e6; a <- rowMeans(cpm[, d$gsm[d$lato == "trattato"], drop = FALSE]); b <- rowMeans(cpm[, d$gsm[d$lato == "controllo"], drop = FALSE])
    lf <- log2((a + 1) / (b + 1)); pa <- setNames(rep(NA, length(lf)), names(lf)); met <- "rapporto"
  }
  for (g in GENI) if (g %in% names(lf)) RIG[[length(RIG) + 1]] <- data.frame(parte = d$parte[1], verdetto = d$verdetto[1], studio = d$studio[1], confronto = d$confronto[1], n = paste0(nt, "v", nc), metodo = met, gene = g, log2FC = lf[[g]], padj = pa[[g]])
}
R <- do.call(rbind, RIG); write.table(R, paste0(O, "deseq_mbnl.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(R[R$gene %in% c("MBNL1", "MBNL2"), ], digits = 3, row.names = FALSE)
sink()
