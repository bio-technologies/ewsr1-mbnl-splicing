a <- commandArgs(FALSE); RADICE <- paste0(normalizePath(dirname(sub("^--file=", "", a[grep("^--file=", a)])), winslash = "/"), "/")
# Paper version 10 (rule in the work log, 29/11/2026): DESeq2 in the GSE293629 lines, fusion silenced versus active, as in the other
# experiments (design ~ group). Authors' counts prepared by study2025_expression.py (study2025/counts.tsv.gz, study2025/samples.tsv).
# usage: Rscript recent_studies_deseq2.R [folder]  -> <cartella>/deseq.log, <cartella>/deseq.tsv   (nl: GSE293629; nl2: GSE263504, test NL2)
cart <- commandArgs(TRUE); cart <- if (length(cart)) cart[1] else "study2025"
suppressMessages(library(DESeq2)); O <- paste0(RADICE, cart, "/"); sink(paste0(O, "deseq.log"), split = TRUE)
cat("R", as.character(getRversion()), "| DESeq2", as.character(packageVersion("DESeq2")), "\n")
C <- as.matrix(read.delim(gzfile(paste0(O, "counts.tsv.gz")), row.names = 1, check.names = FALSE)); D <- read.delim(paste0(O, "samples.tsv"))
G <- c("MBNL1", "MBNL2", "MBNL3", "NR0B1", "NKX2-2"); out <- NULL
for (l in unique(D$linea)) {
  d <- D[D$linea == l, ]; x <- C[, d$sample_alias]; x <- x[rowSums(x) >= 10, ]
  cd <- data.frame(g = factor(d$lato, levels = c("acceso", "spento")), row.names = d$sample_alias)
  r <- results(DESeq(DESeqDataSetFromMatrix(x, cd, ~g), quiet = TRUE), contrast = c("g", "spento", "acceso"))
  for (g in G) out <- rbind(out, data.frame(linea = l, n = paste(sum(d$lato == "spento"), "contro", sum(d$lato == "acceso")), gene = g,
                                            log2FC = round(r[g, "log2FoldChange"], 6), padj = signif(r[g, "padj"], 3), geni = nrow(r)))
}
print(out, row.names = FALSE); write.table(out, paste0(O, "deseq.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
