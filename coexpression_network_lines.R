.f <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)); RADICE <- paste0(normalizePath(if (length(.f)) dirname(.f) else ".", winslash = "/"), "/")
# Test CI (rule in the work log, 29/11/2026): corto network with transcription factors (CollecTRI) as centroids,
# on Ewing cells in culture with the fusion untouched (screens/coexpression_matrix.tsv.gz, from coexpression_network_prepare.py). usage: Rscript coexpression_network_lines.R -> screens/coexpression_rete.rds, screens/coexpression_edges.tsv
suppressMessages(library(corto)); set.seed(1)
O <- paste0(RADICE, "screens/")
tf <- readLines(paste0(RADICE, "screens/tf_collectri.txt"))   # CollecTRI transcription factors (list of names, same order as the table)
x <- as.matrix(read.delim(gzfile(paste0(O, "coexpression_matrix.tsv.gz")), row.names = 1, check.names = FALSE))
cen <- intersect(tf, rownames(x)); cat("campioni", ncol(x), "| geni", nrow(x), "| centroidi", length(cen), "| corto", as.character(packageVersion("corto")), "\n")
t0 <- Sys.time()
n <- corto(x, centroids = cen, nbootstraps = 100, p = 1e-8, nthreads = 8, verbose = FALSE); saveRDS(n, paste0(O, "coexpression_rete.rds"))
cat("rete costruita in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minuti | regoloni", length(n), "\n")
A <- do.call(rbind, lapply(names(n), function(t) data.frame(tf = t, bersaglio = names(n[[t]]$tfmode), modo = as.numeric(n[[t]]$tfmode), forza = as.numeric(n[[t]]$likelihood))))
write.table(A, paste0(O, "coexpression_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE); cat("archi", nrow(A), "\n")
