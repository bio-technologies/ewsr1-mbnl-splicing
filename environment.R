# Versions of R and of the packages cited in the paper methods. usage: Rscript environment.R > environment_R.txt
cat("R", paste(R.version$major, R.version$minor, sep = "."), "\n")
for (p in c("DESeq2", "survival", "corto", "estimate")) cat(p, as.character(packageVersion(p)), "\n")
