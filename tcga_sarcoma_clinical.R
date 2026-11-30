# Clinical table of the TCGA sarcomas: public file of the Broad (Firehose, 28/01/2016), read as it is from the data folder.
# Gives `cl` (one row per patient, one column per variable, names as in the file) and `cn` (column names).
# If the public file is missing, a local copy with the same structure is used (locale/tcga_SARC-clinical.rda).
.tar <- paste0(DATI, "gdac.broadinstitute.org_SARC.Merge_Clinical.Level_1.2016012800.0.0.tar.gz")
if (file.exists(.tar)) {
  .tmp <- tempfile(); dir.create(.tmp); untar(.tar, exdir = .tmp)
  .m <- read.delim(list.files(.tmp, pattern = "SARC.clin.merged.txt$", recursive = TRUE, full.names = TRUE)[1], header = FALSE, stringsAsFactors = FALSE, quote = "", colClasses = "character", na.strings = c("NA", ""))
  cl <- as.data.frame(t(as.matrix(.m[, -1])), stringsAsFactors = FALSE); colnames(cl) <- .m[, 1]; rownames(cl) <- NULL; unlink(.tmp, recursive = TRUE)
} else { .e <- new.env(); load(paste0(RADICE, "locale/tcga_SARC-clinical.rda"), envir = .e); cl <- .e$clinical }
cn <- colnames(cl)
