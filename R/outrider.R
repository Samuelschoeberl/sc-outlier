# OUTRIDER (Brechtmann et al. 2018) on a gene x donor count matrix (scripts/24_outrider_check.py).
# Adapted from lr-outlier's R/outrider.R. Genes are pre-filtered in Python, so filterExpression() is skipped.
# Encoding dimension q: estimateBestQ() unless given. Uses the OUTRIDER install in ~/R/library-4.4 (lr-outlier).
# Writes <out>/{pvalue,padjust,zscore}.tsv.gz (gene x donor) and <out>/q.txt.
# Usage: Rscript R/outrider.R <counts.tsv.gz> <out_dir> [q|auto] [threads]
suppressPackageStartupMessages({
  .libPaths(c("~/R/library-4.4", .libPaths()))
  library(OUTRIDER)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
threads <- if (length(args) >= 4) as.integer(args[4]) else 4L
register(MulticoreParam(threads))

t0 <- Sys.time()
cts <- fread(args[1])
mat <- as.matrix(cts[, -1])
rownames(mat) <- as.character(cts[[1]])
mode(mat) <- "integer"
ods <- OutriderDataSet(countData = mat)
ods <- estimateSizeFactors(ods)
q <- if (length(args) >= 3 && args[3] != "auto") as.integer(args[3]) else estimateBestQ(ods)
q <- max(2L, min(q, ncol(ods) - 2L))
set.seed(0)
# OUTRIDER 1.24 can stop with "L-BFGS-B needs finite values of 'fn'" in the first decoder update for one gene of a
# large matrix (CD4 Naive: RPL15, 6,118 genes; the same gene fits in a 600-gene subset). Drop the gene that
# BiocParallel names and refit, at most 5 times; dropped genes are written to dropped.txt and count as not called.
dropped <- character(0)
for (attempt in 1:6) {
  res <- tryCatch(controlForConfounders(ods, q = q), error = function(e) e)
  if (!inherits(res, "error")) { ods <- res; break }
  hit <- regmatches(conditionMessage(res), regexpr("element index: [0-9]+", conditionMessage(res)))
  if (attempt == 6 || length(hit) == 0) stop(res)
  idx <- as.integer(sub("element index: ", "", hit))
  cat("controlForConfounders failed at gene", rownames(ods)[idx], "- dropping it and refitting\n")
  dropped <- c(dropped, rownames(ods)[idx])
  ods <- ods[-idx, ]
}
writeLines(dropped, file.path(out, "dropped.txt"))
ods <- fit(ods)
ods <- computePvalues(ods, alternative = "two.sided", method = "BY")
ods <- computeZscores(ods)

save_mat <- function(m, name) {
  fwrite(data.table(gene = rownames(m), m), file.path(out, paste0(name, ".tsv.gz")), sep = "\t")
}
save_mat(pValue(ods), "pvalue")
save_mat(padj(ods), "padjust")
save_mat(zScore(ods), "zscore")
writeLines(as.character(q), file.path(out, "q.txt"))
cat("OUTRIDER done: q =", q, ",", nrow(ods), "genes x", ncol(ods), "donors,", length(dropped), "dropped,",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
