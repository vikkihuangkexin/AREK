#!/usr/bin/env Rscript
# 05 merged cohort, optional parallel version: MMUPHin::adjust_batch(batch = Study, covariates = Case) on the merged
# genus / family common-unit counts of the example data. The adjusted tables are read by run_example.py, which refits
# CLR ~ Case + Study on them. Exits with status 3 (skipped) when MMUPHin is not installed.
# Usage: Rscript 05_merged_cohort/mmuphin_example.R <data_dir> <out_dir>
args <- commandArgs(TRUE); dd <- args[1]; od <- args[2]; dir.create(od, FALSE, TRUE)
if (!requireNamespace("MMUPHin", quietly = TRUE)) { message("SKIP: R package MMUPHin not installed"); quit(status = 3) }
suppressPackageStartupMessages(library(MMUPHin))
meta <- read.delim(file.path(dd, "metadata.tsv"), row.names = 1, check.names = FALSE)
meta$Study <- factor(meta$study); meta$Case <- factor(meta$case)
for (level in c("genus", "family")) {
  X <- read.delim(gzfile(file.path(dd, sprintf("merged_%s_common_units_counts.tsv.gz", level))), row.names = 1, check.names = FALSE)
  X <- t(as.matrix(X[rownames(meta), ]))                       # features x samples
  X <- X[rowSums(X > 0) > 0, ]
  rel <- sweep(X, 2, colSums(X), "/")                          # relative abundance input
  fit <- adjust_batch(feature_abd = rel, batch = "Study", covariates = "Case", data = meta,
                      control = list(verbose = FALSE, diagnostic_plot = NULL))
  out <- data.frame(unit = rownames(fit$feature_abd_adj), signif(fit$feature_abd_adj, 6), check.names = FALSE)
  write.table(out, file.path(od, sprintf("mmuphin_adjusted_%s.tsv", level)), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(level, "adjusted:", nrow(out), "units x", ncol(out) - 1, "samples\n")
}
cat("MMUPHin", as.character(packageVersion("MMUPHin")), "\n")
