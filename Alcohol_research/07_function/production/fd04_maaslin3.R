#!/usr/bin/env Rscript
# FD04 (post-hoc, function_deep): MaAsLin 3 for every line x table x estimable version (data/versions.tsv).
# Input: data/<line>_<table>_relab.tsv.gz (relative abundance over ALL features of the table, filtered to the
# prevalence >= 0.10 and mean >= 1e-4 features). normalization = "NONE" (already relative abundance; re-closing over
# the filtered features would change the scale), transform = "LOG" (log2), abundance model on non-zero values and
# logistic prevalence model, reported separately. MaAsLin 3 defaults kept: median_comparison_abundance = TRUE (tests
# abundance coefficients against the median coefficient, the compositional correction for relative data),
# median_comparison_prevalence = FALSE. min_abundance / min_prevalence = 0 (filtering done in FD01).
# Case is a factor Health (reference) / Alcohol; covariates age10, male, BMI5 are pre-scaled (standardize = FALSE).
# Output: results/maaslin3/<line>_<table>_<version>/ (MaAsLin 3 output) and results/maaslin3/<line>_<table>_<version>.tsv
# Usage: fd04_maaslin3.R <ncores> [job filter regex]
Sys.setenv(R_LIBS = "${R_LIBS_ROOT}/function_deep_bioc320")   # parallel workers must see the separate library too
suppressPackageStartupMessages({.libPaths(c("${R_LIBS_ROOT}/function_deep_bioc320", .libPaths())); library(maaslin3); library(data.table)})
args <- commandArgs(TRUE); nc <- as.integer(args[1]); flt <- if (length(args) > 1) args[2] else "."
fd <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
V <- fread(file.path(fd, "data/versions.tsv"))[estimable == TRUE]
od <- file.path(fd, "results/maaslin3"); dir.create(od, FALSE, TRUE)
for (i in seq_len(nrow(V))) for (tb in c("pathway", "KO")) {
  v <- V[i]; job <- paste(v$line, tb, v$version, sep = "_")
  if (!grepl(flt, job) || file.exists(file.path(od, paste0(job, ".tsv")))) next
  meta <- read.delim(file.path(fd, sprintf("data/meta_%s.tsv", v$line)), row.names = 1, check.names = FALSE)
  if (v$subset != "all") meta <- meta[as.logical(meta[[v$subset]]), , drop = FALSE]
  covs <- if (nzchar(v$covariates)) strsplit(v$covariates, "\\+")[[1]] else character(0)
  if (length(covs)) meta <- meta[complete.cases(meta[, covs]), , drop = FALSE]
  meta$Case <- factor(ifelse(meta$Case == 1, "Alcohol", "Health"), levels = c("Health", "Alcohol")); meta$Study <- factor(meta$Study)
  X <- as.data.frame(fread(file.path(fd, sprintf("data/%s_%s_relab.tsv.gz", v$line, tb))), stringsAsFactors = FALSE)
  rownames(X) <- X[[1]]; X <- X[rownames(meta), -1, drop = FALSE]
  X <- X[, colSums(X > 0) >= 2, drop = FALSE]                        # features absent in this subset cannot be fitted
  f <- paste(c("~ Case", covs, if (v$effects == "RE") "(1|Study)" else "Study"), collapse = " + ")
  t0 <- Sys.time(); cat(format(t0), job, "n =", nrow(meta), "features =", ncol(X), "formula", f, "\n")
  set.seed(20261123)
  fit <- maaslin3(input_data = X, input_metadata = meta, output = file.path(od, job), formula = f,
                  normalization = "NONE", transform = "LOG", standardize = FALSE, min_abundance = 0, min_prevalence = 0,
                  zero_threshold = 0, max_significance = 0.2, cores = nc, plot_summary_plot = FALSE, plot_associations = FALSE,
                  save_plots_rds = FALSE, save_models = FALSE, verbosity = "WARN")
  R <- fread(file.path(od, job, "all_results.tsv"))
  R <- R[metadata == "Case"]; R[, `:=`(line = v$line, table = tb, version = v$version, formula = f, n = nrow(meta))]
  fwrite(R, file.path(od, paste0(job, ".tsv")), sep = "\t")
  cat(format(Sys.time()), job, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min;",
      "q<0.20 abundance", R[model == "abundance" & qval_individual < 0.2, .N], "prevalence", R[model == "prevalence" & qval_individual < 0.2, .N], "\n")
}
cat("MAASLIN3_ALL_DONE\n")
