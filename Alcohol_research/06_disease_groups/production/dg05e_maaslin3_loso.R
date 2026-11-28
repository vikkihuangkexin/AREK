#!/usr/bin/env Rscript
# DG05e (post-hoc, disease groups): leave-one-double-arm-study-out sensitivity of HUMAnN pathway POP vs HEALTH (FE); same code as DG05b on function_sens/jobs.tsv, same settings as function_deep FD04
# (normalization NONE on relative abundance, transform LOG (log2), standardize FALSE, no further filtering,
# median_comparison_abundance default TRUE; abundance and prevalence models). Group = 1 for group 1, 0 for group 2.
# Output: function/maaslin3/<job>/ and function/maaslin3/<job>.tsv (Group rows). Skips finished jobs.
# Usage: dg05b_maaslin3.R <ncores> [job regex]
Sys.setenv(R_LIBS = "${R_LIBS_ROOT}/function_deep_bioc320")
suppressPackageStartupMessages({.libPaths(c("${R_LIBS_ROOT}/function_deep_bioc320", .libPaths())); library(maaslin3); library(data.table)})
args <- commandArgs(TRUE); nc <- as.integer(args[1]); flt <- if (length(args) > 1) args[2] else "."
fd <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "../function_sens"))
J <- fread(file.path(fd, "jobs.tsv")); od <- file.path(fd, "maaslin3"); dir.create(od, FALSE, TRUE)
for (i in seq_len(nrow(J))) {
  j <- J[i]; if (!grepl(flt, j$job) || file.exists(file.path(od, paste0(j$job, ".tsv")))) next
  meta <- read.delim(file.path(fd, "meta", paste0(j$job, ".tsv")), row.names = 1, check.names = FALSE)
  meta$Group <- factor(meta$Group, levels = c(0, 1)); meta$Study <- factor(meta$Study)
  X <- as.data.frame(fread(j$data)); rownames(X) <- X[[1]]; X <- X[rownames(meta), -1, drop = FALSE]
  X <- X[, colSums(X > 0) >= 2, drop = FALSE]
  t0 <- Sys.time(); cat(format(t0), j$job, "n =", nrow(meta), "features =", ncol(X), j$formula, "\n")
  set.seed(20261124)
  maaslin3(input_data = X, input_metadata = meta, output = file.path(od, j$job), formula = j$formula,
           normalization = "NONE", transform = "LOG", standardize = FALSE, min_abundance = 0, min_prevalence = 0, zero_threshold = 0,
           max_significance = 0.2, cores = nc, plot_summary_plot = FALSE, plot_associations = FALSE, save_plots_rds = FALSE,
           save_models = FALSE, verbosity = "WARN")
  R <- fread(file.path(od, j$job, "all_results.tsv"))[metadata == "Group"]
  R[, `:=`(job = j$job, line = j$line, table = j$table, comparison = j$comparison, model_version = j$model, formula = j$formula, n = nrow(meta))]
  fwrite(R, file.path(od, paste0(j$job, ".tsv")), sep = "\t")
  cat(format(Sys.time()), j$job, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; q<0.20 abundance",
      R[model == "abundance" & qval_individual < 0.2, .N], "prevalence", R[model == "prevalence" & qval_individual < 0.2, .N], "\n")
}
cat("DG05B_ALL_DONE\n")
