#!/usr/bin/env Rscript
# FD04b (post-hoc, function_deep; exploratory supplement): MaAsLin 3 main model (2026-11-25: ~ Case + Study, all samples,
# same settings as FD04) on data/supp_custom/<line>_KO_relab.tsv.gz (main KOs + low-abundance custom-set KOs with
# prevalence >= 0.10), then fgsea on the custom alcohol sets only (minSize 2; ranking as FD06). Main results untouched.
# Output: results/supp_custom/<line>_KO_all_supp.tsv, results/supp_custom/<line>_custom_alcohol_supp.tsv
# Usage: fd04b_custom_supp.R <ncores>
Sys.setenv(R_LIBS = "${R_LIBS_ROOT}/function_deep_bioc320")
suppressPackageStartupMessages({.libPaths(c("${R_LIBS_ROOT}/function_deep_bioc320", .libPaths())); library(maaslin3); library(fgsea); library(data.table)})
nc <- as.integer(commandArgs(TRUE)[1])
fd <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
od <- file.path(fd, "results/supp_custom"); dir.create(od, FALSE, TRUE)
G <- fread(file.path(fd, "data/genesets_long.tsv"))[collection == "custom_alcohol"]
for (line in c("PICRUSt2", "HUMAnN")) {
  fo <- file.path(od, sprintf("%s_KO_all_supp.tsv", line))
  if (!file.exists(fo)) {
    meta <- read.delim(file.path(fd, sprintf("data/meta_%s.tsv", line)), row.names = 1, check.names = FALSE)
    meta$Case <- factor(ifelse(meta$Case == 1, "Alcohol", "Health"), levels = c("Health", "Alcohol")); meta$Study <- factor(meta$Study)
    X <- as.data.frame(fread(file.path(fd, sprintf("data/supp_custom/%s_KO_relab.tsv.gz", line)))); rownames(X) <- X[[1]]; X <- X[rownames(meta), -1]
    t0 <- Sys.time(); set.seed(20261123)
    maaslin3(input_data = X, input_metadata = meta, output = file.path(od, paste0(line, "_KO_all_supp")), formula = "~ Case + Study",
             normalization = "NONE", transform = "LOG", standardize = FALSE, min_abundance = 0, min_prevalence = 0, zero_threshold = 0,
             max_significance = 0.2, cores = nc, plot_summary_plot = FALSE, plot_associations = FALSE, save_plots_rds = FALSE,
             save_models = FALSE, verbosity = "WARN")
    R <- fread(file.path(od, paste0(line, "_KO_all_supp"), "all_results.tsv"))[metadata == "Case"]
    R[, `:=`(line = line, table = "KO", version = "all_FE_supp_custom", formula = "~ Case + Study", n = nrow(meta))]
    fwrite(R, fo, sep = "\t"); cat(format(Sys.time()), line, "supp MaAsLin3 done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
  }
  R <- fread(fo)[model == "abundance" & !is.na(coef) & !is.na(stderr) & stderr > 0]
  R[, stat := (coef - median(coef)) / stderr]; st <- sort(setNames(R$stat, R$feature), decreasing = TRUE)
  sets <- split(G$KO, G$set_id); set.seed(20261123)
  res <- as.data.table(fgseaMultilevel(sets, st, minSize = 2, maxSize = 500, eps = 0, nproc = 1))
  res <- merge(res, unique(G[, .(set_id, set_name)]), by.x = "pathway", by.y = "set_id", all.x = TRUE)
  res[, `:=`(n_in_set_total = lengths(sets)[pathway], leadingEdge = vapply(leadingEdge, paste, "", collapse = ";"), line = line,
             version = "all_FE_supp_custom", collection = "custom_alcohol_supp", n_ranked = length(st))]
  setorder(res, padj); fwrite(res, file.path(od, sprintf("%s_custom_alcohol_supp.tsv", line)), sep = "\t")
  print(res[, .(pathway, size, NES, pval, padj)])
}
cat("SUPP_CUSTOM_DONE\n")
