#!/usr/bin/env Rscript
# FD06 (post-hoc, function_deep): KO-level gene-set enrichment (fgsea 1.32, preranked, multilevel, eps = 0).
# Ranking statistic per KO: MaAsLin 3 abundance model, (coef - median(coef)) / stderr, i.e. the same median
# comparison MaAsLin 3 uses for its abundance p-values (relative data); KOs whose fit failed are dropped.
# Gene sets (data/genesets_long.tsv, KEGG snapshot 2026-11-23): KEGG pathways (minSize 10, maxSize 500), KEGG modules
# (minSize 5, maxSize 500), custom alcohol-related sets (minSize 3). Gene sets are restricted to tested KOs; BH within
# each collection and run. Class summary: KEGG pathways grouped by BRITE level B; additionally each level-B class is
# tested as one union set (exploratory).
# Runs (2026-11-25, main model = study fixed effect ~ Case + Study): HUMAnN all_FE / noPRJEB6337_FE / pop3_FE,
# PICRUSt2 all_FE (decontaminated); random-intercept sensitivity: HUMAnN all / noPRJEB6337 / pop3, PICRUSt2 all.
# Existing output files are not recomputed.
# Output: results/enrichment/<line>_<version>_{KEGG_pathway,KEGG_module,custom_alcohol,KEGG_classB}.tsv, ranks_<line>_<version>.tsv
# Usage (bats env R, fgsea): fd06_enrichment.R <ncores>
Sys.setenv(R_LIBS = "${R_LIBS_ROOT}/function_deep_bioc320")   # parallel workers must see the separate library too
suppressPackageStartupMessages({.libPaths(c("${R_LIBS_ROOT}/function_deep_bioc320", .libPaths())); library(fgsea); library(data.table)})
args <- commandArgs(TRUE); nc <- as.integer(args[1])
fd <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
od <- file.path(fd, "results/enrichment"); dir.create(od, FALSE, TRUE)
G <- fread(file.path(fd, "data/genesets_long.tsv"))
SIZE <- list(KEGG_pathway = c(10, 500), KEGG_module = c(5, 500), custom_alcohol = c(3, 500), KEGG_classB = c(10, 2000))
runs <- list(c("HUMAnN", "all_FE"), c("HUMAnN", "noPRJEB6337_FE"), c("HUMAnN", "pop3_FE"), c("PICRUSt2", "all_FE"),
             c("HUMAnN", "all"), c("HUMAnN", "noPRJEB6337"), c("HUMAnN", "pop3"), c("PICRUSt2", "all"))
flt <- if (length(args) > 1) args[2] else "."
for (r in runs) {
  if (!grepl(flt, paste(r, collapse = "_")) || file.exists(file.path(od, sprintf("%s_%s_KEGG_classB.tsv", r[1], r[2])))) next
  R <- fread(file.path(fd, sprintf("results/maaslin3/%s_KO_%s.tsv", r[1], r[2])))[model == "abundance" & !is.na(coef) & !is.na(stderr) & stderr > 0]
  R[, stat := (coef - median(coef)) / stderr]
  st <- setNames(R$stat, R$feature); st <- sort(st, decreasing = TRUE)
  fwrite(R[, .(feature, coef, stderr, stat, qval_individual)], file.path(od, sprintf("ranks_%s_%s.tsv", r[1], r[2])), sep = "\t")
  GG <- rbind(G, G[collection == "KEGG_pathway", .(collection = "KEGG_classB", set_id = class_B, set_name = class_B, class_A, class_B, KO)], fill = TRUE)
  GG <- unique(GG, by = c("collection", "set_id", "KO"))
  for (col in names(SIZE)) {
    g <- GG[collection == col]; sets <- split(g$KO, g$set_id)
    set.seed(20261123)
    res <- fgseaMultilevel(sets, st, minSize = SIZE[[col]][1], maxSize = SIZE[[col]][2], eps = 0, nproc = nc)
    info <- unique(g[, .(set_id, set_name, class_A, class_B)], by = "set_id")
    res <- merge(as.data.table(res), info, by.x = "pathway", by.y = "set_id", all.x = TRUE)
    res[, n_in_set_total := lengths(sets)[pathway]]
    res[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]
    res[, `:=`(line = r[1], version = r[2], collection = col, n_ranked = length(st))]
    setorder(res, padj, -NES)
    fwrite(res, file.path(od, sprintf("%s_%s_%s.tsv", r[1], r[2], col)), sep = "\t")
    cat(r[1], r[2], col, "sets", nrow(res), "padj<0.20 up", res[padj < 0.2 & NES > 0, .N], "down", res[padj < 0.2 & NES < 0, .N], "\n")
  }
}
cat("ENRICHMENT_ALL_DONE\n")
