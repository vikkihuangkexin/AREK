#!/usr/bin/env Rscript
# P15b (post-hoc): PERMANOVA (adonis2 dist ~ Study + Case, 9999 permutations within Study blocks; single study -> dist ~ Case,
# free permutation) and betadisper (median, bias.adjust = TRUE) per severity tier vs Health, one sample per unit,
# Bray-Curtis on TSS and Aitchison on CLR (main-analysis inputs). Usage: p15b_beta_tiers.R <severity_tiers/beta> [ncores]
suppressPackageStartupMessages({library(vegan); library(permute); library(data.table)})
args <- commandArgs(TRUE); root <- args[1]; nc <- if (length(args) > 1) as.integer(args[2]) else 12
set.seed(20261117)
res <- list()
for (d in list.dirs(root, recursive = FALSE)) {
  meta <- read.delim(file.path(d, "meta_unit.tsv"), row.names = 1, check.names = FALSE)
  meta$Case <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study)
  tssm <- as.matrix(read.delim(gzfile(file.path(d, "tss.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), ]
  clrm <- as.matrix(read.delim(gzfile(file.path(d, "clr.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), ]
  one <- nlevels(droplevels(meta$Study)) == 1
  h <- if (one) how(nperm = 9999) else how(blocks = meta$Study, nperm = 9999)
  for (nm in c("BrayCurtis", "Aitchison")) {
    dist <- if (nm == "BrayCurtis") vegdist(tssm, "bray") else dist(clrm)
    a <- if (one) adonis2(dist ~ Case, data = meta, permutations = h, by = "terms", parallel = nc) else
         adonis2(dist ~ Study + Case, data = meta, permutations = h, by = "terms", parallel = nc)
    bd <- betadisper(dist, meta$Case, type = "median", bias.adjust = TRUE); pt <- permutest(bd, permutations = h, parallel = nc)
    res[[length(res) + 1]] <- data.frame(set = basename(d), distance = nm, n = nrow(meta), n_case = sum(meta$Case == 1), n_ref = sum(meta$Case == 0),
                                         n_studies = nlevels(droplevels(meta$Study)), R2_case = a["Case", "R2"], p_location = a["Case", "Pr(>F)"],
                                         p_dispersion = pt$tab[1, "Pr(>F)"], permutations = 9999)
  }
  cat("done", d, "\n")
}
fwrite(rbindlist(res), file.path(root, "permanova_betadisper_by_tier.tsv"), sep = "\t")
