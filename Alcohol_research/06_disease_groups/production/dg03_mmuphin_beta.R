#!/usr/bin/env Rscript
# DG03 (post-hoc, disease groups): per comparison x level, MMUPHin adjust_batch on the panel counts of the comparison's
# samples (batch = Study x within-study technical level, from DG02 samples.tsv; covariates = Group only), then beta
# diversity before / after correction.
#   PERMANOVA (adonis2, 999, permutations within Study = strata): main = dist ~ Study + Group (by margin: Study-adjusted
#     R2 and P); also dist ~ Group (R2 not Study-adjusted). Dispersion: betadisper(Group) on the double-arm studies'
#     samples, permutations within Study (999).
#   Distances: Aitchison (CLR; before = merged_cohort panel CLR, after = closure over the panel), Bray-Curtis (TSS).
#   PCoA (first two axes) for plotting.
# Input : <cmp_dir>/samples.tsv, <matrix_dir>/{counts*.tsv.gz, clr_panel.tsv.gz}
# Output: <cmp_dir>/batch_corrected/{mmuphin_adjusted_counts.tsv.gz, note.txt, diagnostic.pdf, permanova.tsv,
#         dispersion.tsv, pcoa.tsv.gz}
# Usage : dg03_mmuphin_beta.R <cmp_dir> <matrix_dir> <ncores>
suppressPackageStartupMessages({library(vegan); library(data.table); library(permute)})
args <- commandArgs(TRUE); d <- args[1]; mx <- args[2]; nc <- as.integer(args[3])
set.seed(20261124)
out <- file.path(d, "batch_corrected"); dir.create(out, FALSE, TRUE)
meta <- read.delim(file.path(d, "samples.tsv"), row.names = 1, check.names = FALSE)
cf <- if (file.exists(file.path(mx, "counts_common_units.tsv.gz"))) "counts_common_units.tsv.gz" else "counts.tsv.gz"
full <- as.matrix(read.delim(gzfile(file.path(mx, cf)), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
clr0 <- as.matrix(read.delim(gzfile(file.path(mx, "clr_panel.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
panel <- colnames(clr0); cnt <- full[, panel, drop = FALSE]
tss <- function(m) m / rowSums(m)
clr_of <- function(m) { p <- tss(m); p[p <= 0] <- 1e-6; p <- p / rowSums(p); l <- log(p); l - rowMeans(l) }
meta$Group <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study); meta$batch <- factor(meta$batch)
ctrl <- list(verbose = FALSE, diagnostic_plot = file.path(out, "mmuphin_adjust_batch_diagnostic.pdf"))
note <- sprintf("adjust_batch(batch = Study x within-study technical level [%d batches], covariates = Group)", nlevels(meta$batch))
adj <- MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "batch", covariates = "Group", data = meta, control = ctrl)$feature_abd_adj
adj <- t(adj)[rownames(meta), panel]
writeLines(note, file.path(out, "note.txt"))
fwrite(data.table(sample_id = rownames(adj), adj), file.path(out, "mmuphin_adjusted_counts.tsv.gz"), sep = "\t")
res <- list(); disp <- list(); pc <- list()
for (state in c("before", "after_MMUPHin")) {
  m <- if (state == "before") cnt else adj
  keep <- rowSums(m) > 0; m <- m[keep, ]; mm <- droplevels(meta[keep, ])
  for (dn in c("Aitchison", "Bray-Curtis")) {
    Z <- if (dn == "Aitchison") (if (state == "before") clr0[rownames(m), ] else clr_of(m)) else NULL
    dist <- if (dn == "Aitchison") dist(Z) else vegdist(tss(m), "bray")
    p <- cmdscale(dist, k = 2, eig = TRUE); ev <- p$eig[p$eig > 0]
    pc[[length(pc) + 1]] <- data.frame(sample_id = rownames(m), state = state, distance = dn, PC1 = p$points[, 1], PC2 = p$points[, 2],
                                       Study = mm$Study, Case = mm$Case, technology = mm$technology, var_PC1 = ev[1] / sum(ev), var_PC2 = ev[2] / sum(ev))
    fm <- if (nlevels(mm$Study) > 1) dist ~ Study + Group else dist ~ Group
    a <- adonis2(fm, data = mm, permutations = how(blocks = mm$Study, nperm = 999), by = "margin", parallel = nc)
    res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "main: dist ~ Study + Group (by margin), permutations within Study", term = "Group",
                                         R2 = a["Group", "R2"], F = a["Group", "F"], p = a["Group", "Pr(>F)"], n = nrow(mm))
    b <- adonis2(dist ~ Group, data = mm, permutations = how(blocks = mm$Study, nperm = 999), parallel = nc)
    res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "dist ~ Group, permutations within Study (R2 not Study-adjusted)", term = "Group",
                                         R2 = b[1, "R2"], F = b[1, "F"], p = b[1, "Pr(>F)"], n = nrow(mm))
    # dispersion: samples of the double-arm studies only, permutations within Study
    da <- names(which(tapply(mm$Group, mm$Study, function(g) length(unique(g)) == 2)))
    k2 <- mm$Study %in% da; dd <- as.dist(as.matrix(dist)[k2, k2]); m2 <- droplevels(mm[k2, ])
    bd <- betadisper(dd, m2$Group)
    pts <- permutest(bd, permutations = how(blocks = m2$Study, nperm = 999))
    disp[[length(disp) + 1]] <- data.frame(state = state, distance = dn, n_double_arm_samples = nrow(m2), double_arm = paste(da, collapse = ";"),
                                           mean_dist_group2 = bd$group.distances[["0"]], mean_dist_group1 = bd$group.distances[["1"]],
                                           p_dispersion_within_study_perm = pts$tab[1, "Pr(>F)"])
    cat(format(Sys.time()), d, state, dn, "done\n")
  }
}
fwrite(rbindlist(res), file.path(out, "permanova.tsv"), sep = "\t")
fwrite(rbindlist(disp), file.path(out, "dispersion.tsv"), sep = "\t")
fwrite(rbindlist(pc), file.path(out, "pcoa.tsv.gz"), sep = "\t")
cat("DONE", d, note, "\n")
