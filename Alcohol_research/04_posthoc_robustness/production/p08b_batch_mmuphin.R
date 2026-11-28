#!/usr/bin/env Rscript
# P08b (post-hoc): MMUPHin adjust_batch (batch = Study, covariate = Case) for VISUALISATION ONLY.
# Before / after: Bray-Curtis PCoA on TSS; PERMANOVA R2 of Study, Case and (integrated panel) assay, each fitted as a
# single term (adonis2, 999 permutations, descriptive). Formal inference stays with M1 (main analysis).
# Usage: p08b_batch_mmuphin.R <posthoc/batch/<panel>> [ncores]
suppressPackageStartupMessages({library(vegan); library(data.table)})
args <- commandArgs(TRUE); d <- args[1]; nc <- if (length(args) > 1) as.integer(args[2]) else 12
set.seed(20261117)
meta <- read.delim(file.path(d, "inputs/meta.tsv"), row.names = 1, check.names = FALSE)
cnt <- as.matrix(read.delim(gzfile(file.path(d, "inputs/counts.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]; meta <- meta[rownames(cnt), , drop = FALSE]
meta$Case <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study); meta$assay <- factor(meta$assay)
out <- file.path(d, "tables"); dir.create(out, FALSE, TRUE)
note <- "adjust_batch(batch = Study, covariates = Case)"
adj <- tryCatch(MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "Study", covariates = "Case", data = meta,
                                      control = list(verbose = FALSE))$feature_abd_adj, error = function(e) e)
if (inherits(adj, "error")) {
  note <- paste("adjust_batch with Case failed (", conditionMessage(adj), "); refitted with batch only")
  adj <- MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "Study", data = meta, control = list(verbose = FALSE))$feature_abd_adj
}
adj <- t(adj)
writeLines(note, file.path(out, "mmuphin_adjust_note.txt"))
fwrite(data.table(sample_id = rownames(adj), adj), file.path(out, "mmuphin_adjusted_counts.tsv.gz"), sep = "\t")
tss <- function(m) m / rowSums(m)
res <- list(); pc <- list()
for (state in c("before", "after")) {
  m <- if (state == "before") cnt else adj
  keep <- rowSums(m) > 0; m <- m[keep, ]; mm <- meta[keep, ]
  dist <- vegdist(tss(m), "bray")
  p <- cmdscale(dist, k = 2, eig = TRUE); ev <- p$eig[p$eig > 0]
  pc[[state]] <- data.frame(sample_id = rownames(m), state = state, PC1 = p$points[, 1], PC2 = p$points[, 2], Study = mm$Study, Case = mm$Case,
                            assay = mm$assay, var_PC1 = ev[1] / sum(ev), var_PC2 = ev[2] / sum(ev))
  terms <- c("Study", "Case"); if (nlevels(mm$assay) > 1) terms <- c(terms, "assay")
  for (tm in terms) {
    a <- adonis2(as.formula(paste("dist ~", tm)), data = mm, permutations = 999, parallel = nc)
    res[[length(res) + 1]] <- data.frame(state = state, term = tm, R2 = a[1, "R2"], F = a[1, "F"], p = a[1, "Pr(>F)"], n = nrow(mm), permutations = 999,
                                         model = paste("bray ~", tm, "(single term)"))
  }
}
fwrite(rbindlist(res), file.path(out, "permanova_R2_before_after.tsv"), sep = "\t")
fwrite(rbindlist(pc), file.path(out, "pcoa_before_after.tsv"), sep = "\t")
cat("done", d, note, "\n")
