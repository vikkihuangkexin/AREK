#!/usr/bin/env Rscript
# P20b (post-hoc, merged cohort): MMUPHin batch correction + beta diversity on the common panel of one level.
#   input : posthoc/merged_cohort/<level>/matrix/{counts_common_units.tsv.gz, feature_table.tsv, sample_metadata.tsv, clr_panel.tsv.gz}
#   MMUPHin adjust_batch(batch = Study, covariates = Case) on panel counts -> adjusted counts (used for the MMUPHin model
#   in P20c and the adjusted PCoA). Distances: Aitchison (Euclidean on CLR, pseudocount 1e-6 on TSS as lib.filter_and_clr)
#   and Bray-Curtis (TSS over the panel). PERMANOVA (adonis2, 999 permutations):
#     A) dist ~ Study + Case, by = "margin"  (Study as covariate; Case R2 / P given Study)
#     B) dist ~ Case, permutations restricted within Study (Study as stratum)
#     single-term R2 of Study / technology / Case (descriptive)
#   dispersion: betadisper(dist, Case) + permutest (999), also within-Study (strata) permutation.
# MMUPHin diagnostic PDF goes to <level>/beta/ (the default would overwrite posthoc/adjust_batch_diagnostic.pdf from P08).
# Usage: p20b_merged_beta_mmuphin.R <level_dir> [ncores] [skip_mmuphin]
suppressPackageStartupMessages({library(vegan); library(data.table); library(permute)})
args <- commandArgs(TRUE); d <- args[1]; nc <- if (length(args) > 1) as.integer(args[2]) else 12
skip_mm <- length(args) > 2 && args[3] == "skip_mmuphin"
set.seed(20261117)
mx <- file.path(d, "matrix"); out <- file.path(d, "beta"); dir.create(out, FALSE, TRUE)
meta <- read.delim(file.path(mx, "sample_metadata.tsv"), row.names = 1, check.names = FALSE)
ft <- read.delim(file.path(mx, "feature_table.tsv"), row.names = 1, check.names = FALSE)
cnt_file <- if (file.exists(file.path(mx, "counts_common_units.tsv.gz"))) "counts_common_units.tsv.gz" else "counts.tsv.gz"
cnt <- as.matrix(read.delim(gzfile(file.path(mx, cnt_file)), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
clr0 <- as.matrix(read.delim(gzfile(file.path(mx, "clr_panel.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
panel <- colnames(clr0); full <- cnt; cnt <- cnt[, panel, drop = FALSE]
meta$Case <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study); meta$technology <- factor(meta$technology)
tss <- function(m) m / rowSums(m)
# CLR exactly as lib.filter_and_clr: TSS over all common units, keep panel, zeros -> 1e-6, re-close, log, centre.
# (MMUPHin-adjusted data exist for panel units only, so their TSS is over the panel.)
clr_of <- function(m, ref = m) { p <- tss(ref)[, colnames(m), drop = FALSE]; p[p <= 0] <- 1e-6; p <- p / rowSums(p); l <- log(p); l - rowMeans(l) }
stopifnot(max(abs(clr_of(cnt, full) - clr0)) < 1e-8)

adj <- NULL; note <- "not run"
if (!skip_mm) {
  note <- "adjust_batch(batch = Study, covariates = Case)"
  adj <- tryCatch(MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "Study", covariates = "Case", data = meta,
                                        control = list(verbose = FALSE, diagnostic_plot = file.path(out, "mmuphin_adjust_batch_diagnostic.pdf")))$feature_abd_adj, error = function(e) e)
  if (inherits(adj, "error")) {
    note <- paste("adjust_batch with Case failed (", conditionMessage(adj), "); refitted with batch only")
    adj <- MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "Study", data = meta, control = list(verbose = FALSE, diagnostic_plot = file.path(out, "mmuphin_adjust_batch_diagnostic.pdf")))$feature_abd_adj
  }
  adj <- t(adj)[rownames(meta), panel]
  writeLines(note, file.path(out, "mmuphin_adjust_note.txt"))
  fwrite(data.table(sample_id = rownames(adj), adj), file.path(out, "mmuphin_adjusted_counts.tsv.gz"), sep = "\t")
}
techs <- nlevels(droplevels(meta$technology)) > 1
res <- list(); disp <- list(); pc <- list()
states <- if (is.null(adj)) "before" else c("before", "after_MMUPHin")
for (state in states) {
  m <- if (state == "before") cnt else adj
  keep <- rowSums(m) > 0; m <- m[keep, ]; mm <- droplevels(meta[keep, ])
  for (dn in c("Aitchison", "Bray-Curtis")) {
    dist <- if (dn == "Aitchison") dist(if (state == "before") clr_of(m, full[rownames(m), ]) else clr_of(m)) else vegdist(tss(m), "bray")
    p <- cmdscale(dist, k = 2, eig = TRUE); ev <- p$eig[p$eig > 0]
    pc[[length(pc) + 1]] <- data.frame(sample_id = rownames(m), state = state, distance = dn, PC1 = p$points[, 1], PC2 = p$points[, 2],
                                       Study = mm$Study, Case = mm$Case, technology = mm$technology,
                                       var_PC1 = ev[1] / sum(ev), var_PC2 = ev[2] / sum(ev))
    {
      a <- adonis2(dist ~ Study + Case, data = mm, permutations = 999, by = "margin", parallel = nc)
      res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "A: dist ~ Study + Case (by margin; Study as covariate)", term = "Case",
                                           R2 = a["Case", "R2"], F = a["Case", "F"], p = a["Case", "Pr(>F)"], n = nrow(mm))
      ctrl <- how(blocks = mm$Study, nperm = 999)
      b <- adonis2(dist ~ Case, data = mm, permutations = ctrl, parallel = nc)
      res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "B: dist ~ Case, permutations within Study (Study as stratum)", term = "Case",
                                           R2 = b[1, "R2"], F = b[1, "F"], p = b[1, "Pr(>F)"], n = nrow(mm))
      terms <- c("Study", "Case"); if (techs) terms <- c(terms, "technology")
      for (tm in terms) {
        s <- adonis2(as.formula(paste("dist ~", tm)), data = mm, permutations = 199, parallel = nc)
        res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "single term (descriptive, 199 permutations)", term = tm,
                                             R2 = s[1, "R2"], F = s[1, "F"], p = s[1, "Pr(>F)"], n = nrow(mm))
      }
      bd <- betadisper(dist, mm$Case)
      pt <- permutest(bd, permutations = 999, parallel = nc)
      pts <- permutest(bd, permutations = how(blocks = mm$Study, nperm = 999))
      disp[[length(disp) + 1]] <- data.frame(state = state, distance = dn, mean_dist_Health = bd$group.distances[["0"]], mean_dist_Alcohol = bd$group.distances[["1"]],
                                             p_dispersion = pt$tab[1, "Pr(>F)"], p_dispersion_within_study_perm = pts$tab[1, "Pr(>F)"])
    }
    cat(state, dn, "done\n")
  }
}
fwrite(rbindlist(res), file.path(out, "permanova.tsv"), sep = "\t")
fwrite(rbindlist(disp), file.path(out, "dispersion.tsv"), sep = "\t")
fwrite(rbindlist(pc), file.path(out, "pcoa.tsv.gz"), sep = "\t")
cat("done", d, note, "\n")
