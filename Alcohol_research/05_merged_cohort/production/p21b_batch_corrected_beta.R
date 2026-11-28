#!/usr/bin/env Rscript
# P21b (post-hoc, merged cohort): MMUPHin adjust_batch(batch = Study, covariates = Case + within-study technical
# indicators) on the common panel of one level, then beta diversity before / after correction.
#   input : <level_dir>/matrix/{counts*.tsv.gz, clr_panel.tsv.gz, sample_metadata.tsv}; optional technical indicators
#           (posthoc/merged_cohort/tech/m1b_covariates_gut.tsv; columns constant in this sample set are dropped)
#   output: <level_dir>/batch_corrected/{mmuphin_adjusted_counts.tsv.gz, mmuphin_adjust_note.txt,
#           mmuphin_adjust_batch_diagnostic.pdf, permanova.tsv, dispersion.tsv, pcoa.tsv.gz, covariate_names.tsv}
#   PERMANOVA (adonis2): A) dist ~ Study [+ technical] + Case, by = "margin" (999); B) dist ~ Case with permutations
#   within Study (999); single-term R2 of Study and technology (199, descriptive). Dispersion: betadisper(Case) with
#   free and within-Study permutations (999). Distances: Aitchison (CLR; before = exactly lib.filter_and_clr; after =
#   closure over the panel) and Bray-Curtis (TSS over the panel).
# Usage: p21b_batch_corrected_beta.R <level_dir> <ncores> [covariate_file]
suppressPackageStartupMessages({library(vegan); library(data.table); library(permute)})
args <- commandArgs(TRUE); d <- args[1]; nc <- as.integer(args[2]); covf <- if (length(args) > 2) args[3] else ""
set.seed(20261117)
mx <- file.path(d, "matrix"); out <- file.path(d, "batch_corrected"); dir.create(out, FALSE, TRUE)
meta <- read.delim(file.path(mx, "sample_metadata.tsv"), row.names = 1, check.names = FALSE)
cnt_file <- if (file.exists(file.path(mx, "counts_common_units.tsv.gz"))) "counts_common_units.tsv.gz" else "counts.tsv.gz"
full <- as.matrix(read.delim(gzfile(file.path(mx, cnt_file)), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
clr0 <- as.matrix(read.delim(gzfile(file.path(mx, "clr_panel.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
panel <- colnames(clr0); cnt <- full[, panel, drop = FALSE]
tss <- function(m) m / rowSums(m)
clr_of <- function(m, ref = m) { p <- tss(ref)[, colnames(m), drop = FALSE]; p[p <= 0] <- 1e-6; p <- p / rowSums(p); l <- log(p); l - rowMeans(l) }
stopifnot(max(abs(clr_of(cnt, full) - clr0)) < 1e-8)
tech <- character(0); cmap <- data.frame(r_name = character(0), covariate = character(0))
if (nzchar(covf)) {
  cv <- read.delim(covf, row.names = 1, check.names = FALSE)[rownames(meta), , drop = FALSE]
  cv <- cv[, apply(cv, 2, function(x) length(unique(x)) > 1), drop = FALSE]
  if (ncol(cv)) {
    tech <- sprintf("tech%02d", seq_len(ncol(cv))); cmap <- data.frame(r_name = tech, covariate = colnames(cv))
    colnames(cv) <- tech; meta <- cbind(meta, cv)
  }
}
fwrite(cmap, file.path(out, "covariate_names.tsv"), sep = "\t")
meta$Case <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study); meta$technology <- factor(meta$technology)
covs <- c("Case", tech)
ctrl <- list(verbose = FALSE, diagnostic_plot = file.path(out, "mmuphin_adjust_batch_diagnostic.pdf"))
note <- paste0("adjust_batch(batch = Study, covariates = ", paste(c("Case", cmap$covariate), collapse = " + "), ")")
adj <- tryCatch(MMUPHin::adjust_batch(feature_abd = t(cnt), batch = "Study", covariates = covs, data = meta, control = ctrl)$feature_abd_adj,
                error = function(e) e)
if (inherits(adj, "error")) stop(paste("adjust_batch failed:", conditionMessage(adj)))
adj <- t(adj)[rownames(meta), panel]
writeLines(note, file.path(out, "mmuphin_adjust_note.txt"))
fwrite(data.table(sample_id = rownames(adj), adj), file.path(out, "mmuphin_adjusted_counts.tsv.gz"), sep = "\t")
techs <- nlevels(droplevels(meta$technology)) > 1
res <- list(); disp <- list(); pc <- list()
rhs_A <- paste(c("Study", tech, "Case"), collapse = " + ")
for (state in c("before", "after_MMUPHin")) {
  m <- if (state == "before") cnt else adj
  keep <- rowSums(m) > 0; m <- m[keep, ]; mm <- droplevels(meta[keep, ])
  for (dn in c("Aitchison", "Bray-Curtis")) {
    dist <- if (dn == "Aitchison") dist(if (state == "before") clr_of(m, full[rownames(m), ]) else clr_of(m)) else vegdist(tss(m), "bray")
    p <- cmdscale(dist, k = 2, eig = TRUE); ev <- p$eig[p$eig > 0]
    pc[[length(pc) + 1]] <- data.frame(sample_id = rownames(m), state = state, distance = dn, PC1 = p$points[, 1], PC2 = p$points[, 2],
                                       Study = mm$Study, Case = mm$Case, technology = mm$technology, var_PC1 = ev[1] / sum(ev), var_PC2 = ev[2] / sum(ev))
    a <- adonis2(as.formula(paste("dist ~", rhs_A)), data = mm, permutations = 999, by = "margin", parallel = nc)
    res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = paste0("A: dist ~ ", rhs_A, " (by margin)"), term = "Case",
                                         R2 = a["Case", "R2"], F = a["Case", "F"], p = a["Case", "Pr(>F)"], n = nrow(mm))
    b <- adonis2(dist ~ Case, data = mm, permutations = how(blocks = mm$Study, nperm = 999), parallel = nc)
    res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "B: dist ~ Case, permutations within Study", term = "Case",
                                         R2 = b[1, "R2"], F = b[1, "F"], p = b[1, "Pr(>F)"], n = nrow(mm))
    for (tm in c("Study", if (techs) "technology")) {
      s <- adonis2(as.formula(paste("dist ~", tm)), data = mm, permutations = 199, parallel = nc)
      res[[length(res) + 1]] <- data.frame(state = state, distance = dn, model = "single term (descriptive, 199 permutations)", term = tm,
                                           R2 = s[1, "R2"], F = s[1, "F"], p = s[1, "Pr(>F)"], n = nrow(mm))
    }
    bd <- betadisper(dist, mm$Case)
    pt <- permutest(bd, permutations = 999, parallel = nc); pts <- permutest(bd, permutations = how(blocks = mm$Study, nperm = 999))
    disp[[length(disp) + 1]] <- data.frame(state = state, distance = dn, mean_dist_Health = bd$group.distances[["0"]], mean_dist_Alcohol = bd$group.distances[["1"]],
                                           p_dispersion = pt$tab[1, "Pr(>F)"], p_dispersion_within_study_perm = pts$tab[1, "Pr(>F)"])
    cat(state, dn, "done\n")
  }
}
fwrite(rbindlist(res), file.path(out, "permanova.tsv"), sep = "\t")
fwrite(rbindlist(disp), file.path(out, "dispersion.tsv"), sep = "\t")
fwrite(rbindlist(pc), file.path(out, "pcoa.tsv.gz"), sep = "\t")
cat("done", d, note, "\n")
