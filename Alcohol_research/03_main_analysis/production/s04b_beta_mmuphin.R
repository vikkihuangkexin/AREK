#!/usr/bin/env Rscript
# Step 4b: PERMANOVA (adonis2, 9999 permutations within Study blocks, one sample per unit), betadisper (median,
# bias.adjust = TRUE, permutest within Study blocks), PCoA coordinates; sensitivity on double-arm studies only.
# MMUPHin lm_meta (batch = Study; TSS / AST / LM / REML) on all samples of the set.
# Usage: s04b_beta_mmuphin.R <dir .../beta> [ncores]
suppressPackageStartupMessages({library(vegan); library(permute); library(data.table)})
args <- commandArgs(TRUE); d <- args[1]; ncores <- if (length(args) > 1) as.integer(args[2]) else 16
set.seed(20261116 + 3)
inp <- file.path(d, "inputs"); out <- file.path(d, "tables"); dir.create(out, FALSE, TRUE)
meta <- read.delim(file.path(inp, "meta_unit.tsv"), row.names = 1, check.names = FALSE)
meta$Case <- factor(meta$Case, levels = c(0, 1)); meta$Study <- factor(meta$Study)
tssm <- as.matrix(read.delim(gzfile(file.path(inp, "tss.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
clrm <- as.matrix(read.delim(gzfile(file.path(inp, "clr.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(meta), , drop = FALSE]
res <- list(); disp <- list()
run_one <- function(dist, label, m, subset_tag) {
  one <- nlevels(droplevels(m$Study)) == 1
  h <- if (one) how(nperm = 9999) else how(blocks = m$Study, nperm = 9999)
  a <- if (one) adonis2(dist ~ Case, data = m, permutations = h, by = "terms", parallel = ncores) else
       adonis2(dist ~ Study + Case, data = m, permutations = h, by = "terms", parallel = ncores)
  bd <- betadisper(dist, m$Case, type = "median", bias.adjust = TRUE)
  pt <- permutest(bd, permutations = h, parallel = ncores)
  r2 <- a["Case", "R2"]
  res[[length(res) + 1]] <<- data.frame(distance = label, subset = subset_tag, n = nrow(m), n_case = sum(m$Case == 1), n_ref = sum(m$Case == 0),
                                         n_studies = nlevels(droplevels(m$Study)), R2_case = r2, R2_case_pct = 100 * r2, F_case = a["Case", "F"],
                                         p_case = a["Case", "Pr(>F)"], R2_study = if (one) NA else a["Study", "R2"], permutations = 9999,
                                         model = if (one) "dist ~ Case (single study, free permutation)" else "dist ~ Study + Case (blocks = Study)",
                                         betadisper_F = pt$tab[1, "F"], betadisper_p = pt$tab[1, "Pr(>F)"],
                                         median_dist_case = median(bd$distances[m$Case == 1]), median_dist_ref = median(bd$distances[m$Case == 0]))
  disp[[length(disp) + 1]] <<- data.frame(sample_id = rownames(m), distance = label, subset = subset_tag, Case = m$Case, Study = m$Study, dist_to_centre = bd$distances)
}
bray <- vegdist(tssm, "bray"); ait <- dist(clrm)
run_one(bray, "BrayCurtis", meta, "all_studies")
run_one(ait, "Aitchison", meta, "all_studies")
da <- meta$double_arm %in% c(TRUE, "True")
if (sum(da) > 10 && length(unique(meta$Case[da])) == 2) {
  m2 <- droplevels(meta[da, ])
  run_one(vegdist(tssm[da, ], "bray"), "BrayCurtis", m2, "double_arm_only")
  run_one(dist(clrm[da, ]), "Aitchison", m2, "double_arm_only")
}
fwrite(rbindlist(res), file.path(out, "permanova_betadisper.tsv"), sep = "\t")
fwrite(rbindlist(disp), file.path(out, "distance_to_centre.tsv"), sep = "\t")
for (nm in c("BrayCurtis", "Aitchison")) {
  dd <- if (nm == "BrayCurtis") bray else ait
  pc <- cmdscale(dd, k = 2, eig = TRUE)
  ev <- pc$eig[pc$eig > 0]
  fwrite(data.frame(sample_id = rownames(meta), PC1 = pc$points[, 1], PC2 = pc$points[, 2], Case = meta$Case, Study = meta$Study,
                    var_PC1 = ev[1] / sum(ev), var_PC2 = ev[2] / sum(ev)), file.path(out, paste0("pcoa_", nm, ".tsv")), sep = "\t")
}
# MMUPHin
ok <- requireNamespace("MMUPHin", quietly = TRUE)
if (ok) {
  ma <- read.delim(file.path(inp, "meta_all.tsv"), row.names = 1, check.names = FALSE)
  ma$Case <- factor(ma$Case, levels = c(0, 1)); ma$Study <- factor(ma$Study)
  cnt <- as.matrix(read.delim(gzfile(file.path(inp, "counts_kept.tsv.gz")), row.names = 1, check.names = FALSE))[rownames(ma), , drop = FALSE]
  tmp <- file.path(out, "mmuphin_tmp"); dir.create(tmp, FALSE)
  fit <- tryCatch(MMUPHin::lm_meta(feature_abd = t(cnt), batch = "Study", exposure = "Case", data = ma,
                                   control = list(normalization = "TSS", transform = "AST", analysis_method = "LM", rma_method = "REML",
                                                  output = tmp, verbose = FALSE)), error = function(e) e)
  if (inherits(fit, "error")) {
    writeLines(conditionMessage(fit), file.path(out, "mmuphin_error.txt"))
  } else {
    fwrite(fit$meta_fits, file.path(out, "mmuphin_meta_fits.tsv"), sep = "\t")
    fwrite(fit$maaslin_fits |> rbindlist(idcol = "Study", fill = TRUE), file.path(out, "mmuphin_per_study_fits.tsv"), sep = "\t")
  }
  unlink(tmp, recursive = TRUE)
}
cat("done", d, "\n")
