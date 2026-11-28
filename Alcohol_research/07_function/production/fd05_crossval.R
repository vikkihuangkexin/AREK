#!/usr/bin/env Rscript
# FD05 (post-hoc, function_deep): cross-validation of the main version ("all_FE", ~ Case + Study) with two other methods, same filtered
# features and samples as MaAsLin 3:
#   ALDEx2 1.38 : aldex.clr(counts, model.matrix(~ Case + Study), mc.samples = 128, denom = "all") + aldex.glm.
#                 Counts = rounded HUMAnN RPK (pathway abundance / KO RPK) or PICRUSt2 predicted abundance. ALDEx2 has
#                 no random effects, so Study enters as a fixed effect (contrast within studies).
#   LinDA (MicrobiomeStat): linda(relative abundance, formula = "~ Case + Study", feature.dat.type = "proportion"),
#                 i.e. the same study fixed-effect model as the MaAsLin 3 main version (2026-11-25: main model switched
#                 to ~ Case + Study; the earlier ~ Case + (1|Study) LinDA results are kept as *_linda_RE.tsv); no further filtering.
# Output: results/crossval/<line>_<table>_{aldex2,linda}.tsv (feature, estimate, se/stat, p, q).
# Usage: fd05_crossval.R <ncores> [job filter regex]
Sys.setenv(R_LIBS = "${R_LIBS_ROOT}/function_deep_bioc320")   # parallel workers must see the separate library too
suppressPackageStartupMessages({.libPaths(c("${R_LIBS_ROOT}/function_deep_bioc320", .libPaths()))
  library(data.table); library(ALDEx2); library(MicrobiomeStat)})
args <- commandArgs(TRUE); nc <- as.integer(args[1]); flt <- if (length(args) > 1) args[2] else "."
fd <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
od <- file.path(fd, "results/crossval"); dir.create(od, FALSE, TRUE)
rd <- function(f) { x <- as.data.frame(fread(f)); rownames(x) <- x[[1]]; x[, -1, drop = FALSE] }
for (line in c("HUMAnN", "PICRUSt2")) for (tb in c("pathway", "KO")) {
  job <- paste(line, tb, sep = "_"); if (!grepl(flt, job)) next
  meta <- read.delim(file.path(fd, sprintf("data/meta_%s.tsv", line)), row.names = 1, check.names = FALSE)
  meta$Case <- factor(ifelse(meta$Case == 1, "Alcohol", "Health"), levels = c("Health", "Alcohol")); meta$Study <- factor(meta$Study)
  rel <- rd(file.path(fd, sprintf("data/%s_%s_relab.tsv.gz", line, tb)))[rownames(meta), ]
  cnt <- rd(file.path(fd, sprintf("data/%s_%s_counts.tsv.gz", line, tb)))[rownames(meta), colnames(rel)]
  fa <- file.path(od, paste0(job, "_aldex2.tsv"))
  if (!file.exists(fa)) {
    t0 <- Sys.time(); set.seed(20261123)
    mm <- model.matrix(~ Case + Study, meta)
    cl <- aldex.clr(t(as.matrix(cnt)), mm, mc.samples = 128, denom = "all", verbose = FALSE)
    g <- aldex.glm(cl, mm)
    cc <- grep("CaseAlcohol", colnames(g), value = TRUE)   # ALDEx2 1.38: CaseAlcohol:{Est,SE,t.val,pval,pval.padj}
    stopifnot(length(grep(":pval$", cc)) == 1, length(grep(":pval.padj$", cc)) == 1)
    out <- data.table(feature = rownames(g), estimate = g[[grep("Est", cc, value = TRUE)[1]]], se = g[[grep("SE|Std", cc, value = TRUE)[1]]],
                      p = g[[grep(":pval$", cc, value = TRUE)[1]]], q = g[[grep(":pval.padj$", cc, value = TRUE)[1]]])
    out[, `:=`(method = "ALDEx2 (aldex.glm, ~ Case + Study, CLR, mc 128)", columns_used = paste(cc, collapse = "; "))]
    fwrite(out, fa, sep = "\t"); cat(format(Sys.time()), job, "ALDEx2", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; q<0.20", sum(out$q < 0.2, na.rm = TRUE), "\n")
  }
  fl <- file.path(od, paste0(job, "_linda.tsv"))
  if (!file.exists(fl)) {
    t0 <- Sys.time(); set.seed(20261123)
    L <- linda(feature.dat = t(as.matrix(rel)), meta.dat = meta, formula = "~ Case + Study", feature.dat.type = "proportion",
               prev.filter = 0, mean.abund.filter = 0, max.abund.filter = 0, n.cores = nc, verbose = FALSE)
    o <- L$output[[grep("Case", names(L$output), value = TRUE)[1]]]
    out <- data.table(feature = rownames(o), estimate = o$log2FoldChange, se = o$lfcSE, p = o$pvalue, q = o$padj,
                      method = "LinDA (~ Case + Study, proportion)")
    fwrite(out, fl, sep = "\t"); cat(format(Sys.time()), job, "LinDA", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min; q<0.20", sum(out$q < 0.2, na.rm = TRUE), "\n")
  }
}
cat("CROSSVAL_ALL_DONE\n")
