#!/usr/bin/env Rscript
# 07 function, step 2 (example data): MaAsLin 3 main model per job, ALDEx2 and LinDA cross-validation for the overall
# (ALL) comparison, and preranked fgsea of MetaCyc functional categories.
#   MaAsLin 3: relative abundance input (already filtered), normalization = "NONE", transform = "LOG", standardize = FALSE,
#              min_abundance = min_prevalence = zero_threshold = 0; abundance (non-zero values) and prevalence (logistic)
#              models; median_comparison_abundance = TRUE (package default, compositional correction). Formula ~ Case + Study
#              (study fixed effect; ~ Case when the job has a single study).
#   ALDEx2:    aldex.clr(rounded counts, model.matrix(formula), mc.samples = 128, denom = "all") + aldex.glm.
#   LinDA:     MicrobiomeStat::linda(relative abundance, formula, feature.dat.type = "proportion"), no further filter.
#   fgsea:     rank = (coef - median(coef)) / stderr of the MaAsLin 3 abundance model; sets = functional categories,
#              minSize 5; fgseaMultilevel, eps = 0, seed 20261123.
# Packages that are not installed are skipped (exit status 3 when MaAsLin 3 itself is missing).
# Jobs whose samples and features equal an earlier job (alias_of) reuse that job's MaAsLin 3 table.
# Usage: Rscript 07_function/function_example.R <out_dir> [ncores=4]   (inputs from prepare_example.py in <out_dir>/inputs)
args <- commandArgs(TRUE); od <- args[1]; nc <- if (length(args) > 1) as.integer(args[2]) else 4L; inp <- file.path(od, "inputs"); rd <- file.path(od, "r_results"); dir.create(rd, FALSE, TRUE)
has <- function(p) requireNamespace(p, quietly = TRUE)
if (!has("maaslin3") || !has("data.table")) { message("SKIP: maaslin3 / data.table not installed"); quit(status = 3) }
suppressPackageStartupMessages({library(data.table); library(maaslin3)})
rdt <- function(f) { x <- as.data.frame(fread(f)); rownames(x) <- x[[1]]; x[, -1, drop = FALSE] }
J <- fread(file.path(inp, "jobs.tsv"))
vers <- list(R = R.version.string, maaslin3 = as.character(packageVersion("maaslin3")))
for (i in seq_len(nrow(J))) {
  job <- J$job[i]; t0 <- Sys.time()
  tm <- function(what) cat(sprintf("  %s %s: %.1f min\n", job, what, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (!is.na(J$alias_of[i]) && nzchar(J$alias_of[i])) {
    R <- fread(file.path(rd, paste0("maaslin3_", J$alias_of[i], ".tsv"))); R[, job := J$job[i]]
    fwrite(R, file.path(rd, paste0("maaslin3_", job, ".tsv")), sep = "\t"); cat(job, "= alias of", J$alias_of[i], "\n"); next
  }
  meta <- rdt(file.path(inp, paste0(job, "_meta.tsv")))
  meta$Case <- factor(ifelse(meta$Case == 1, "Case", "Ref"), levels = c("Ref", "Case")); meta$Study <- factor(meta$Study)
  X <- rdt(file.path(inp, paste0(job, "_relab.tsv")))[rownames(meta), , drop = FALSE]
  f <- J$formula[i]
  set.seed(20261123)
  invisible(capture.output(fit <- maaslin3(input_data = X, input_metadata = meta, output = file.path(rd, paste0("maaslin3_", job)), formula = f,
                  normalization = "NONE", transform = "LOG", standardize = FALSE, min_abundance = 0, min_prevalence = 0,
                  zero_threshold = 0, max_significance = 0.2, cores = nc, plot_summary_plot = FALSE, plot_associations = FALSE,
                  save_plots_rds = FALSE, save_models = FALSE, verbosity = "ERROR")))
  R <- fread(file.path(rd, paste0("maaslin3_", job), "all_results.tsv"))[metadata == "Case"]
  R <- R[, .(feature, model, coef, stderr, pval_individual, qval_individual, N, N_not_zero, error)]
  R[, `:=`(job = job, formula = f)]
  setorder(R, model, feature)
  fwrite(R, file.path(rd, paste0("maaslin3_", job, ".tsv")), sep = "\t")
  cat(job, "MaAsLin 3:", R[model == "abundance" & qval_individual < 0.2, .N], "abundance q<0.20\n"); tm("MaAsLin 3")
  if (isTRUE(J$crossval[i])) {
    cnt <- rdt(file.path(inp, paste0(job, "_counts.tsv")))[rownames(meta), colnames(X)]
    mm <- model.matrix(as.formula(f), meta)
    if (has("ALDEx2")) {
      suppressPackageStartupMessages(library(ALDEx2)); vers$ALDEx2 <- as.character(packageVersion("ALDEx2"))
      set.seed(20261123)
      cl <- aldex.clr(t(round(as.matrix(cnt))), mm, mc.samples = 128, denom = "all", verbose = FALSE)
      g <- aldex.glm(cl, mm)
      cc <- grep("CaseCase", colnames(g), value = TRUE)
      out <- data.table(feature = rownames(g), estimate = g[[grep("Est", cc, value = TRUE)[1]]], se = g[[grep("SE|Std", cc, value = TRUE)[1]]],
                        p = g[[grep(":pval$", cc, value = TRUE)[1]]], q = g[[grep(":pval.padj$", cc, value = TRUE)[1]]])
      fwrite(out[order(feature)], file.path(rd, paste0("aldex2_", job, ".tsv")), sep = "\t")
      cat(job, "ALDEx2:", sum(out$q < 0.2, na.rm = TRUE), "q<0.20\n"); tm("ALDEx2")
    } else message("SKIP ALDEx2: not installed")
    if (has("MicrobiomeStat")) {
      suppressPackageStartupMessages(library(MicrobiomeStat)); vers$MicrobiomeStat <- as.character(packageVersion("MicrobiomeStat"))
      set.seed(20261123)
      invisible(capture.output(L <- linda(feature.dat = t(as.matrix(X)), meta.dat = meta, formula = f, feature.dat.type = "proportion",
                 prev.filter = 0, mean.abund.filter = 0, max.abund.filter = 0, n.cores = nc, verbose = FALSE)))
      o <- L$output[[grep("Case", names(L$output), value = TRUE)[1]]]
      out <- data.table(feature = rownames(o), estimate = o$log2FoldChange, se = o$lfcSE, p = o$pvalue, q = o$padj)
      fwrite(out[order(feature)], file.path(rd, paste0("linda_", job, ".tsv")), sep = "\t")
      cat(job, "LinDA:", sum(out$q < 0.2, na.rm = TRUE), "q<0.20\n"); tm("LinDA")
    } else message("SKIP LinDA: MicrobiomeStat not installed")
    if (has("fgsea")) {
      suppressPackageStartupMessages(library(fgsea)); vers$fgsea <- as.character(packageVersion("fgsea"))
      A <- R[model == "abundance" & !is.na(coef) & !is.na(stderr) & stderr > 0]
      st <- sort(setNames((A$coef - median(A$coef)) / A$stderr, A$feature), decreasing = TRUE)
      G <- fread(file.path(inp, "pathway_category_sets.tsv")); sets <- split(G$pathway, G$category)
      set.seed(20261123)
      res <- fgseaMultilevel(sets, st, minSize = 5, maxSize = 500, eps = 0, nproc = 1)
      res[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]
      fwrite(res[order(pathway)], file.path(rd, paste0("fgsea_categories_", job, ".tsv")), sep = "\t")
      cat(job, "fgsea:", sum(res$padj < 0.2, na.rm = TRUE), "categories padj<0.20\n")
    } else message("SKIP fgsea: not installed")
  }
  unlink(file.path(rd, paste0("maaslin3_", job)), recursive = TRUE)     # keep only the tidy tables
}
writeLines(paste(names(vers), unlist(vers), sep = "\t"), file.path(rd, "r_versions.tsv"))
cat("FUNCTION_R_DONE\n")
