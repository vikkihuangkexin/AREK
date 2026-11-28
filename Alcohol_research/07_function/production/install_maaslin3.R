# MaAsLin 3 is not in Bioconductor 3.20 (R 4.4); install the Bioconductor 3.22 release branch (maaslin3 1.2.0,
# git.bioconductor.org commit 9669f9537be86288d77f30d503a94e282fe8c7b0, Depends R >= 4.4) from the source copy kept in
# reference/src/, into the same separate library. Dependencies from CRAN / Bioconductor 3.20.
lib <- "${R_LIBS_ROOT}/function_deep_bioc320"; .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
deps <- c("dplyr", "plyr", "pbapply", "lmerTest", "lme4", "optparse", "logging", "multcomp", "ggplot2", "RColorBrewer", "patchwork",
          "scales", "rlang", "tibble", "ggnewscale", "survival", "BiocGenerics", "SummarizedExperiment", "TreeSummarizedExperiment")  # release 1.2.0 Imports
need <- deps[!vapply(deps, requireNamespace, TRUE, quietly = TRUE)]
if (length(need)) BiocManager::install(need, lib = lib, update = FALSE, ask = FALSE)
install.packages("${ALCOHOL_ROOT}/Results/COHORT_ANALYSIS_20261116T1708Z/posthoc/function_deep/reference/src/maaslin3_RELEASE_3_22_9669f95",
                 repos = NULL, type = "source", lib = lib)
cat("maaslin3", as.character(packageVersion("maaslin3")), "\nMAASLIN3_INSTALL_DONE\n")
