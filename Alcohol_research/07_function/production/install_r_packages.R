# Installs the differential-abundance packages for function_deep into a SEPARATE library
# (${R_LIBS_ROOT}/function_deep_bioc320) on top of the bats env R 4.4.2 / Bioconductor 3.20; no existing env is modified.
lib <- "${R_LIBS_ROOT}/function_deep_bioc320"; .libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 8)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
BiocManager::install(c("maaslin3", "ALDEx2", "ANCOMBC"), lib = lib, update = FALSE, ask = FALSE)
install.packages("MicrobiomeStat", lib = lib)
for (p in c("maaslin3", "ALDEx2", "ANCOMBC", "MicrobiomeStat", "fgsea")) cat(p, requireNamespace(p, quietly = TRUE),
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "", "\n")
cat("INSTALL_DONE\n")
