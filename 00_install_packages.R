# 00_install_packages.R
# Run once inside an RStudio Server session on Explorer (Open OnDemand).
# Installs everything needed for the 1-week multi-omics subtyping project.

options(repos = c(CRAN = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

BiocManager::install(c(
  "curatedTCGAData", "MultiAssayExperiment", "TCGAutils",  # data
  "MOFA2",                                                 # integration
  "maftools", "limma", "clusterProfiler", "msigdbr"        # Days 4-5
), update = FALSE, ask = FALSE)

install.packages(c("matrixStats", "cluster", "survival", "survminer",
                   "ggplot2", "SNFtool"))

# Quick check that everything loads
pkgs <- c("curatedTCGAData", "MultiAssayExperiment", "TCGAutils", "MOFA2",
          "matrixStats", "cluster", "survival", "survminer", "ggplot2")
print(sapply(pkgs, requireNamespace, quietly = TRUE))
