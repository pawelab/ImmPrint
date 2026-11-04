# =============================================================================
# ImmuneArch | Install R dependencies
# Versions used in the manuscript: GSVA 2.4.5, limma 3.66.0, rpart 4.1.24,
# pvca 1.50.0, pwr 1.3-0, ggplot2 4.0.2, tidyverse 2.0.0.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

cran <- c(
  # core
  "here", "tidyverse", "optparse",
  # machine learning
  "caret", "randomForest", "glmnet", "kernlab", "e1071", "dbarts",
  "pROC", "PRROC", "rpart", "rpart.plot", "pscl",
  # stats
  "pwr",
  # plotting / tables
  "ggrepel", "viridis", "scales", "pheatmap", "circlize", "colorspace",
  "fmsb", "VennDiagram", "ggvenn", "ggVennDiagram", "MetBrewer",
  "patchwork", "uwot", "tidytext", "gt", "kableExtra", "reactable", "knitr",
  "pacman"
)
bioc <- c("GSVA", "limma", "pvca", "Biobase", "SummarizedExperiment")

install.packages(setdiff(cran, rownames(installed.packages())))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE)
