# =============================================================================
# ImmPrint | Project paths
# Every script sources this file. Override any path with an environment
# variable (e.g. in ~/.Renviron) instead of editing scripts.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

IMMPRINT_ROOT <- here::here()

# Inputs: ISDR-derived expression/metadata CSVs and gene-set files
DATA_DIR     <- Sys.getenv("IMMPRINT_DATA_DIR",     file.path(IMMPRINT_ROOT, "data"))
GENESET_DIR  <- Sys.getenv("IMMPRINT_GENESET_DIR",  file.path(DATA_DIR, "gene_sets"))

# Pipeline outputs: filtered/sanitized datasets, ML results, downstream tables
PIPELINE_DIR <- Sys.getenv("IMMPRINT_PIPELINE_DIR", file.path(IMMPRINT_ROOT, "output", "fc_btm_pipeline"))
RESULTS_DIR  <- paste0(file.path(PIPELINE_DIR, "results"), "/")  # trailing "/" kept for paste0() calls

# Figures and other one-off outputs
FIG_DIR      <- Sys.getenv("IMMPRINT_FIG_DIR",      file.path(IMMPRINT_ROOT, "output", "figures"))

for (d in c(PIPELINE_DIR, RESULTS_DIR, FIG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
