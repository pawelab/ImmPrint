# =============================================================================
# ImmuneArch | Step 0: build timepoint expression tables from the ISDR eset
# Source: HIPC Immune Signatures Data Resource (Diray-Arce et al. 2022,
#         Sci Data 9:635, https://doi.org/10.1038/s41597-022-01714-7)
# Adapted from pandora_hipc/2024/data_combine/main.R.
#
# In : DATA_DIR/all_noNorm_withResponse_eset.rds  (ExpressionSet, genes x samples)
# Out: DATA_DIR/filtered_expression_data_<subset>.csv            genes x samples
#      DATA_DIR/filtered_expression_data_<subset>_with_meta.csv  samples x (35 meta + genes)
#      for <subset> = timepoint_0, timepoint_3, minimum_timepoint
#
# Note on the output layout (kept to match the files used in the paper):
# every table contains ALL samples in the eset. Metadata columns are filled
# only for samples in the requested subset and are NA for all other samples.
# Downstream steps keep the subset with filter(!is.na(age_imputed)).
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

suppressPackageStartupMessages({
  library(Biobase)
  library(dplyr)
})

eset_file <- Sys.getenv("IMMUNEARCH_ESET",
                        file.path(DATA_DIR, "all_noNorm_withResponse_eset.rds"))
data <- readRDS(eset_file)

pheno <- pData(data)
pheno$study_time_collected <- as.integer(as.numeric(as.character(pheno$study_time_collected)))

# ---- sample subsets ---------------------------------------------------------
pheno_0 <- pheno %>% filter(study_time_collected == 0)
pheno_3 <- pheno %>% filter(study_time_collected == 3)

# earliest post-vaccination sample per participant (excludes day 0 and day -7)
pheno_min <- pheno %>%
  group_by(participant_id) %>%
  filter(!study_time_collected %in% c(0, -7)) %>%
  filter(study_time_collected == min(study_time_collected)) %>%
  ungroup() %>%
  as.data.frame()

# ---- the 35 metadata columns, in output order -------------------------------
meta_cols <- c(
  "uid", "participant_id", "age_imputed", "gender", "race", "ethnicity",
  "study_accession", "vaccine", "vaccine_type", "adjuvant", "pathogen",
  "study_time_collected", "study_time_collected_unit", "time_post_last_vax",
  "unit_post_last_vax", "age_reported", "age_group", "assay", "MFC", "maxRBA",
  "maxStrain_MFC", "maxStrain_RBA",
  "ImmResp_baseline_value_MFC", "ImmResp_baseline_timepoint_MFC",
  "ImmResp_postVax_value_MFC", "ImmResp_postVax_timepoint_MFC",
  "ImmResp_baseline_value_RBA", "ImmResp_baseline_timepoint_RBA",
  "ImmResp_postVax_value_RBA", "ImmResp_postVax_timepoint_RBA",
  "MFC_p30", "MFC_p40", "maxRBA_p30", "maxRBA_p40", "maxRBA_p50"
)
stopifnot(length(meta_cols) == 35, all(meta_cols %in% colnames(pheno)))

expr_mat  <- exprs(data)   # genes x samples (all samples)
expr_t    <- t(expr_mat)   # samples x genes

write_subset <- function(pheno_subset, suffix) {
  meta <- as.data.frame(pheno_subset)[, meta_cols]

  # uid + metadata + genes; all expression samples kept (metadata NA outside subset)
  merged <- merge(meta, expr_t, by.x = "uid", by.y = "row.names",
                  all.x = TRUE, all.y = TRUE)

  write.csv(expr_mat, file.path(DATA_DIR, paste0("filtered_expression_data_", suffix, ".csv")),
            row.names = TRUE)
  write.csv(merged, file.path(DATA_DIR, paste0("filtered_expression_data_", suffix, "_with_meta.csv")),
            row.names = FALSE)

  message(sprintf("%-18s %4d samples with metadata / %4d rows / %d genes",
                  suffix, nrow(meta), nrow(merged), ncol(expr_t)))
}

write_subset(pheno_0,   "timepoint_0")
write_subset(pheno_3,   "timepoint_3")
write_subset(pheno_min, "minimum_timepoint")
