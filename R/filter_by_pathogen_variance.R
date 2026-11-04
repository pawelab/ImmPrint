# =============================================================================
# ImmuneArch | Variance-based gene filtering, per pathogen
# Function library (sourced by scripts/02_feature_engineering.qmd).
# Keeps the top-X% most variable genes per pathogen in 5% steps.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

filter_by_pathogen_variance <- function(
    input_file = file.path(DATA_DIR, "time_zero_min_fold_change_meta_v3.csv"),
    output_dir = file.path(PIPELINE_DIR, "filtered_by_pathogen"),
    n_meta_cols = 35
) {
  library(dplyr)
  library(readr)
  library(stringr)
  
  # --- Load Data ---
  message("Reading: ", input_file)
  df <- read_csv(input_file, show_col_types = FALSE)
  
  if (ncol(df) < n_meta_cols) {
    stop(sprintf("Dataset has only %d columns, but n_meta_cols=%d.", ncol(df), n_meta_cols))
  }
  
  # ---- NEW: metadata = first n_meta_cols columns ----
  meta_columns <- names(df)[seq_len(n_meta_cols)]
  gene_columns <- setdiff(names(df), meta_columns)
  
  # Convert expression to numeric
  expr <- df %>%
    select(all_of(gene_columns)) %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.))))
  
  # Remove all-NA genes
  all_na <- names(expr)[colSums(is.na(expr)) == nrow(expr)]
  if (length(all_na) > 0) {
    message("Removing ", length(all_na), " all-NA genes.")
    expr <- expr %>% select(-all_of(all_na))
  }
  
  # Add metadata back
  meta <- df %>% select(all_of(meta_columns))
  
  # Unique pathogens
  if (!("pathogen" %in% meta_columns)) {
    stop("Expected a 'pathogen' column in the first n_meta_cols metadata columns, but it wasn't found.")
  }
  
  pathogens <- unique(df$pathogen)
  message("Found pathogens: ", paste(pathogens, collapse = ", "))
  
  # === Loop over pathogens ===
  for (p in pathogens) {
    message("Processing pathogen: ", p)
    
    # Create subdirectory
    pathogen_dir <- file.path(output_dir, p)
    dir.create(pathogen_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Subset by pathogen
    idx <- df$pathogen == p
    meta_p <- meta[idx, ]
    expr_p <- expr[idx, ]
    
    # Compute mean expression for this pathogen subset
    gene_means <- colMeans(expr_p, na.rm = TRUE)
    
    # Range of filters
    thresholds <- seq(0.10, 0.90, by = 0.05)
    
    for (th in thresholds) {
      quantile_cutoff <- quantile(gene_means, probs = th, na.rm = TRUE)
      genes_to_keep <- names(gene_means[gene_means > quantile_cutoff])
      
      filtered_expr <- expr_p %>% select(all_of(genes_to_keep))
      final_df <- bind_cols(meta_p, filtered_expr)
      
      out_file <- file.path(
        pathogen_dir,
        paste0(p, "_meta_filtered_top", th * 100, "expr.csv")
      )
      
      write_csv(final_df, out_file)
      
      message("   Saved: ", basename(out_file),
              " (kept ", length(genes_to_keep), " genes)")
    }
  }
  
  message("All pathogen filtering completed.")
}

# ---- Run ----
# filter_by_pathogen_variance(n_meta_cols = 35)