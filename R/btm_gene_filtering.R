# =============================================================================
# ImmuneArch | Restrict expression to BTM member genes
# Function library (sourced by scripts/02_feature_engineering.qmd).
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tidyr)

# ---- Function ----
process_btm_outputs <- function(
    files,
    btm_long_path = btm_file_path,
    output_dir = output_directory,
    n_meta_cols = 35
) {
  # Ensure output dir
  outdir <- path.expand(output_dir)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  # Timestamped log file
  ts <- format(Sys.time(), "%Y%m%d-%H%M%S")
  log_path <- file.path(outdir, sprintf("run_output_%s.txt", ts))
  
  # helpers: print to console AND append to log
  log_cat <- function(...) {
    txt <- paste0(...)
    cat(txt)
    cat(txt, file = log_path, append = TRUE)
  }
  log_msg <- function(text) {
    message(text)
    cat(paste0(text, "\n"), file = log_path, append = TRUE)
  }
  
  log_cat(sprintf("== process_btm_outputs: %s ==\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  log_cat("BTM longform: ", btm_long_path, "\n")
  log_cat("Output dir: ", outdir, "\n")
  log_cat("Files: ", length(files), "\n")
  log_cat("n_meta_cols: ", n_meta_cols, "\n")
  
  # Read BTM longform
  btm_long <- readr::read_csv(btm_long_path, show_col_types = FALSE)
  if (!all(c("id","genes") %in% names(btm_long))) {
    stop("btm_long file must contain columns: id and genes (name optional).")
  }
  btm_long <- btm_long %>% mutate(genes = as.character(genes), id = as.character(id))
  btm_genes <- unique(btm_long$genes)
  log_cat("BTM rows: ", nrow(btm_long), " | unique genes: ", length(btm_genes), "\n")
  
  results <- vector("list", length(files))
  names(results) <- basename(files)
  
  for (i in seq_along(files)) {
    infile <- files[i]
    log_cat("\n-- Processing: ", basename(infile), sprintf(" (%d/%d) --\n", i, length(files)))
    dat <- readr::read_csv(infile, show_col_types = FALSE)
    
    if (ncol(dat) < n_meta_cols) {
      stop(sprintf(
        "File %s has only %d columns, but n_meta_cols=%d.",
        basename(infile), ncol(dat), n_meta_cols
      ))
    }
    
    # Define metadata columns as 1:n_meta_cols
    meta_cols  <- names(dat)[seq_len(n_meta_cols)]
    gene_cols  <- setdiff(names(dat), meta_cols)
    present_genes <- intersect(gene_cols, btm_genes)
    
    log_cat("meta cols: ", length(meta_cols),
            " | expr cols: ", length(gene_cols),
            " | BTM genes present: ", length(present_genes), "\n")
    
    # 1) filtered data
    filtered_df <- dat %>% select(all_of(c(meta_cols, present_genes)))
    prefix <- stringr::str_replace(basename(infile), "\\.csv$", "")
    out_data   <- file.path(outdir, paste0(prefix, "_BTMgenes.csv"))
    readr::write_csv(filtered_df, out_data)
    log_cat("Wrote: ", out_data, "\n")
    
    # 2) summary per pathway
    btm_present <- btm_long %>% filter(genes %in% present_genes)
    include_name <- "name" %in% names(btm_present)
    
    summary_tbl <- btm_present %>%
      group_by(id) %>%
      summarise(
        n_genes_found = n_distinct(genes),
        genes_found   = paste(sort(unique(genes)), collapse = "; "),
        .groups = "drop"
      ) %>%
      arrange(desc(n_genes_found))
    
    if (include_name) {
      name_map <- btm_present %>% distinct(id, name)
      summary_tbl <- summary_tbl %>% left_join(name_map, by = "id") %>% relocate(name, .after = id)
    }
    
    out_summary <- file.path(outdir, paste0(prefix, "_BTMsummary.csv"))
    readr::write_csv(summary_tbl, out_summary)
    log_cat("Wrote: ", out_summary, "\n")
    
    results[[i]] <- list(
      input_file = infile,
      n_meta_cols = n_meta_cols,
      kept_genes = length(present_genes),
      out_data = out_data,
      out_summary = out_summary,
      log_path = log_path
    )
    
    log_msg(sprintf("[%s] kept %d BTM genes", basename(infile), length(present_genes)))
  }
  
  log_cat("\n== complete ==\n")
  invisible(results)
}

# ---- Set Paths ----
# output_directory <- file.path(PIPELINE_DIR, "btm_filtered")
# input_directory  <- PIPELINE_DIR
# btm_file_path    <- file.path(GENESET_DIR, "BTM_plus/BTM_Plus_Longform.csv")

# ---- Execute ----
# filtered_files <- list.files(input_directory, pattern = "_filtered_top\\d{2}expr\\.csv$", full.names = TRUE)
# 
# process_btm_outputs(
#   files = filtered_files,
#   btm_long_path = btm_file_path,
#   output_dir = output_directory,
#   n_meta_cols = 35
# )
