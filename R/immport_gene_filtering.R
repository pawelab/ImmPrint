# =============================================================================
# ImmuneArch | Restrict expression to ImmPort immune genes
# Function library. ImmPort features were evaluated during model development
# and are reported in Supp Table 2; downstream analyses use BTM features.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tidyr)

# ---- Function ----

# ---- tiny logger (console + file) ----
.make_logger <- function(outdir) {
  ts <- format(Sys.time(), "%Y%m%d-%H%M%S")
  log_path <- file.path(outdir, sprintf("run_output_%s.txt", ts))
  list(
    path = log_path,
    cat2 = function(...) { txt <- paste0(...); cat(txt); cat(txt, file = log_path, append = TRUE) },
    msg2 = function(text) { message(text); cat(paste0(text, "\n"), file = log_path, append = TRUE) }
  )
}

# ---- Main (ImmPort already long: uses gene_symbol and term_name) ----
process_immport_outputs <- function(
    files,
    immport_path = immport_file_path,
    output_dir   = output_directory,
    n_meta_cols  = 35
) {
  outdir <- path.expand(output_dir)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  log <- .make_logger(outdir)
  
  log$cat2(sprintf("== process_immport_outputs: %s ==\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  log$cat2("ImmPort file: ", immport_path, "\n")
  log$cat2("Output dir:  ", outdir, "\n")
  log$cat2("Files:       ", length(files), "\n")
  log$cat2("n_meta_cols: ", n_meta_cols, "\n")
  
  # Expect columns: term_name, gene_symbol (plus optional others)
  imm_long <- readr::read_csv(immport_path, show_col_types = FALSE)
  req <- c("term_name", "gene_symbol")
  if (!all(req %in% names(imm_long))) {
    stop("ImmPort file must contain columns: term_name and gene_symbol.")
  }
  imm_long <- imm_long %>%
    transmute(term_name = as.character(term_name),
              gene_symbol = as.character(gene_symbol)) %>%
    filter(!is.na(gene_symbol), gene_symbol != "") %>%
    distinct()
  
  imm_genes <- unique(imm_long$gene_symbol)
  log$cat2("ImmPort rows: ", nrow(imm_long), " | unique genes: ", length(imm_genes), "\n")
  
  results <- vector("list", length(files))
  names(results) <- basename(files)
  
  for (i in seq_along(files)) {
    infile <- files[i]
    log$cat2("\n-- Processing: ", basename(infile), sprintf(" (%d/%d) --\n", i, length(files)))
    dat <- readr::read_csv(infile, show_col_types = FALSE)
    
    if (ncol(dat) < n_meta_cols) {
      stop(sprintf(
        "File %s has only %d columns, but n_meta_cols=%d.",
        basename(infile), ncol(dat), n_meta_cols
      ))
    }
    
    # ---- NEW: metadata = first n_meta_cols columns ----
    meta_cols <- names(dat)[seq_len(n_meta_cols)]
    gene_cols <- setdiff(names(dat), meta_cols)
    present_genes <- intersect(gene_cols, imm_genes)
    
    log$cat2("meta cols: ", length(meta_cols),
             " | expr cols: ", length(gene_cols),
             " | ImmPort genes present: ", length(present_genes), "\n")
    
    # 1) filtered data (metadata + present ImmPort genes)
    filtered_df <- dat %>% dplyr::select(dplyr::all_of(c(meta_cols, present_genes)))
    prefix <- stringr::str_replace(basename(infile), "\\.csv$", "")
    out_data <- file.path(outdir, paste0(prefix, "_IMMPORTgenes.csv"))
    readr::write_csv(filtered_df, out_data)
    log$cat2("Wrote: ", out_data, "\n")
    
    # 2) summary by term_name
    imp_present <- imm_long %>% filter(gene_symbol %in% present_genes)
    
    summary_tbl <- imp_present %>%
      group_by(term_name) %>%
      summarise(
        n_genes_found = n_distinct(gene_symbol),
        genes_found   = paste(sort(unique(gene_symbol)), collapse = "; "),
        .groups = "drop"
      ) %>%
      arrange(desc(n_genes_found))
    
    out_summary <- file.path(outdir, paste0(prefix, "_IMMPORTsummary.csv"))
    readr::write_csv(summary_tbl, out_summary)
    log$cat2("Wrote: ", out_summary, "\n")
    
    results[[i]] <- list(
      input_file  = infile,
      n_meta_cols = n_meta_cols,
      kept_genes  = length(present_genes),
      out_data    = out_data,
      out_summary = out_summary,
      log_path    = log$path
    )
    
    log$msg2(sprintf("[%s] kept %d ImmPort genes", basename(infile), length(present_genes)))
  }
  
  log$cat2("\n== complete ==\n")
  invisible(results)
}


# ---- Set Paths ----
# output_directory <- file.path(PIPELINE_DIR, "immport_filtered")
# input_directory  <- PIPELINE_DIR
# immport_file_path    <- file.path(GENESET_DIR, "Immport/immport_all_genes_expanded_wide.csv")

# ---- Execute ----
# filtered_files <- list.files(input_directory, pattern = "_filtered_top\\d{2}expr\\.csv$", full.names = TRUE)
# 
# process_immport_outputs(
#   files        = filtered_files,
#   immport_path = immport_file_path,
#   output_dir   = output_directory,
#   n_meta_cols  = 35
# )


