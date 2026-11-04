# =============================================================================
# ImmuneArch | BTM module scores: mean, weighted mean, GSVA
# Function library (sourced by scripts/02_feature_engineering.qmd).
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

library(GSVA)
library(dplyr)
library(readr)
library(stringr)
library(purrr)
library(tidyr)

# ---- tiny logger ----
.make_logger <- function(outdir){
  ts <- format(Sys.time(), "%Y%m%d-%H%M%S")
  log_path <- file.path(outdir, sprintf("run_output_%s.txt", ts))
  list(
    path = log_path,
    cat2 = function(...) { txt <- paste0(...); cat(txt); cat(txt, file=log_path, append=TRUE) },
    msg2 = function(text) { message(text); cat(paste0(text,"\n"), file=log_path, append=TRUE) }
  )
}

# ---- build BTM sets + degree ----
.build_btm_sets <- function(btm_long){
  if (!"name" %in% names(btm_long)) btm_long <- dplyr::mutate(btm_long, name = id)
  
  if (is.list(btm_long$genes)) {
    btm_long <- tidyr::unnest_longer(btm_long, genes, keep_empty = FALSE)
  }
  
  btm_long <- btm_long %>%
    dplyr::mutate(genes = trimws(as.character(genes))) %>%
    dplyr::filter(!is.na(genes), genes != "") %>%
    dplyr::distinct(id, name, genes, .keep_all = TRUE)
  
  btm_sets <- btm_long %>%
    dplyr::group_by(id, name) %>%
    dplyr::summarise(genes = list(unique(genes)), .groups = "drop") %>%
    dplyr::mutate(label = dplyr::if_else(is.na(name) | name == "", id, paste(id, name, sep=" | ")))
  
  deg <- btm_long %>%
    dplyr::count(genes, name="n_pathways")
  
  list(
    sets   = btm_sets,
    degree = stats::setNames(deg$n_pathways, deg$genes)
  )
}

# ---- scoring helpers ----
.score_mean <- function(expr_sxg, gene_list){
  sapply(gene_list, function(g){
    g <- intersect(g, colnames(expr_sxg))
    if (!length(g)) return(rep(NA_real_, nrow(expr_sxg)))
    rowMeans(expr_sxg[, g, drop=FALSE], na.rm=TRUE)
  })
}

.score_weighted <- function(expr_sxg, gene_list, deg_map){
  sapply(gene_list, function(g){
    g <- intersect(g, colnames(expr_sxg))
    if (!length(g)) return(rep(NA_real_, nrow(expr_sxg)))
    w <- 1 / deg_map[g]; w[!is.finite(w)] <- 0
    s <- sum(w, na.rm=TRUE); if (s == 0) return(rep(NA_real_, nrow(expr_sxg)))
    w <- w / s
    as.numeric(as.matrix(expr_sxg[, g, drop=FALSE]) %*% w)
  })
}


# ---------- MAIN ----------
process_btm_pathway_scores_from_filtered <- function(
    files,
    btm_long_path = btm_file_path,
    output_dir    = output_directory,
    n_meta_cols   = 35,
    methods       = c("mean", "weighted", "gsva")
){
  # ---- validate methods ----
  methods <- tolower(methods)
  allowed <- c("mean", "weighted", "gsva")
  bad <- setdiff(methods, allowed)
  if (length(bad)) stop("Unknown method(s): ", paste(bad, collapse = ", "),
                        ". Allowed: ", paste(allowed, collapse = ", "))
  run_mean     <- "mean"     %in% methods
  run_weighted <- "weighted" %in% methods
  run_gsva     <- "gsva"     %in% methods
  
  outdir <- path.expand(output_dir)
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  
  # Only make method-specific dirs if needed
  if (run_mean)     { dir_mean     <- file.path(outdir, "btm_mean");     dir.create(dir_mean, recursive=TRUE, showWarnings=FALSE) }
  if (run_weighted) { dir_weighted <- file.path(outdir, "btm_weighted"); dir.create(dir_weighted, recursive=TRUE, showWarnings=FALSE) }
  if (run_gsva)     { dir_gsva     <- file.path(outdir, "btm_gsva");     dir.create(dir_gsva, recursive=TRUE, showWarnings=FALSE) }
  
  if (length(files) == 0) stop("No input files provided (expected *_BTMgenes.csv). Check input_directory & pattern.")
  
  log <- .make_logger(outdir)
  log$cat2(sprintf("== BTM pathway scoring from filtered files: %s ==\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  log$cat2("BTM longform: ", btm_long_path, "\n")
  log$cat2("Output dir:   ", outdir, "\n")
  log$cat2("Num files:    ", length(files), "\n")
  log$cat2("n_meta_cols:  ", n_meta_cols, "\n")
  log$cat2("methods:      ", paste(methods, collapse = ", "), "\n")
  
  # Load BTM gene sets + normalize 'genes' to a plain character column
  btm_long <- readr::read_csv(btm_long_path, show_col_types = FALSE)
  stopifnot("id" %in% names(btm_long), "genes" %in% names(btm_long))
  if (!"name" %in% names(btm_long)) btm_long <- dplyr::mutate(btm_long, name = id)
  
  # normalize list-column safely
  if (is.list(btm_long$genes)) {
    lens <- lengths(btm_long$genes)
    if (any(is.na(lens))) lens[is.na(lens)] <- 0L
    if (any(lens > 1L)) {
      btm_long <- tidyr::unnest_longer(btm_long, genes)
    } else {
      btm_long$genes <- as.character(unlist(btm_long$genes))
    }
  }
  
  # clean & de-dup
  btm_long <- btm_long %>%
    dplyr::mutate(
      id    = as.character(id),
      name  = as.character(name),
      genes = trimws(as.character(genes))
    ) %>%
    dplyr::filter(!is.na(genes), genes != "") %>%
    dplyr::distinct(id, name, genes, .keep_all = TRUE)
  
  sets_info <- .build_btm_sets(btm_long)
  btm_sets  <- sets_info$sets
  deg_map   <- sets_info$degree
  
  for (i in seq_along(files)){
    infile <- files[i]
    log$cat2("\n-- File ", i, "/", length(files), ": ", basename(infile), " --\n")
    
    # Read the already-filtered table (metadata + only BTM genes)
    df <- readr::read_csv(infile, show_col_types = FALSE)
    
    if (ncol(df) < n_meta_cols) {
      stop(sprintf("File %s has only %d columns, but n_meta_cols=%d.",
                   basename(infile), ncol(df), n_meta_cols))
    }
    
    # ---- metadata = first n_meta_cols ----
    meta_cols <- names(df)[seq_len(n_meta_cols)]
    gene_cols <- setdiff(names(df), meta_cols)
    if (!length(gene_cols)) { log$msg2("No gene columns detected; skipping."); next }
    
    # Build samples × genes matrix (keep ORIGINAL gene symbols)
    expr_raw <- df %>%
      dplyr::select(dplyr::all_of(gene_cols)) %>%
      dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric))
    
    # Collapse duplicate gene columns by row-mean, preserving the original symbol
    expr_sxg <- as.data.frame(
      lapply(
        split.default(expr_raw, names(expr_raw)),
        function(d) {
          if (is.data.frame(d)) rowMeans(as.matrix(d), na.rm = TRUE) else as.numeric(d)
        }
      ),
      check.names = FALSE
    )
    rownames(expr_sxg) <- seq_len(nrow(expr_sxg))
    
    # Gene lists AFTER intersecting with the preserved column names
    gene_lists <- lapply(btm_sets$genes, function(g) intersect(g, colnames(expr_sxg)))
    names(gene_lists) <- btm_sets$label
    
    prefix <- stringr::str_replace(basename(infile), "\\.csv$", "")
    
    # -----------------
    # Method 1: mean
    # -----------------
    if (run_mean) {
      m1 <- .score_mean(expr_sxg, gene_lists)
      if (is.vector(m1)) m1 <- matrix(m1, ncol=1, dimnames=list(rownames(expr_sxg), names(gene_lists)))
      colnames(m1) <- paste0("BTMmean__", make.names(colnames(m1), unique=TRUE))
      
      out_mean <- file.path(dir_mean, paste0(prefix, "_BTMpathways_mean.csv"))
      readr::write_csv(dplyr::bind_cols(df, as.data.frame(m1)), out_mean)
      log$cat2("Wrote: ", out_mean, "\n")
    }
    
    # -------------------------
    # Method 2: degree-weighted
    # -------------------------
    if (run_weighted) {
      m2 <- .score_weighted(expr_sxg, gene_lists, deg_map)
      if (is.vector(m2)) m2 <- matrix(m2, ncol=1, dimnames=list(rownames(expr_sxg), names(gene_lists)))
      colnames(m2) <- paste0("BTMweighted__", make.names(colnames(m2), unique=TRUE))
      
      out_wgt <- file.path(dir_weighted, paste0(prefix, "_BTMpathways_weighted.csv"))
      readr::write_csv(dplyr::bind_cols(df, as.data.frame(m2)), out_wgt)
      log$cat2("Wrote: ", out_wgt, "\n")
    }
    
    # -----------------
    # Method 3: GSVA
    # -----------------
    if (run_gsva) {
      m3 <- NULL
      gsva_sets <- gene_lists[ vapply(gene_lists, length, integer(1)) >= 5 ]
      log$cat2("GSVA candidate sets: ", length(gsva_sets), "\n")
      
      if (length(gsva_sets) > 0 && requireNamespace("GSVA", quietly = TRUE)) {
        expr_gxs <- t(as.matrix(expr_sxg))
        
        if (is.null(rownames(expr_gxs))) stop("GSVA: expression matrix has no gene rownames.")
        if (anyDuplicated(rownames(expr_gxs))) {
          expr_gxs <- rowsum(expr_gxs, group = rownames(expr_gxs))
          expr_gxs <- sweep(expr_gxs, 1, as.vector(table(rownames(expr_gxs))), "/")
        }
        
        m3_try <- try({
          if ("gsvaParam" %in% getNamespaceExports("GSVA")) {
            param <- try(
              GSVA::gsvaParam(exprData = expr_gxs,
                              geneSets  = gsva_sets,
                              kcdf      = "Gaussian"),
              silent = TRUE
            )
            if (inherits(param, "try-error") && requireNamespace("SummarizedExperiment", quietly = TRUE)) {
              se <- SummarizedExperiment::SummarizedExperiment(assays = list(exprs = expr_gxs))
              param <- GSVA::gsvaParam(exprData = se,
                                       geneSets  = gsva_sets,
                                       assay     = "exprs",
                                       kcdf      = "Gaussian")
            }
            GSVA::gsva(param)
          } else {
            GSVA::gsva(expr = expr_gxs,
                       gset.idx.list = gsva_sets,
                       method = "gsva",
                       kcdf   = "Gaussian",
                       parallel.sz = 1)
          }
        }, silent = TRUE)
        
        if (!inherits(m3_try, "try-error")) {
          m3 <- t(m3_try)
          colnames(m3) <- paste0("BTMgsva__", make.names(colnames(m3), unique = TRUE))
          
          out_gsva <- file.path(dir_gsva, paste0(prefix, "_BTMpathways_gsva.csv"))
          readr::write_csv(dplyr::bind_cols(df, as.data.frame(m3)), out_gsva)
          log$cat2("Wrote: ", out_gsva, "\n")
        } else {
          log$cat2("GSVA failed; skipping GSVA. Error: ", as.character(m3_try), "\n")
        }
      } else if (!requireNamespace("GSVA", quietly = TRUE)) {
        log$cat2("GSVA package not installed; skipping GSVA.\n")
      } else {
        log$cat2("No gene sets >=5 genes after intersection; skipping GSVA.\n")
      }
    }
    
    log$msg2(sprintf("[%s] done: %s",
                     basename(infile),
                     paste(methods, collapse = ", ")))
  }
  
  log$cat2("\n== complete ==\n")
  invisible(TRUE)
}


# ---- Set Paths ----
# output_directory <- file.path(PIPELINE_DIR, "btm_filtered")
# input_directory  <- PIPELINE_DIR
# btm_file_path    <- file.path(GENESET_DIR, "BTM_plus/BTM_Plus_Longform.csv")

# ---- Execute ----
# filtered_files <- list.files(input_directory, pattern = "_filtered_top\\d{2}expr\\.csv$", full.names = TRUE)
# 
# process_btm_pathway_scores_from_filtered(
#   files = filtered_files,
#   btm_long_path = btm_file_path,
#   output_dir = output_directory,
#   n_meta_cols = 35,
#   methods = c("mean", "weighted", "gsva")
# )