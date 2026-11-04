# =============================================================================
# ImmuneArch | ImmPort GO-pathway scores: mean, weighted mean, GSVA
# Function library. ImmPort GO-pathway features were evaluated during model
# development and are reported in Supp Table 2; downstream analyses use BTM features.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

# ================= ImmPort pathway scoring from *_IMMPORTgenes.csv =================

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(GSVA)
library(SummarizedExperiment)

# ---- tiny logger (console + file) ----
.make_logger <- function(outdir){
  ts <- format(Sys.time(), "%Y%m%d-%H%M%S")
  log_path <- file.path(outdir, sprintf("run_output_%s.txt", ts))
  list(
    path = log_path,
    cat2 = function(...) { txt <- paste0(...); cat(txt); cat(txt, file=log_path, append=TRUE) },
    msg2 = function(text) { message(text); cat(paste0(text,"\n"), file=log_path, append=TRUE) }
  )
}

# ---- build ImmPort gene sets (term_name -> vector of gene_symbol) + gene degree ----
# .build_immport_sets <- function(imm_long){
#   req <- c("term_name", "gene_symbol")
#   stopifnot(all(req %in% names(imm_long)))
#   
#   # clean + one gene per row
#   imm_long <- imm_long %>%
#     transmute(
#       term_name  = trimws(as.character(term_name)),
#       gene_symbol = trimws(as.character(gene_symbol))
#     ) %>%
#     filter(!is.na(gene_symbol), gene_symbol != "",
#            !is.na(term_name), term_name != "") %>%
#     distinct()
#   
#   imm_sets <- imm_long %>%
#     group_by(term_name) %>%
#     summarise(genes = list(unique(gene_symbol)), .groups = "drop")
#   
#   deg <- imm_long %>%
#     count(gene_symbol, name = "n_pathways")
#   
#   list(
#     sets   = imm_sets,
#     degree = setNames(deg$n_pathways, deg$gene_symbol)
#   )
# }
.build_immport_sets <- function(imm_long){
  # --- ensure required cols ---
  req <- c("term_name", "gene_symbol")
  stopifnot(all(req %in% names(imm_long)))
  
  # --- normalize list-columns to atomic character, one gene per row ---
  # 1) If term_name or gene_symbol are list-columns, unnest them
  if (is.list(imm_long$term_name)) {
    imm_long <- tidyr::unnest_longer(imm_long, term_name, keep_empty = FALSE)
  }
  if (is.list(imm_long$gene_symbol)) {
    imm_long <- tidyr::unnest_longer(imm_long, gene_symbol, keep_empty = FALSE)
  }
  
  # 2) Coerce to character and trim
  imm_long <- imm_long %>%
    dplyr::mutate(
      term_name   = trimws(as.character(term_name)),
      gene_symbol = trimws(as.character(gene_symbol))
    ) %>%
    dplyr::filter(term_name != "", !is.na(term_name),
                  gene_symbol != "", !is.na(gene_symbol))
  
  # 3) If any cell still contains multiple genes delimited by , ; | or space,
  #    split them into separate rows
  has_delim <- grepl("[,;|\\s]", imm_long$gene_symbol)
  if (any(has_delim)) {
    # be conservative: split on comma/semicolon/pipe/whitespace runs
    imm_long <- imm_long %>%
      tidyr::separate_rows(gene_symbol, sep = "[,;|\\s]+", convert = FALSE) %>%
      dplyr::mutate(gene_symbol = trimws(gene_symbol)) %>%
      dplyr::filter(gene_symbol != "")
  }
  
  # 4) drop duplicates
  imm_long <- imm_long %>% dplyr::distinct(term_name, gene_symbol)
  
  # --- build gene sets and degree map ---
  imm_sets <- imm_long %>%
    dplyr::group_by(term_name) %>%
    dplyr::summarise(genes = list(unique(gene_symbol)), .groups = "drop")
  
  deg <- imm_long %>%
    dplyr::count(gene_symbol, name = "n_pathways")
  
  list(
    sets   = imm_sets,                              # tibble(term_name, genes=list of symbols)
    degree = stats::setNames(deg$n_pathways, deg$gene_symbol)  # named integer vector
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

# ---- GSVA runner (handles 2.x Param API and legacy) ----
.run_gsva <- function(expr_gxs, gene_sets_named){
  if (!requireNamespace("GSVA", quietly = TRUE)) return(NULL)
  
  out <- try({
    if ("gsvaParam" %in% getNamespaceExports("GSVA")) {
      # Preferred new API: pass exprData+geneSets into the Param, then gsva(param)
      param <- try(
        GSVA::gsvaParam(exprData = expr_gxs, geneSets = gene_sets_named, kcdf = "Gaussian"),
        silent = TRUE
      )
      if (inherits(param, "try-error") && requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        se <- SummarizedExperiment::SummarizedExperiment(assays = list(exprs = expr_gxs))
        param <- GSVA::gsvaParam(exprData = se, geneSets = gene_sets_named, assay = "exprs", kcdf = "Gaussian")
      }
      GSVA::gsva(param)
    } else {
      # Legacy fallback
      GSVA::gsva(expr = expr_gxs, gset.idx.list = gene_sets_named,
                 method = "gsva", kcdf = "Gaussian", parallel.sz = 1)
    }
  }, silent = TRUE)
  
  if (inherits(out, "try-error")) return(out)
  out
}

# ---- MAIN ----
# files: paths to your *_IMMPORTgenes.csv files produced by process_immport_outputs()
process_immport_pathway_scores_from_filtered <- function(
    files,
    immport_path,
    output_dir,
    n_meta_cols = 35,
    methods = c("mean", "weighted", "gsva")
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
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  # Only make method-specific dirs if needed
  if (run_mean)     { dir_mean     <- file.path(outdir, "imm_mean");     dir.create(dir_mean, recursive = TRUE, showWarnings = FALSE) }
  if (run_weighted) { dir_weighted <- file.path(outdir, "imm_weighted"); dir.create(dir_weighted, recursive = TRUE, showWarnings = FALSE) }
  if (run_gsva)     { dir_gsva     <- file.path(outdir, "imm_gsva");     dir.create(dir_gsva, recursive = TRUE, showWarnings = FALSE) }
  
  if (length(files) == 0) stop("No input files provided (expected *_IMMPORTgenes.csv).")
  
  log <- .make_logger(outdir)
  log$cat2(sprintf("== ImmPort pathway scoring from filtered files: %s ==\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  log$cat2("ImmPort long: ", immport_path, "\n")
  log$cat2("Output dir:   ", outdir, "\n")
  log$cat2("Num files:    ", length(files), "\n")
  log$cat2("n_meta_cols:  ", n_meta_cols, "\n")
  log$cat2("methods:      ", paste(methods, collapse = ", "), "\n")
  
  # Load ImmPort gene sets (term_name, gene_symbol)
  imm_long <- readr::read_csv(immport_path, show_col_types = FALSE)
  log$cat2("Classes: term_name=", paste(class(imm_long$term_name), collapse=","),
           " gene_symbol=", paste(class(imm_long$gene_symbol), collapse=","), "\n")
  
  sets_info <- .build_immport_sets(imm_long)
  imm_sets  <- sets_info$sets          # term_name, genes(list)
  deg_map   <- sets_info$degree        # named integer vector (gene -> pathways count)
  
  log$cat2("ImmPort pathways: ", nrow(imm_sets), " | degree genes: ", length(deg_map), "\n")
  
  for (i in seq_along(files)) {
    infile <- files[i]
    log$cat2("\n-- File ", i, "/", length(files), ": ", basename(infile), " --\n")
    
    df <- readr::read_csv(infile, show_col_types = FALSE)
    
    if (ncol(df) < n_meta_cols) {
      stop(sprintf("File %s has only %d columns, but n_meta_cols=%d.",
                   basename(infile), ncol(df), n_meta_cols))
    }
    
    # ---- NEW: metadata = first n_meta_cols ----
    meta_cols <- names(df)[seq_len(n_meta_cols)]
    gene_cols <- setdiff(names(df), meta_cols)
    if (!length(gene_cols)) { log$msg2("No gene columns detected; skipping."); next }
    
    # numeric samples x genes matrix (collapse duplicate gene columns by row mean)
    expr_raw <- df %>%
      dplyr::select(dplyr::all_of(gene_cols)) %>%
      dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric))
    
    expr_sxg <- as.data.frame(
      lapply(
        split.default(expr_raw, names(expr_raw)),
        function(d) if (is.data.frame(d)) rowMeans(as.matrix(d), na.rm = TRUE) else as.numeric(d)
      ),
      check.names = FALSE
    )
    rownames(expr_sxg) <- seq_len(nrow(expr_sxg))
    
    # intersect gene sets with available columns
    gene_lists <- lapply(imm_sets$genes, function(g) intersect(g, colnames(expr_sxg)))
    names(gene_lists) <- imm_sets$term_name
    
    prefix <- stringr::str_replace(basename(infile), "\\.csv$", "")
    
    # -----------------
    # Method 1: mean
    # -----------------
    if (run_mean) {
      m1 <- .score_mean(expr_sxg, gene_lists)
      if (is.vector(m1)) m1 <- matrix(m1, ncol = 1, dimnames = list(rownames(expr_sxg), names(gene_lists)))
      colnames(m1) <- paste0("IMMmean__", make.names(colnames(m1), unique = TRUE))
      
      out_mean <- file.path(dir_mean, paste0(prefix, "_IMMpathways_mean.csv"))
      readr::write_csv(dplyr::bind_cols(df, as.data.frame(m1)), out_mean)
      log$cat2("Wrote: ", out_mean, "\n")
    }
    
    # -------------------------
    # Method 2: degree-weighted
    # -------------------------
    if (run_weighted) {
      m2 <- .score_weighted(expr_sxg, gene_lists, deg_map)
      if (is.vector(m2)) m2 <- matrix(m2, ncol = 1, dimnames = list(rownames(expr_sxg), names(gene_lists)))
      colnames(m2) <- paste0("IMMweighted__", make.names(colnames(m2), unique = TRUE))
      
      out_wgt <- file.path(dir_weighted, paste0(prefix, "_IMMpathways_weighted.csv"))
      readr::write_csv(dplyr::bind_cols(df, as.data.frame(m2)), out_wgt)
      log$cat2("Wrote: ", out_wgt, "\n")
    }
    
    # -----------------
    # Method 3: GSVA
    # -----------------
    if (run_gsva) {
      m3 <- NULL
      gsva_sets <- gene_lists[vapply(gene_lists, length, integer(1)) >= 5]
      log$cat2("GSVA candidate sets: ", length(gsva_sets), "\n")
      
      if (length(gsva_sets) > 0 && requireNamespace("GSVA", quietly = TRUE)) {
        expr_gxs <- t(as.matrix(expr_sxg))   # genes x samples
        
        # ensure unique gene rownames (collapse duplicates by mean)
        if (anyDuplicated(rownames(expr_gxs))) {
          grp <- rownames(expr_gxs)
          expr_gxs <- rowsum(expr_gxs, group = grp)
          expr_gxs <- sweep(expr_gxs, 1, as.vector(table(grp)), "/")
        }
        
        res <- .run_gsva(expr_gxs, gsva_sets)
        if (!inherits(res, "try-error") && !is.null(res)) {
          m3 <- t(res)
          colnames(m3) <- paste0("IMMgsva__", make.names(colnames(m3), unique = TRUE))
          
          out_gsva <- file.path(dir_gsva, paste0(prefix, "_IMMpathways_gsva.csv"))
          readr::write_csv(dplyr::bind_cols(df, as.data.frame(m3)), out_gsva)
          log$cat2("Wrote: ", out_gsva, "\n")
        } else {
          log$cat2("GSVA failed; skipping GSVA. Error: ", as.character(res), "\n")
        }
      } else if (!requireNamespace("GSVA", quietly = TRUE)) {
        log$cat2("GSVA not installed; skipping.\n")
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


# ========================= CONFIG & CALL =========================
# output_directory <- file.path(PIPELINE_DIR, "immport_filtered/pathways")
# input_directory  <- file.path(PIPELINE_DIR, "immport_filtered")
# immport_file_path <- file.path(GENESET_DIR, "Immport/immport_all_genes_expanded_wide.csv")
# 
# # these are the outputs from process_immport_outputs(): *_IMMPORTgenes.csv
# immport_files <- list.files(input_directory, pattern = "_IMMPORTgenes\\.csv$", full.names = TRUE)
# length(immport_files); utils::head(basename(immport_files))
# 
# process_immport_pathway_scores_from_filtered(
#   files        = immport_files,
#   immport_path = immport_file_path,
#   output_dir   = output_directory,
#   n_meta_cols  = 35,
#   methods = c("mean", "weighted", "gsva")
# )
