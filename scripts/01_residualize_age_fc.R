# =============================================================================
# ImmArch | Step 1: age residualization + fold-change dataset
# Residualizes each gene on age (Y ~ Age) at baseline and post-vaccination,
# then computes FC = post - baseline on the VST scale.
# In : DATA_DIR/filtered_expression_data_{timepoint_0,minimum_timepoint}_with_meta.csv
# Out: DATA_DIR/filtered_expression_data_FC_age_residualized.csv
# =============================================================================

source(here::here("config.R"))

library(tidyverse)

set.seed(2026)

zfile <- file.path(DATA_DIR, "filtered_expression_data_timepoint_0_with_meta.csv")
mfile <- file.path(DATA_DIR, "filtered_expression_data_minimum_timepoint_with_meta.csv")

n_metadata_cols <- 35  # adjust if needed


zero <- read_csv(zfile, show_col_types = FALSE) %>%
  filter(!is.na(age_imputed))

min <- read_csv(mfile, show_col_types = FALSE) %>%
  filter(!is.na(age_imputed))

## -----------------------------
## Helpers
## -----------------------------

split_meta_expr <- function(df, n_metadata_cols) {
  meta <- df[, 1:n_metadata_cols, drop = FALSE]
  expr <- df[, -(1:n_metadata_cols), drop = FALSE]
  
  expr <- as.matrix(expr)
  expr <- expr[, apply(expr, 2, is.numeric), drop = FALSE]
  
  list(meta = meta, expr = expr)
}

residualize_by_age <- function(expr, age_vec) {
  age_vec <- as.numeric(age_vec)
  if (anyNA(age_vec)) stop("age_imputed contains NA values.")
  
  X <- model.matrix(~ age_vec)          # intercept + age
  XtX_inv <- solve(crossprod(X))
  B <- XtX_inv %*% crossprod(X, expr)
  fitted <- X %*% B
  
  resid <- expr - fitted
  colnames(resid) <- colnames(expr)
  rownames(resid) <- rownames(expr)
  resid
}

pick_id_col <- function(meta) {
  candidates <- c(
    "participant_id", "participant", "Participant",
    "subject_id", "Subject", "ID", "id"
  )
  hit <- intersect(candidates, colnames(meta))
  if (length(hit) == 0) stop("No participant ID column found.")
  hit[1]
}

## -----------------------------
## 1) Split metadata / expression
## -----------------------------

z <- split_meta_expr(zero, n_metadata_cols)
m <- split_meta_expr(min,  n_metadata_cols)

if (!("age_imputed" %in% colnames(z$meta)))
  stop("age_imputed not found in zero metadata.")
if (!("age_imputed" %in% colnames(m$meta)))
  stop("age_imputed not found in min metadata.")

id_col <- pick_id_col(z$meta)

id0 <- as.character(z$meta[[id_col]])
id1 <- as.character(m$meta[[id_col]])

## -----------------------------
## 2) Residualize by age (per timepoint)
## -----------------------------

expr0_resid <- residualize_by_age(z$expr, z$meta$age_imputed)
expr1_resid <- residualize_by_age(m$expr, m$meta$age_imputed)

## -----------------------------
## 3) Match participants + genes
## -----------------------------

common_ids   <- intersect(id0, id1)
common_genes <- intersect(colnames(expr0_resid), colnames(expr1_resid))

if (length(common_ids) == 0)
  stop("No overlapping participants between timepoints.")
if (length(common_genes) == 0)
  stop("No overlapping gene columns between timepoints.")

expr0_sub <- expr0_resid[match(common_ids, id0), common_genes, drop = FALSE]
expr1_sub <- expr1_resid[match(common_ids, id1), common_genes, drop = FALSE]

## -----------------------------
## 4) Compute FC (VST-scale logFC proxy)
## -----------------------------

fc_expr <- expr1_sub - expr0_sub
rownames(fc_expr) <- common_ids

## -----------------------------
## 5) Build final FC dataset
## -----------------------------

meta_zero_sub <- z$meta[match(common_ids, id0), , drop = FALSE]

fc_df <- cbind(
  meta_zero_sub,
  as.data.frame(fc_expr, check.names = FALSE)
)

## -----------------------------
## 6) Sanity checks
## -----------------------------

dim(fc_df)
summary(fc_df$age_imputed)
fc_df[1:3, 1:6]

# output path
out_file <- file.path(DATA_DIR, "filtered_expression_data_FC_age_residualized.csv")

# write CSV
write_csv(fc_df, out_file)

# confirm
message("Saved age-residualized FC dataset to:\n", out_file)

library(uwot)
library(ggplot2)

# matched raw (for before/after plots)
expr0_raw_sub <- z$expr[match(common_ids, id0), common_genes, drop = FALSE]
expr1_raw_sub <- m$expr[match(common_ids, id1), common_genes, drop = FALSE]

# matched residualized (these were missing for you)
expr0_resid_sub <- expr0_resid[match(common_ids, id0), common_genes, drop = FALSE]
expr1_resid_sub <- expr1_resid[match(common_ids, id1), common_genes, drop = FALSE]

# matched metadata
meta0_sub <- z$meta[match(common_ids, id0), , drop = FALSE]
meta1_sub <- m$meta[match(common_ids, id1), , drop = FALSE]

# FC on VST scale (logFC proxy): min - zero
fc_expr <- expr1_resid_sub - expr0_resid_sub

umap_plot <- function(expr_mat,
                      meta_df,
                      color_by,
                      label,
                      seed = 2026,
                      n_neighbors = 15,
                      min_dist = 0.1,
                      metric = "cosine") {
  
  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop("Please install the 'uwot' package.")
  }
  
  # scale expression
  expr_scaled <- scale(expr_mat)
  
  set.seed(seed)
  emb <- uwot::umap(
    expr_scaled,
    n_neighbors = n_neighbors,
    min_dist = min_dist,
    metric = metric,
    verbose = FALSE
  )
  
  dfp <- data.frame(
    UMAP1 = emb[, 1],
    UMAP2 = emb[, 2]
  )
  
  dfp[[color_by]] <- meta_df[[color_by]]
  
  # detect discrete vs continuous
  is_discrete <- is.factor(dfp[[color_by]]) ||
    is.character(dfp[[color_by]])
  
  # Okabe–Ito palette (color-blind friendly)
  okabe_ito <- c(
    "#000000", "#E69F00", "#56B4E9", "#009E73",
    "#F0E442", "#0072B2", "#D55E00", "#CC79A7"
  )
  
  ggplot(dfp, aes(UMAP1, UMAP2, color = .data[[color_by]])) +
    geom_point(size = 2, alpha = 0.85) +
    {
      if (is_discrete) {
        scale_color_manual(values = okabe_ito)
      } else {
        scale_color_gradientn(colors = c("#0072B2", "#F0F0F0", "#D55E00"))
      }
    } +
    theme_classic(base_size = 14) +
    labs(
      title = paste("UMAP:", label),
      color = color_by
    )
}


p_umap_raw   <- umap_plot(expr0_raw_sub,  meta0_sub, color_by = "age_imputed", label = "T0 RAW")
p_umap_resid <- umap_plot(expr0_resid_sub, meta0_sub, color_by = "age_imputed", label = "T0 AGE-RESID")

p_umap_raw
p_umap_resid

p_umap_min_resid <- umap_plot(
  expr_mat = expr1_resid_sub,
  meta_df  = meta1_sub,
  color_by = "age_imputed",
  label    = "Time min (AGE-RESID)"
)

p_umap_min_resid

p_umap_fc_resid <- umap_plot(
  expr_mat = fc_expr,
  meta_df  = meta0_sub,
  color_by = "age_imputed",
  label    = "FC min − zero (AGE-RESID)"
)

p_umap_fc_resid

p_umap_fc_resid <- umap_plot(
  expr_mat = fc_expr,
  meta_df  = meta0_sub,
  color_by = "pathogen",
  label    = "FC min − zero (AGE-RESID)"
)

p_umap_fc_resid
