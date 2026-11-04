# =============================================================================
# ImmuneArch | Fig 1B + Supp Fig 1: age/sex residualization checks (UMAP, PCA, R2, PVCA)
# In : DATA_DIR timepoint CSVs. Out: FIG_DIR/age_validation/, FIG_DIR/sex_validation/
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(tidyverse)
library(uwot)
library(ggplot2)
library(viridis)

set.seed(2026)

# ============================================================
# 1) Read timepoint files, same as QMD
# ============================================================

zfile <- file.path(DATA_DIR, "filtered_expression_data_timepoint_0_with_meta.csv")
mfile <- file.path(DATA_DIR, "filtered_expression_data_minimum_timepoint_with_meta.csv")

n_metadata_cols <- 35

zero <- read_csv(zfile, show_col_types = FALSE) %>%
  filter(!is.na(age_imputed))

min <- read_csv(mfile, show_col_types = FALSE) %>%
  filter(!is.na(age_imputed))

# ============================================================
# 2) Helper functions from QMD
# ============================================================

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
  
  X <- model.matrix(~ age_vec)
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
    "Participant_ID",
    "subject_id", "Subject", "ID", "id"
  )
  hit <- intersect(candidates, colnames(meta))
  if (length(hit) == 0) stop("No participant ID column found.")
  hit[1]
}

# ============================================================
# 3) Split metadata and expression
# ============================================================

z <- split_meta_expr(zero, n_metadata_cols)
m <- split_meta_expr(min,  n_metadata_cols)

id_col <- pick_id_col(z$meta)

id0 <- as.character(z$meta[[id_col]])
id1 <- as.character(m$meta[[id_col]])

# ============================================================
# 4) Residualize each timepoint by age
# ============================================================

expr0_resid <- residualize_by_age(z$expr, z$meta$age_imputed)
expr1_resid <- residualize_by_age(m$expr, m$meta$age_imputed)

# ============================================================
# 5) Match participants and genes
# ============================================================

common_ids   <- intersect(id0, id1)
common_genes <- intersect(colnames(z$expr), colnames(m$expr))

expr0_raw_sub <- z$expr[match(common_ids, id0), common_genes, drop = FALSE]
expr1_raw_sub <- m$expr[match(common_ids, id1), common_genes, drop = FALSE]

expr0_resid_sub <- expr0_resid[match(common_ids, id0), common_genes, drop = FALSE]
expr1_resid_sub <- expr1_resid[match(common_ids, id1), common_genes, drop = FALSE]

meta0_sub <- z$meta[match(common_ids, id0), , drop = FALSE]

# ============================================================
# 6) Compute FC exactly like QMD
# ============================================================

fc_expr_raw <- expr1_raw_sub - expr0_raw_sub
fc_expr_resid <- expr1_resid_sub - expr0_resid_sub

# ============================================================
# 7) UMAP plotting function exactly like QMD style
# ============================================================

umap_plot_age <- function(expr_mat, meta_df, label) {
  
  expr_scaled <- scale(expr_mat)
  
  set.seed(2026)
  emb <- uwot::umap(
    expr_scaled,
    n_neighbors = 15,
    min_dist = 0.1,
    metric = "cosine",
    verbose = FALSE
  )
  
  dfp <- data.frame(
    UMAP1 = emb[, 1],
    UMAP2 = emb[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  ggplot(dfp, aes(UMAP1, UMAP2, color = age_imputed)) +
    geom_point(size = 2, alpha = 0.85) +
    # scale_color_viridis_c(option = "plasma", name = "Age") + 
    scale_color_viridis_c(option = "viridis", name = "Age") + 
    # scale_color_gradientn(
    #   colors = c("#0072B2", "#F0F0F0", "#D55E00"),
    #   name = "age_imputed"
    # ) +
    theme_classic(base_size = 14) +
    labs(
      title = paste("UMAP:", label),
      color = "age_imputed"
    )
}

# ============================================================
# 8) Recreate QMD FC UMAPs
# ============================================================

p_umap_fc_raw_age <- umap_plot_age(
  expr_mat = fc_expr_raw,
  meta_df = meta0_sub,
  label = "FC min − zero (RAW)"
)

p_umap_fc_resid_age <- umap_plot_age(
  expr_mat = fc_expr_resid,
  meta_df = meta0_sub,
  label = "FC min − zero (AGE-RESID)"
)

p_umap_fc_raw_age
p_umap_fc_resid_age

# ============================================================
# 9) PCA plotting function
# ============================================================

pca_plot_age <- function(expr_mat, meta_df, label) {
  
  expr_scaled <- scale(expr_mat)
  
  pca_res <- prcomp(expr_scaled, center = TRUE, scale. = FALSE)
  
  var_explained <- (pca_res$sdev^2) / sum(pca_res$sdev^2)
  
  dfp <- data.frame(
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  ggplot(dfp, aes(PC1, PC2, color = age_imputed)) +
    geom_point(size = 2, alpha = 0.85) +
    scale_color_viridis_c(option = "plasma", name = "age_impted") + 
    # scale_color_gradientn(
    #   colors = c("#0072B2", "#F0F0F0", "#D55E00"),
    #   name = "age_imputed"
    # ) +
    coord_equal() +
    theme_classic(base_size = 14) +
    labs(
      title = paste("PCA:", label),
      x = paste0("PC1 (", round(var_explained[1] * 100, 1), "%)"),
      y = paste0("PC2 (", round(var_explained[2] * 100, 1), "%)"),
      color = "age_imputed"
    )
}

# ============================================================
# 10) Recreate FC PCA plots
# ============================================================

p_pca_fc_raw_age <- pca_plot_age(
  expr_mat = fc_expr_raw,
  meta_df = meta0_sub,
  label = "FC min − zero (RAW)"
)

p_pca_fc_resid_age <- pca_plot_age(
  expr_mat = fc_expr_resid,
  meta_df = meta0_sub,
  label = "FC min − zero (AGE-RESID)"
)

p_pca_fc_raw_age
p_pca_fc_resid_age

# 
# ggsave("age_residualized_fc_raw_umap_04262026.pdf", p_umap_fc_raw_age, width = 10, height = 8)
# ggsave("age_residualized_fc_resid_umap_04262026.pdf", p_umap_fc_resid_age, width = 10, height = 8)
# 
# ggsave("age_residualized_fc_raw_pca_04262026.pdf", p_pca_fc_raw_age, width = 10, height = 8)
# ggsave("age_residualized_fc_resid_pca_04262026.pdf", p_pca_fc_resid_age, width = 10, height = 8)


# Time 0 
umap_plot_age <- function(expr_mat, meta_df, title) {
  
  expr_scaled <- scale(expr_mat)
  
  set.seed(2026)
  emb <- uwot::umap(
    expr_scaled,
    n_neighbors = 15,
    min_dist = 0.1,
    metric = "cosine",
    verbose = FALSE
  )
  
  dfp <- data.frame(
    UMAP1 = emb[, 1],
    UMAP2 = emb[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  ggplot(dfp, aes(UMAP1, UMAP2, color = age_imputed)) +
    geom_point(size = 1.8, alpha = 0.65) +
    # scale_color_viridis_c(option = "plasma", name = "Age") +
    scale_color_viridis_c(option = "viridis", name = "Age") + 
    coord_equal() +
    theme_classic(base_size = 14) +
    labs(title = title)
}


p_umap_t0_raw <- umap_plot_age(
  expr0_raw_sub,
  meta0_sub,
  "Time 0 (RAW)"
)

p_umap_t0_resid <- umap_plot_age(
  expr0_resid_sub,
  meta0_sub,
  "Time 0 (AGE-RESID)"
)

p_umap_t0_raw
p_umap_t0_resid

pca_plot_age <- function(expr_mat, meta_df, title) {
  
  expr_scaled <- scale(expr_mat)
  
  pca_res <- prcomp(expr_scaled, center = TRUE, scale. = FALSE)
  
  var_explained <- (pca_res$sdev^2) / sum(pca_res$sdev^2)
  
  dfp <- data.frame(
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  ggplot(dfp, aes(PC1, PC2, color = age_imputed)) +
    geom_point(size = 1.8, alpha = 0.65) +
    scale_color_viridis_c(option = "plasma", name = "Age") +
    coord_equal() +
    theme_classic(base_size = 14) +
    labs(
      title = title,
      x = paste0("PC1 (", round(var_explained[1] * 100, 1), "%)"),
      y = paste0("PC2 (", round(var_explained[2] * 100, 1), "%)")
    )
}

p_pca_t0_raw <- pca_plot_age(
  expr0_raw_sub,
  meta0_sub,
  "Time 0 (RAW)"
)

p_pca_t0_resid <- pca_plot_age(
  expr0_resid_sub,
  meta0_sub,
  "Time 0 (AGE-RESID)"
)

p_pca_t0_raw
p_pca_t0_resid


out_dir <- file.path(FIG_DIR, "age_validation/")
dir.create(out_dir, showWarnings = FALSE)
ggsave(file.path(out_dir, "t0_umap_raw_age.pdf"), p_umap_t0_raw, width = 8, height = 6)
ggsave(file.path(out_dir, "t0_umap_resid_age.pdf"), p_umap_t0_resid, width = 8, height = 6)
ggsave(file.path(out_dir, "t0_pca_raw_age.pdf"), p_pca_t0_raw, width = 8, height = 6)
ggsave(file.path(out_dir, "t0_pca_resid_age.pdf"), p_pca_t0_resid, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_umap_raw_age.pdf"), p_umap_fc_raw_age, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_umap_resid_age.pdf"), p_umap_fc_resid_age, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_pca_raw_age.pdf"), p_pca_fc_raw_age, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_pca_resid_age.pdf"),p_pca_fc_resid_age, width = 8, height = 6)

# Time 0 
umap_plot_age <- function(expr_mat, meta_df, title) {
  
  expr_scaled <- scale(expr_mat)
  
  set.seed(2026)
  emb <- uwot::umap(
    expr_scaled,
    n_neighbors = 15,
    min_dist = 0.1,
    metric = "cosine",
    verbose = FALSE
  )
  
  dfp <- data.frame(
    UMAP1 = emb[, 1],
    UMAP2 = emb[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  ggplot(dfp, aes(UMAP1, UMAP2, color = age_imputed)) +
    geom_point(size = 1.8, alpha = 0.65) +
    # scale_color_viridis_c(option = "plasma", name = "Age") +
    scale_color_viridis_c(option = "viridis", name = "Age") +
    coord_equal(
      xlim = c(-6.5, 5),
      ylim = c(-6.5, 5)
    ) +
    theme_classic(base_size = 14) +
    labs(title = title)
}


p_umap_t0_raw_lim <- umap_plot_age(
  expr0_raw_sub,
  meta0_sub,
  "Time 0 (RAW)"
)

p_umap_t0_resid_lim <- umap_plot_age(
  expr0_resid_sub,
  meta0_sub,
  "Time 0 (AGE-RESID)"
)

p_umap_t0_raw_lim
p_umap_t0_resid_lim

ggsave(file.path(out_dir, "fc_umap_raw_age_sameaxis.pdf"), p_umap_t0_raw_lim, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_umap_resid_age_sameaxis.pdf"),p_umap_t0_resid_lim, width = 8, height = 6)

p_umap_t0_raw_lim <- umap_plot_age(
  expr0_raw_sub,
  meta0_sub,
  "Time 0 (RAW)"
)

p_umap_t0_resid_lim <- umap_plot_age(
  expr0_resid_sub,
  meta0_sub,
  "Time 0 (AGE-RESID)"
)

p_umap_t0_raw_lim
p_umap_t0_resid_lim

ggsave(file.path(out_dir, "fc_umap_raw_age_sameaxis_viridis.pdf"), p_umap_t0_raw_lim, width = 8, height = 6)
ggsave(file.path(out_dir, "fc_umap_resid_age_sameaxis_viridis.pdf"),p_umap_t0_resid_lim, width = 8, height = 6)


# Calculating Resid Effct Size
lm_raw <- lm(age_imputed ~ PC1 + PC2, data = data.frame(
  pca_plot_age(expr0_raw_sub, meta0_sub, "")$data
))

lm_resid <- lm(age_imputed ~ PC1 + PC2, data = data.frame(
  pca_plot_age(expr0_resid_sub, meta0_sub, "")$data
))

summary(lm_raw)$r.squared
summary(lm_resid)$r.squared


pca_plot_age <- function(expr_mat, meta_df, title) {
  
  expr_scaled <- scale(expr_mat)
  pca_res <- prcomp(expr_scaled, center = TRUE, scale. = FALSE)
  
  dfp <- data.frame(
    PC1 = pca_res$x[, 1],
    PC2 = pca_res$x[, 2],
    age_imputed = meta_df$age_imputed
  )
  
  p <- ggplot(dfp, aes(PC1, PC2, color = age_imputed)) +
    geom_point(size = 1.8, alpha = 0.65) +
    scale_color_viridis_c(option = "plasma", name = "Age") +
    coord_equal() +
    theme_classic(base_size = 14) +
    labs(title = title)
  
  list(plot = p, data = dfp)
}


# ============================================================
# Quantify age-associated structure in PCA embedding
# ============================================================

# Generate PCA embeddings for baseline (Time 0)
# using raw and age-residualized expression matrices
raw_obj   <- pca_plot_age(expr0_raw_sub, meta0_sub, "")
resid_obj <- pca_plot_age(expr0_resid_sub, meta0_sub, "")

# Fit linear models to estimate how much variance in age
# is explained by the first two principal components
# (proxy for age-associated structure in embedding space)
lm_raw   <- lm(age_imputed ~ PC1 + PC2, data = raw_obj$data)
lm_resid <- lm(age_imputed ~ PC1 + PC2, data = resid_obj$data)

# Extract R² values as a quantitative measure of
# age association with global transcriptomic structure
r2_raw   <- summary(lm_raw)$r.squared
r2_resid <- summary(lm_resid)$r.squared

# Compile results for visualization
r2_df <- data.frame(
  condition = c("Raw", "Age-residualized"),
  R2 = c(r2_raw, r2_resid)
)

# Bar Plot 
ggplot(r2_df, aes(x = condition, y = R2, fill = condition)) +
  geom_bar(stat = "identity", width = 0.6) +
  scale_fill_manual(values = c("#d95f02", "#1b9e77")) +
  theme_classic(base_size = 14) +
  labs(
    title = "Age association with transcriptomic structure",
    y = expression(R^2),
    x = ""
  ) +
  ylim(0, max(r2_df$R2) * 1.2)

# Get CI and P Value
set.seed(2026)

n_boot <- 1000

r2_diff <- numeric(n_boot)

df_raw   <- raw_obj$data
df_resid <- resid_obj$data

n <- nrow(df_raw)

for (i in 1:n_boot) {
  
  idx <- sample(1:n, replace = TRUE)
  
  d_raw   <- df_raw[idx, ]
  d_resid <- df_resid[idx, ]
  
  r2_raw   <- summary(lm(age_imputed ~ PC1 + PC2, data = d_raw))$r.squared
  r2_resid <- summary(lm(age_imputed ~ PC1 + PC2, data = d_resid))$r.squared
  
  r2_diff[i] <- r2_raw - r2_resid
}

# p-value (one-sided: is raw > resid?)
p_val <- mean(r2_diff <= 0)

# CI
quantile(r2_diff, c(0.025, 0.975))

# get max for positioning
y_max <- max(r2_df$R2)

# ============================
# Prepare data (correct order)
# ============================

r2_df <- data.frame(
  condition = c("Raw", "Age-residualized"),
  R2 = c(
    summary(lm_raw)$r.squared,
    summary(lm_resid)$r.squared
  )
)

# force plotting order: Raw first, then age-residualized
r2_df$condition <- factor(
  r2_df$condition,
  levels = c("Raw", "Age-residualized")
)

# effect size
delta_r2 <- diff(r2_df$R2)  # Raw - Resid

# max for plotting
y_max <- max(r2_df$R2)

# ============================
# Plot
# ============================

p_r2 <- ggplot(r2_df, aes(x = condition, y = R2, fill = condition)) +
  
  geom_bar(stat = "identity", width = 0.6) +
  
  scale_fill_manual(values = c(
    "Raw" = "grey50",
    "Age-residualized" = "grey20"
  )) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12)
  ) +
  
  labs(
    title = "Reduction of age-associated structure after residualization",
    y = expression(R^2),
    x = ""
  ) +
  
  ylim(0, y_max * 1.4) +
  
  # bracket
  geom_segment(
    aes(x = 1, xend = 2,
        y = y_max * 1.15,
        yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  
  geom_segment(
    aes(x = 1, xend = 1,
        y = y_max * 1.1,
        yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  
  geom_segment(
    aes(x = 2, xend = 2,
        y = y_max * 1.1,
        yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  
  # effect size (primary message)
  annotate(
    "text",
    x = 1.5,
    y = y_max * 1.28,
    label = paste0("ΔR² = ", round(delta_r2, 3)),
    size = 5
  ) +
  
  # optional p-value (secondary)
  annotate(
    "text",
    x = 1.5,
    y = y_max * 1.20,
    label = paste0("p = ", signif(p_val, 2)),
    size = 4
  )

ggsave(
  file.path(out_dir, "t0_age_r2_barplot.pdf"),
  p_r2,
  width = 8,
  height = 6
)

# ============================================================
# UMAP colored by sex/gender
# ============================================================

umap_plot_sex <- function(expr_mat, meta_df, title) {
  
  expr_scaled <- scale(expr_mat)
  
  set.seed(2026)
  emb <- uwot::umap(
    expr_scaled,
    n_neighbors = 15,
    min_dist = 0.1,
    metric = "cosine",
    verbose = FALSE
  )
  
  dfp <- data.frame(
    UMAP1 = emb[, 1],
    UMAP2 = emb[, 2],
    gender = as.factor(meta_df$gender)
  )
  
  ggplot(dfp, aes(UMAP1, UMAP2, color = gender)) +
    geom_point(size = 1.8, alpha = 0.75) +
    coord_equal() +
    scale_color_manual(
      values = c(
        "Female"       = "#37948a",
        "Male"         = "#0074a7",
        "Not Specified"= "#ddb892",
        "Unknown"      = "#e69c25"
      )
    ) +
    coord_equal(
      xlim = c(-6.5, 5),
      ylim = c(-6.5, 5)
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = title,
      color = "Sex"
    )
}

# ============================================================
# Time 0 UMAPs colored by sex
# ============================================================
out_dir <- file.path(FIG_DIR, "sex_validation/")
p_umap_t0_raw_sex <- umap_plot_sex(
  expr0_raw_sub,
  meta0_sub,
  "Time 0 (RAW)"
)

p_umap_t0_resid_sex <- umap_plot_sex(
  expr0_resid_sub,
  meta0_sub,
  "Time 0 (AGE-RESID)"
)

p_umap_t0_raw_sex
p_umap_t0_resid_sex

ggsave(file.path(out_dir, "t0_umap_raw_sex.pdf"), p_umap_t0_raw_sex, width = 8, height = 6)
ggsave(file.path(out_dir, "t0_umap_resid_sex.pdf"), p_umap_t0_resid_sex, width = 8, height = 6)


# ============================================================
# Quantify sex-associated structure in PCA embedding
# Female/Male only
# ============================================================

library(pscl)

# Add gender to PCA embedding data
df_raw <- raw_obj$data %>%
  mutate(gender = meta0_sub$gender) %>%
  filter(gender %in% c("Female", "Male")) %>%
  mutate(sex_bin = ifelse(gender == "Male", 1, 0))

df_resid <- resid_obj$data %>%
  mutate(gender = meta0_sub$gender) %>%
  filter(gender %in% c("Female", "Male")) %>%
  mutate(sex_bin = ifelse(gender == "Male", 1, 0))

# Logistic models
glm_raw <- glm(
  sex_bin ~ PC1 + PC2,
  data = df_raw,
  family = binomial
)

glm_resid <- glm(
  sex_bin ~ PC1 + PC2,
  data = df_resid,
  family = binomial
)

# McFadden pseudo-R²
r2_raw <- as.numeric(pscl::pR2(glm_raw)["McFadden"])
r2_resid <- as.numeric(pscl::pR2(glm_resid)["McFadden"])

# ============================
# Bootstrap CI and p-value
# ============================

set.seed(2026)

n_boot <- 1000
r2_diff <- numeric(n_boot)

n <- nrow(df_raw)

for (i in 1:n_boot) {
  
  idx <- sample(seq_len(n), replace = TRUE)
  
  d_raw <- df_raw[idx, ]
  d_resid <- df_resid[idx, ]
  
  fit_raw <- glm(
    sex_bin ~ PC1 + PC2,
    data = d_raw,
    family = binomial
  )
  
  fit_resid <- glm(
    sex_bin ~ PC1 + PC2,
    data = d_resid,
    family = binomial
  )
  
  r2_raw_i <- as.numeric(pscl::pR2(fit_raw)["McFadden"])
  r2_resid_i <- as.numeric(pscl::pR2(fit_resid)["McFadden"])
  
  r2_diff[i] <- r2_raw_i - r2_resid_i
}

# one-sided: is raw > age-residualized?
p_val <- mean(r2_diff <= 0)

ci_diff <- quantile(r2_diff, c(0.025, 0.975), na.rm = TRUE)

ci_diff
p_val

# ============================
# Prepare plotting data
# ============================

r2_df <- data.frame(
  condition = c("Raw", "Age-residualized"),
  R2 = c(r2_raw, r2_resid)
)

r2_df$condition <- factor(
  r2_df$condition,
  levels = c("Raw", "Age-residualized")
)

delta_r2 <- r2_raw - r2_resid
y_max <- max(r2_df$R2)

# ============================
# Plot
# ============================

p_r2_sex <- ggplot(r2_df, aes(x = condition, y = R2, fill = condition)) +
  
  geom_bar(stat = "identity", width = 0.6) +
  
  # value labels
  geom_text(
    aes(label = sprintf("%.4f", R2)),
    vjust = -0.6,
    size = 4.5
  ) +
  
  scale_fill_manual(values = c(
    "Raw" = "grey50",
    "Age-residualized" = "grey20"
  )) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12)
  ) +
  
  labs(
    title = "Sex-associated structure in PCA embedding",
    y = expression("McFadden pseudo-"*R^2),
    x = ""
  ) +
  
  ylim(0, y_max * 1.45) +
  
  geom_segment(
    aes(x = 1, xend = 2, y = y_max * 1.15, yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  geom_segment(
    aes(x = 1, xend = 1, y = y_max * 1.1, yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  geom_segment(
    aes(x = 2, xend = 2, y = y_max * 1.1, yend = y_max * 1.15),
    inherit.aes = FALSE
  ) +
  
  annotate(
    "text",
    x = 1.5,
    y = y_max * 1.30,
    label = paste0("Δ pseudo-R² = ", round(delta_r2, 3)),
    size = 5
  ) +
  
  annotate(
    "text",
    x = 1.5,
    y = y_max * 1.22,
    label = paste0("p = ", signif(p_val, 2)),
    size = 4
  )

p_r2_sex

ggsave(
  file.path(out_dir, "t0_sex_pseudo_r2_barplot.pdf"),
  p_r2_sex,
  width = 4,
  height = 6
)


# ============================================================
# PVCA after age residualization
# Follows age_residualization_pca.R workflow
# ============================================================

library(Biobase)
library(pvca)
library(tidyverse)
library(ggplot2)

out_dir <- file.path(FIG_DIR, "age_validation/")

# ------------------------------------------------------------
# Helper: make ExpressionSet for PVCA
# PVCA expects genes x samples
# ------------------------------------------------------------

make_pvca_eset <- function(expr_mat, meta_df, sample_prefix = "S") {
  
  stopifnot(nrow(expr_mat) == nrow(meta_df))
  
  sample_ids <- paste0(sample_prefix, seq_len(nrow(expr_mat)))
  rownames(meta_df) <- sample_ids
  rownames(expr_mat) <- sample_ids
  
  expr_t <- t(expr_mat)
  colnames(expr_t) <- sample_ids
  
  eset <- ExpressionSet(
    assayData = expr_t,
    phenoData = AnnotatedDataFrame(as.data.frame(meta_df))
  )
  
  return(eset)
}

# ------------------------------------------------------------
# Helper: run PVCA and return clean dataframe
# ------------------------------------------------------------

run_pvca_clean <- function(expr_mat, meta_df, factors, label, threshold = 0.6) {
  
  meta_pvca <- meta_df %>%
    as.data.frame() %>%
    mutate(
      age_bin = cut(
        age_imputed,
        breaks = quantile(age_imputed, probs = seq(0, 1, 0.25), na.rm = TRUE),
        include.lowest = TRUE,
        labels = c("Q1", "Q2", "Q3", "Q4")
      ),
      gender = as.factor(gender),
      study_accession = as.factor(study_accession)
    )
  
  if ("platform" %in% colnames(meta_pvca)) {
    meta_pvca$platform <- as.factor(meta_pvca$platform)
  }
  
  keep <- complete.cases(meta_pvca[, factors, drop = FALSE])
  
  expr_keep <- expr_mat[keep, , drop = FALSE]
  meta_keep <- meta_pvca[keep, , drop = FALSE]
  
  eset <- make_pvca_eset(expr_keep, meta_keep)
  
  pvca_res <- pvcaBatchAssess(
    eset,
    batch.factors = factors,
    threshold = threshold
  )
  
  pvca_values <- as.numeric(pvca_res$dat)
  pvca_labels <- as.character(pvca_res$label)
  
  out <- data.frame(
    factor = pvca_labels,
    weighted_variance = pvca_values,
    condition = label,
    row.names = NULL
  )
  
  return(out)
}

# ============================================================
# Run PVCA on Time 0 raw vs age-residualized expression
# ============================================================

# pvca_factors <- c("age_bin", "gender", "study_accession")
# 
# # add platform only if present
# if ("platform" %in% colnames(meta0_sub)) {
#   pvca_factors <- c(pvca_factors, "platform")
# }
# 
# pvca_t0_raw <- run_pvca_clean(
#   expr_mat = expr0_raw_sub,
#   meta_df = meta0_sub,
#   factors = pvca_factors,
#   label = "Time 0 RAW"
# )
# 
# pvca_t0_age_resid <- run_pvca_clean(
#   expr_mat = expr0_resid_sub,
#   meta_df = meta0_sub,
#   factors = pvca_factors,
#   label = "Time 0 AGE-RESID"
# )

pvca_t0_raw <- run_pvca_clean(
  expr_mat = expr0_raw_sub,
  meta_df = meta0_sub,
  factors = pvca_factors,
  label = "Time 0 RAW"
)

pvca_t0_age_resid <- run_pvca_clean(
  expr_mat = expr0_resid_sub,
  meta_df = meta0_sub,
  factors = pvca_factors,
  label = "Time 0 AGE-RESID"
)

pvca_compare <- bind_rows(
  pvca_t0_raw,
  pvca_t0_age_resid
)

pvca_compare

pvca_t0_raw7 <- run_pvca_clean(
  threshold = 0.7,
  expr_mat = expr0_raw_sub,
  meta_df = meta0_sub,
  factors = pvca_factors,
  label = "Time 0 RAW"
)

pvca_t0_age_resid7 <- run_pvca_clean(
  threshold = 0.7,
  expr_mat = expr0_resid_sub,
  meta_df = meta0_sub,
  factors = pvca_factors,
  label = "Time 0 AGE-RESID"
)

pvca_compare7 <- bind_rows(
  pvca_t0_raw7,
  pvca_t0_age_resid7
)

pvca_compare7

# ============================================================
# Plot PVCA result
# ============================================================

pvca_compare$condition <- factor(
  pvca_compare$condition,
  levels = c("Time 0 RAW", "Time 0 AGE-RESID")
)

p_pvca_t0 <- ggplot(
  pvca_compare,
  aes(
    x = condition,
    y = weighted_variance,
    fill = factor
  )
) +
  geom_col(width = 0.7) +
  scale_fill_brewer(
    palette = "Set2",
    name = "Factor"
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "PVCA Before and After Age Residualization",
    x = NULL,
    y = "Weighted Variance Proportion"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(face = "bold")
  )

p_pvca_t0

library(forcats)

# Order panels
pvca_compare$condition <- factor(
  pvca_compare$condition,
  levels = c("Time 0 RAW", "Time 0 AGE-RESID")
)

# Order factors by variance in RAW
factor_order <- pvca_compare %>%
  dplyr::filter(condition == "Time 0 RAW") %>%
  dplyr::arrange(desc(weighted_variance)) %>%
  dplyr::pull(factor)

pvca_compare$factor <- factor(
  pvca_compare$factor,
  levels = factor_order
)

p_pvca <- ggplot(
  pvca_compare,
  aes(
    x = factor,
    y = weighted_variance,
    fill = factor
  )
) +
  geom_col(width = 0.75, color = "black", linewidth = 0.2) +
  facet_wrap(~condition, nrow = 1) +
  geom_text(
    aes(label = sprintf("%.2f", weighted_variance)),
    vjust = -0.35,
    size = 3.8
  ) +
  scale_fill_manual(values = c(
    "#0072B2",  # blue
    "#E69F00",  # orange
    "#009E73",  # green
    "#CC79A7",  # purple
    "#56B4E9",  # sky blue
    "#D55E00",  # vermillion
    "grey70"    # residual
  )) +
  labs(
    title = "PVCA Before and After Age Residualization",
    x = NULL,
    y = "Weighted Variance"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 13),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )

p_pvca

ggsave(
  filename = file.path(out_dir, "t0_pvca_raw_vs_age_resid_faceted.pdf"),
  p_pvca,
  width = 10,
  height = 8
)

write_csv(
  pvca_compare,
  file.path(out_dir, "t0_pvca_raw_vs_age_resid.csv")
)


# run_pvca_debug <- function(expr_mat, meta_df, factors, label, threshold = 0.6) {
#   
#   meta_pvca <- meta_df %>%
#     as.data.frame() %>%
#     dplyr::mutate(
#       age_bin = cut(
#         age_imputed,
#         breaks = quantile(age_imputed, probs = seq(0, 1, 0.25), na.rm = TRUE),
#         include.lowest = TRUE,
#         labels = c("Q1", "Q2", "Q3", "Q4")
#       ),
#       gender = as.factor(gender),
#       study_accession = as.factor(study_accession)
#     )
#   
#   if ("platform" %in% colnames(meta_pvca)) {
#     meta_pvca$platform <- as.factor(meta_pvca$platform)
#   }
#   
#   keep <- complete.cases(meta_pvca[, factors, drop = FALSE])
#   
#   expr_keep <- expr_mat[keep, , drop = FALSE]
#   meta_keep <- meta_pvca[keep, , drop = FALSE]
#   
#   eset <- make_pvca_eset(expr_keep, meta_keep)
#   
#   pvca_res <- pvcaBatchAssess(
#     eset,
#     batch.factors = factors,
#     threshold = threshold
#   )
#   
#   # STOP HERE AND INSPECT OUTPUT
#   return(list(
#     pvca_res = pvca_res,
#     pvca_names = names(pvca_res),
#     dat_class = class(pvca_res$dat),
#     dat_str = str(pvca_res$dat),
#     dat = pvca_res$dat
#   ))
# }
# 
# test_pvca <- run_pvca_debug(
#   expr_mat = expr0_raw_sub,
#   meta_df = meta0_sub,
#   factors = pvca_factors,
#   label = "Time 0 RAW"
# )
# 
# test_pvca$pvca_names
# test_pvca$dat_class
# test_pvca$dat
