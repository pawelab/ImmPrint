# =============================================================================
# ImmuneArch | Fig 3G-I: correlation heatmaps of top (knee-point) BTMs
# In : PIPELINE_DIR/results/weighted_knee_module_correlations/*_cor_matrix.csv
#      (written by scripts/04_xai_model_interpretation.qmd)
# Out: FIG_DIR/heatmaps_with_scale/, FIG_DIR/heatmaps_raw/
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(pheatmap)
dir.create(file.path(FIG_DIR, "heatmaps_with_scale"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG_DIR, "heatmaps_raw"), recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# File paths
# -----------------------------
flu_file <- file.path(PIPELINE_DIR, "results/weighted_knee_module_correlations/Influenza_weighted_knee_module_cor_matrix.csv")
hb_file  <- file.path(PIPELINE_DIR, "results/weighted_knee_module_correlations/Hepatitis B_weighted_knee_module_cor_matrix.csv")
yf_file  <- file.path(PIPELINE_DIR, "results/weighted_knee_module_correlations/Yellow Fever_weighted_knee_module_cor_matrix.csv")

# -----------------------------
# Read matrices
# -----------------------------
flu_cor <- read.csv(flu_file, row.names = 1, check.names = FALSE)
hb_cor  <- read.csv(hb_file, row.names = 1, check.names = FALSE)
yf_cor  <- read.csv(yf_file, row.names = 1, check.names = FALSE)

flu_cor <- as.matrix(flu_cor)
hb_cor  <- as.matrix(hb_cor)
yf_cor  <- as.matrix(yf_cor)

mode(flu_cor) <- "numeric"
mode(hb_cor)  <- "numeric"
mode(yf_cor)  <- "numeric"

# -----------------------------
# Color palettes
# -----------------------------
flu_cols <- colorRampPalette(c("#f0d8d2", "#7d1229"))(100)
hb_cols  <- colorRampPalette(c("#cbe2f5", "#1d2754"))(100)
yf_cols  <- colorRampPalette(c("#e6d4e8", "#3c164b"))(100)

# -----------------------------
# Shared correlation scale
# Use same scale across all heatmaps
# -----------------------------
common_breaks <- seq(-0.6, 1, length.out = 101)

# -----------------------------
# Output folder
# -----------------------------
dir.create("heatmaps_with_scale", showWarnings = FALSE)

# -----------------------------
# Influenza heatmap
# -----------------------------
pdf(file.path(FIG_DIR, "heatmaps_with_scale/Influenza_heatmap_with_scale.pdf"), width = 4, height = 4)

pheatmap(
  flu_cor,
  color = flu_cols,
  breaks = common_breaks,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  main = "Influenza",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7
)

dev.off()

# -----------------------------
# Hepatitis B heatmap
# -----------------------------
pdf(file.path(FIG_DIR, "heatmaps_with_scale/HepatitisB_heatmap_with_scale.pdf"), width = 4, height = 4)

pheatmap(
  hb_cor,
  color = hb_cols,
  breaks = common_breaks,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  main = "Hepatitis B",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7
)

dev.off()

# -----------------------------
# Yellow Fever heatmap
# -----------------------------
pdf(file.path(FIG_DIR, "heatmaps_with_scale/YellowFever_heatmap_with_scale.pdf"), width = 4, height = 4)

pheatmap(
  yf_cor,
  color = yf_cols,
  breaks = common_breaks,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  main = "Yellow Fever",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7
)

dev.off()

dir.create("heatmaps_raw", showWarnings = FALSE)

#-----------------------------
# Influenza
#-----------------------------
pdf(file.path(FIG_DIR, "heatmaps_raw/Influenza_heatmap.pdf"), width = 4, height = 4)

pheatmap(
  flu_cor,
  color = flu_cols,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  main = "Influenza"
)

dev.off()

#-----------------------------
# Hepatitis B
#-----------------------------
pdf(file.path(FIG_DIR, "heatmaps_raw/HepatitisB_heatmap.pdf"), width = 4, height = 4)

pheatmap(
  hb_cor,
  color = hb_cols,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  main = "Hepatitis B"
)

dev.off()

#-----------------------------
# Yellow Fever
#-----------------------------
pdf(file.path(FIG_DIR, "heatmaps_raw/YellowFever_heatmap.pdf"), width = 4, height = 4)

pheatmap(
  yf_cor,
  color = yf_cols,
  legend = TRUE,
  border_color = NA,
  clustering_method = "complete",
  fontsize = 8,
  fontsize_row = 7,
  fontsize_col = 7,
  main = "Yellow Fever"
)

dev.off()
