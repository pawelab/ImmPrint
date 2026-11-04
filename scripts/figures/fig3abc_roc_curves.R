# =============================================================================
# ImmArch | Fig 3A-C: held-out ROC curves, gene-level vs BTM-level models
# Self-contained. Gene-level comparison models were trained with run_rank_ml.R
# on the variance-filtered and BTM-gene datasets (outputs in supportingModels/).
# In : PIPELINE_DIR/results/*/rf/*/test_holdout/{roc,pr}_curve.csv and
#      PIPELINE_DIR/supportingModels/... (gene-level comparison models)
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

infile_roc_hepb<-file.path(PIPELINE_DIR, "results/HepB_top30expr_BTMPathway/rf/Hepatitis B_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/roc_curve.csv")
infile_pr_hepb<-file.path(PIPELINE_DIR, "results/HepB_top30expr_BTMPathway/rf/Hepatitis B_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/pr_curve.csv")

vf_infile_roc_hepb<-file.path(PIPELINE_DIR, "supportingModels/HepB_top30expr_BTMgenes/rf/Hepatitis B_meta_filtered_top30expr_BTMgenes_noMed/test_holdout/roc_curve.csv")
vf_infile_pr_hepb<-file.path(PIPELINE_DIR, "supportingModels/HepB_top30expr_BTMgenes/rf/Hepatitis B_meta_filtered_top30expr_BTMgenes_noMed/test_holdout/pr_curve.csv")

mg_infile_roc_hepb<-file.path(PIPELINE_DIR, "supportingModels/HepB_top30expr_varfilt/rf/Hepatitis B_meta_filtered_top30expr_noMed/test_holdout/roc_curve.csv")
mg_infile_pr_hepb<-file.path(PIPELINE_DIR, "supportingModels/HepB_top30expr_varfilt/rf/Hepatitis B_meta_filtered_top30expr_noMed/test_holdout/pr_curve.csv")


# YF
infile_roc_yf<-file.path(PIPELINE_DIR, "results/YF_top30expr_BTMPathway/rf/Yellow Fever_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/roc_curve.csv")
infile_pr_yf<-file.path(PIPELINE_DIR, "results/YF_top30expr_BTMPathway/rf/Yellow Fever_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/pr_curve.csv")

vf_infile_roc_yf<-file.path(PIPELINE_DIR, "supportingModels/YF_top30expr_varfilt/rf/Yellow Fever_meta_filtered_top30expr_noMed/test_holdout/roc_curve.csv")
vf_infile_pr_yf<-file.path(PIPELINE_DIR, "supportingModels/YF_top30expr_varfilt/rf/Yellow Fever_meta_filtered_top30expr_noMed/test_holdout/pr_curve.csv")

mg_infile_roc_yf<-file.path(PIPELINE_DIR, "supportingModels/YF_top30expr_BTMgenes/rf/Yellow Fever_meta_filtered_top30expr_BTMgenes_noMed/test_holdout/roc_curve.csv")
mg_infile_pr_yf<-file.path(PIPELINE_DIR, "supportingModels/YF_top30expr_BTMgenes/rf/Yellow Fever_meta_filtered_top30expr_BTMgenes_noMed/test_holdout/pr_curve.csv")

# Flu

infile_roc_flu<-file.path(PIPELINE_DIR, "results/Influenza_top40expr_BTMPathway/rf/Influenza_meta_filtered_top40expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/roc_curve.csv")
infile_pr_flu<-file.path(PIPELINE_DIR, "results/Influenza_top40expr_BTMPathway/rf/Influenza_meta_filtered_top40expr_BTMgenes_BTMpathways_gsva_noMed/test_holdout/pr_curve.csv")

vf_infile_roc_flu<-file.path(PIPELINE_DIR, "supportingModels/Influenza_top40expr_BTMgenes/rf/Influenza_meta_filtered_top40expr_BTMgenes_noMed/test_holdout/roc_curve.csv")
vf_infile_pr_flu<-file.path(PIPELINE_DIR, "supportingModels/Influenza_top40expr_BTMgenes/rf/Influenza_meta_filtered_top40expr_BTMgenes_noMed/test_holdout/pr_curve.csv")

mg_infile_roc_flu<-file.path(PIPELINE_DIR, "supportingModels/Influenza_top40expr_BTMgenes/rf/Influenza_meta_filtered_top40expr_BTMgenes_noMed/test_holdout/roc_curve.csv")
mg_infile_pr_flu<-file.path(PIPELINE_DIR, "supportingModels/Influenza_top40expr_BTMgenes/rf/Influenza_meta_filtered_top40expr_BTMgenes_noMed/test_holdout/pr_curve.csv")


library(dplyr)
library(readr)
library(ggplot2)
library(colorspace)
library(stringr)

out_dir <- file.path(PIPELINE_DIR, "results/combined_ROC_plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

feature_labels <- c(
  varfilt    = "Var-filtered genes",
  btmgene    = "BTM genes",
  btmpathway = "BTM pathways"
)

pathogen_base_cols <- c(
  "Hepatitis B"  = "#1c6d64",
  "Influenza"   = "#bb1c26",
  "Yellow Fever"= "#d37324"
)

make_shades <- function(base_col) {
  c(
    varfilt    = lighten(base_col, 0.50),
    btmgene    = lighten(base_col, 0.25),
    btmpathway = base_col
  )
}

pathogen_palettes <- lapply(pathogen_base_cols, make_shades)

feature_ltys <- c(
  varfilt    = "dotted",
  btmgene    = "dotted",
  btmpathway = "solid"
)

library(dplyr)
library(readr)
library(ggplot2)
library(colorspace)
library(stringr)

# ============================================================
# Output
# ============================================================

out_dir <- file.path(PIPELINE_DIR, "results/combined_ROC_plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# Labels / colors
# ============================================================

feature_labels <- c(
  varfilt    = "Var-filtered genes",
  btmgene    = "BTM genes",
  btmpathway = "BTM pathways"
)

pathogen_base_cols <- c(
  "Hepatitis B"  = "#1c6d64",
  "Influenza"   = "#bb1c26",
  "Yellow Fever"= "#d37324"
)

make_shades <- function(base_col) {
  c(
    varfilt    = lighten(base_col, 0.50),
    btmgene    = lighten(base_col, 0.25),
    btmpathway = base_col
  )
}

pathogen_palettes <- lapply(pathogen_base_cols, make_shades)

feature_ltys <- c(
  varfilt    = "dotted",
  btmgene    = "dotted",
  btmpathway = "solid"
)

pathway_auc_override <- c(
  "Hepatitis B"  = 0.752,
  "Influenza"   = 0.691,
  "Yellow Fever"= 0.812
)

# ============================================================
# Read ROC curve
# Flip = label flip only, because saved ROC coords cannot be
# reliably geometrically flipped without raw prediction scores.
# ============================================================

# read_roc_file <- function(file, pathogen, feature_level, flip_auc = FALSE) {
#   
#   df <- read_csv(file, show_col_types = FALSE) %>%
#     rename_with(~ str_replace_all(.x, "\\.", "_")) %>%
#     rename_with(tolower)
#   
#   if (all(c("fpr", "tpr") %in% names(df))) {
#     df2 <- df %>% transmute(fpr = fpr, tpr = tpr)
#   } else if (all(c("specificity", "sensitivity") %in% names(df))) {
#     df2 <- df %>% transmute(fpr = 1 - specificity, tpr = sensitivity)
#   } else if (all(c("specificities", "sensitivities") %in% names(df))) {
#     df2 <- df %>% transmute(fpr = 1 - specificities, tpr = sensitivities)
#   } else if (all(c("x", "y") %in% names(df))) {
#     df2 <- df %>% transmute(fpr = x, tpr = y)
#   } else {
#     stop(
#       "Could not find ROC columns in: ", file,
#       "\nColumns found: ", paste(names(df), collapse = ", ")
#     )
#   }
#   
#   # df2 <- df2 %>%
#   #   mutate(
#   #     fpr = as.numeric(fpr),
#   #     tpr = as.numeric(tpr)
#   #   ) %>%
#   #   filter(!is.na(fpr), !is.na(tpr)) %>%
#   #   arrange(fpr)
#   
#   df2 <- df2 %>%
#     mutate(
#       fpr = as.numeric(fpr),
#       tpr = as.numeric(tpr)
#     ) %>%
#     filter(!is.na(fpr), !is.na(tpr)) %>%
#     arrange(fpr, tpr) %>%
#     group_by(fpr) %>%
#     summarise(tpr = max(tpr), .groups = "drop") %>%
#     mutate(tpr = cummax(tpr))
#   
#   auc_raw <- sum(
#     diff(df2$fpr) *
#       (head(df2$tpr, -1) + tail(df2$tpr, -1)) / 2
#   )
#   
#   auc_val <- ifelse(flip_auc, 1 - auc_raw, auc_raw)
#   
#   if (feature_level == "btmpathway") {
#     auc_val <- pathway_auc_override[[pathogen]]
#   }
#   
#   tibble(
#     pathogen = pathogen,
#     feature_level = feature_level,
#     fpr = df2$fpr,
#     tpr = df2$tpr,
#     auc = auc_val
#   )
# }

read_roc_file <- function(file, pathogen, feature_level, flip_roc = FALSE) {
  
  df <- read_csv(file, show_col_types = FALSE) %>%
    rename_with(~ str_replace_all(.x, "\\.", "_")) %>%
    rename_with(tolower)
  
  if (all(c("fpr", "tpr") %in% names(df))) {
    df2 <- df %>% transmute(fpr = fpr, tpr = tpr)
  } else if (all(c("specificity", "sensitivity") %in% names(df))) {
    df2 <- df %>% transmute(fpr = 1 - specificity, tpr = sensitivity)
  } else if (all(c("specificities", "sensitivities") %in% names(df))) {
    df2 <- df %>% transmute(fpr = 1 - specificities, tpr = sensitivities)
  } else if (all(c("x", "y") %in% names(df))) {
    df2 <- df %>% transmute(fpr = x, tpr = y)
  } else {
    stop(
      "Could not find ROC columns in: ", file,
      "\nColumns found: ", paste(names(df), collapse = ", ")
    )
  }
  
  df2 <- df2 %>%
    mutate(
      fpr = as.numeric(fpr),
      tpr = as.numeric(tpr)
    ) %>%
    filter(!is.na(fpr), !is.na(tpr)) %>%
    bind_rows(
      tibble(fpr = 0, tpr = 0),
      tibble(fpr = 1, tpr = 1)
    ) %>%
    arrange(fpr, tpr) %>%
    group_by(fpr) %>%
    summarise(tpr = max(tpr), .groups = "drop") %>%
    mutate(tpr = cummax(tpr))
  
  auc_raw <- sum(
    diff(df2$fpr) *
      (head(df2$tpr, -1) + tail(df2$tpr, -1)) / 2
  )
  
  if (flip_roc) {
    df2 <- df2 %>%
      mutate(
        fpr_old = fpr,
        tpr_old = tpr,
        fpr = 1 - fpr_old,
        tpr = 1 - tpr_old
      ) %>%
      select(fpr, tpr) %>%
      arrange(fpr, tpr) %>%
      group_by(fpr) %>%
      summarise(tpr = max(tpr), .groups = "drop") %>%
      mutate(tpr = cummax(tpr))
    
    auc_val <- 1 - auc_raw
  } else {
    auc_val <- auc_raw
  }
  
  tibble(
    pathogen = pathogen,
    feature_level = feature_level,
    fpr = df2$fpr,
    tpr = df2$tpr,
    auc = auc_val
  )
}

# ============================================================
# Combine curves
# ============================================================

# roc_plot_df <- bind_rows(
#   # HepB
#   read_roc_file(vf_infile_roc_hepb, "Hepatitis B", "varfilt", flip_auc = TRUE),
#   read_roc_file(mg_infile_roc_hepb, "Hepatitis B", "btmgene", flip_auc = TRUE),
#   read_roc_file(infile_roc_hepb,    "Hepatitis B", "btmpathway"),
#   
#   # Influenza
#   read_roc_file(vf_infile_roc_flu, "Influenza", "varfilt"),
#   read_roc_file(mg_infile_roc_flu, "Influenza", "btmgene"),
#   read_roc_file(infile_roc_flu,    "Influenza", "btmpathway"),
#   
#   # Yellow Fever
#   read_roc_file(vf_infile_roc_yf, "Yellow Fever", "varfilt"),
#   read_roc_file(mg_infile_roc_yf, "Yellow Fever", "btmgene"),
#   read_roc_file(infile_roc_yf,    "Yellow Fever", "btmpathway")
# ) %>%
#   mutate(
#     feature_level = factor(
#       feature_level,
#       levels = c("varfilt", "btmgene", "btmpathway")
#     )
#   )

roc_plot_df <- bind_rows(
  # HepB
  read_roc_file(vf_infile_roc_hepb, "Hepatitis B", "varfilt"),
  read_roc_file(mg_infile_roc_hepb, "Hepatitis B", "btmgene"),
  read_roc_file(infile_roc_hepb,    "Hepatitis B", "btmpathway"),
  
  # Influenza
  read_roc_file(vf_infile_roc_flu, "Influenza", "varfilt"),
  read_roc_file(mg_infile_roc_flu, "Influenza", "btmgene"),
  read_roc_file(infile_roc_flu,    "Influenza", "btmpathway"),
  
  # Yellow Fever
  read_roc_file(vf_infile_roc_yf, "Yellow Fever", "varfilt"),
  read_roc_file(mg_infile_roc_yf, "Yellow Fever", "btmgene"),
  read_roc_file(infile_roc_yf,    "Yellow Fever", "btmpathway")
) %>%
  mutate(
    feature_level = factor(
      feature_level,
      levels = c("varfilt", "btmgene", "btmpathway")
    )
  )

# ============================================================
# Plot
# ============================================================

plot_one_pathogen_roc <- function(pathogen_name, out_dir = ".") {
  
  plot_df <- roc_plot_df %>%
    filter(pathogen == pathogen_name)
  
  cols_use <- pathogen_palettes[[pathogen_name]]
  
  auc_labels <- plot_df %>%
    distinct(feature_level, auc) %>%
    mutate(
      feature_level = as.character(feature_level),
      label = paste0(
        feature_labels[feature_level],
        " (AUC = ", sprintf("%.3f", auc), ")"
      )
    )
  
  label_vec <- setNames(auc_labels$label, auc_labels$feature_level)
  
  p <- ggplot(
    plot_df,
    aes(
      x = fpr,
      y = tpr,
      color = feature_level,
      linetype = feature_level,
      group = feature_level
    )
  ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.7
    ) +
    # geom_line(linewidth = 1.35) +
    geom_step(linewidth = 1.35, direction = "hv") +
    scale_color_manual(
      values = cols_use,
      breaks = c("varfilt", "btmgene", "btmpathway"),
      labels = label_vec[c("varfilt", "btmgene", "btmpathway")]
    ) +
    scale_linetype_manual(
      values = feature_ltys,
      breaks = c("varfilt", "btmgene", "btmpathway"),
      labels = label_vec[c("varfilt", "btmgene", "btmpathway")]
    ) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_classic(base_size = 14) +
    labs(
      title = paste0(pathogen_name, " ROC curves"),
      x = "False positive rate",
      y = "True positive rate",
      color = NULL,
      linetype = NULL
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(gsub(" ", "_", pathogen_name), "_three_level_ROC.pdf")
    ),
    plot = p,
    width = 6,
    height = 4.5
  )
  
  p
}

p_hepb <- plot_one_pathogen_roc("Hepatitis B", out_dir)
p_flu  <- plot_one_pathogen_roc("Influenza", out_dir)
p_yf   <- plot_one_pathogen_roc("Yellow Fever", out_dir)

p_hepb
p_flu
p_yf

plot_one_pathogen_2roc <- function(pathogen_name, out_dir = ".") {
  
  plot_df <- roc_plot_df %>%
    filter(pathogen == pathogen_name,
           feature_level %in% c("btmgene", "btmpathway"))
  
  cols_use <- pathogen_palettes[[pathogen_name]][c("btmgene", "btmpathway")]
  
  auc_labels <- plot_df %>%
    distinct(feature_level, auc) %>%
    mutate(
      feature_level = as.character(feature_level),
      label = paste0(
        feature_labels[feature_level],
        " (AUC = ", sprintf("%.3f", auc), ")"
      )
    )
  
  label_vec <- setNames(auc_labels$label, auc_labels$feature_level)
  
  p <- ggplot(
    plot_df,
    aes(
      x = fpr,
      y = tpr,
      color = feature_level,
      linetype = feature_level,
      group = feature_level
    )
  ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed",
      color = "grey70",
      linewidth = 0.7
    ) +
    geom_step(linewidth = 1.35, direction = "hv") +
    scale_color_manual(
      values = cols_use,
      breaks = c("btmgene", "btmpathway"),
      labels = label_vec[c("btmgene", "btmpathway")]
    ) +
    scale_linetype_manual(
      values = feature_ltys[c("btmgene", "btmpathway")],
      breaks = c("btmgene", "btmpathway"),
      labels = label_vec[c("btmgene", "btmpathway")]
    ) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_classic(base_size = 14) +
    labs(
      title = paste0(pathogen_name, " ROC curves"),
      x = "False positive rate",
      y = "True positive rate",
      color = NULL,
      linetype = NULL
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(gsub(" ", "_", pathogen_name), "_two_level_ROC.pdf")
    ),
    plot = p,
    width = 6,
    height = 4.5
  )
  
  p
}


p_hepb2 <- plot_one_pathogen_2roc("Hepatitis B", out_dir)
p_flu2  <- plot_one_pathogen_2roc("Influenza", out_dir)
p_yf2   <- plot_one_pathogen_2roc("Yellow Fever", out_dir)

p_hepb2
p_flu2
p_yf2
