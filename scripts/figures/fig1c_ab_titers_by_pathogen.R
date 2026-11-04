# =============================================================================
# ImmuneArch | Fig 1C: antibody response distributions by pathogen and response group
# In : DATA_DIR/filtered_expression_data_FC_age_residualized.csv. Out: FIG_DIR
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(readr)
library(dplyr)
library(ggplot2)
library(forcats)

# ============================================================
# 1) Read in dataset
# ============================================================

out_file <- file.path(DATA_DIR, "filtered_expression_data_FC_age_residualized.csv")
fc_df <- read_csv(out_file)

# ============================================================
# 2) Create unified responder + antibody VALUE column
# ============================================================

fc_df_plot <- fc_df %>%
  mutate(
    response = case_when(
      pathogen == "Influenza" ~ as.character(maxRBA_p30),
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ as.character(MFC_p30),
      TRUE ~ NA_character_
    ),
    response = factor(
      response,
      levels = c("lowResponder", "moderateResponder", "highResponder")
    ),
    
    # ✅ unified antibody VALUE (not timepoint)
    ab_value = case_when(
      pathogen == "Influenza" ~ ImmResp_postVax_value_RBA,
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ ImmResp_postVax_value_MFC,
      TRUE ~ NA_real_
    ),
    
    metric_label = case_when(
      pathogen == "Influenza" ~ "RBA",
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ "MFC",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(pathogen),
    !is.na(response),
    !is.na(ab_value)
  )

# check
table(fc_df_plot$pathogen, fc_df_plot$response, useNA = "ifany")

# ============================================================
# 3) Prettify labels
# ============================================================

fc_df_plot <- fc_df_plot %>%
  mutate(
    response_pretty = factor(
      response,
      levels = c("lowResponder", "moderateResponder", "highResponder"),
      labels = c("Low", "Medium", "High")
    ),
    pathogen = factor(
      pathogen,
      levels = c("Hepatitis B", "Influenza", "Yellow Fever")
    )
  )

# ============================================================
# 4) Violin + jitter plot of antibody VALUES
# ============================================================
p_ab_violin <- ggplot(
  fc_df_plot,
  aes(x = response_pretty, y = ab_value, fill = response_pretty)
) +
  geom_violin(trim = FALSE, alpha = 0.55, color = NA) +
  geom_boxplot(
    width = 0.15,
    outlier.shape = NA,
    alpha = 0.85,
    color = "black"
  ) +
  geom_jitter(
    aes(color = response_pretty),
    width = 0.12,
    size = 1.8,
    alpha = 0.75,
    show.legend = FALSE
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  scale_fill_manual(
    values = c("Low"="#ff8d3b","Medium"="#aa98ff","High"="#0095e0")
  ) +
  scale_color_manual(
    values = c("Low"="#ff8d3b","Medium"="#aa98ff","High"="#0095e0")
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Antibody response values across responder groups",
    x = "Responder group",
    y = "Post-vaccination antibody value"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

p_ab_violin

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave("tripathogen_fc_ab_titer_response_nonlog.pdf", p_ab_violin, device = "pdf", width = 12, height = 6)

p_ab_violin_log <- ggplot(
  fc_df_plot,
  aes(x = response_pretty, y = ab_value, fill = response_pretty)
) +
  geom_violin(
    #aes(fill = response_pretty, color = response_pretty),
    trim = FALSE,
    alpha = 0.45,
    linewidth = 0.5
  ) +
  geom_jitter(
    aes(color = response_pretty),
    width = 0.12,
    size = 1.2,
    alpha = 0.6
  ) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.7) +
  facet_wrap(~ pathogen) +
  scale_y_log10() +
  scale_fill_manual(values = c("Low"="#ff8d3b","Medium"="#aa98ff","High"="#0095e0")) +
  scale_color_manual(values = c("Low"="#ff8d3b","Medium"="#aa98ff","High"="#0095e0")) +
  theme_classic(base_size = 14) +
  labs(
    title = "Antibody response values across responder groups by MFC/RBA",
    y = "Antibody value (log10 scale)",
    x = "Responder group"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

p_ab_violin_log

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave("tripathogen_fc_ab_titer_response.pdf", p_ab_violin_log, device = "pdf", width = 12, height = 6)


# ============================================================
# 4) Horizontal stacked barplot: number of patients per response class
# ============================================================
response_counts <- fc_df_plot %>%
  count(pathogen, response_pretty, name = "n")

p_response_stacked <- ggplot(
  response_counts,
  aes(x = pathogen, y = n, fill = response_pretty)
) +
  geom_col(
    color = "black",
    linewidth = 0.3,
    width = 0.75
  ) +
  geom_text(
    aes(label = n),
    position = position_stack(vjust = 0.5),
    size = 4,
    color = "black"
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Low" = "#ff8d3b",
      "Medium" = "#aa98ff",
      "High" = "#0095e0"
    )
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Responder class distribution by vaccine",
    x = "Vaccine",
    y = "Number of patients",
    fill = "Responder group"
  ) +
  theme(
    legend.position = "right"
  )

p_response_stacked

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave(
  "tripathogen_response_class_stacked_barplot_horizontal.pdf",
  p_response_stacked,
  device = "pdf",
  width = 10,
  height = 7
)

# With Ratios
response_counts <- fc_df_plot %>%
  count(pathogen, response_pretty, name = "n") %>%
  group_by(pathogen) %>%
  mutate(
    total = sum(n),
    ratio = n / total,
    label = paste0(n, "\n(", scales::percent(ratio, accuracy = 1), ")")
  ) %>%
  ungroup()

p_response_stacked <- ggplot(
  response_counts,
  aes(x = pathogen, y = n, fill = response_pretty)
) +
  geom_col(
    color = "black",
    linewidth = 0.3,
    width = 0.75
  ) +
  geom_text(
    aes(label = label),
    position = position_stack(vjust = 0.5),
    size = 3.6,
    color = "black",
    lineheight = 0.9
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Low" = "#ff8d3b",
      "Medium" = "#aa98ff",
      "High" = "#0095e0"
    )
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Responder class distribution by vaccine",
    x = "Vaccine",
    y = "Number of patients",
    fill = "Responder group"
  ) +
  theme(
    legend.position = "right"
  )

p_response_stacked

ggsave(
  "tripathogen_response_class_stacked_barplot_horizontal_ratio.pdf",
  p_response_stacked,
  device = "pdf",
  width = 10,
  height = 7
)

# ============================================================
# PCA of FC transcriptome
# ============================================================

metadata_ncol <- 55
gene_cols <- colnames(fc_df)[(metadata_ncol + 1):ncol(fc_df)]

# sanity check
length(gene_cols)
head(gene_cols)
sum(gene_cols %in% colnames(fc_df))

pca_df <- fc_df %>%
  mutate(
    response = case_when(
      pathogen == "Influenza" ~ as.character(maxRBA_p30),
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ as.character(MFC_p30),
      TRUE ~ NA_character_
    ),
    response_pretty = factor(
      response,
      levels = c("lowResponder", "moderateResponder", "highResponder"),
      labels = c("Low", "Medium", "High")
    ),
    pathogen = factor(
      pathogen,
      levels = c("Hepatitis B", "Influenza", "Yellow Fever")
    )
  ) %>%
  filter(
    pathogen %in% c("Hepatitis B", "Influenza", "Yellow Fever"),
    !is.na(response_pretty)
  )

expr_mat <- pca_df %>%
  select(all_of(gene_cols)) %>%
  as.matrix()

# remove genes with any NA or zero variance
keep_genes <- colSums(is.na(expr_mat)) == 0 & apply(expr_mat, 2, sd, na.rm = TRUE) > 0
expr_mat <- expr_mat[, keep_genes]

pca_res <- prcomp(expr_mat, center = TRUE, scale. = TRUE)

var_exp <- 100 * (pca_res$sdev^2 / sum(pca_res$sdev^2))

pca_plot_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  pathogen = pca_df$pathogen,
  response_pretty = pca_df$response_pretty
)

p_fc_pca <- ggplot(
  pca_plot_df,
  aes(
    x = PC1,
    y = PC2,
    color = response_pretty
  )
) +
  geom_point(
    size = 2.2,
    alpha = 0.75
  ) +
  # stat_ellipse(
  #   aes(group = response_pretty),
  #   linewidth = 0.8,
  #   alpha = 0.4
  # ) +
  facet_wrap(~pathogen) +
  scale_color_manual(
    values = c(
      "Low" = "#ff8d3b",
      "Medium" = "#aa98ff",
      "High" = "#0095e0"
    )
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA of fold-change transcriptomes",
    x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
    y = paste0("PC2 (", round(var_exp[2], 1), "%)"),
    color = "Responder group"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  )


p_fc_pca

ggsave(
  "tripathogen_fc_pca_pathogen_response.pdf",
  p_fc_pca,
  device = "pdf",
  width = 14,
  height = 10
)
