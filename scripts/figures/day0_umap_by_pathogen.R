# =============================================================================
# ImmuneArch | UMAP of raw Day-0 expression colored by pathogen
# In : DATA_DIR/filtered_expression_data_timepoint_0_with_meta.csv
# Out: FIG_DIR/20260225_figures/raw_dataset_UMAP_Day0_Pathogen.pdf
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(tidyverse)
library(uwot)
library(viridis)

t0_infile <- file.path(DATA_DIR, "filtered_expression_data_timepoint_0_with_meta.csv")
df <- read_csv(t0_infile, show_col_types = FALSE)

stopifnot("pathogen" %in% names(df))

# ---- keep pathogen as metadata explicitly ----
meta_cols <- df %>% select(pathogen)

# ---- numeric expression (but exclude meta if it’s numeric) ----
expr_cols <- df %>%
  select(where(is.numeric)) %>%
  select(-any_of(c("pathogen")))  # harmless if not numeric

# ---- clean expression matrix ----
expr_cols <- expr_cols[, colMeans(is.na(expr_cols)) < 0.2]

var_vec <- apply(expr_cols, 2, var, na.rm = TRUE)
expr_cols <- expr_cols[, var_vec > 0 & !is.na(var_vec)]

expr_cols[is.na(expr_cols)] <- 0

# ---- PCA -> UMAP ----
set.seed(123)
expr_scaled <- scale(expr_cols)

pca_res <- prcomp(expr_scaled, center = FALSE, scale. = FALSE)
k <- min(50, ncol(pca_res$x))

umap_res <- uwot::umap(
  pca_res$x[, 1:k, drop = FALSE],
  n_neighbors = 15,
  min_dist = 0.3
)

umap_df <- as.data.frame(umap_res)
colnames(umap_df) <- c("UMAP1", "UMAP2")

plot_df <- bind_cols(umap_df, meta_cols)

# Remove samples with missing pathogen
plot_df2 <- plot_df %>%
  filter(!is.na(pathogen))

library(MetBrewer)

p<-ggplot(plot_df2, aes(UMAP1, UMAP2, color = pathogen)) +
  geom_point(size = 2, alpha = 0.75) +
  scale_color_manual(values = met.brewer("Nizami", 
                                         direction=1)) +
  theme_classic(base_size = 14) +
  labs(title = "UMAP of Day 0 Transcriptomes", color = "Pathogen")

p


ggsave(
  filename = file.path(FIG_DIR, "20260225_figures/raw_dataset_UMAP_Day0_Pathogen.pdf"),
  plot = p,
  width = 14,
  height = 10,
  units = "in",
  dpi = 399
)
