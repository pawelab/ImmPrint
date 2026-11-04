# =============================================================================
# ImmuneArch | Fig 1D + Supp Fig 2: UMAP/PCA of fold-change profiles by pathogen and response
# In : DATA_DIR/filtered_expression_data_FC_age_residualized.csv. Out: FIG_DIR
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(readr)
library(dplyr)
library(ggplot2)
library(uwot)
library(tibble)

# ============================================================
# 1) Read in age-residualized FC dataset
# ============================================================

out_file <- file.path(DATA_DIR, "filtered_expression_data_FC_age_residualized.csv")
fc_df <- read_csv(out_file)

# ============================================================
# 2) Create unified responder column
#    Influenza -> maxRBA_p30
#    Hepatitis B / Yellow Fever -> MFC_p30
# ============================================================

fc_df <- fc_df %>%
  mutate(
    response = case_when(
      pathogen == "Influenza" ~ as.character(maxRBA_p30),
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ as.character(MFC_p30),
      TRUE ~ NA_character_
    ),
    response = factor(
      response,
      levels = c("lowResponder", "highResponder")
    )
  ) %>%
  filter(response %in% c("lowResponder", "highResponder"))

# check
table(fc_df$pathogen, fc_df$response, useNA = "ifany")

# ============================================================
# 3) Separate metadata and gene matrix
#    Assumes first 35 columns are metadata
# ============================================================

meta_df <- fc_df[, 1:35]
expr_mat <- fc_df[, -(1:35)]

# if there is an extra responder column now added to fc_df,
# rebuild metadata/expression cleanly like this instead:
meta_df <- fc_df %>% select(1:35, response)
expr_mat <- fc_df %>% select(-(1:35), -response)

# convert to matrix
expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- fc_df$Participant_ID

# make sure numeric
expr_mat <- apply(expr_mat, 2, as.numeric)
rownames(expr_mat) <- fc_df$Participant_ID

# ============================================================
# 4) Run UMAP on age-residualized FC expression
# ============================================================

expr_scaled <- scale(expr_mat)

set.seed(2026)
umap_emb <- uwot::umap(
  expr_scaled,
  n_neighbors = 15,
  min_dist = 0.1,
  metric = "cosine",
  verbose = FALSE
)

umap_df <- data.frame(
  UMAP1 = umap_emb[, 1],
  UMAP2 = umap_emb[, 2]
) %>%
  bind_cols(meta_df %>% select(pathogen, response))

# ============================================================
# 5) Global UMAP colored by pathogen
# ============================================================

p_umap_pathogen <- ggplot(umap_df, aes(UMAP1, UMAP2, color = pathogen)) +
  geom_point(size = 2.5, alpha = 0.85) +
  scale_color_manual(
    values = c(
      "Hepatitis B" = "#1c6d64",
      "Influenza"   = "#bb1c26",
      "Yellow Fever" = "#d37324"
    )
  ) +
  coord_equal() +
  theme_classic(base_size = 14) +
  labs(
    title = "Age-residualized fold-change UMAP",
    color = "Pathogen"
  )

p_umap_pathogen

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave("tripathogen_fc_umap.pdf", p_umap_pathogen, device = "pdf", width = 8, height = 6)

# ============================================================
# 6) Same UMAP, faceted by pathogen, colored by response
# ============================================================

p_umap_response_facet <- ggplot(umap_df, aes(UMAP1, UMAP2, color = response)) +
  geom_point(size = 1.8, alpha = 0.8) +
  facet_wrap(~ pathogen) +
  scale_color_manual(
    values = c(
      lowResponder  = "#d46127",
      highResponder = "#19486f"
    ),
    drop = FALSE
  ) +
  coord_equal() +
  theme_classic(base_size = 14) +
  labs(
    title = "Age-residualized fold-change UMAP, faceted by pathogen",
    color = "Response"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_umap_response_facet

ggsave("tripathogen_fc_umap_response.pdf", p_umap_response_facet, device = "pdf", width = 12, height = 6)


### With Moderate Responders ###

# ============================================================
# 1) Read in age-residualized FC dataset
# ============================================================

out_file <- file.path(DATA_DIR, "filtered_expression_data_FC_age_residualized.csv")
fc_df <- read_csv(out_file)

# ============================================================
# 2) Create unified responder column
#    Influenza -> maxRBA_p30
#    Hepatitis B / Yellow Fever -> MFC_p30
#    Now includes low / moderate / high responders
# ============================================================

fc_df <- fc_df %>%
  mutate(
    response = case_when(
      pathogen == "Influenza" ~ as.character(maxRBA_p30),
      pathogen %in% c("Hepatitis B", "Yellow Fever") ~ as.character(MFC_p30),
      TRUE ~ NA_character_
    ),
    response = factor(
      response,
      levels = c("lowResponder", "moderateResponder", "highResponder")
    )
  ) %>%
  filter(response %in% c("lowResponder", "moderateResponder", "highResponder"))

# check
table(fc_df$pathogen, fc_df$response, useNA = "ifany")

# ============================================================
# 3) Separate metadata and gene matrix
#    Assumes first 35 columns are metadata
# ============================================================

meta_df <- fc_df[, 1:35]
expr_mat <- fc_df[, -(1:35)]

# if there is an extra responder column now added to fc_df,
# rebuild metadata/expression cleanly like this instead:
meta_df <- fc_df %>% select(1:35, response)
expr_mat <- fc_df %>% select(-(1:35), -response)

# convert to matrix
expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- fc_df$Participant_ID

# make sure numeric
expr_mat <- apply(expr_mat, 2, as.numeric)
rownames(expr_mat) <- fc_df$Participant_ID

# ============================================================
# 4) Run UMAP on age-residualized FC expression
# ============================================================

expr_scaled <- scale(expr_mat)

set.seed(2026)
umap_emb <- uwot::umap(
  expr_scaled,
  n_neighbors = 15,
  min_dist = 0.1,
  metric = "cosine",
  verbose = FALSE
)

umap_df <- data.frame(
  UMAP1 = umap_emb[, 1],
  UMAP2 = umap_emb[, 2]
) %>%
  bind_cols(meta_df %>% select(pathogen, response))

# ============================================================
# 5) Global UMAP colored by pathogen
# ============================================================

p_umap_pathogen <- ggplot(umap_df, aes(UMAP1, UMAP2, color = pathogen)) +
  geom_point(size = 2.5, alpha = 0.85) +
  scale_color_manual(
    values = c(
      "Hepatitis B" = "#1c6d64",
      "Influenza" = "#bb1c26",
      "Yellow Fever" = "#d37324"
    )
  ) +
  coord_equal() +
  theme_classic(base_size = 14) +
  labs(
    title = "Age-residualized fold-change UMAP",
    color = "Pathogen"
  )

p_umap_pathogen

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave("tripathogen_fc_umap_withMod.pdf", p_umap_pathogen, device = "pdf", width = 8, height = 6)

# ============================================================
# 6) Same UMAP, faceted by pathogen, colored by response
#    Now includes moderate responders
# ============================================================

p_umap_response_facet <- ggplot(umap_df, aes(UMAP1, UMAP2, color = response)) +
  geom_point(size = 1.8, alpha = 0.7) +
  facet_wrap(~ pathogen) +
  scale_color_manual(
    values = c(
      lowResponder = "#ff8d3b",
      moderateResponder = "#aa98ff",
      highResponder = "#0095e0"
    ),
    drop = FALSE
  ) +
  coord_equal() +
  theme_classic(base_size = 14) +
  labs(
    title = "Age-residualized fold-change UMAP, faceted by pathogen",
    color = "Response"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_umap_response_facet

ggsave("tripathogen_fc_umap_response_withMod.pdf", p_umap_response_facet, device = "pdf", width = 12, height = 6)


# 04/27/2026

# ============================================================
# 4) Run PCA on age-residualized FC expression
# ============================================================

expr_scaled <- scale(expr_mat)

pca_res <- prcomp(expr_scaled, center = TRUE, scale. = FALSE)

pca_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2]
) %>%
  bind_cols(meta_df %>% select(pathogen, response))

p_pca_response_facet <- ggplot(pca_df, aes(PC1, PC2, color = response)) +
  geom_point(size = 1.8, alpha = 0.75) +
  facet_wrap(~ pathogen) +
  scale_color_manual(
    values = c(
      highResponder = "#ff8d3b",
      moderateResponder = "#aa98ff",
      lowResponder = "#0095e0"
    ),
    drop = FALSE
  ) +
  coord_equal() +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA of age-residualized fold-change expression",
    x = "PC1",
    y = "PC2",
    color = "Response"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

p_pca_response_facet

ggsave(
  "tripathogen_fc_pca_response_withMod.pdf",
  p_pca_response_facet,
  device = "pdf",
  width = 12,
  height = 6
)
