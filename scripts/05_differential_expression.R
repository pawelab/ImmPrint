# =============================================================================
# ImmuneArch | Step 5: differential expression analysis of all predictive BTMs (Fig 5C)
# In : PIPELINE_DIR/sanitized/FC_resid/btm_pathways/btm_gsva/*_gsva_noMed.csv
# Out: PIPELINE_DIR/results/all_BTMs/ (limma table -> Supp Data 7-9; volcano PDFs)
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(dplyr)
library(readr)
library(stringr)
library(limma)
library(tibble)
library(purrr)

# =========================
# Load data
# =========================

f <- read_csv(
  file.path(PIPELINE_DIR, "sanitized/FC_resid/btm_pathways/btm_gsva/Influenza_meta_filtered_top40expr_BTMgenes_BTMpathways_gsva_noMed.csv")
)

yf <- read_csv(
  file.path(PIPELINE_DIR, "sanitized/FC_resid/btm_pathways/btm_gsva/Yellow Fever_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed.csv")
)

hb <- read_csv(
  file.path(PIPELINE_DIR, "sanitized/FC_resid/btm_pathways/btm_gsva/Hepatitis B_meta_filtered_top30expr_BTMgenes_BTMpathways_gsva_noMed.csv")
)

# =========================
# Function to run limma
# =========================

run_btm_limma <- function(df, pathogen_name) {
  
  # -------------------------
  # identify ALL GSVA BTM cols
  # -------------------------
  
  btm_cols <- grep(
    "^BTMgsva__",
    colnames(df),
    value = TRUE
  )
  
  cat("\n", pathogen_name, "\n")
  cat("Number of BTM columns:", length(btm_cols), "\n")
  
  # -------------------------
  # response variable
  # -------------------------
  
  # adjust if your column differs
  response_col <- case_when(
    pathogen_name == "Influenza" ~ "maxRBA_p30",
    TRUE ~ "MFC_p30"
  )
  
  # -------------------------
  # keep high + low only
  # -------------------------
  
  limma_df <- df %>%
    filter(
      .data[[response_col]] %in% c(
        "highResponder",
        "lowResponder"
      )
    ) %>%
    mutate(
      response = factor(
        .data[[response_col]],
        levels = c("lowResponder", "highResponder")
      )
    )
  
  # -------------------------
  # expression matrix
  # -------------------------
  
  expr <- limma_df %>%
    select(all_of(btm_cols)) %>%
    as.matrix()
  
  expr <- t(expr)
  
  # -------------------------
  # design matrix
  # -------------------------
  
  design <- model.matrix(~ response, data = limma_df)
  
  # -------------------------
  # limma
  # -------------------------
  
  fit <- lmFit(expr, design)
  fit <- eBayes(fit)
  
  res <- topTable(
    fit,
    coef = "responsehighResponder",
    number = Inf,
    sort.by = "P"
  ) %>%
    rownames_to_column("feature")
  
  # -------------------------
  # clean feature names
  # -------------------------
  
  res <- res %>%
    mutate(
      pathogen = pathogen_name,
      id = str_extract(feature, "P[0-9]+"),
      name = str_remove(feature, "^BTMgsva__P[0-9]+\\."),
      name = str_replace_all(name, "\\.", " ")
    )
  
  return(res)
}

# =========================
# Run limma
# =========================

flu_limma <- run_btm_limma(f, "Influenza")

yf_limma <- run_btm_limma(yf, "Yellow Fever")

hb_limma <- run_btm_limma(hb, "Hepatitis B")

# =========================
# Combine
# =========================

all_btm_limma <- bind_rows(
  flu_limma,
  yf_limma,
  hb_limma
)

# =========================
# Quick summary
# =========================

all_btm_limma %>%
  group_by(pathogen) %>%
  summarise(
    n_btms = n(),
    n_sig_fdr05 = sum(adj.P.Val < 0.05),
    .groups = "drop"
  )

# =========================
# Save
# =========================

write_csv(
  all_btm_limma,
  file.path(PIPELINE_DIR, "results/all_BTMs/all_BTM_limma_results.csv")
)


library(ggplot2)
library(ggrepel)

# =========================
# Define shared positive ML BTMs
# =========================

shared_btms <- pos_pathways %>%
  dplyr::count(id) %>%
  dplyr::filter(n == 3) %>%
  dplyr::pull(id)

# =========================
# Determine concordance across pathogens
# =========================

shared_direction_df <- all_btm_limma %>%
  dplyr::filter(id %in% shared_btms) %>%
  dplyr::mutate(direction = sign(logFC)) %>%
  dplyr::group_by(id) %>%
  dplyr::summarise(
    n_pathogens = dplyr::n_distinct(pathogen),
    n_directions = dplyr::n_distinct(direction[direction != 0]),
    concordant = n_pathogens == 3 & n_directions == 1,
    .groups = "drop"
  )

concordant_btms <- shared_direction_df %>%
  dplyr::filter(concordant) %>%
  dplyr::pull(id)

# =========================
# Prepare volcano dataframe
# =========================

volcano_df <- all_btm_limma %>%
  dplyr::mutate(
    neglog10_fdr = -log10(adj.P.Val),
    highlight = dplyr::case_when(
      id %in% concordant_btms ~ "Shared + concordant",
      id %in% shared_btms ~ "Shared positive ML feature",
      TRUE ~ "Other BTM"
    ),
    label = dplyr::if_else(
      id %in% shared_btms,
      paste0(id, ": ", name),
      NA_character_
    )
  )

# =========================
# Volcano plot
# =========================

p_btm_volcano <- ggplot(
  volcano_df,
  aes(x = logFC, y = neglog10_fdr)
) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Other BTM"),
    color = "grey75",
    alpha = 0.55,
    size = 1.8
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared positive ML feature"),
    color = "#e69c25",
    alpha = 0.9,
    size = 2.5
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared + concordant"),
    shape = 21,
    color = "black",
    fill = "#006a5c",
    stroke = 0.35,
    alpha = 0.95,
    size = 3.5
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey40"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "black"
  ) +
  geom_text_repel(
    data = volcano_df %>% dplyr::filter(id %in% concordant_btms),
    aes(label = label),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  labs(
    title = "Differential BTM activity associated with durable antibody response",
    subtitle = "All tested BTMs shown; shared positive ML features and concordant modules highlighted",
    x = "logFC: high responder vs low responder",
    y = "-log10(FDR)",
    color = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

p_btm_volcano

ggsave(
  filename = file.path(PIPELINE_DIR, "results/all_BTMs/all_BTM_limma_shared_concordant_volcano.pdf"),
  plot = p_btm_volcano,
  width = 12,
  height = 5,
  dpi = 300
)

volcano_df %>%
  dplyr::filter(id %in% shared_btms) %>%
  dplyr::select(pathogen, id, name, logFC, adj.P.Val, highlight) %>%
  dplyr::arrange(id, pathogen)


## Label Grey p.adj significant 

volcano_df <- all_btm_limma %>%
  dplyr::mutate(
    neglog10_fdr = -log10(adj.P.Val),
    highlight = dplyr::case_when(
      id %in% concordant_btms ~ "Shared + concordant",
      id %in% shared_btms ~ "Shared positive ML feature",
      TRUE ~ "Other BTM"
    ),
    label = dplyr::case_when(
      id %in% concordant_btms ~ paste0(id, ": ", name),
      highlight == "Other BTM" & adj.P.Val < 0.05 ~ paste0(id, ": ", name),
      TRUE ~ NA_character_
    )
  )


# =========================
# Volcano plot
# =========================

p_btm_volcano <- ggplot(
  volcano_df,
  aes(x = logFC, y = neglog10_fdr)
) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Other BTM"),
    color = "grey75",
    alpha = 0.55,
    size = 1.8
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared positive ML feature"),
    color = "#e69c25",
    alpha = 0.9,
    size = 2.5
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared + concordant"),
    shape = 21,
    color = "black",
    fill = "#006a5c",
    stroke = 0.35,
    alpha = 0.95,
    size = 3.5
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey40"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "black"
  ) +
  geom_text_repel(
    data = volcano_df %>% dplyr::filter(!is.na(label)),
    aes(label = label),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    min.segment.length = 0
  )+
  facet_wrap(~ pathogen, scales = "free_y") +
  labs(
    title = "Differential BTM activity associated with durable antibody response",
    subtitle = "All tested BTMs shown; shared positive ML features and concordant modules highlighted",
    x = "logFC: high responder vs low responder",
    y = "-log10(FDR)",
    color = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

p_btm_volcano

ggsave(
  filename = file.path(PIPELINE_DIR, "results/all_BTMs/all_BTM_limma_shared_concordant_volcano_padj_labeled.pdf"),
  plot = p_btm_volcano,
  width = 12,
  height = 5,
  dpi = 300
)

volcano_df %>%
  dplyr::filter(highlight == "Other BTM", adj.P.Val < 0.05) %>%
  dplyr::select(pathogen, id, name, logFC, adj.P.Val) %>%
  dplyr::arrange(pathogen, adj.P.Val)


## Nominal P Value


volcano_df <- all_btm_limma %>%
  dplyr::mutate(
    neglog10_p = -log10(P.Value),
    highlight = dplyr::case_when(
      id %in% concordant_btms ~ "Shared + concordant",
      id %in% shared_btms ~ "Shared positive ML feature",
      TRUE ~ "Other BTM"
    ),
    label = dplyr::if_else(
      id %in% concordant_btms,
      paste0(id, ": ", name),
      NA_character_
    )
  )

p_btm_volcano_p <- ggplot(
  volcano_df,
  aes(x = logFC, y = neglog10_p)
) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Other BTM"),
    color = "grey78",
    alpha = 0.6,
    size = 1.7
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared positive ML feature"),
    color = "#e69c25",
    alpha = 0.9,
    size = 2.6
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared + concordant"),
    aes(fill = highlight),
    shape = 21,
    color = "black",
    fill = "#006a5c",
    stroke = 0.35,
    alpha = 0.95,
    size = 3.4
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "black"
  ) +
  geom_text_repel(
    data = volcano_df %>% dplyr::filter(id %in% concordant_btms),
    aes(label = label),
    size = 3.1,
    max.overlaps = Inf,
    box.padding = 0.45,
    point.padding = 0.35,
    min.segment.length = 0,
    force = 3,
    force_pull = 0.2
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  coord_cartesian(xlim = c(-0.3, 0.3)) +
  labs(
    title = "Differential BTM activity associated with durable antibody response",
    subtitle = "All tested BTMs shown; shared positive ML features and concordant modules highlighted",
    x = "logFC: high responder vs low responder",
    y = "-log10(nominal p-value)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

p_btm_volcano_p

volcano_df <- all_btm_limma %>%
  dplyr::mutate(
    neglog10_p = -log10(P.Value),
    highlight = dplyr::case_when(
      id %in% concordant_btms ~ "Shared + concordant",
      id %in% shared_btms ~ "Shared positive ML feature",
      TRUE ~ "Other BTM"
    ),
    
    # label:
    # 1) all concordant modules
    # 2) any shared positive module with nominal p < 0.05
    
    label = dplyr::case_when(
      id %in% concordant_btms ~ paste0(id, ": ", name),
      id %in% shared_btms & P.Value < 0.05 ~ paste0(id, ": ", name),
      TRUE ~ NA_character_
    )
  )

volcano_df <- all_btm_limma %>%
  dplyr::mutate(
    neglog10_p = -log10(P.Value),
    highlight = dplyr::case_when(
      id %in% concordant_btms ~ "Shared + concordant",
      id %in% shared_btms ~ "Shared positive ML feature",
      TRUE ~ "Other BTM"
    ),
    
    # label:
    # 1) all concordant modules
    # 2) any shared positive module with nominal p < 0.05
    
    label = dplyr::case_when(
      id %in% concordant_btms ~ paste0(id, ": ", name),
      id %in% shared_btms & P.Value < 0.05 ~ paste0(id, ": ", name),
      TRUE ~ NA_character_
    )
  )

p_btm_volcano_p <- ggplot(
  volcano_df,
  aes(x = logFC, y = neglog10_p)
) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Other BTM"),
    color = "grey78",
    alpha = 0.6,
    size = 1.7
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared positive ML feature"),
    color = "#e69c25",
    alpha = 0.9,
    size = 2.6
  ) +
  geom_point(
    data = volcano_df %>% dplyr::filter(highlight == "Shared + concordant"),
    shape = 21,
    color = "black",
    fill = "#006a5c",
    stroke = 0.35,
    alpha = 0.95,
    size = 3.5
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.45,
    color = "grey40"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "black"
  ) +
  geom_text_repel(
    data = volcano_df %>%
      dplyr::filter(!is.na(label)),
    aes(label = label),
    size = 3.1,
    max.overlaps = Inf,
    box.padding = 0.45,
    point.padding = 0.35,
    min.segment.length = 0,
    force = 3,
    force_pull = 0.2
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  coord_cartesian(xlim = c(-0.3, 0.3)) +
  labs(
    title = "Differential BTM activity associated with durable antibody response",
    subtitle = "Shared predictive BTMs and concordant modules highlighted across pathogens",
    x = "logFC: high responder vs low responder",
    y = "-log10(nominal p-value)"
  ) +
  theme_classic(base_size = 13) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

p_btm_volcano_p

ggsave(
  filename = file.path(PIPELINE_DIR, "results/all_BTMs/all_BTM_limma_shared_concordant_volcano_nominalP_labeled.pdf"),
  plot = p_btm_volcano_p,
  width = 12,
  height = 5,
  dpi = 300
)
