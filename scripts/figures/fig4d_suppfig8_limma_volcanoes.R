# =============================================================================
# ImmuneArch | Fig 4D + Supp Fig 8A: module- and gene-level limma volcano plots
# In : PIPELINE_DIR/results/perModule_*limma*/ (written by 04_xai_model_interpretation.qmd)
# Out: PIPELINE_DIR/results/perModule_gene_limma/, perModule_BTM_GSVA_limma/
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

#| label: volcano_facet_3pathogens_genes
#| echo: true
#| warning: false
#| message: true

library(dplyr)
library(readr)
library(ggplot2)
library(stringr)
library(ggrepel)

# ---- inputs ----
hepb_csv <- file.path(PIPELINE_DIR, "results/perModule_limma_unadjusted/Hepatitis_B_limma_unadjusted_gene_pvals_byModule.csv")
flu_csv  <- file.path(PIPELINE_DIR, "results/perModule_limma_unadjusted/Influenza_limma_unadjusted_gene_pvals_byModule.csv")
yf_csv   <- file.path(PIPELINE_DIR, "results/perModule_limma_unadjusted/Yellow_Fever_limma_unadjusted_gene_pvals_byModule.csv")

# ---- load + combine ----
df_all <- bind_rows(
  read_csv(hepb_csv, show_col_types = FALSE) %>% mutate(pathogen = "Hepatitis B"),
  read_csv(flu_csv,  show_col_types = FALSE) %>% mutate(pathogen = "Influenza"),
  read_csv(yf_csv,   show_col_types = FALSE) %>% mutate(pathogen = "Yellow Fever")
)

pathogen_cols <- c(
  "Hepatitis B"  = "#1c6d64",
  "Influenza"    = "#bb1c26",
  "Yellow Fever" = "#d37324"
)

# ---- prep for gene volcano ----
plot_df <- df_all %>%
  mutate(
    logFC = as.numeric(logFC),
    adj.P.Val = as.numeric(adj.P.Val),
    P.Value = as.numeric(P.Value),
    
    neglog10_fdr = -log10(pmax(adj.P.Val, 1e-300)),
    
    gene_label = gene
  )

# ---- optional: label top genes per pathogen ----
label_df <- plot_df %>%
  filter(!is.na(P.Value), !is.na(logFC)) %>%
  group_by(pathogen) %>%
  slice_min(P.Value, n = 8, with_ties = FALSE) %>%
  ungroup()

# ---- faceted gene-level volcano ----
p <- ggplot(plot_df, aes(x = logFC, y = neglog10_fdr, color = pathogen)) +
  geom_point(alpha = 0.75, size = 1.6) +
  geom_vline(xintercept = 0, linewidth = 0.35) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey40"
  )+
  geom_text_repel(
    data = label_df,
    aes(label = gene_label),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.size = 0.25,
    show.legend = FALSE,
    min.segment.length = 0
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  scale_color_manual(values = pathogen_cols) +
  labs(
    title = "Gene-level volcano plots",
    x = "logFC durable − nondurable",
    y = expression(-log[10]("unadjusted p-value")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11),
    legend.position = "none"
  )

print(p)

# ---- prep for gene volcano ----
fdr_cut <- 0.05
top_n_label <- 8

plot_df <- df_all %>%
  mutate(
    logFC = as.numeric(logFC),
    P.Value = as.numeric(P.Value),
    adj.P.Val = as.numeric(adj.P.Val),
    neglog10_fdr = -log10(pmax(adj.P.Val, 1e-300)),
    gene_label = gene
  )

# ---- label top genes per pathogen by FDR + effect size ----
label_df <- plot_df %>%
  filter(!is.na(adj.P.Val), !is.na(logFC)) %>%
  group_by(pathogen) %>%
  arrange(adj.P.Val, desc(abs(logFC))) %>%
  slice_head(n = top_n_label) %>%
  ungroup()

# ---- fixed x/y limits for all facets ----
x_lim <- max(abs(plot_df$logFC), na.rm = TRUE)
y_lim <- max(plot_df$neglog10_fdr, na.rm = TRUE)

fdr_line_df <- plot_df %>%
  group_by(pathogen) %>%
  summarise(y_max = max(neglog10_fdr, na.rm = TRUE), .groups = "drop") %>%
  filter(y_max >= -log10(fdr_cut)) %>%
  mutate(yintercept = -log10(fdr_cut))

p <- ggplot(plot_df, aes(x = logFC, y = neglog10_fdr, color = pathogen)) +
  geom_point(alpha = 0.75, size = 1.8) +
  geom_hline(
    data = fdr_line_df,
    aes(yintercept = yintercept),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey45"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    color = "black"
  ) +
  geom_text_repel(
    data = label_df,
    aes(label = gene_label),
    size = 2.8,
    max.overlaps = Inf,
    
    force = 8,
    force_pull = 0.5,
    
    box.padding = 0.7,
    point.padding = 0.45,
    
    min.segment.length = 0,
    segment.size = 0.25,
    segment.color = "grey45",
    
    direction = "both",
    
    show.legend = FALSE
  ) +
  facet_wrap(~ pathogen, nrow = 1, scales = "free") +
  scale_color_manual(values = pathogen_cols) +
  # coord_cartesian(
  #   xlim = c(-x_lim, x_lim),
  #   ylim = c(0, y_lim * 1.08)
  # ) +
  labs(
    title = "Gene-level volcano plots",
    x = "logFC durable − nondurable",
    y = expression(-log[10]("FDR (BH)")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11),
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

print(p)

# fdr_y <- -log10(fdr_cut)
# 
# plot_df2 <- plot_df %>%
#   group_by(pathogen) %>%
#   mutate(
#     y_panel_max = max(c(neglog10_fdr, fdr_y), na.rm = TRUE)
#   ) %>%
#   ungroup()
# 
# p <- ggplot(plot_df2, aes(x = logFC, y = neglog10_fdr, color = pathogen)) +
#   geom_blank(aes(y = y_panel_max * 1.05)) +
#   geom_point(alpha = 0.75, size = 1.8) +
#   geom_hline(
#     yintercept = fdr_y,
#     linetype = "dashed",
#     linewidth = 0.4,
#     color = "grey45"
#   ) +
#   geom_vline(xintercept = 0, linewidth = 0.35, color = "black") +
#   geom_text_repel(
#     data = label_df,
#     aes(label = gene_label),
#     size = 3,
#     max.overlaps = Inf,
#     box.padding = 0.35,
#     point.padding = 0.25,
#     segment.size = 0.25,
#     segment.color = "grey45",
#     min.segment.length = 0,
#     show.legend = FALSE
#   ) +
#   facet_wrap(~ pathogen, nrow = 1, scales = "free") +
#   scale_color_manual(values = pathogen_cols) +
#   labs(
#     title = "Gene-level volcano plots",
#     x = "logFC durable − nondurable",
#     y = expression(-log[10]("FDR (BH)")),
#     color = NULL
#   ) +
#   theme_classic(base_size = 12) +
#   theme(
#     strip.background = element_rect(fill = "grey95", color = NA),
#     strip.text = element_text(size = 11),
#     legend.position = "none",
#     plot.title = element_text(face = "bold")
#   )
# 
# print(p)

out_directory<-file.path(PIPELINE_DIR, "results/")
# ---- save ----
out_dir <- file.path(out_directory, "perModule_gene_limma")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_png <- file.path(out_dir, "volcano_faceted_3pathogens_genelevel_padj_zoomin.png")
ggsave(out_png, p, width = 12.5, height = 4.2, dpi = 300)

out_pdf <- file.path(out_dir, "volcano_faceted_3pathogens_genelevel_padj_zoomin.pdf")
ggsave(out_pdf, p, width = 12.5, height = 4.2)

message("Saved: ", out_png)
message("Saved: ", out_pdf)

#| label: volcano_facet_3pathogens_gsva
#| echo: true
#| warning: false
#| message: true

library(dplyr)
library(readr)
library(ggplot2)
library(stringr)
library(ggrepel)

# ---- inputs ----
hepb_csv <- file.path(PIPELINE_DIR, "results/perModule_BTM_GSVA_limma/Hepatitis_B_existingGSVAcols_limma.csv")
flu_csv  <- file.path(PIPELINE_DIR, "results/perModule_BTM_GSVA_limma/Influenza_existingGSVAcols_limma.csv")
yf_csv   <- file.path(PIPELINE_DIR, "results/perModule_BTM_GSVA_limma/Yellow_Fever_existingGSVAcols_limma.csv")

# ---- load + combine ----
df_all <- bind_rows(
  read_csv(hepb_csv, show_col_types = FALSE) %>%
    mutate(pathogen = "Hepatitis B"),
  
  read_csv(flu_csv, show_col_types = FALSE) %>%
    mutate(pathogen = "Influenza"),
  
  read_csv(yf_csv, show_col_types = FALSE) %>%
    mutate(pathogen = "Yellow Fever")
)

# ---- prep for volcano ----
fdr_cut <- 0.05
top_n_nonsig <- 5

plot_df <- df_all %>%
  mutate(
    adj.P.Val = as.numeric(adj.P.Val),
    logFC = as.numeric(logFC),
    neglog10_fdr = -log10(pmax(adj.P.Val, 1e-300)),
    sig = ifelse(
      !is.na(adj.P.Val) & adj.P.Val < fdr_cut,
      "FDR < 0.05",
      "NS"
    ),
    sig = factor(sig, levels = c("NS", "FDR < 0.05"))
  )

# ---- labels: significant + selected non-significant modules ----
label_df <- bind_rows(
  # all significant modules
  plot_df %>%
    filter(!is.na(adj.P.Val), adj.P.Val < fdr_cut),
  
  # top non-significant modules per pathogen
  plot_df %>%
    filter(!is.na(adj.P.Val), adj.P.Val >= fdr_cut) %>%
    group_by(pathogen) %>%
    slice_min(adj.P.Val, n = top_n_nonsig, with_ties = FALSE) %>%
    ungroup()
) %>%
  distinct(pathogen, module_name, .keep_all = TRUE)

# ---- faceted volcano ----
p <- ggplot(plot_df, aes(x = logFC, y = neglog10_fdr, color = sig)) +
  geom_point(alpha = 0.85, size = 2) +
  geom_hline(
    yintercept = -log10(fdr_cut),
    linewidth = 0.4,
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35
  ) +
  geom_text_repel(
    data = label_df,
    aes(label = module_name),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.4,
    point.padding = 0.3,
    segment.size = 0.4,
    segment.color = "grey30",
    min.segment.length = 0
  ) +
  facet_wrap(~ pathogen, scales = "free_y") +
  scale_color_manual(
    values = c(
      "NS" = "grey60",
      "FDR < 0.05" = "darkred"
    )
  ) +
  labs(
    title = "Module-level volcano plots (limma on existing GSVA features)",
    x = "Δ GSVA score (durable − nondurable)",
    y = expression(-log[10]("FDR (BH)")),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11),
    legend.position = "top"
  )

print(p)

# ---- save ----
out_dir <- file.path(out_directory, "perModule_BTM_GSVA_limma")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_png <- file.path(out_dir, "volcano_faceted_3pathogens_FDR005_labeled_top_nonsig.png")
ggsave(out_png, p, width = 10.5, height = 4.2, dpi = 300)

out_pdf <- file.path(out_dir, "volcano_faceted_3pathogens_FDR005_labeled_top_nonsig.pdf")
ggsave(out_pdf, p, width = 10.5, height = 4.2)

message("Saved: ", out_png)
message("Saved: ", out_pdf)

