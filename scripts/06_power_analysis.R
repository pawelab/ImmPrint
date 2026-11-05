# =============================================================================
# ImmuneArch | Step 6: power analysis, gene vs module level (Supp Fig 10)
# Uses pwr; no input data. Out: FIG_DIR/power_curve_*.pdf
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================

source(here::here("config.R"))

library(pwr)
library(dplyr)
library(ggplot2)
library(tidyr)

# Cohen's D 2 groups effect size

# sample sizes per group to evaluate
n_seq <- 10:300

# effect sizes
effect_sizes <- c(0.3, 0.5, 0.8)

# build power dataframe
power_df <- expand.grid(
  n_per_group = n_seq,
  effect_size_d = effect_sizes
) %>%
  rowwise() %>%
  mutate(
    power = pwr.t2n.test(
      n1 = n_per_group,
      n2 = n_per_group,
      d = effect_size_d,
      sig.level = 0.05,
      alternative = "two.sided"
    )$power
  ) %>%
  ungroup() %>%
  mutate(effect_size_d = factor(effect_size_d, levels = c(0.3, 0.5, 0.8)))

# plot
# ggplot(power_df, aes(x = n_per_group, y = power, linetype = effect_size_d)) +
#   geom_line(linewidth = 1) +
#   geom_hline(yintercept = 0.80, linetype = "dashed") +
#   labs(
#     title = "Power curves for two-group comparisons",
#     x = "Sample size per group",
#     y = "Power",
#     linetype = "Effect size (Cohen's d)"
#   ) +
#   theme_bw(base_size = 12)

# Compute Thresholds
threshold_df <- power_df %>%
  group_by(effect_size_d) %>%
  filter(power >= 0.80) %>%
  slice_min(n_per_group) %>%
  ungroup()

p<-ggplot(power_df, aes(x = n_per_group, y = power,
                     color = effect_size_d)) +
  geom_line(linewidth = 1.1, linetype = "solid") +
  
  # horizontal 80% power line
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  
  # vertical "stabilization" lines
  geom_vline(
    data = threshold_df,
    aes(xintercept = n_per_group, color = effect_size_d),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  
  labs(
    title = "Power curves for two-group comparisons",
    x = "Sample size per group",
    y = "Power",
    color = "Effect size (Cohen's d)",
    linetype = "Effect size (Cohen's d)"
  ) +
  
  scale_color_manual(values = c(
    "0.3" = "#1d7b91",   # blue (small)
    "0.5" = "#ea7b26",   # orange (medium)
    "0.8" = "#c12727"    # red (large)
  )) +
  
  theme_classic(base_size = 12) +

  geom_text(
    data = threshold_df,
    aes(x = n_per_group, y = 0.05,
        label = paste0("n=", n_per_group)),
    angle = 90,
    vjust = -0.5,
    size = 3,
    show.legend = FALSE
  )

p 

effects <- c(0.3, 0.5, 0.8)

power_table_80 <- lapply(effects, function(d) {
  out <- pwr.t.test(
    d = d,
    power = 0.80,
    sig.level = 0.05,
    type = "two.sample",
    alternative = "two.sided"
  )
  
  data.frame(
    effect_size_d = d,
    target_power = 0.80,
    n_per_group = ceiling(out$n),
    total_n = ceiling(out$n) * 2
  )
}) %>%
  bind_rows()

power_table_90 <- lapply(effects, function(d) {
  out <- pwr.t.test(
    d = d,
    power = 0.90,
    sig.level = 0.05,
    type = "two.sample",
    alternative = "two.sided"
  )
  
  data.frame(
    effect_size_d = d,
    target_power = 0.90,
    n_per_group = ceiling(out$n),
    total_n = ceiling(out$n) * 2
  )
}) %>%
  bind_rows()

bind_rows(power_table_80, power_table_90)


## 3 Groups
## Cohen's f effect size

library(pwr)

# one-way ANOVA power analysis
pwr.anova.test(
  k = 3,          # number of groups
  f = 0.25,       # effect size: small/moderate-ish
  sig.level = 0.05,
  power = 0.80
)


f_vals <- c(0.10, 0.25, 0.40)

anova_power_table <- lapply(f_vals, function(f_now) {
  out <- pwr.anova.test(
    k = 3,
    f = f_now,
    sig.level = 0.05,
    power = 0.80
  )
  
  data.frame(
    effect_size_f = f_now,
    n_per_group = ceiling(out$n),
    total_n = ceiling(out$n) * 3
  )
}) %>%
  bind_rows()

anova_power_table


n_seq <- 10:500
f_vals <- c(0.10, 0.25, 0.40)

anova_df <- expand.grid(
  n_per_group = n_seq,
  effect_size_f = f_vals
) %>%
  rowwise() %>%
  mutate(
    power = pwr.anova.test(
      k = 3,
      n = n_per_group,
      f = effect_size_f,
      sig.level = 0.05
    )$power
  ) %>%
  ungroup() %>%
  mutate(effect_size_f = factor(effect_size_f, levels = c(0.10, 0.25, 0.40)))

# ggplot(anova_df, aes(x = n_per_group, y = power, linetype = effect_size_f)) +
#   geom_line(linewidth = 1) +
#   geom_hline(yintercept = 0.80, linetype = "dashed") +
#   labs(
#     title = "Power curves for three-group comparison",
#     x = "Sample size per group",
#     y = "Power",
#     linetype = "Effect size (Cohen's f)"
#   ) +
#   theme_bw(base_size = 12)

# Compute Thresholds
threshold_df_2 <- anova_df %>%
  group_by(effect_size_f) %>%
  filter(power >= 0.80) %>%
  slice_min(n_per_group) %>%
  ungroup()

x<-ggplot(anova_df, aes(x = n_per_group, y = power,
                     color = effect_size_f)) +
  
  geom_line(linewidth = 1.1, linetype = "solid") +
  
  # horizontal 80% power line
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  
  # vertical stabilization lines
  geom_vline(
    data = threshold_df_2,
    aes(xintercept = n_per_group, color = effect_size_f),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  
  # MATCH colors to your 2-group plot
  scale_color_manual(values = c(
    "0.1" = "#1d7b91",   # blue (small)
    "0.25" = "#ea7b26",  # orange (medium)
    "0.4" = "#c12727"    # red (large)
  )) +
  
  labs(
    title = "Power curves for three-group comparison",
    x = "Sample size per group",
    y = "Power",
    color = "Effect size (Cohen's f)",
    linetype = "Effect size (Cohen's f)"
  ) +
  
  theme_classic(base_size = 12) +
  
  geom_text(
    data = threshold_df_2,
    aes(x = n_per_group, y = 0.05,
        label = paste0("n=", n_per_group)),
    angle = 90,
    vjust = -0.5,
    size = 4,
    show.legend = FALSE
  )

x 

setwd(FIG_DIR)  # figures below are written to FIG_DIR

ggsave("power_curve_cohend_2group.pdf", p, device = "pdf", width = 7, height = 4)
ggsave("power_curve_cohendf_3group.pdf", x, device = "pdf", width = 7, height = 4)

# 3 way GENE level
n_genes_tested <- 10000
alpha_gene <- 0.05 / n_genes_tested

f_vals <- c(0.10, 0.25, 0.40)

anova_power_table_gene <- lapply(f_vals, function(f_now) {
  out <- pwr.anova.test(
    k = 3,
    f = f_now,
    sig.level = alpha_gene,
    power = 0.80
  )
  
  data.frame(
    effect_size_f = f_now,
    n_per_group = ceiling(out$n),
    total_n = ceiling(out$n) * 3
  )
}) %>%
  bind_rows()

anova_power_table_gene

n_seq <- 10:1500
f_vals <- c(0.10, 0.25, 0.40)

anova_df_gene <- expand.grid(
  n_per_group = n_seq,
  effect_size_f = f_vals
) %>%
  rowwise() %>%
  mutate(
    power = pwr.anova.test(
      k = 3,
      n = n_per_group,
      f = effect_size_f,
      sig.level = alpha_gene
    )$power
  ) %>%
  ungroup() %>%
  mutate(effect_size_f = factor(effect_size_f, levels = c(0.10, 0.25, 0.40)))

threshold_df_gene <- anova_df_gene %>%
  group_by(effect_size_f) %>%
  filter(power >= 0.80) %>%
  slice_min(n_per_group) %>%
  ungroup()

x_gene <- ggplot(anova_df_gene, aes(x = n_per_group, y = power, color = effect_size_f)) +
  geom_line(linewidth = 1.1, linetype = "solid") +
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  geom_vline(
    data = threshold_df_gene,
    aes(xintercept = n_per_group, color = effect_size_f),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  scale_color_manual(values = c(
    "0.1" = "#1d7b91",
    "0.25" = "#ea7b26",
    "0.4" = "#c12727"
  )) +
  labs(
    title = paste0("Gene-level power curves for three-group comparison\n(alpha = ", signif(alpha_gene, 2), ")"),
    x = "Sample size per group",
    y = "Power",
    color = "Approximate Gene-Level\nEffect Sizes"
  ) +
  theme_classic(base_size = 12) +
  geom_text(
    data = threshold_df_gene,
    aes(x = n_per_group, y = 0.05, label = paste0("n=", n_per_group)),
    angle = 90,
    vjust = -0.5,
    size = 4,
    show.legend = FALSE
  )

x_gene

ggsave("power_curve_gene_anova_3group.pdf", x_gene, device = "pdf", width = 7, height = 4)

# 2 way GENE

# approximate gene-level significance threshold
alpha_gene <- 0.05 / 10000

# sample sizes per group to evaluate
n_seq <- 10:1000

# effect sizes
effect_sizes <- c(0.3, 0.5, 0.8)

# build power dataframe
power_df_gene <- expand.grid(
  n_per_group = n_seq,
  effect_size_d = effect_sizes
) %>%
  rowwise() %>%
  mutate(
    power = pwr.t2n.test(
      n1 = n_per_group,
      n2 = n_per_group,
      d = effect_size_d,
      sig.level = alpha_gene,
      alternative = "two.sided"
    )$power
  ) %>%
  ungroup() %>%
  mutate(effect_size_d = factor(effect_size_d, levels = c(0.3, 0.5, 0.8)))

# compute thresholds
threshold_df_gene <- power_df_gene %>%
  group_by(effect_size_d) %>%
  filter(power >= 0.80) %>%
  slice_min(n_per_group) %>%
  ungroup()

# plot
p_gene <- ggplot(power_df_gene, aes(x = n_per_group, y = power,
                                    color = effect_size_d)) +
  geom_line(linewidth = 1.1, linetype = "solid") +
  
  geom_hline(yintercept = 0.80, linetype = "dashed") +
  
  geom_vline(
    data = threshold_df_gene,
    aes(xintercept = n_per_group, color = effect_size_d),
    linetype = "dotted",
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  
  scale_color_manual(values = c(
    "0.3" = "#1d7b91",
    "0.5" = "#ea7b26",
    "0.8" = "#c12727"
  )) +
  
  labs(
    title = paste0("Gene-level power curves for two-group comparisons\n(alpha = ", alpha_gene, ")"),
    x = "Sample size per group",
    y = "Power",
    color = "Effect size (Cohen's d)"
  ) +
  
  theme_classic(base_size = 12) +
  
  geom_text(
    data = threshold_df_gene,
    aes(x = n_per_group, y = 0.05,
        label = paste0("n=", n_per_group)),
    angle = 90,
    vjust = -0.5,
    size = 3,
    show.legend = FALSE
  )

p_gene

ggsave("power_curve_gene_2group.pdf", p_gene, device = "pdf", width = 7, height = 4)
