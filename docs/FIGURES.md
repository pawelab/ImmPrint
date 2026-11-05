# Figure and table map

Which script produces each figure and table in the manuscript.

| Figure / table | Script |
|---|---|
| Fig 1B, Supp Fig 1 | `scripts/figures/fig1b_suppfig1_age_sex_residualization.R` |
| Fig 1C | `scripts/figures/fig1c_ab_titers_by_pathogen.R` |
| Fig 1D, Supp Fig 2 (and the study/pathogen embedding panels) | `scripts/figures/fig1d_suppfig2_fc_umap_pca.R` |
| Fig 3A–C | `scripts/figures/fig3abc_roc_curves.R` |
| Fig 3D–F, Supp Fig 4 (knee point) | `04_xai_model_interpretation.qmd`, sections *Feature Importance Stability* and *Weighted Knee Detections* |
| Fig 3G–I | Correlation matrices from `04_xai_model_interpretation.qmd`, plotted by `scripts/figures/fig3ghi_top_btm_corr_heatmaps.R` |
| Fig 4A–C, Supp Fig 7 | `04_xai_model_interpretation.qmd`, section *Decision Trees* |
| Fig 4D, Supp Fig 8A | `scripts/figures/fig4d_suppfig8_limma_volcanoes.R` (limma tables from `04_xai_model_interpretation.qmd`, section *P Values*) |
| Fig 5A, Supp Fig 9 | `04_xai_model_interpretation.qmd`, sections *BTM Pathway Overlaps* and *BTM Genes Overlap* |
| Fig 5B | `04_xai_model_interpretation.qmd`, section *BTM Shared Modules* (Cohen's d, permutation test, directional concordance) |
| Fig 5C | `scripts/05_differential_expression.R` |
| Supp Figs 5–6 | `04_xai_model_interpretation.qmd`, sections *BTM Module Heatmaps* and *Violin plots* |
| Supp Fig 10 | `scripts/06_power_analysis.R` |
| Supp Table 1 | `scripts/figures/supptable1_participant_table.R` |
| Supp Table 2 | Aggregated from step 3 outputs (BTM and ImmPort runs): `04_xai_model_interpretation.qmd`, section *Model Stats Check* |
| Supp Data 2–4, 7–9 | `04_xai_model_interpretation.qmd` (*P Values*) and `05_differential_expression.R` |

Figs 1A and 2 and Supp Fig 3 are schematics and have no code.
