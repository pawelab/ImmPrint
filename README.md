# ImmArch

Code for **"Learned Immune Architectures of Antibody Responsiveness Across Vaccines"**.

ImmArch is an interpretable machine-learning framework that predicts high vs. low antibody responders from post-vaccination blood transcriptomic fold changes. It covers three HIPC / Immune Signatures Data Resource (ISDR) cohorts: influenza (n = 776), hepatitis B (n = 160) and yellow fever (n = 96). Genes are aggregated into Blood Transcriptional Modules (BTMs) with GSVA, and a random forest is trained for each pathogen. Predictions are then interpreted with bootstrapped permutation importance, surrogate decision trees, limma differential expression and a cross-pathogen concordance test.

## Repository layout

```
ImmArch/
├── config.R                 # all paths (data, pipeline outputs, figures)
├── install_packages.R       # CRAN + Bioconductor dependencies
├── R/                       # function libraries (sourced, no side effects)
│   ├── filter_by_pathogen_variance.R
│   ├── btm_gene_filtering.R
│   ├── btm_pathway_scores.R
│   ├── immport_gene_filtering.R
│   └── immport_pathway_scores.R
├── scripts/                 # run in numeric order
│   ├── 01_residualize_age_fc.R
│   ├── 02_feature_engineering.qmd
│   ├── 03_ml_hpc/           # SGE array jobs (BU SCC) + run_rank_ml.R
│   ├── 04_tripathogen_analyses.qmd
│   ├── 05_all_btms_limma_fig5c.R
│   ├── 06_power_analysis_suppfig10.R
│   └── figures/             # stand-alone figure/table scripts
└── notebooks/
    ├── exploratory/         # cohort PCA/UMAP overview (not required for results)
    └── qc/                  # responder-label consistency check
```

## Setup

1. Install R (≥ 4.4) and Quarto, then run `Rscript install_packages.R`.
2. Get the ISDR data (see **Data**) and place the derived CSVs in `data/`.
3. Paths default to `data/` and `output/` inside the repo. To use other locations, set environment variables, for example in `~/.Renviron`:

   ```
   IMMARCH_DATA_DIR=/path/to/data
   IMMARCH_GENESET_DIR=/path/to/gene_sets
   IMMARCH_PIPELINE_DIR=/path/to/fc_btm_pipeline
   IMMARCH_FIG_DIR=/path/to/figures
   ```

Open `ImmArch.Rproj` (or run from the repo root) so that `here::here()` resolves correctly.

## Pipeline

| Step | Script | What it does | Main output |
|---|---|---|---|
| 1 | `scripts/01_residualize_age_fc.R` | Regresses each gene on age (`Y ~ Age`) at baseline and post-vaccination and keeps the residuals. Then computes FC = post − baseline. | `DATA_DIR/filtered_expression_data_FC_age_residualized.csv` |
| 2 | `scripts/02_feature_engineering.qmd` | Variance filter (5% steps), then BTM genes, then BTM scores (mean / weighted / GSVA). Drops moderate responders and writes the sanitized datasets. | `PIPELINE_DIR/sanitized/FC_resid/...` |
| 3 | `scripts/03_ml_hpc/` | `make_vaccine_tsv.sh` lists the datasets. `qsub_*.qs` runs `run_rank_ml.R` on each one (glmnet, SVM-radial, RF, BART). | `PIPELINE_DIR/results/<resid>/<model>/<dataset>/` |
| 4 | `scripts/04_tripathogen_analyses.qmd` | Main analysis notebook: ROC, bootstrap importance stability, knee point, overlaps, concordance tests, heatmaps, limma, surrogate trees. | Most of Figs 3–5 and Supp Data |
| 5 | `scripts/05_all_btms_limma_fig5c.R` | limma on all predictive BTMs plus the shared/concordant volcano. | Fig 5C, Supp Data 7–9 |
| 6 | `scripts/06_power_analysis_suppfig10.R` | Gene-level vs module-level power curves. | Supp Fig 10 |

Example call for a single model (outside the scheduler):

```bash
Rscript scripts/03_ml_hpc/run_rank_ml.R \
  --file "<dataset>.csv" --model rf --response MFC_p30 --outdir out/ \
  --n_meta_cols 35 --feature_prefix "BTMgsva__" \
  --folds 10 --repeats 10 --seed 42 --test_frac 0.2 --split_seed 123 \
  --fi_method permute --fi_max_features 1000 --fi_n_permute 3
```

The response column is `maxRBA_p30` for influenza and `MFC_p30` for hepatitis B and yellow fever. Before submitting, edit the `#$ -P`, `BASEDIR` and `SCRIPT` lines in each `qsub_*.qs`. Also set the `-t` array range to match the number of rows in `vaccine_files_with_response.tsv`. `qsub_rf_immport.qs` runs the ImmPort-feature benchmark that is reported in Supp Table 2.

## Figure and table map

| Figure / table | Script |
|---|---|
| Fig 1B, Supp Fig 1 | `scripts/figures/fig1b_suppfig1_age_sex_residualization.R` |
| Fig 1C | `scripts/figures/fig1c_ab_titers_by_pathogen.R` |
| Fig 1D, Supp Fig 2 (and the study/pathogen embedding panels) | `scripts/figures/fig1d_suppfig2_fc_umap_pca.R` |
| Fig 3A–C | `scripts/figures/fig3abc_roc_curves.R` |
| Fig 3D–F, Supp Fig 4 (knee point) | `04_tripathogen_analyses.qmd`, sections *Feature Importance Stability* and *Weighted Knee Detections* |
| Fig 3G–I | Correlation matrices from `04_tripathogen_analyses.qmd`, plotted by `scripts/figures/fig3ghi_top_btm_corr_heatmaps.R` |
| Fig 4A–C, Supp Fig 7 | `04_tripathogen_analyses.qmd`, section *Decision Trees* |
| Fig 4D, Supp Fig 8A | `scripts/figures/fig4d_suppfig8_limma_volcanoes.R` (limma tables from `04_…qmd`, section *P Values*) |
| Fig 5A, Supp Fig 9 | `04_tripathogen_analyses.qmd`, sections *BTM Pathway Overlaps* and *BTM Genes Overlap* |
| Fig 5B | `04_tripathogen_analyses.qmd`, section *BTM Shared Modules* (Cohen's d, permutation test, directional concordance) |
| Fig 5C | `scripts/05_all_btms_limma_fig5c.R` |
| Supp Figs 5–6 | `04_tripathogen_analyses.qmd`, sections *BTM Module Heatmaps* and *Violin plots* |
| Supp Fig 10 | `scripts/06_power_analysis_suppfig10.R` |
| Supp Table 1 | `scripts/figures/supptable1_participant_table.R` |
| Supp Table 2 | Aggregated from step 3 outputs: `04_tripathogen_analyses.qmd`, section *Model Stats Check* |
| Supp Data 2–4, 7–9 | `04_tripathogen_analyses.qmd` (*P Values*) and `05_all_btms_limma_fig5c.R` |

Figs 1A and 2 and Supp Fig 3 are schematics and have no code.

## Data

Expression and antibody data come from the HIPC Immune Signatures Data Resource (Diray-Arce et al., *Sci Data* 2022). Raw data are **not** included in this repository. Scripts expect the following files in `DATA_DIR`:

- `filtered_expression_data_timepoint_0_with_meta.csv`: baseline VST expression plus 35 metadata columns
- `filtered_expression_data_minimum_timepoint_with_meta.csv`: earliest post-vaccination timepoint (days 1–14)
- `gene_sets/BTM_plus/BTM_Plus_Longform.csv`: BTM membership (long format)
- `gene_sets/Immport/immport_all_genes_expanded_wide.csv`: ImmPort gene list (benchmark only)

## Software

R 4.4.3 (ML on BU SCC) and R 4.5.2 (downstream analyses). Main packages: caret, randomForest, glmnet, kernlab, dbarts, pROC, PRROC, GSVA 2.4.5, limma 3.66.0, rpart 4.1.24, pvca 1.50.0, pwr 1.3-0, ggplot2 4.0.2, tidyverse 2.0.0.

The exploratory notebooks in `notebooks/` also source a public helper file: `https://raw.githubusercontent.com/sph17/helperScripts/main/R/utils.R`.

## Citation

> Hao, S. P. & Przytycki, P. F. Learned immune architectures of antibody responsiveness across vaccines. *(in preparation)*

## License

MIT. See `LICENSE`.
