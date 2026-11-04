# ImmArch

Code for **"Learned Immune Architectures of Antibody Responsiveness Across Vaccines"**.

**Author:** Stephanie P Hao (sphao@bu.edu)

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
│   ├── 00_prepare_isdr_data.R
│   ├── 01_residualize_age_fc.qmd
│   ├── 02_feature_engineering.qmd
│   ├── 03_ml_hpc/           # SGE array jobs (BU SCC) + run_rank_ml.R
│   ├── 04_tripathogen_analyses.qmd
│   ├── 05_all_btms_limma_fig5c.R
│   ├── 06_power_analysis_suppfig10.R
│   └── figures/             # stand-alone figure/table scripts
├── docs/FIGURES.md          # figure/table → script map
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
| 0 | `scripts/00_prepare_isdr_data.R` | Splits the ISDR ExpressionSet into day-0, day-3 and earliest post-vaccination tables, with the 35 metadata columns. | `DATA_DIR/filtered_expression_data_{timepoint_0,timepoint_3,minimum_timepoint}[_with_meta].csv` |
| 1 | `scripts/01_residualize_age_fc.qmd` | Regresses each gene on age (`Y ~ Age`) at baseline and post-vaccination and keeps the residuals. Then computes FC = post − baseline, with and without residualization. | `DATA_DIR/filtered_expression_data_FC_age_{residualized,notresidualized}.csv` |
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

The response column is `maxRBA_p30` for influenza and `MFC_p30` for hepatitis B and yellow fever. Before submitting, edit the `#$ -P`, `BASEDIR` and `SCRIPT` lines in each `qsub_*.qs`. Also set the `-t` array range to match the number of rows in `vaccine_files_with_response.tsv`. `qsub_rf_immport.qs` runs the same models on ImmPort-based features, which were evaluated during model development and are reported in Supp Table 2 (downstream analyses use BTM features).

## Figures

See [`docs/FIGURES.md`](docs/FIGURES.md) for which script produces each figure and table.

## Data

Expression and antibody data come from the HIPC Immune Signatures Data Resource (Diray-Arce et al., *Sci Data* 2022, https://doi.org/10.1038/s41597-022-01714-7). Raw data are **not** included in this repository.

1. Download `all_noNorm_withResponse_eset.rds` from the ISDR and place it in `DATA_DIR` (or point `IMMARCH_ESET` to it).
2. Run `scripts/00_prepare_isdr_data.R`. It writes the timepoint tables that step 1 reads:
   - `filtered_expression_data_timepoint_0_with_meta.csv`: baseline samples
   - `filtered_expression_data_minimum_timepoint_with_meta.csv`: earliest post-vaccination sample per participant

   Each table holds every sample in the eset. Metadata (35 columns) is filled only for the samples in that subset, and step 1 keeps those with `filter(!is.na(age_imputed))`.

Gene sets:

- `gene_sets/BTM_plus/BTM_Plus_Longform.csv`: BTM membership in long format. **Included in this repo**; it comes from the MIT-licensed [BTM package](https://github.com/shuzhao-li/BTM) (see `data/gene_sets/BTM_plus/README.md`).
- `gene_sets/Immport/immport_all_genes_expanded_wide.csv`: ImmPort immune gene lists (153 GO/Reactome terms). **Included in this repo**, along with the scripts that downloaded and parsed them (see `data/gene_sets/Immport/README.md`). Used for the ImmPort feature comparison in Supp Table 2; downstream analyses use BTM features.

## Software

R 4.4.3 (ML on BU SCC) and R 4.5.2 (downstream analyses). Main packages: caret, randomForest, glmnet, kernlab, dbarts, pROC, PRROC, GSVA 2.4.5, limma 3.66.0, rpart 4.1.24, pvca 1.50.0, pwr 1.3-0, ggplot2 4.0.2, tidyverse 2.0.0.

The exploratory notebooks in `notebooks/` also source a public helper file: `https://raw.githubusercontent.com/sph17/helperScripts/main/R/utils.R`.

## Citation

> Hao, S. P. & Przytycki, P. F. Learned immune architectures of antibody responsiveness across vaccines. *(in preparation)*

## License

MIT. See `LICENSE`.
