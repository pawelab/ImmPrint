# Pipeline scripts

Run in numeric order. Paths come from `config.R` at the repo root.

| Step | Script | What it does | Main output |
|---|---|---|---|
| 0 | `scripts/00_prepare_isdr_data.R` | Splits the ISDR ExpressionSet into day-0, day-3 and earliest post-vaccination tables, with the 35 metadata columns. | `DATA_DIR/filtered_expression_data_{timepoint_0,timepoint_3,minimum_timepoint}[_with_meta].csv` |
| 1 | `scripts/01_residualize_age_fc.qmd` | Regresses each gene on age (`Y ~ Age`) at baseline and post-vaccination and keeps the residuals. Then computes FC = post − baseline, with and without residualization. | `DATA_DIR/filtered_expression_data_FC_age_{residualized,notresidualized}.csv` |
| 2 | `scripts/02_feature_engineering.qmd` | Variance filter (5% steps), then BTM genes, then BTM scores (mean / weighted / GSVA). Drops moderate responders and writes the sanitized datasets. | `PIPELINE_DIR/sanitized/FC_resid/...` |
| 3 | `scripts/03_list_datasets.sh`, `scripts/03_model_training.R` | Lists the datasets, then trains and evaluates each model on each dataset (glmnet, SVM-radial, RF, BART). See below. | `PIPELINE_DIR/results/<resid>/<model>/<dataset>/` |
| 4 | `scripts/04_xai_model_interpretation.qmd` | Model interpretation (XAI): held-out ROC, bootstrapped permutation importance and stability, knee point, surrogate decision trees, BTM/gene overlaps, cross-pathogen concordance tests, heatmaps and limma on top BTMs. | Most of Figs 3–5 and Supp Data |
| 5 | `scripts/05_differential_expression.R` | Differential expression analysis (limma) of all predictive BTMs, plus the shared/concordant volcano plot. | Fig 5C, Supp Data 7–9 |
| 6 | `scripts/06_power_analysis.R` | Gene-level vs module-level power curves. | Supp Fig 10 |

## Step 3: model training

1. From the pipeline output folder (`PIPELINE_DIR`), run `03_list_datasets.sh`. It writes `vaccine_files_with_response.tsv`, one row per dataset with its response column.
2. Run `03_model_training.R` once per row and model. In the paper this was run as an array job on the BU SCC (R 4.4.3).

Example for one dataset and model:

```bash
Rscript scripts/03_model_training.R \
  --file "<dataset>.csv" --model rf --response MFC_p30 --outdir out/ \
  --n_meta_cols 35 --feature_prefix "BTMgsva__" \
  --folds 10 --repeats 10 --seed 42 --test_frac 0.2 --split_seed 123 \
  --fi_method permute --fi_max_features 1000 --fi_n_permute 3
```

- `--model`: `glmnet`, `svmradial`, `rf` or `bart`
- `--response`: `maxRBA_p30` for influenza, `MFC_p30` for hepatitis B and yellow fever
- `--feature_prefix`: `BTMgsva__` for BTM features, `IMMgsva__` for the ImmPort features reported in Supp Table 2

## Figures

Figure scripts in `figures/` run after the steps above. See [`../docs/FIGURES.md`](../docs/FIGURES.md) for which script makes each figure.
