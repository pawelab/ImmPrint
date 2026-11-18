# Pipeline scripts

Run in numeric order. Paths come from `config.R` at the repo root.

| Script | What it does |
|---|---|
| `00_prepare_isdr_data.R` | Split ISDR eset into timepoint tables |
| `01_residualize_age_fc.qmd` | Age residualization and fold change |
| `02_feature_engineering.qmd` | Variance filter → BTM genes → GSVA scores |
| `03_list_datasets.sh` | List datasets for training |
| `03_model_training.R` | Train and evaluate models (see below) |
| `04_xai_model_interpretation.qmd` | Feature importance, surrogate trees, concordance |
| `05_differential_expression.R` | limma on all predictive BTMs |
| `06_power_analysis.R` | Gene- vs module-level power curves |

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
