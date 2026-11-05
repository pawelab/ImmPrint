# Pipeline scripts

Run in numeric order. Paths come from `config.R` at the repo root.

| Step | Script | What it does | Main output |
|---|---|---|---|
| 0 | `scripts/00_prepare_isdr_data.R` | Splits the ISDR ExpressionSet into day-0, day-3 and earliest post-vaccination tables, with the 35 metadata columns. | `DATA_DIR/filtered_expression_data_{timepoint_0,timepoint_3,minimum_timepoint}[_with_meta].csv` |
| 1 | `scripts/01_residualize_age_fc.qmd` | Regresses each gene on age (`Y ~ Age`) at baseline and post-vaccination and keeps the residuals. Then computes FC = post − baseline, with and without residualization. | `DATA_DIR/filtered_expression_data_FC_age_{residualized,notresidualized}.csv` |
| 2 | `scripts/02_feature_engineering.qmd` | Variance filter (5% steps), then BTM genes, then BTM scores (mean / weighted / GSVA). Drops moderate responders and writes the sanitized datasets. | `PIPELINE_DIR/sanitized/FC_resid/...` |
| 3 | `scripts/03_ml_hpc/` | `make_vaccine_tsv.sh` lists the datasets. `qsub_*.qs` runs `run_rank_ml.R` on each one (glmnet, SVM-radial, RF, BART). | `PIPELINE_DIR/results/<resid>/<model>/<dataset>/` |
| 4 | `scripts/04_xai_model_interpretation.qmd` | Model interpretation (XAI): held-out ROC, bootstrapped permutation importance and stability, knee point, surrogate decision trees, BTM/gene overlaps, cross-pathogen concordance tests, heatmaps and limma on top BTMs. | Most of Figs 3–5 and Supp Data |
| 5 | `scripts/05_differential_expression.R` | Differential expression analysis (limma) of all predictive BTMs, plus the shared/concordant volcano plot. | Fig 5C, Supp Data 7–9 |
| 6 | `scripts/06_power_analysis.R` | Gene-level vs module-level power curves. | Supp Fig 10 |

Figure scripts in `figures/` run after the steps above. See [`../docs/FIGURES.md`](../docs/FIGURES.md) for which script makes each figure.
