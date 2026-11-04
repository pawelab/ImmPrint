# Step 3: model training (BU SCC)

1. From the pipeline output folder, run `make_vaccine_tsv.sh` to list the datasets in `vaccine_files_with_response.tsv`.
2. Edit the `#$ -P`, `BASEDIR` and `SCRIPT` lines in each `qsub_*.qs`, and set the `-t` array range to the number of rows in the TSV.
3. Submit with `submit_qsub.sh` (glmnet, SVM-radial, RF, BART).

`qsub_rf_immport.qs` runs the same models on ImmPort-based features, which are reported in Supp Table 2. Downstream analyses use BTM features.

Example call for a single model (outside the scheduler):

```bash
Rscript scripts/03_ml_hpc/run_rank_ml.R \
  --file "<dataset>.csv" --model rf --response MFC_p30 --outdir out/ \
  --n_meta_cols 35 --feature_prefix "BTMgsva__" \
  --folds 10 --repeats 10 --seed 42 --test_frac 0.2 --split_seed 123 \
  --fi_method permute --fi_max_features 1000 --fi_n_permute 3
```

The response column is `maxRBA_p30` for influenza and `MFC_p30` for hepatitis B and yellow fever.
