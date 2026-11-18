#!/usr/bin/env bash
# =============================================================================
# ImmPrint | Step 3a: list the datasets to train on
# Run from PIPELINE_DIR. Writes vaccine_files_with_response.tsv
# (dataset path + response column) for 03_model_training.R.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================
set -euo pipefail

base="$(pwd -P)"
out="vaccine_files_with_response.tsv"
echo -e "path\tresponse" > "$out"

find sanitized/FC_resid \
  \( -path "*/var_filtered/*" -o -path "*/btm_genes/*" -o -path "*/btm_pathways/*" \) \
  -type f -name "*.csv" \
| grep -E '/(Influenza|Hepatitis B|Yellow Fever)/' \
| grep -E '_meta_filtered_top[0-9]+expr' \
| grep -v 'BTMsummary' \
| while IFS= read -r p; do
    fp="${base}/${p}"
    if [[ "$p" == *"/Influenza/"* ]]; then
      response="maxRBA_p30"
    else
      response="MFC_p30"
    fi
    printf "%s\t%s\n" "$fp" "$response"
  done >> "$out"
