#!/usr/bin/env bash
# =============================================================================
# ImmuneArch | Rebuild the ImmPort gene-set tables from all_paths_lists.json
# Run from this folder:  bash build_immport_genesets.sh
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"

python3 make_index.py                      # 1. index JSON -> immport_gene_list_index.csv
bash download_immport_S3_only.sh           # 2. download lists -> immport_lists/*.json, immport_all_genes_long.csv
Rscript immport_genes_cleaned.R            # 3. parse -> immport_all_genes_expanded_wide.csv
