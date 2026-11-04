# BTM_Plus gene modules

Source: [shuzhao-li/BTM](https://github.com/shuzhao-li/BTM) (Python package `BTM`, module `BTM.BTM_Plus`), MIT License, Copyright (c) Shuzhao Li.

BTM_Plus (2021) is an update of the Blood Transcription Modules from Li et al. 2014 (*Nat Immunol* 15:195). It contains 276 modules: TBA modules are removed, cell-type markers are replaced with markers merged from xCell, CellMarker and Monaco et al., and modules with more than 100 genes are excluded.

| File | Contents |
|---|---|
| `BTM_Plus.csv` | One row per module (`id`, `name`, `src`, `genes` as a list) |
| `BTM_Plus_Longform.csv` | One row per module–gene pair (5,154 rows). This is the file the pipeline reads (`R/btm_gene_filtering.R`, `R/btm_pathway_scores.R`). |

If you use these modules, cite Li et al. 2014 and the BTM repository.
