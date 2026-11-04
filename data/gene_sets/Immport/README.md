# ImmPort immune gene lists

Source: [ImmPort Gene Lists](https://www.immport.org/shared/genelists) (ImmPort, https://doi.org/10.21430/9PD6-Z002). The lists were downloaded in September 2025 from `https://s3.immport.org/release/genelists/current`. That location always serves the current release, so a rebuild may give slightly different lists. The files committed here are the exact ones used in the paper.

The 153 lists are GO and Reactome immune terms (8,640 list–gene pairs, 3,118 unique genes). They were used for the ImmPort feature comparison in Supp Table 2. Downstream analyses use BTM features.

## Files

| File | What it is |
|---|---|
| `all_paths_lists.json` | ImmPort gene-list index (name, id, source, link, gene count) |
| `immport_gene_list_index.csv` | Same index as CSV |
| `immport_all_genes_long.csv` | One row per list–gene record, as downloaded (raw gene record in `gene`) |
| `immport_all_genes_expanded_wide.csv` | Parsed table used by the pipeline (`list_id`, `term_name`, `gene_symbol`, …) |

## How it was built

```bash
cd data/gene_sets/Immport
bash build_immport_genesets.sh
```

1. `make_index.py`: converts `all_paths_lists.json` to `immport_gene_list_index.csv`.
2. `download_immport_S3_only.sh`: downloads `<id>.json` for each list into `immport_lists/`, then merges them into `immport_all_genes_long.csv`. Needs python3 with pandas.
3. `immport_genes_cleaned.R`: parses each gene record (ID, symbol, name, synonyms) and writes `immport_all_genes_expanded_wide.csv`. It also writes a synonyms table and a cleaned symbol table, which are not tracked.

`filter_index_links.py` is an optional step that keeps only index rows with an id and a link. All 153 rows have both, so it changes nothing.
