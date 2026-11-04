#!/usr/bin/env python3
# ImmuneArch | optional: keep index rows that have an id and link.
# (All 153 lists in the Sept 2025 index have both, so this is a no-op.)
# Author: Stephanie P Hao (sphao@bu.edu)
import pandas as pd
df = pd.read_csv('immport_gene_list_index.csv')
df = df[df['id'].notna() & df['link'].notna()]
df.to_csv('immport_gene_list_index_with_links.csv', index=False)
print(f"Wrote immport_gene_list_index_with_links.csv with {len(df)} rows.")
