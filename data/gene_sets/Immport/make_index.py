#!/usr/bin/env python3
# ImmuneArch | ImmPort gene lists, step 1: index JSON -> CSV
# all_paths_lists.json (ImmPort gene-list index) -> immport_gene_list_index.csv
# Author: Stephanie P Hao (sphao@bu.edu)
import csv, json

lists = json.load(open("all_paths_lists.json"))
cols = ["name", "id", "source", "link", "count"]
with open("immport_gene_list_index.csv", "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(cols)
    for x in lists:
        w.writerow([x.get(k, "") for k in cols])
print(f"Wrote immport_gene_list_index.csv with {len(lists)} lists.")
