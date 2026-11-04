#!/usr/bin/env bash
# =============================================================================
# ImmuneArch | ImmPort gene lists, step 2: download each list and merge
# Fetches <id>.json for every list in immport_gene_list_index.csv from
# https://s3.immport.org/release/genelists/current and writes
# immport_all_genes_long.csv (list_id, list_name, source, gene).
# Run from data/gene_sets/Immport/. Requires python3 + pandas.
# Author: Stephanie P Hao (sphao@bu.edu)
# =============================================================================
set -euo pipefail

OUTDIR="${1:-immport_lists}"
INDEX="immport_gene_list_index.csv"
BASE="https://s3.immport.org/release/genelists/current"
mkdir -p "$OUTDIR"

python3 - <<'PYCODE' "$OUTDIR" "$INDEX" "$BASE"
import os, sys, pandas as pd, urllib.request, urllib.parse

outdir, index_csv, base = sys.argv[1], sys.argv[2], sys.argv[3]
df = pd.read_csv(index_csv)

def host(url):
    try:
        return urllib.parse.urlparse(url).netloc.lower()
    except:
        return ""

def fetch(url, path):
    try:
        with urllib.request.urlopen(url, timeout=30) as r:
            data = r.read()
        with open(path, "wb") as f:
            f.write(data)
        print(f"OK   {url}")
        return True
    except Exception as e:
        print(f"WARN {url} -> {e}", file=sys.stderr)
        return False

for _, row in df.iterrows():
    id_ = str(row.get("id", "")).strip()
    link = str(row.get("link", "")).strip()
    if not id_ or id_ == "nan":
        continue

    # Output file
    fname = id_.replace(":", "%3A") + ".json"
    path = os.path.join(outdir, fname)

    # 1) If link is S3, try it first
    if link and link != "nan" and host(link) == "s3.immport.org":
        if fetch(link, path):
            continue
        # fall through to constructed URLs

    # 2) Construct S3 URLs from id (GO:..., R-HSA-..., etc.)
    url1 = f"{base}/{id_}.json"                 # raw colon
    url2 = f"{base}/{id_.replace(':','%3A')}.json"  # encoded colon
    if fetch(url1, path):
        continue
    if fetch(url2, path):
        continue

    # 3) If neither S3 path worked, skip (likely AmiGO/Reactome HTML or out of scope)
    print(f"SKIP {id_} (not available via ImmPort S3)")
PYCODE

echo "Merging into immport_all_genes_long.csv ..."
python3 - << 'PYCODE' "$OUTDIR"
import os, sys, json, csv, glob

outdir = sys.argv[1]
out_csv = "immport_all_genes_long.csv"
fields = ["list_id","list_name","source","gene"]

with open(out_csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    for fp in glob.glob(os.path.join(outdir, "*.json")):
        try:
            obj = json.load(open(fp))
        except Exception as e:
            print(f"WARN parse {fp}: {e}", file=sys.stderr); continue
        gid = obj.get("id"); gname = obj.get("name"); gsrc = obj.get("source")
        genes = obj.get("genes"); members = obj.get("members")
        if isinstance(genes, list):
            for g in genes:
                w.writerow({"list_id": gid, "list_name": gname, "source": gsrc, "gene": g})
        elif isinstance(members, list):
            for m in members:
                sym = m.get("symbol") or m.get("geneSymbol") or m.get("gene") or m.get("GeneSymbol")
                if sym: w.writerow({"list_id": gid, "list_name": gname, "source": gsrc, "gene": sym})
        else:
            pass
print(f"Wrote {out_csv}")
PYCODE
