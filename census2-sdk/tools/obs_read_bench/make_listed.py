"""Write stores.txt and listed.json, the inputs of run.py, from a Census 2 catalog.

    python make_listed.py CATALOG.parquet [N | DATASETS.txt]

stores.txt holds the `store_uri` of each dataset of the catalog. With N, it holds the N datasets with the
fewest cells. With a file of `dataset_id` values (one on each line), it holds those datasets.

listed.json holds, for each store, the sorted category list of each `obs` column that the catalog records.
Only the `sdk` set of run.py uses listed.json. Its codes-only read takes the categories from this file
and reads only the codes from the store.

The script writes the two files into the current directory.
"""

import json
import sys

import numpy as np
import pandas as pd

# The catalog records the value set of each dataset for these `obs` columns.
PAIRS = (
    "assay",
    "cell_type",
    "development_stage",
    "disease",
    "self_reported_ethnicity",
    "sex",
    "tissue",
    "tissue_general",
)
LISTED = tuple(c for p in PAIRS for c in (p, f"{p}_ontology_term_id")) + (
    "suspension_type",
    "tissue_type",
)

frame = pd.read_parquet(sys.argv[1]).sort_values("n_obs")
pick = sys.argv[2] if len(sys.argv) > 2 else None
if pick and pick.isdigit():
    frame = frame.head(int(pick))
elif pick:
    with open(pick) as f:
        wanted = {ln.strip() for ln in f if ln.strip()}
    frame = frame[frame["dataset_id"].astype(str).isin(wanted)]
    missing = sorted(wanted - set(frame["dataset_id"].astype(str)))
    if missing:
        raise SystemExit(f"the catalog lacks {len(missing)} of the datasets: {missing}")
rows = frame.to_dict("records")
out = {
    str(r["store_uri"]): {
        n: sorted(str(v) for v in r[n]) for n in LISTED if np.ndim(r.get(n)) == 1
    }
    for r in rows
}
with open("stores.txt", "w") as f:
    f.write("".join(u + "\n" for u in out))
with open("listed.json", "w") as f:
    json.dump(out, f)
print(len(out), "stores,", sum(int(r["n_obs"]) for r in rows), "cells")
