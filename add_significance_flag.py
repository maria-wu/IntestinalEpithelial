"""
Annotate the OLD coexpression outputs (full-data Spearman) with the significance
verdict from the null-permutation run, without recomputing anything.

The null run (coexpression_outputs/null_perm/) already scored every gene pair.
We keep the old full-data Spearman `correlation`/`pval` and merge on:
  - cell type: new keeps '/', old files use '_'  -> normalize with replace('/','_')
  - gene pair: order isn't guaranteed equal      -> match as frozenset({g1, g2})

Flag definition (chosen deliberately):
    significant = (q_pool_z < 0.05) AND (co_detected >= 10)
Every old |r|>0.3 pair passes FDR (q_pool_z < 0.05 is universally true here), so
the *only* discriminator is the co-detection quality guard: we drop edges whose
correlation rests on fewer than 10 cells where BOTH genes are expressed. We do
NOT re-threshold on the subsampled |r| (that's what pairs_significant_pool.csv
does); the old full-data correlation is kept as the effect size. This differs
from raw pool membership by 68 boundary edges (subsampling noise near r=0.3).

`co_detected` and `q_pool_z` are written alongside so a `significant == False`
next to a tiny q is self-explanatory (it was the co-detection guard).

Writes, in place:
  - coexpression_outputs/pairs_<celltype>.csv          + significant, q_pool_z, co_detected
  - coexpression_outputs/cytoscape_<celltype>.json     edge.data + same three
  - my-app-2/src/coexpression_outputs/cytoscape_*.json  (the copies the app renders)

leiden_* / organ_* / all_slcs have no per-cell-type null run, so they're skipped.
Idempotent: existing significant/q_pool_z/co_detected are overwritten cleanly.
"""
import glob
import json
import os

import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "coexpression_outputs")
NULL = os.path.join(OUT, "null_perm")
APP_CYTO = os.path.join(ROOT, "my-app-2", "src", "coexpression_outputs")


def norm_ct(name: str) -> str:
    return name.replace("/", "_")


def pair_key(ct_key: str, g1: str, g2: str):
    return (ct_key, frozenset({g1, g2}))


Q_THRESH = 0.05
MIN_CODETECT = 10

# ---- build lookups from the null run's full tested pool ------------------
# Every old pair is present here, with its continuous q and co-detection count.
full = pd.read_csv(
    os.path.join(NULL, "pairs_pooled_bh.csv"),
    usecols=["cell_type", "gene1", "gene2", "q_pool_z", "co_detected"],
)
# key -> (q_pool_z, co_detected)
stats = {
    pair_key(norm_ct(r.cell_type), r.gene1, r.gene2): (float(r.q_pool_z), int(r.co_detected))
    for r in full.itertuples()
}
CELL_TYPES = {ct for ct, _ in stats}


def verdict(key):
    """(significant, q_pool_z, co_detected) for a pair key; Nones if untested."""
    if key not in stats:
        return False, None, None
    q, cod = stats[key]
    return bool(q < Q_THRESH and cod >= MIN_CODETECT), q, cod


print(f"{len(stats)} tested pairs, {len(CELL_TYPES)} cell types "
      f"(flag = q_pool_z < {Q_THRESH} & co_detected >= {MIN_CODETECT})")


def annotate_pairs_csv(path: str) -> None:
    ct_key = os.path.basename(path)[len("pairs_"):-len(".csv")]
    if ct_key not in CELL_TYPES:
        return  # leiden_/organ_/other: no per-cell-type null run
    df = pd.read_csv(path)
    if "gene1" not in df.columns:
        return
    v = [verdict(pair_key(ct_key, a, b)) for a, b in zip(df.gene1, df.gene2)]
    df["significant"] = [x[0] for x in v]
    df["q_pool_z"] = [x[1] for x in v]
    df["co_detected"] = [x[2] for x in v]
    df.to_csv(path, index=False)
    n_sig = int(df["significant"].sum())
    print(f"  pairs {ct_key:28} {len(df):5} edges, {n_sig:5} significant")


def annotate_cytoscape(path: str) -> None:
    ct_key = os.path.basename(path)[len("cytoscape_"):-len(".json")]
    if ct_key not in CELL_TYPES:
        return  # all_slcs / leiden_*: leave untouched (no null run)
    with open(path) as f:
        cyto = json.load(f)
    n_sig = 0
    for edge in cyto["edges"]:
        d = edge["data"]
        sig, q, cod = verdict(pair_key(ct_key, d["source"], d["target"]))
        d["significant"] = sig
        d["q_pool_z"] = q
        d["co_detected"] = cod
        n_sig += sig
    with open(path, "w") as f:
        json.dump(cyto, f)
    loc = "app" if APP_CYTO in path else "root"
    print(f"  cyto[{loc}] {ct_key:24} {len(cyto['edges']):5} edges, {n_sig:5} significant")


def main() -> None:
    print("\n== pairs_*.csv ==")
    for p in sorted(glob.glob(os.path.join(OUT, "pairs_*.csv"))):
        annotate_pairs_csv(p)

    print("\n== cytoscape_*.json (root + app copies) ==")
    for base in (OUT, APP_CYTO):
        for p in sorted(glob.glob(os.path.join(base, "cytoscape_*.json"))):
            annotate_cytoscape(p)


if __name__ == "__main__":
    main()
