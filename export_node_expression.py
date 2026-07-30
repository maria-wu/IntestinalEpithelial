"""
Export per-network SLC expression for sizing the coexpression network bubbles.

Each coexpression network in the React app (my-app-2) is one cell type, one
leiden cluster, or "all_slcs". This writes a single JSON keyed by that dataset
key -> { gene: mean_expression }, so the app can size each node by how strongly
the gene is expressed in that group (more expression -> bigger node).

Per-group mean_expression for the cell-type and leiden networks already exists
in coexpression_outputs/expression_*.csv (written by coexpression.ipynb), so we
just read those. "all_slcs" has no csv, so we compute its mean over all cells
straight from the h5ad.
"""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parent
OUTPUTS = ROOT / "coexpression_outputs"
H5AD = ROOT / "slcs_only_adata_20262702.h5ad"
# Write next to the app's other imported json so App.js can import it directly.
OUT_JSON = ROOT / "my-app-2" / "src" / "node_expression.json"

# The dataset keys the app actually loads (one per cytoscape_*.json it bundles).
APP_KEYS = sorted(
    p.name[len("cytoscape_"):-len(".json")]
    for p in (ROOT / "my-app-2" / "src" / "coexpression_outputs").glob("cytoscape_*.json")
)


def expression_from_csv(key: str) -> dict:
    """{gene: mean_expression} from coexpression_outputs/expression_<key>.csv."""
    df = pd.read_csv(OUTPUTS / f"expression_{key}.csv", index_col=0)
    return {gene: float(v) for gene, v in df["mean_expression"].items()}


def all_slcs_expression() -> dict:
    """Mean expression per gene over every cell in the h5ad."""
    import anndata as ad

    adata = ad.read_h5ad(H5AD)
    means = adata.to_df().mean()  # mean over cells, per gene (var_names)
    return {gene: float(v) for gene, v in means.items()}


def main() -> None:
    node_expression = {}
    for key in APP_KEYS:
        if key == "all_slcs":
            node_expression[key] = all_slcs_expression()
        else:
            node_expression[key] = expression_from_csv(key)
        print(f"{key}: {len(node_expression[key])} genes")

    OUT_JSON.write_text(json.dumps(node_expression))
    print(f"\nWrote {OUT_JSON} ({OUT_JSON.stat().st_size:,} bytes, {len(node_expression)} datasets)")


if __name__ == "__main__":
    main()
