"""Export the nodes of each per-cell-type coexpression cytoscape graph to an Excel workbook.

Reads coexpression_outputs/cytoscape_<celltype>.json (skipping the leiden_*, organ_*
and all_slcs aggregate graphs), and writes one sheet per cell type listing the gene
nodes, sorted by degree (number of significant coexpression edges) so hub genes appear
first. Empty Notes / Literature columns are included for manual annotation.
"""

import json
from pathlib import Path

import pandas as pd
from openpyxl.utils import get_column_letter

SRC = Path("coexpression_outputs")
OUT = Path("coexpression_nodes_by_celltype.xlsx")

# Prefixes / names that are not individual cell types.
SKIP_PREFIXES = ("cytoscape_leiden_", "cytoscape_organ_")
SKIP_NAMES = ("cytoscape_all_slcs.json",)


def celltype_files():
    for p in sorted(SRC.glob("cytoscape_*.json")):
        if p.name in SKIP_NAMES:
            continue
        if p.name.startswith(SKIP_PREFIXES):
            continue
        yield p


def node_table(path):
    graph = json.loads(path.read_text())
    # Degree = number of edges touching each node.
    degree = {}
    for edge in graph.get("edges", []):
        d = edge["data"]
        degree[d["source"]] = degree.get(d["source"], 0) + 1
        degree[d["target"]] = degree.get(d["target"], 0) + 1

    rows = []
    for node in graph.get("nodes", []):
        gene = node["data"]["id"]
        rows.append({"Gene": gene, "Connections": degree.get(gene, 0)})

    df = pd.DataFrame(rows)
    df = df.sort_values(["Connections", "Gene"], ascending=[False, True]).reset_index(drop=True)
    df["Notes"] = ""
    df["Literature"] = ""
    return df


def excel_sheet_name(celltype, used):
    # Excel sheet names: max 31 chars, must be unique.
    name = celltype[:31]
    n = 1
    while name in used:
        suffix = f"_{n}"
        name = celltype[: 31 - len(suffix)] + suffix
        n += 1
    used.add(name)
    return name


def autosize(worksheet, df):
    for i, col in enumerate(df.columns, start=1):
        header_len = len(str(col))
        max_cell = df[col].astype(str).map(len).max() if len(df) else 0
        width = max(header_len, int(max_cell), 10) + 2
        worksheet.column_dimensions[get_column_letter(i)].width = min(width, 60)


def main():
    files = list(celltype_files())
    print(f"Found {len(files)} cell-type graphs")

    summary_rows = []
    long_rows = []
    used_names = set()

    with pd.ExcelWriter(OUT, engine="openpyxl") as writer:
        # Placeholder sheets written first so Summary/All genes land at the front.
        for path in files:
            celltype = path.stem.replace("cytoscape_", "")
            df = node_table(path)
            sheet = excel_sheet_name(celltype, used_names)
            df.to_excel(writer, sheet_name=sheet, index=False)
            autosize(writer.sheets[sheet], df)

            summary_rows.append({"Cell type": celltype, "Sheet": sheet, "Gene nodes": len(df)})
            for _, r in df.iterrows():
                long_rows.append(
                    {"Cell type": celltype, "Gene": r["Gene"], "Connections": r["Connections"]}
                )

        summary_df = pd.DataFrame(summary_rows).sort_values("Cell type").reset_index(drop=True)
        long_df = pd.DataFrame(long_rows)

        summary_df.to_excel(writer, sheet_name="Summary", index=False)
        autosize(writer.sheets["Summary"], summary_df)
        long_df.to_excel(writer, sheet_name="All genes", index=False)
        autosize(writer.sheets["All genes"], long_df)

        # Move Summary and All genes to the front.
        wb = writer.book
        order = ["Summary", "All genes"] + [s for s in used_names if s not in ("Summary", "All genes")]
        wb._sheets.sort(key=lambda ws: order.index(ws.title) if ws.title in order else 999)

    print(f"Wrote {OUT.resolve()}")
    print(f"  {len(summary_rows)} cell-type sheets + Summary + All genes")
    print(f"  {len(long_rows)} total gene rows")


if __name__ == "__main__":
    main()
