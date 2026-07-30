"""
run_slc_tf_lookup.py
--------------------
Runs tf_lookup.py on all SLC genes from your annotation CSV and appends
TF results as new columns to that same table, saving an enriched CSV.

Output columns added:
    ensembl_id              Ensembl gene ID (from Ensembl REST, as confirmation)
    tf_aliases              known gene symbol aliases
    n_small_scale_TFs       count of high-confidence TFs
    n_large_scale_TFs       count of ChIP-seq TFs
    n_overlap_TFs           count of TFs with evidence in both tiers
    small_scale_TFs         semicolon-separated TF names (small-scale)
    large_scale_TFs         semicolon-separated TF names (large-scale)
    overlap_TFs             semicolon-separated TF names (both tiers)
    small_scale_sources     semicolon-separated source DBs for small-scale TFs
    large_scale_sources     semicolon-separated source DBs for large-scale TFs
    tf_lookup_note          any warnings (e.g. alias used, gene not found)

Place this file in the same folder as tf_lookup.py and the TFLink TSV.
Run with: python run_slc_tf_lookup.py
"""

import pandas as pd
import json
import time
from pathlib import Path

from tflookup import lookup_tfs, check_tflink_file

# ─── Configuration ────────────────────────────────────────────────────────────

SLC_CSV    = Path("C:/Users/maria/Downloads/SLC_annotation_short.csv")
OUTPUT_CSV = Path("C:/Users/maria/Downloads/SLC_annotation_with_TFs_short.csv")
OUTPUT_DIR = Path("tf_results")   # individual per-gene JSON/TSV files still saved here

# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    check_tflink_file()
    OUTPUT_DIR.mkdir(exist_ok=True)

    # Load SLC annotation table
    slc_df = pd.read_csv(SLC_CSV, skiprows=1)
    print(f"Loaded {len(slc_df)} rows from {SLC_CSV.name}")
    print(f"Columns: {list(slc_df.columns)}")

    # Initialise new columns with empty defaults
    new_cols = [
        "ensembl_id", "tf_aliases",
        "n_small_scale_TFs", "n_large_scale_TFs", "n_overlap_TFs",
        "small_scale_TFs", "large_scale_TFs", "overlap_TFs",
        "small_scale_sources", "large_scale_sources",
        "tf_lookup_note",
    ]
    for col in new_cols:
        slc_df[col] = ""

    all_results = {}

    for idx, row in slc_df.iterrows():
        gene = str(row.get("HGNC symbol", "")).strip()
        if not gene or gene.lower() == "nan":
            slc_df.at[idx, "tf_lookup_note"] = "no gene symbol"
            continue

        i = idx + 1
        print(f"\n[{i}/{len(slc_df)}] {gene}")

        try:
            result = lookup_tfs(gene)
            all_results[gene] = result

            if "error" in result:
                slc_df.at[idx, "tf_lookup_note"] = f"ERROR: {result['error']}"
                continue

            gene_meta = result.get("gene", {})
            small     = result.get("small_scale_TFs", [])
            large     = result.get("large_scale_TFs", [])
            overlap   = result.get("overlap", [])

            # Note if a different symbol was used to find results
            symbol_used = result.get("tflink_symbols_used", gene)
            note = ""
            if symbol_used != gene_meta.get("canonical_symbol", gene):
                note = f"TFLink queried as '{symbol_used}'"
            canonical = gene_meta.get("canonical_symbol", gene)
            if canonical != gene:
                note = (note + f"; canonical symbol is '{canonical}'" ).lstrip("; ")

            # Aggregate source DBs across all TFs in each tier
            small_sources = sorted(set(
                db for tf in small for db in tf.get("source_dbs", [])
            ))
            large_sources = sorted(set(
                db for tf in large for db in tf.get("source_dbs", [])
            ))

            slc_df.at[idx, "ensembl_id"]          = gene_meta.get("ensembl_id", "")
            slc_df.at[idx, "tf_aliases"]           = ";".join(gene_meta.get("aliases", []))
            slc_df.at[idx, "n_small_scale_TFs"]    = len(small)
            slc_df.at[idx, "n_large_scale_TFs"]    = len(large)
            slc_df.at[idx, "n_overlap_TFs"]        = len(overlap)
            slc_df.at[idx, "small_scale_TFs"]      = ";".join(tf["tf_name"] for tf in small)
            slc_df.at[idx, "large_scale_TFs"]      = ";".join(tf["tf_name"] for tf in large)
            slc_df.at[idx, "overlap_TFs"]          = ";".join(overlap)
            slc_df.at[idx, "small_scale_sources"]  = ";".join(small_sources)
            slc_df.at[idx, "large_scale_sources"]  = ";".join(large_sources)
            slc_df.at[idx, "tf_lookup_note"]       = note

            # Also save individual JSON for each gene
            out_json = OUTPUT_DIR / f"{canonical}_tf_results.json"
            with open(out_json, "w") as f:
                json.dump(result, f, indent=2)

        except Exception as e:
            print(f"  FAILED: {e}")
            slc_df.at[idx, "tf_lookup_note"] = f"EXCEPTION: {e}"

        time.sleep(0.3)

    # Save enriched CSV
    slc_df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nSaved enriched CSV -> {OUTPUT_CSV}")

    # Save combined JSON too
    combined = OUTPUT_DIR / "all_slc_tf_results.json"
    with open(combined, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"Saved combined JSON -> {combined}")

    # Quick summary stats
    n_any    = (slc_df["n_small_scale_TFs"].astype(str).str.strip() != "").sum()
    n_small  = (pd.to_numeric(slc_df["n_small_scale_TFs"], errors="coerce") > 0).sum()
    n_large  = (pd.to_numeric(slc_df["n_large_scale_TFs"], errors="coerce") > 0).sum()
    n_errors = slc_df["tf_lookup_note"].str.startswith("ERROR", na=False).sum()
    print(f"\n--- Summary ---")
    print(f"  Genes with any small-scale TFs : {n_small}")
    print(f"  Genes with any large-scale TFs : {n_large}")
    print(f"  Lookup errors                  : {n_errors}")
    print(f"  Total genes processed          : {len(slc_df)}")
    print("\nDone.")


if __name__ == "__main__":
    main()