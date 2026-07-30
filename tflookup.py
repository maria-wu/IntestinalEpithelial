"""
tf_lookup.py
------------
Look up transcription factors (TFs) targeting a given human gene using the
TFLink bulk interaction table.

SETUP (one-time):
    1. Go to https://tflink.net/download/
    2. Download: TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv
    3. Place it in the same directory as this script (or set TFLINK_FILE below)

The table has these key columns:
    Name.TF              - TF gene symbol
    Name.Target          - target gene symbol
    Detection.method     - experimental method
    Pubmed.ID            - supporting publication
    Organism             - species
    Source.database      - which of the 10 source DBs (GTRD, JASPAR, TRRUST, etc.)
    Small-scale.evidence - "Yes" = high-confidence (EMSA, reporter, etc.)
                          "No"  = large-scale (ChIP-seq, etc.)

Usage:
    python tf_lookup.py SLC25A6
    python tf_lookup.py ENSG00000169100          # Ensembl ID also works
    python tf_lookup.py SLC25A6 SLC2A1 SLC5A1    # multiple genes at once

Outputs per gene:
    <GENE>_tf_results.json   full structured result
    <GENE>_tf_results.tsv    two-column table: small-scale | large-scale TFs
"""

import sys
import json
import re
import csv
import time
import requests
from pathlib import Path

# ─── Configuration ────────────────────────────────────────────────────────────

# Path to the downloaded TFLink bulk file — edit if stored elsewhere
TFLINK_FILE = Path("C:/Users/maria/Downloads/TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv/TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv")

ENSEMBL_API = "https://rest.ensembl.org"

# ─── Gene resolution via Ensembl ─────────────────────────────────────────────

def resolve_gene(query: str) -> dict:
    """
    Accepts a gene symbol OR Ensembl ID (ENSG...).
    Returns canonical symbol, Ensembl ID, and known aliases.
    Raises ValueError if the gene can't be found.
    """
    query = query.strip()
    headers = {"Content-Type": "application/json"}
    is_ensembl = bool(re.match(r"^ENSG\d+", query, re.IGNORECASE))

    url = (f"{ENSEMBL_API}/lookup/id/{query}" if is_ensembl
           else f"{ENSEMBL_API}/lookup/symbol/homo_sapiens/{query}")

    resp = requests.get(url, params={"expand": 0}, headers=headers, timeout=30)

    if resp.status_code in (400, 404) and not is_ensembl:
        print(f"  [Ensembl] '{query}' not found as primary symbol, searching aliases ...")
        return _resolve_via_xref(query)

    resp.raise_for_status()
    data = resp.json()

    ensembl_id    = data.get("id", "")
    canonical_sym = data.get("display_name", query)
    description   = data.get("description", "")

    aliases = _get_aliases(ensembl_id)

    return {
        "input":            query,
        "ensembl_id":       ensembl_id,
        "canonical_symbol": canonical_sym,
        "aliases":          aliases,
        "description":      description,
    }


def _resolve_via_xref(query: str) -> dict:
    """Fallback: find gene via Ensembl xref search (catches aliases/old names)."""
    headers = {"Content-Type": "application/json"}
    resp = requests.get(
        f"{ENSEMBL_API}/xrefs/symbol/homo_sapiens/{query}",
        params={"object_type": "gene"}, headers=headers, timeout=30
    )
    resp.raise_for_status()
    hits = [h for h in resp.json() if h.get("type", "").lower() == "gene"]
    if not hits:
        raise ValueError(
            f"Could not resolve '{query}' via Ensembl. "
            "Check the symbol or use the Ensembl ID (ENSG...)."
        )
    result = resolve_gene(hits[0]["id"])
    result["input"] = query
    return result


def _get_aliases(ensembl_id: str) -> list:
    """Fetch HGNC synonyms from Ensembl xrefs."""
    headers = {"Content-Type": "application/json"}
    try:
        resp = requests.get(
            f"{ENSEMBL_API}/xrefs/id/{ensembl_id}",
            params={"external_db": "HGNC", "all_levels": 1},
            headers=headers, timeout=30
        )
        resp.raise_for_status()
        synonyms = []
        for xref in resp.json():
            synonyms.extend(xref.get("synonyms", []))
        return sorted(set(synonyms))
    except Exception:
        return []


# ─── TFLink local file query ──────────────────────────────────────────────────

def check_tflink_file():
    """Verify the TFLink file exists and give a clear error if not."""
    if not TFLINK_FILE.exists():
        print(f"\nERROR: TFLink file not found at '{TFLINK_FILE}'")
        print("\nTo fix this:")
        print("  1. Go to https://tflink.net/download/")
        print("  2. Download: TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv")
        print(f"  3. Place it at: {TFLINK_FILE.resolve()}")
        print("     (or edit the TFLINK_FILE path at the top of this script)")
        sys.exit(1)


def query_tflink(gene_info: dict) -> tuple:
    """
    Scan the local TFLink TSV for all TF interactions targeting this gene.
    Tries canonical symbol first, then aliases one by one until hits are found.
    Returns (rows, symbol_used).
    """
    candidates = [gene_info["canonical_symbol"]] + gene_info.get("aliases", [])
    seen = set()
    unique = []
    for c in candidates:
        if c.upper() not in seen:
            seen.add(c.upper())
            unique.append(c)

    for symbol in unique:
        rows = _scan_tflink(symbol)
        if rows:
            if symbol != gene_info["canonical_symbol"]:
                print(f"  [TFLink] Found hits using alias '{symbol}'")
            return rows, symbol
        print(f"  [TFLink] No hits for '{symbol}'" +
              (" (trying aliases...)" if symbol == unique[0] and len(unique) > 1 else ""))

    return [], unique[0]


def _scan_tflink(target_symbol: str) -> list:
    """Read through the TFLink TSV and collect rows where Name.Target matches."""
    target_upper = target_symbol.upper()
    rows = []
    with open(TFLINK_FILE, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row.get("Name.Target", "").strip().upper() == target_upper:
                rows.append(row)
    return rows


# ─── Result assembly ──────────────────────────────────────────────────────────

def deduplicate_tfs(raw_rows: list) -> list:
    """
    Collapse multiple rows for the same TF into one entry,
    aggregating source databases, methods, and publication IDs.
    Returns a list sorted by TF name.
    """
    by_name = {}
    for row in raw_rows:
        name = row.get("Name.TF", "").strip()
        if not name or name == "-":
            continue
        if name not in by_name:
            by_name[name] = {
                "tf_name":       name,
                "source_dbs":    set(),
                "methods":       set(),
                "pubmed_ids":    set(),
                "n_interactions": 0,
            }
        src = row.get("Source.database", "").strip()
        mth = row.get("Detection.method", "").strip()
        pub = row.get("Pubmed.ID", "").strip()
        if src:
            by_name[name]["source_dbs"].add(src)
        if mth:
            by_name[name]["methods"].add(mth)
        if pub and pub != "-":
            by_name[name]["pubmed_ids"].add(pub)
        by_name[name]["n_interactions"] += 1

    result = []
    for entry in by_name.values():
        entry["source_dbs"] = sorted(entry["source_dbs"])
        entry["methods"]    = sorted(entry["methods"])
        entry["pubmed_ids"] = sorted(entry["pubmed_ids"])
        result.append(entry)

    return sorted(result, key=lambda x: x["tf_name"])


def lookup_tfs(query: str) -> dict:
    """Main entry point. Returns the full result dictionary for one gene."""
    query = query.strip()
    print(f"\n{'='*65}")
    print(f"Query: {query}")
    print(f"{'='*65}")

    # Resolve gene identity
    print(f"\n[1/2] Resolving gene identity via Ensembl ...")
    try:
        gene_info = resolve_gene(query)
    except Exception as e:
        print(f"  ERROR: {e}")
        return {"query": query, "error": str(e)}

    canonical  = gene_info["canonical_symbol"]
    ensembl_id = gene_info["ensembl_id"]
    aliases    = gene_info["aliases"]

    print(f"  Canonical symbol : {canonical}")
    print(f"  Ensembl ID       : {ensembl_id}")
    print(f"  Aliases          : {', '.join(aliases) if aliases else 'none'}")
    desc = gene_info.get("description", "")
    print(f"  Description      : {desc[:80]}{'...' if len(desc) > 80 else ''}")

    if query.upper() != canonical.upper() and not query.upper().startswith("ENSG"):
        print(f"  NOTE: '{query}' resolved to canonical symbol '{canonical}'")

    time.sleep(0.3)  # be polite to Ensembl

    # Query TFLink
    print(f"\n[2/2] Scanning TFLink for TF interactions ...")
    raw_rows, symbol_used = query_tflink(gene_info)

    # Split by evidence tier
    small_rows = [r for r in raw_rows if r.get("Small-scale.evidence", "").strip() == "Yes"]
    large_rows = [r for r in raw_rows if r.get("Small-scale.evidence", "").strip() != "Yes"]

    small_tfs = deduplicate_tfs(small_rows)
    large_tfs = deduplicate_tfs(large_rows)

    small_names = [tf["tf_name"] for tf in small_tfs]
    large_names = [tf["tf_name"] for tf in large_tfs]
    overlap     = sorted(set(small_names) & set(large_names))

    print(f"  -> {len(small_tfs)} unique TFs  (small-scale: EMSA, reporter assays, etc.)")
    print(f"  -> {len(large_tfs)} unique TFs  (large-scale: ChIP-seq, etc.)")
    print(f"  -> {len(overlap)} TFs with evidence in both tiers")

    return {
        "query": query,
        "gene": {
            "canonical_symbol": canonical,
            "ensembl_id":       ensembl_id,
            "aliases":          aliases,
            "description":      gene_info.get("description", ""),
        },
        "tflink_symbols_used":   symbol_used,  # comma-separated if multiple aliases had hits
        "small_scale_TFs":       small_tfs,
        "large_scale_TFs":       large_tfs,
        "small_scale_TF_names":  small_names,
        "large_scale_TF_names":  large_names,
        "overlap":               overlap,
        "metadata": {
            "source":         "TFLink v1.0 (aggregates: JASPAR, GTRD, ReMap, TRRUST, "
                              "DoRothEA, ORegAnno, HTRIdb, TRED, REDfly, Yeastract)",
            "n_raw_rows":     len(raw_rows),
            "tflink_file":    str(TFLINK_FILE),
        }
    }


# ─── Output ───────────────────────────────────────────────────────────────────

def save_json(result: dict, outdir: Path = Path(".")):
    gene = result.get("gene", {}).get("canonical_symbol", result.get("query", "unknown"))
    path = outdir / f"{gene}_tf_results.json"
    with open(path, "w") as f:
        json.dump(result, f, indent=2)
    print(f"\n  Saved JSON -> {path}")


def save_tsv(result: dict, outdir: Path = Path(".")):
    """
    Two-column TSV: small-scale TFs | large-scale TFs.
    Each row: TF_name (source_dbs) in each column.
    TFs appearing in both tiers are starred (*).
    """
    gene      = result.get("gene", {}).get("canonical_symbol", result.get("query", "unknown"))
    path      = outdir / f"{gene}_tf_results.tsv"
    meta      = result.get("gene", {})
    ov_set    = set(result.get("overlap", []))
    small     = result.get("small_scale_TFs", [])
    large     = result.get("large_scale_TFs", [])
    max_len   = max(len(small), len(large), 1)

    small_pad = small + [{}] * (max_len - len(small))
    large_pad = large + [{}] * (max_len - len(large))

    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([
            "# Gene:", meta.get("canonical_symbol", gene),
            f"Ensembl: {meta.get('ensembl_id', '')}",
            f"Aliases: {', '.join(meta.get('aliases', []))}",
        ])
        writer.writerow([
            f"{gene}_small_scale_TF  [high-confidence]",
            "source_db(s)",
            f"{gene}_large_scale_TF  [ChIP-seq/high-throughput]",
            "source_db(s)",
            "in_both_tiers",
        ])
        for s, l in zip(small_pad, large_pad):
            s_name = s.get("tf_name", "")
            l_name = l.get("tf_name", "")
            s_src  = "|".join(s.get("source_dbs", []))
            l_src  = "|".join(l.get("source_dbs", []))
            writer.writerow([
                f"{s_name}*" if s_name in ov_set else s_name,
                s_src,
                f"{l_name}*" if l_name in ov_set else l_name,
                l_src,
                "YES" if (s_name in ov_set or l_name in ov_set) and (s_name or l_name) else "",
            ])

    print(f"  Saved TSV  -> {path}  (* = appears in both tiers)")


def print_summary(result: dict):
    if "error" in result:
        print(f"\n  ERROR: {result['error']}")
        return

    meta     = result.get("gene", {})
    gene     = meta.get("canonical_symbol", result.get("query"))
    small    = result.get("small_scale_TF_names", [])
    large    = result.get("large_scale_TF_names", [])
    overlap  = result.get("overlap", [])
    ov_set   = set(overlap)
    s_detail = {tf["tf_name"]: tf for tf in result.get("small_scale_TFs", [])}
    l_detail = {tf["tf_name"]: tf for tf in result.get("large_scale_TFs", [])}

    print(f"\n{'─'*65}")
    print(f"Summary for {gene}  [{meta.get('ensembl_id', '')}]")
    print(f"{'─'*65}")
    print(f"  Small-scale TFs (high-confidence) : {len(small)}")
    print(f"  Large-scale TFs (ChIP-seq etc.)   : {len(large)}")
    print(f"  Both tiers                        : {len(overlap)}")

    if overlap:
        print(f"\n  TFs in BOTH tiers (highest confidence):")
        for tf in overlap:
            d = s_detail.get(tf, {})
            srcs = "|".join(d.get("source_dbs", []))
            print(f"    {tf}  [{srcs}]")

    if small:
        print(f"\n  Small-scale TFs (first 15):")
        for tf in small[:15]:
            d = s_detail.get(tf, {})
            srcs = "|".join(d.get("source_dbs", []))
            mark = "  <- also large-scale" if tf in ov_set else ""
            print(f"    {tf}  [{srcs}]{mark}")

    if large:
        print(f"\n  Large-scale TFs (first 15):")
        for tf in large[:15]:
            d = l_detail.get(tf, {})
            srcs = "|".join(d.get("source_dbs", []))
            n    = d.get("n_interactions", "?")
            mark = "  <- also small-scale" if tf in ov_set else ""
            print(f"    {tf}  [{srcs}]  ({n} expts){mark}")

    if not small and not large:
        print(f"\n  No TF interactions found for {gene} in TFLink.")
        print(f"  This can mean the gene is not a well-studied TF target,")
        print(f"  or it may be under a different symbol in TFLink.")
        print(f"  Check manually at: https://tflink.net")


# ─── CLI ─────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    check_tflink_file()

    queries = sys.argv[1:] if len(sys.argv) > 1 else ["SLC25A6"]
    outdir  = Path(".")

    all_results = {}
    for query in queries:
        result = lookup_tfs(query)
        print_summary(result)
        if "error" not in result:
            save_json(result, outdir)
            save_tsv(result, outdir)
        all_results[query] = result
        time.sleep(0.3)

    if len(queries) > 1:
        combined = outdir / "combined_tf_results.json"
        with open(combined, "w") as f:
            json.dump(all_results, f, indent=2)
        print(f"\nCombined results -> {combined}")

    print("\nDone.")