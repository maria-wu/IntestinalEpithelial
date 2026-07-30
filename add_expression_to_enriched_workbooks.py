from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


DEFAULT_OUTPUT_DIR = Path("coexpression_outputs")
DEFAULT_WORKBOOKS = (
    "enriched_by_cell_type_qval_lt_0p05.xlsx",
    "enriched_by_leiden_qval_lt_0p05.xlsx",
    "enriched_by_organ_qval_lt_0p05.xlsx",
)
EXPRESSION_COLUMNS = ("mean_expression", "detection_rate")


def expression_path_for_sheet(output_dir: Path, workbook_name: str, sheet_name: str) -> Path:
    # Sheet names already carry the by_<axis> prefix used in the expression CSV
    # filenames (leiden_<id>, organ_<name>) for everything except the cell-type
    # workbook, where sheets are bare cell-type names matched by expression_<ct>.csv.
    if "by_leiden" in workbook_name or "by_organ" in workbook_name or "by_cell_type" in workbook_name:
        return output_dir / f"expression_{sheet_name}.csv"
    raise ValueError(
        f"Cannot infer expression CSV naming for {workbook_name!r}; "
        "expected a filename containing 'by_cell_type', 'by_leiden', or 'by_organ'."
    )


def load_expression_lookup(path: Path) -> pd.DataFrame:
    expr = pd.read_csv(path)
    required = {"feature_name", *EXPRESSION_COLUMNS}
    missing = required - set(expr.columns)
    if missing:
        raise ValueError(f"{path} is missing required column(s): {sorted(missing)}")

    return (
        expr.loc[:, ["feature_name", *EXPRESSION_COLUMNS]]
        .drop_duplicates(subset=["feature_name"], keep="first")
        .set_index("feature_name")
    )


def annotate_sheet(df: pd.DataFrame, expr_lookup: pd.DataFrame) -> pd.DataFrame:
    required = {"gene1", "gene2"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Worksheet is missing required column(s): {sorted(missing)}")

    annotated = df.copy()
    annotated["gene1_mean_expression"] = annotated["gene1"].map(expr_lookup["mean_expression"])
    annotated["gene1_detection_rate"] = annotated["gene1"].map(expr_lookup["detection_rate"])
    annotated["gene2_mean_expression"] = annotated["gene2"].map(expr_lookup["mean_expression"])
    annotated["gene2_detection_rate"] = annotated["gene2"].map(expr_lookup["detection_rate"])
    return annotated


def output_path_for_workbook(path: Path, suffix: str) -> Path:
    return path.with_name(f"{path.stem}{suffix}{path.suffix}")


def annotate_workbook(workbook_path: Path, output_dir: Path, suffix: str) -> Path:
    out_path = output_path_for_workbook(workbook_path, suffix)
    xls = pd.ExcelFile(workbook_path)

    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        for sheet_name in xls.sheet_names:
            expr_path = expression_path_for_sheet(output_dir, workbook_path.name, sheet_name)
            if not expr_path.exists():
                raise FileNotFoundError(
                    f"Missing expression CSV for worksheet {sheet_name!r}: {expr_path}"
                )

            df = pd.read_excel(xls, sheet_name=sheet_name)
            expr_lookup = load_expression_lookup(expr_path)
            annotated = annotate_sheet(df, expr_lookup)
            annotated.to_excel(writer, sheet_name=sheet_name[:31], index=False)

            missing_gene1 = annotated["gene1_mean_expression"].isna().sum()
            missing_gene2 = annotated["gene2_mean_expression"].isna().sum()
            print(
                f"  {sheet_name}: {len(annotated)} rows "
                f"({missing_gene1} missing gene1 expression, "
                f"{missing_gene2} missing gene2 expression)"
            )

    return out_path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Add gene1/gene2 mean_expression and detection_rate columns to "
            "enriched_by_cell_type and enriched_by_leiden Excel workbooks."
        )
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory containing enriched workbooks and expression_*.csv files.",
    )
    parser.add_argument(
        "--workbooks",
        nargs="+",
        default=list(DEFAULT_WORKBOOKS),
        help="Workbook filenames or paths to annotate.",
    )
    parser.add_argument(
        "--suffix",
        default="_with_expression",
        help="Suffix added before .xlsx for annotated output workbooks.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output_dir = args.output_dir

    for workbook in args.workbooks:
        workbook_path = Path(workbook)
        if not workbook_path.is_absolute() and workbook_path.parent == Path("."):
            workbook_path = output_dir / workbook_path
        if not workbook_path.exists():
            raise FileNotFoundError(f"Workbook not found: {workbook_path}")

        print(f"[run] {workbook_path}")
        out_path = annotate_workbook(workbook_path, output_dir, args.suffix)
        print(f"[wrote] {out_path}\n")


if __name__ == "__main__":
    main()
