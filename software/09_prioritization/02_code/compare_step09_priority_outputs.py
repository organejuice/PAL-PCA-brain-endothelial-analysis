#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
STEP9 = ROOT / "09_prioritization"
OUT = STEP9 / "04_outputs"
REPORTS = ROOT / "10_reports"
CURRENT = OUT / "no_bias_priority_summary.csv"
CURRENT_JSON = OUT / "step9_summary.json"
METABOLITE_GENE_ROWS = (
    ROOT
    / "04_disease_context"
    / "04_outputs"
    / "processed_omics_rebuild"
    / "metabolite_gene_mapping"
    / "ST001637_metabolite_gene_prioritization_rows.csv"
)
PXD057192_GENE_ROWS = (
    ROOT
    / "04_disease_context"
    / "04_outputs"
    / "processed_omics_rebuild"
    / "proteomics"
    / "PXD057192_step04_candidate_rows.csv"
)
STEP4_OMICS_ROWS = ROOT / "04_disease_context" / "04_outputs" / "no_bias_omics_context_target_rows.csv"
STEP5_BROAD = ROOT / "05_intersection" / "04_outputs" / "broad_disease_intersection.csv"
STEP5_REFINED = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"


KEYS = ["layer_type", "layer_name"]
COMPARE_COLUMNS = [
    "gene_count",
    "interpretation",
    "edge_count",
    "network_interpretation",
    "string_api_status",
    "formal_string_edge_count",
    "connected_input_genes",
    "formal_ppi_interpretation",
    "formal_all_gene_significant_terms",
    "formal_all_gene_priority_terms",
    "ppi_core_gene_lists",
    "ppi_core_enrichment_successful",
    "ppi_core_formal_priority_terms",
]


def latest_baseline() -> Path:
    candidates = sorted(OUT.glob("baseline_before_*/no_bias_priority_summary.csv"), key=lambda p: p.stat().st_mtime)
    if not candidates:
        raise FileNotFoundError("No baseline_before_*/no_bias_priority_summary.csv found under Step09 outputs.")
    return candidates[-1]


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def numeric_delta(new_value, old_value):
    new_num = pd.to_numeric(pd.Series([new_value]), errors="coerce").iloc[0]
    old_num = pd.to_numeric(pd.Series([old_value]), errors="coerce").iloc[0]
    if pd.isna(new_num) or pd.isna(old_num):
        return ""
    return new_num - old_num


def md_table(df: pd.DataFrame, max_rows: int = 50) -> str:
    if df.empty:
        return "None"
    show = df.head(max_rows).fillna("").astype(str)
    cols = list(show.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in show.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def compare(baseline_csv: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    old = pd.read_csv(baseline_csv)
    new = pd.read_csv(CURRENT)
    merged = old.merge(new, on=KEYS, how="outer", suffixes=("_old", "_new"), indicator=True)

    layer_rows = []
    delta_rows = []
    for _, row in merged.iterrows():
        layer_id = f"{row.get('layer_type', '')}:{row.get('layer_name', '')}"
        status = row["_merge"]
        changed_fields = []
        record = {
            "layer_id": layer_id,
            "status": status,
        }
        for col in COMPARE_COLUMNS:
            old_col = f"{col}_old"
            new_col = f"{col}_new"
            old_val = row.get(old_col, "")
            new_val = row.get(new_col, "")
            if pd.isna(old_val):
                old_val = ""
            if pd.isna(new_val):
                new_val = ""
            record[f"{col}_old"] = old_val
            record[f"{col}_new"] = new_val
            delta = numeric_delta(new_val, old_val)
            if delta != "":
                record[f"{col}_delta"] = delta
                if delta != 0:
                    changed_fields.append(col)
            elif str(old_val) != str(new_val):
                changed_fields.append(col)
        record["changed_fields"] = "; ".join(changed_fields)
        layer_rows.append(record)
        for col in COMPARE_COLUMNS:
            delta = record.get(f"{col}_delta", "")
            if delta != "" and delta != 0:
                delta_rows.append({
                    "layer_id": layer_id,
                    "metric": col,
                    "old": record[f"{col}_old"],
                    "new": record[f"{col}_new"],
                    "delta": delta,
                })

    layer_compare = pd.DataFrame(layer_rows)
    numeric_deltas = pd.DataFrame(delta_rows)
    old_json = read_json(baseline_csv.parent / "step9_summary.json")
    new_json = read_json(CURRENT_JSON)
    meta = {
        "baseline_csv": str(baseline_csv),
        "current_csv": str(CURRENT),
        "old_layers": int(len(old)),
        "new_layers": int(len(new)),
        "added_layers": layer_compare.loc[layer_compare["status"] == "right_only", "layer_id"].tolist(),
        "removed_layers": layer_compare.loc[layer_compare["status"] == "left_only", "layer_id"].tolist(),
        "changed_layers": layer_compare.loc[layer_compare["changed_fields"].ne(""), "layer_id"].tolist(),
        "old_step9_summary": old_json,
        "new_step9_summary": new_json,
    }
    return layer_compare, numeric_deltas, meta


def write_outputs(layer_compare: pd.DataFrame, numeric_deltas: pd.DataFrame, meta: dict) -> None:
    REPORTS.mkdir(parents=True, exist_ok=True)
    layer_compare.to_csv(OUT / "step09_priority_baseline_comparison.csv", index=False, encoding="utf-8-sig")
    numeric_deltas.to_csv(OUT / "step09_priority_numeric_deltas.csv", index=False, encoding="utf-8-sig")
    (OUT / "step09_priority_baseline_comparison_summary.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    summary_rows = pd.DataFrame([
        {
            "old_layers": meta["old_layers"],
            "new_layers": meta["new_layers"],
            "added_layers": len(meta["added_layers"]),
            "removed_layers": len(meta["removed_layers"]),
            "changed_layers": len(meta["changed_layers"]),
            "old_refined_intersection_gene_count": meta["old_step9_summary"].get("refined_intersection_gene_count", ""),
            "new_refined_intersection_gene_count": meta["new_step9_summary"].get("refined_intersection_gene_count", ""),
            "old_ppi_core_formal_priority_terms": meta["old_step9_summary"].get("ppi_core_formal_priority_terms", ""),
            "new_ppi_core_formal_priority_terms": meta["new_step9_summary"].get("ppi_core_formal_priority_terms", ""),
        }
    ])
    metabolite_impact = omics_gene_impact(METABOLITE_GENE_ROWS, "ST001637_metabolite_gene_mapping", "gene")
    pxd_impact = omics_gene_impact(PXD057192_GENE_ROWS, "PXD057192_human_BMV_BBB_proteomics", "gene")
    report = [
        "# Step09 priority baseline comparison",
        "",
        "This compares the current Step09 output with the selected saved Step09 baseline.",
        "",
        "## Summary",
        "",
        md_table(summary_rows),
        "",
        "## Changed Layers",
        "",
        md_table(layer_compare.loc[layer_compare["changed_fields"].ne(""), ["layer_id", "status", "changed_fields"]]),
        "",
        "## Numeric Deltas",
        "",
        md_table(numeric_deltas),
        "",
        "## ST001637 Metabolite-Gene Impact",
        "",
        md_table(pd.DataFrame([metabolite_impact["summary"]])),
        "",
        "Metabolite-derived genes present in Step04 but absent from Step05 broad/refined intersections do not change Step09 priority layers.",
        "",
        md_table(metabolite_impact["gene_table"]),
        "",
        "## PXD057192 Proteomics Impact",
        "",
        md_table(pd.DataFrame([pxd_impact["summary"]])),
        "",
        "Protein-derived genes present in Step04 but absent from Step05 broad/refined intersections do not change Step09 priority layers.",
        "",
        md_table(pxd_impact["gene_table"]),
        "",
        "## Output Files",
        "",
        "- `09_prioritization/04_outputs/step09_priority_baseline_comparison.csv`",
        "- `09_prioritization/04_outputs/step09_priority_numeric_deltas.csv`",
        "- `09_prioritization/04_outputs/step09_priority_baseline_comparison_summary.json`",
    ]
    (REPORTS / "step09_priority_baseline_comparison_report.md").write_text("\n".join(report), encoding="utf-8")


def read_gene_set(path: Path) -> set[str]:
    if not path.exists():
        return set()
    df = pd.read_csv(path)
    col = "Gene symbol" if "Gene symbol" in df.columns else "gene" if "gene" in df.columns else None
    if col is None:
        return set()
    return set(df[col].dropna().astype(str).str.upper())


def omics_gene_impact(path: Path, label: str, gene_col: str) -> dict:
    if not path.exists():
        return {
            "summary": {
                "source_label": label,
                "gene_rows_available": False,
                "genes": 0,
                "present_in_step4_omics": 0,
                "present_in_step5_broad": 0,
                "present_in_step5_refined": 0,
            },
            "gene_table": pd.DataFrame(),
        }
    step4 = read_gene_set(STEP4_OMICS_ROWS)
    if STEP4_OMICS_ROWS.exists():
        step4_rows = pd.read_csv(STEP4_OMICS_ROWS)
        if "target_set_id" in step4_rows.columns and "Gene symbol" in step4_rows.columns:
            target_rows = step4_rows[step4_rows["target_set_id"].astype(str).eq(label)]
            if not target_rows.empty:
                genes = sorted(set(target_rows["Gene symbol"].dropna().astype(str).str.upper()))
            else:
                rows = pd.read_csv(path)
                genes = sorted(set(rows[gene_col].dropna().astype(str).str.upper()))
        else:
            rows = pd.read_csv(path)
            genes = sorted(set(rows[gene_col].dropna().astype(str).str.upper()))
    else:
        rows = pd.read_csv(path)
        genes = sorted(set(rows[gene_col].dropna().astype(str).str.upper()))
    broad = read_gene_set(STEP5_BROAD)
    refined = read_gene_set(STEP5_REFINED)
    table = pd.DataFrame([
        {
            "gene": gene,
            "present_in_step4_omics": gene in step4,
            "present_in_step5_broad": gene in broad,
            "present_in_step5_refined": gene in refined,
        }
        for gene in genes
    ])
    return {
        "summary": {
            "source_label": label,
            "gene_rows_available": True,
            "genes": len(genes),
            "present_in_step4_omics": int(table["present_in_step4_omics"].sum()) if not table.empty else 0,
            "present_in_step5_broad": int(table["present_in_step5_broad"].sum()) if not table.empty else 0,
            "present_in_step5_refined": int(table["present_in_step5_refined"].sum()) if not table.empty else 0,
        },
        "gene_table": table,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, default=None)
    args = parser.parse_args()
    baseline = args.baseline or latest_baseline()
    layer_compare, numeric_deltas, meta = compare(baseline)
    write_outputs(layer_compare, numeric_deltas, meta)
    print(json.dumps({
        "baseline": str(baseline),
        "changed_layers": meta["changed_layers"],
        "added_layers": meta["added_layers"],
        "removed_layers": meta["removed_layers"],
        "numeric_delta_rows": int(len(numeric_deltas)),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
