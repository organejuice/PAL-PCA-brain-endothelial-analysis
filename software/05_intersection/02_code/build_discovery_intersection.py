#!/usr/bin/env python3
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
TARGETS = ROOT / "03_target_prediction" / "04_outputs" / "no_bias_retained_targets.csv"
DISEASE_04A = ROOT / "04a_disease_context_database" / "04_outputs" / "accepted_disease_context_targets.csv"
OMICS_ROWS = ROOT / "04_disease_context" / "04_outputs" / "no_bias_omics_context_target_rows.csv"
OMICS_CONFIDENCE = ROOT / "04_disease_context" / "04_outputs" / "target_confidence_tiers.csv"
OUT = ROOT / "05_intersection" / "04_outputs"
REPORT = ROOT / "05_intersection" / "06_report"
LAYER_OUT = OUT / "layer_inputs"

for p in [OUT, REPORT, LAYER_OUT]:
    p.mkdir(parents=True, exist_ok=True)


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip() or "unassigned")


def clean_layer_name(value: Any) -> str:
    text = str(value or "").strip()
    return "" if text.lower() in {"", "nan", "none", "null", "unassigned"} else text


def join_unique(values: pd.Series) -> str:
    tokens: set[str] = set()
    for value in values.dropna().astype(str):
        for token in re.split(r";\s*", value):
            token = token.strip()
            if token and token.lower() != "nan":
                tokens.add(token)
    return "; ".join(sorted(tokens))


def consensus_direction(values: pd.Series) -> str:
    directions = set(values.dropna().astype(str))
    if directions == {"up_in_model"}:
        return "up_in_disease_model"
    if directions == {"down_in_model"}:
        return "down_in_disease_model"
    if directions:
        return "mixed_direction"
    return "no_direction_available"


def read_required(path: Path, message: str) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"{message}: {path}")
    return pd.read_csv(path)


def build_target_summary(targets: pd.DataFrame) -> pd.DataFrame:
    targets = targets.copy()
    targets["Target symbol"] = targets["Target symbol"].map(norm_gene)
    targets = targets[targets["Target symbol"].ne("")]
    rows = []
    for gene, sub in targets.groupby("Target symbol", sort=True):
        rows.append({
            "Gene symbol": gene,
            "Compound support": join_unique(sub["Compound"]),
            "Target sources": join_unique(sub["Sources"]),
            "Max target platforms": int(pd.to_numeric(sub["max_n_platforms"], errors="coerce").fillna(0).max()),
            "Target evidence types": join_unique(sub.get("Evidence types", pd.Series(dtype=str))),
            "Target retention tiers": join_unique(sub.get("Retention tier", pd.Series(dtype=str))),
        })
    return pd.DataFrame(rows)


def build_broad_intersection(target_summary: pd.DataFrame, disease: pd.DataFrame) -> pd.DataFrame:
    disease = disease.copy()
    disease["Gene symbol"] = disease["Gene symbol"].map(norm_gene)
    merged = target_summary.merge(disease, on="Gene symbol", how="inner", suffixes=("", "_disease"))
    if merged.empty:
        return pd.DataFrame(columns=[
            "Gene symbol", "Compound support", "Target sources", "Max target platforms",
            "Disease layer", "Disease/context databases", "Disease/context evidence levels",
            "Disease/context endpoints", "Disease/context confidence",
            "Use in downstream refinement",
        ])

    rows = []
    for gene, sub in merged.groupby("Gene symbol", sort=True):
        first = sub.iloc[0]
        rows.append({
            "Gene symbol": gene,
            "Compound support": first["Compound support"],
            "Target sources": first["Target sources"],
            "Max target platforms": first["Max target platforms"],
            "Disease layer": "disease_phenotype",
            "Disease/context databases": join_unique(sub.get("Database", pd.Series(dtype=str))),
            "Disease/context evidence levels": join_unique(sub.get("evidence_level", pd.Series(dtype=str))),
            "Disease/context endpoints": join_unique(sub.get("observed_endpoints", pd.Series(dtype=str))),
            "Disease/context confidence": join_unique(sub.get("target_confidence", pd.Series(dtype=str))),
            "Disease/context ref_nos": join_unique(sub.get("supporting_ref_nos", pd.Series(dtype=str))),
            "Use in downstream refinement": "Yes",
        })
    return pd.DataFrame(rows)


def build_refined_intersection(target_summary: pd.DataFrame, broad: pd.DataFrame, omics_rows: pd.DataFrame, omics_confidence: pd.DataFrame) -> pd.DataFrame:
    if target_summary.empty or omics_rows.empty:
        return pd.DataFrame(columns=[
            "Gene symbol", "Compound support", "Target sources", "Max target platforms",
            "Disease/context databases", "Disease/context confidence",
            "structure_layer", "cell_layer", "sample_source_label",
            "omics_target_sets", "omics_layers", "omics_evidence_levels",
            "observed_endpoints", "direction", "mean_log2FC", "min_padj",
            "structure_cell_confidence", "Use in downstream discovery",
        ])

    omics = omics_rows.copy()
    omics["Gene symbol"] = omics["Gene symbol"].map(norm_gene)
    confidence_table = omics_confidence.copy() if not omics_confidence.empty else pd.DataFrame(columns=["Gene symbol"])
    confidence_table["Gene symbol"] = confidence_table["Gene symbol"].map(norm_gene)
    confidence = confidence_table.set_index("Gene symbol").get("target_confidence", pd.Series(dtype=str)).to_dict()
    target_lookup = target_summary.copy()
    target_lookup["Gene symbol"] = target_lookup["Gene symbol"].map(norm_gene)
    target_lookup = target_lookup[target_lookup["Gene symbol"].ne("")].set_index("Gene symbol", drop=False)
    broad_lookup = broad.copy() if not broad.empty else pd.DataFrame(columns=["Gene symbol"])
    broad_lookup["Gene symbol"] = broad_lookup["Gene symbol"].map(norm_gene)
    broad_lookup = broad_lookup[broad_lookup["Gene symbol"].ne("")]
    broad_lookup = broad_lookup.set_index("Gene symbol", drop=False) if not broad_lookup.empty else broad_lookup

    rows = []
    target_genes = set(target_lookup.index)
    for (gene, structure, cell), sub in omics[omics["Gene symbol"].isin(target_genes)].groupby(
        ["Gene symbol", "structure_layer", "cell_layer"],
        dropna=False,
        sort=True,
    ):
        first = target_lookup.loc[gene]
        if isinstance(first, pd.DataFrame):
            first = first.iloc[0]
        in_broad = gene in set(broad_lookup.index) if not broad_lookup.empty else False
        if in_broad:
            bfirst = broad_lookup.loc[gene]
            if isinstance(bfirst, pd.DataFrame):
                bfirst = bfirst.iloc[0]
            disease_databases = bfirst.get("Disease/context databases", "")
            disease_confidence = bfirst.get("Disease/context confidence", "")
        else:
            disease_databases = ""
            disease_confidence = "not_required_for_drug_structure_cell_intersection"
        rows.append({
            "Gene symbol": gene,
            "Compound support": first["Compound support"],
            "Target sources": first["Target sources"],
            "Max target platforms": first["Max target platforms"],
            "Disease/context databases": disease_databases,
            "Disease/context confidence": disease_confidence,
            "In broad disease intersection": "Yes" if in_broad else "No",
            "structure_layer": clean_layer_name(structure),
            "cell_layer": clean_layer_name(cell),
            "sample_source_label": join_unique(sub.get("sample_source_label", pd.Series(dtype=str))),
            "omics_target_sets": join_unique(sub.get("target_set_id", pd.Series(dtype=str))),
            "omics_layers": join_unique(sub.get("omics_layer", pd.Series(dtype=str))),
            "omics_evidence_levels": join_unique(sub.get("evidence_level", pd.Series(dtype=str))),
            "observed_endpoints": join_unique(sub.get("observed_endpoints", pd.Series(dtype=str))),
            "direction": consensus_direction(sub.get("direction", pd.Series(dtype=str))),
            "mean_log2FC": float(pd.to_numeric(sub["log2FC"], errors="coerce").mean()),
            "min_padj": float(pd.to_numeric(sub["padj"], errors="coerce").min()),
            "structure_cell_confidence": confidence.get(gene, "omics_supported_not_formal"),
            "Use in downstream discovery": "Yes",
        })
    return pd.DataFrame(rows)


def write_layer_inputs(broad: pd.DataFrame, refined: pd.DataFrame) -> pd.DataFrame:
    for old in LAYER_OUT.glob("*.csv"):
        old.unlink()

    summaries = []
    disease_path = LAYER_OUT / "disease_layer_broad_genes.csv"
    broad.to_csv(disease_path, index=False, encoding="utf-8-sig")
    summaries.append({
        "layer_type": "disease_layer",
        "layer_name": "disease_phenotype",
        "analysis_unit": "disease_layer:disease_phenotype",
        "input_path": str(disease_path.relative_to(ROOT)),
        "gene_count": int(broad["Gene symbol"].nunique()) if not broad.empty else 0,
        "up_in_model_genes": 0,
        "down_in_model_genes": 0,
        "mixed_direction_genes": 0,
        "direction_note": "database disease layer has no expression direction",
    })

    if not refined.empty:
        for layer, sub in refined.groupby("structure_layer", sort=True):
            layer_name = clean_layer_name(layer)
            if not layer_name:
                continue
            path = LAYER_OUT / f"structure_{safe_name(layer_name)}_genes.csv"
            sub.to_csv(path, index=False, encoding="utf-8-sig")
            summaries.append({
                "layer_type": "structure_layer",
                "layer_name": layer_name,
                "analysis_unit": f"structure_layer:{layer_name}",
                "input_path": str(path.relative_to(ROOT)),
                "gene_count": int(sub["Gene symbol"].nunique()),
                "up_in_model_genes": int(sub.loc[sub["direction"] == "up_in_disease_model", "Gene symbol"].nunique()),
                "down_in_model_genes": int(sub.loc[sub["direction"] == "down_in_disease_model", "Gene symbol"].nunique()),
                "mixed_direction_genes": int(sub.loc[sub["direction"] == "mixed_direction", "Gene symbol"].nunique()),
                "direction_note": "direction derived from matched omics log2FC",
            })
        for layer, sub in refined.groupby("cell_layer", sort=True):
            layer_name = clean_layer_name(layer)
            if not layer_name:
                continue
            path = LAYER_OUT / f"cell_{safe_name(layer_name)}_genes.csv"
            sub.to_csv(path, index=False, encoding="utf-8-sig")
            summaries.append({
                "layer_type": "cell_layer",
                "layer_name": layer_name,
                "analysis_unit": f"cell_layer:{layer_name}",
                "input_path": str(path.relative_to(ROOT)),
                "gene_count": int(sub["Gene symbol"].nunique()),
                "up_in_model_genes": int(sub.loc[sub["direction"] == "up_in_disease_model", "Gene symbol"].nunique()),
                "down_in_model_genes": int(sub.loc[sub["direction"] == "down_in_disease_model", "Gene symbol"].nunique()),
                "mixed_direction_genes": int(sub.loc[sub["direction"] == "mixed_direction", "Gene symbol"].nunique()),
                "direction_note": "direction derived from matched omics log2FC",
            })

    layer_summary = pd.DataFrame(summaries)
    duplicated = layer_summary.duplicated(["layer_type", "layer_name"], keep=False)
    if duplicated.any():
        duplicates = layer_summary.loc[duplicated, ["layer_type", "layer_name", "input_path"]]
        raise ValueError(
            "Duplicate Step05 analysis units would mix different biological categories:\n"
            + duplicates.to_string(index=False)
        )
    layer_summary.to_csv(OUT / "layer_intersection_summary.csv", index=False, encoding="utf-8-sig")
    return layer_summary


def main() -> None:
    targets = read_required(TARGETS, "Run Step 3 target filtering first")
    disease = read_required(DISEASE_04A, "Run or restore Step 04a database disease context first")
    omics_rows = read_required(OMICS_ROWS, "Run Step 04 omics context first")
    omics_confidence = pd.read_csv(OMICS_CONFIDENCE) if OMICS_CONFIDENCE.exists() else pd.DataFrame(columns=["Gene symbol"])

    target_summary = build_target_summary(targets)
    broad = build_broad_intersection(target_summary, disease)
    refined = build_refined_intersection(target_summary, broad, omics_rows, omics_confidence)
    layer_summary = write_layer_inputs(broad, refined)

    broad.to_csv(OUT / "broad_disease_intersection.csv", index=False, encoding="utf-8-sig")
    refined.to_csv(OUT / "refined_structure_cell_intersection.csv", index=False, encoding="utf-8-sig")

    with pd.ExcelWriter(OUT / "layered_intersections.xlsx", engine="openpyxl") as writer:
        broad.to_excel(writer, index=False, sheet_name="05a_broad_disease")
        refined.to_excel(writer, index=False, sheet_name="05b_refined")
        layer_summary.to_excel(writer, index=False, sheet_name="layer_summary")
        target_summary.to_excel(writer, index=False, sheet_name="input_no_bias_targets")

    meta = {
        "target_genes": int(target_summary["Gene symbol"].nunique()) if not target_summary.empty else 0,
        "disease_layer_input": str(DISEASE_04A.relative_to(ROOT)),
        "disease_layer_genes": int(disease["Gene symbol"].map(norm_gene).nunique()) if not disease.empty else 0,
        "broad_intersection_genes": int(broad["Gene symbol"].nunique()) if not broad.empty else 0,
        "refined_intersection_genes": int(refined["Gene symbol"].nunique()) if not refined.empty else 0,
        "refined_intersection_policy": "Step03 complete drug target genes intersected directly with active Step04 retained cell-layer omics genes; broad disease intersection is retained as an annotation and separate disease layer, not as a prefilter for refined cell-layer intersections; archived structure-layer omics rows are excluded.",
        "refined_genes_also_in_broad_disease": int(refined.loc[refined["In broad disease intersection"] == "Yes", "Gene symbol"].nunique()) if not refined.empty and "In broad disease intersection" in refined.columns else 0,
        "refined_genes_not_in_broad_disease": int(refined.loc[refined["In broad disease intersection"] == "No", "Gene symbol"].nunique()) if not refined.empty and "In broad disease intersection" in refined.columns else 0,
        "refined_structure_layers": sorted({clean_layer_name(value) for value in refined["structure_layer"].dropna()} - {""}) if not refined.empty else [],
        "refined_cell_layers": sorted({clean_layer_name(value) for value in refined["cell_layer"].dropna()} - {""}) if not refined.empty else [],
        "genes": sorted(refined["Gene symbol"].unique().tolist()) if not refined.empty else [],
        "formal_discovery_input": "05_intersection/04_outputs/refined_structure_cell_intersection.csv",
    }
    (OUT / "step5_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step5_intersection_report.md").write_text(
        "# Step 5 layered intersection report\n\n"
        f"- No-bias retained target genes: {meta['target_genes']}\n"
        f"- Disease-layer input: {meta['disease_layer_input']}\n"
        f"- Disease-layer genes: {meta['disease_layer_genes']}\n"
        f"- 05a broad drug-disease genes: {meta['broad_intersection_genes']}\n"
        f"- 05b refined drug-disease-structure/cell genes: {meta['refined_intersection_genes']}\n"
        f"- 05b refined policy: {meta['refined_intersection_policy']}\n"
        f"- 05b refined genes also in broad disease: {meta['refined_genes_also_in_broad_disease']}\n"
        f"- 05b refined genes not in broad disease: {meta['refined_genes_not_in_broad_disease']}\n"
        f"- Refined structure layers: {', '.join(meta['refined_structure_layers']) if meta['refined_structure_layers'] else 'None'}\n"
        f"- Refined cell layers: {', '.join(meta['refined_cell_layers']) if meta['refined_cell_layers'] else 'None'}\n"
        f"- Refined genes: {', '.join(meta['genes']) if meta['genes'] else 'None'}\n\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
