#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


STEP_INPUTS = get_step_inputs("04", project_root=PROJECT)
STEP = ROOT / "04_disease_context"
ACQUISITION_REGISTRY = STEP_INPUTS["external_omics_acquisition_registry"]
OMICS_REGISTRY = STEP_INPUTS["omics_dataset_registry"]
OUT = STEP / "04_outputs"
REPORT = STEP / "06_report"
PROCESSED_OUT = OUT / "processed_omics"
PCA_QC_SCRIPT = STEP / "02_code" / "run_step04_pca_qc.py"

ACTIVE_STATUS = "active_processed_available"
SUPPORTED_LAYERS = {
    "bulk_transcriptome": "DEG",
    "single_cell_transcriptome": "pseudobulk_differential_expression",
    "proteomics": "differential_protein_abundance",
    "metabolomics": "metabolite_gene_mapping",
}

STANDARD_COLUMNS = [
    "dataset_id",
    "accession",
    "omics_layer",
    "source_database",
    "species",
    "role",
    "gene",
    "log2FC",
    "pvalue",
    "padj",
    "direction",
    "evidence_type",
    "source_processed_path",
    "processing_status",
]


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(PROJECT))
    except ValueError:
        return str(path)


def project_path(value: Any) -> Path | None:
    text = str(value or "").strip()
    if not text or text.upper() in {"NA", "TBD"}:
        return None
    path = Path(text)
    if path.is_absolute():
        return path
    return (PROJECT / path).resolve()


def first_existing_column(df: pd.DataFrame, candidates: list[str]) -> str | None:
    lookup = {col.lower(): col for col in df.columns}
    for candidate in candidates:
        if candidate.lower() in lookup:
            return lookup[candidate.lower()]
    return None


def normalize_direction(value: Any, log2fc: Any) -> str:
    text = str(value or "").strip()
    if text and text.lower() != "nan":
        return text
    try:
        fc = float(log2fc)
    except (TypeError, ValueError):
        return ""
    if fc > 0:
        return "up_in_model"
    if fc < 0:
        return "down_in_model"
    return "unchanged"


def standardize_processed_table(row: pd.Series, path: Path) -> tuple[pd.DataFrame, str]:
    df = pd.read_csv(path, dtype=str).fillna("")
    layer = str(row.get("omics_layer", "")).strip()
    evidence_type = SUPPORTED_LAYERS.get(layer)
    if evidence_type is None:
        return pd.DataFrame(columns=STANDARD_COLUMNS), "unsupported_omics_layer"

    gene_col = first_existing_column(df, ["gene", "Gene symbol", "gene_symbol", "Gene", "symbol", "protein_gene"])
    logfc_col = first_existing_column(df, ["log2FC", "log2FoldChange", "logFC", "estimate", "effect_size"])
    pvalue_col = first_existing_column(df, ["pvalue", "p_value", "P.Value", "pval", "p"])
    padj_col = first_existing_column(df, ["padj", "adj.P.Val", "FDR", "qvalue", "q_value"])
    direction_col = first_existing_column(df, ["direction", "Direction"])

    missing = []
    if gene_col is None:
        missing.append("gene")
    if logfc_col is None:
        missing.append("log2FC")
    if padj_col is None:
        missing.append("padj")
    if missing:
        return pd.DataFrame(columns=STANDARD_COLUMNS), "invalid_processed_schema:" + ",".join(missing)

    work = pd.DataFrame()
    work["gene"] = df[gene_col].astype(str).str.strip().str.upper()
    work["log2FC"] = pd.to_numeric(df[logfc_col], errors="coerce")
    if pvalue_col:
        work["pvalue"] = pd.to_numeric(df[pvalue_col], errors="coerce")
    else:
        work["pvalue"] = math.nan
    work["padj"] = pd.to_numeric(df[padj_col], errors="coerce")
    if direction_col:
        direction_values = df[direction_col]
    else:
        direction_values = pd.Series([""] * len(df))
    work["direction"] = [
        normalize_direction(direction, fc)
        for direction, fc in zip(direction_values, work["log2FC"], strict=False)
    ]
    work = work[work["gene"].ne("")].copy()

    for column, value in {
        "dataset_id": row.get("dataset_id", ""),
        "accession": row.get("accession", ""),
        "omics_layer": layer,
        "source_database": row.get("source_database", ""),
        "species": row.get("species", ""),
        "role": row.get("role", ""),
        "evidence_type": evidence_type,
        "source_processed_path": rel(path),
        "processing_status": "standardized_from_existing_processed_table",
    }.items():
        work[column] = str(value)

    return work[STANDARD_COLUMNS], "processed"


def build_processed_outputs(acquisition: pd.DataFrame, omics_registry: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    standardized_parts: list[pd.DataFrame] = []
    manifest_rows: list[dict[str, Any]] = []
    enabled_registry_keys = {
        str(row.get("target_set_id", "")).strip()
        for _, row in omics_registry.iterrows()
        if str(row.get("enabled", "")).strip().lower() == "true"
    }

    for _, row in acquisition.iterrows():
        dataset_id = str(row.get("dataset_id", "")).strip()
        registry_status = str(row.get("status", "")).strip()
        layer = str(row.get("omics_layer", "")).strip()
        expected_path = project_path(row.get("expected_processed_path", ""))
        enabled_in_omics_registry = dataset_id in enabled_registry_keys
        source_rows = 0
        standardized_rows = 0
        unique_genes = 0

        if registry_status != ACTIVE_STATUS:
            processing_status = "planned_not_enabled"
        elif expected_path is None or not expected_path.exists():
            processing_status = "missing_processed"
        elif layer not in SUPPORTED_LAYERS:
            processing_status = "unsupported_omics_layer"
        else:
            standardized, processing_status = standardize_processed_table(row, expected_path)
            if processing_status == "processed":
                source_rows = int(len(pd.read_csv(expected_path, usecols=None)))
                standardized_rows = int(len(standardized))
                unique_genes = int(standardized["gene"].nunique()) if not standardized.empty else 0
                standardized_parts.append(standardized)

        manifest_rows.append({
            "dataset_id": dataset_id,
            "accession": str(row.get("accession", "")),
            "omics_layer": layer,
            "registry_status": registry_status,
            "enabled_in_omics_registry": str(enabled_in_omics_registry),
            "expected_processed_path": str(row.get("expected_processed_path", "")),
            "processed_path_exists": str(bool(expected_path and expected_path.exists())),
            "processing_status": processing_status,
            "source_rows": source_rows,
            "standardized_rows": standardized_rows,
            "unique_genes": unique_genes,
            "evidence_type": SUPPORTED_LAYERS.get(layer, ""),
        })

    standardized_df = (
        pd.concat([part for part in standardized_parts if not part.empty], ignore_index=True)
        if any(not part.empty for part in standardized_parts)
        else pd.DataFrame(columns=STANDARD_COLUMNS)
    )
    manifest_df = pd.DataFrame(manifest_rows)

    acquisition_keys = set(acquisition["dataset_id"].astype(str).str.strip())
    for _, row in omics_registry.iterrows():
        if str(row.get("enabled", "")).strip().lower() != "true":
            continue
        target_set_id = str(row.get("target_set_id", "")).strip()
        if target_set_id in acquisition_keys:
            continue
        manifest_df = pd.concat([
            manifest_df,
            pd.DataFrame([{
                "dataset_id": target_set_id,
                "accession": str(row.get("accession", "")),
                "omics_layer": str(row.get("omics_layer", "")),
                "registry_status": "missing_acquisition_row",
                "enabled_in_omics_registry": "True",
                "expected_processed_path": str(row.get("source_path", "")),
                "processed_path_exists": "",
                "processing_status": "missing_acquisition_row",
                "source_rows": 0,
                "standardized_rows": 0,
                "unique_genes": 0,
                "evidence_type": "",
            }]),
        ], ignore_index=True)

    return standardized_df, manifest_df


def summarize_layers(standardized: pd.DataFrame, manifest: pd.DataFrame) -> pd.DataFrame:
    status_summary = (
        manifest.groupby(["omics_layer", "processing_status"], dropna=False)
        .size()
        .reset_index(name="dataset_count")
    )
    status_summary["standardized_rows"] = 0
    status_summary["unique_genes"] = 0
    if standardized.empty:
        return status_summary

    gene_summary = (
        standardized.groupby("omics_layer", dropna=False)
        .agg(standardized_rows=("gene", "size"), unique_genes=("gene", "nunique"))
        .reset_index()
    )
    for _, row in gene_summary.iterrows():
        idx = (
            status_summary["omics_layer"].eq(row["omics_layer"])
            & status_summary["processing_status"].eq("processed")
        )
        status_summary.loc[idx, "standardized_rows"] = int(row["standardized_rows"])
        status_summary.loc[idx, "unique_genes"] = int(row["unique_genes"])
    return status_summary


def md_table(df: pd.DataFrame, max_rows: int = 50) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_report(summary: dict[str, Any], manifest: pd.DataFrame, layer_summary: pd.DataFrame) -> None:
    lines = [
        "# Step04 processed omics standardization report",
        "",
        "This script standardizes already processed Step J outputs. It does not download raw data or run new DEG/DEP/metabolite analysis.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([summary])),
        "",
        "## Dataset manifest",
        "",
        md_table(manifest[[
            "dataset_id",
            "accession",
            "omics_layer",
            "registry_status",
            "processing_status",
            "standardized_rows",
            "unique_genes",
        ]], max_rows=100),
        "",
        "## Layer summary",
        "",
        md_table(layer_summary, max_rows=100),
        "",
        "## PCA QC",
        "",
        "PCA QC is generated as a fixed Step04 side product by `run_step04_pca_qc.py`; it is sample-level QC only and is not used for gene-level target retention.",
        "",
        "Report: `no_bias_pipeline/04_disease_context/06_report/step4_pca_qc_report.md`",
        "",
        "## Method boundary",
        "",
        "The HCC lactylation article is used only as a workflow reference for separating data layers. PAL/PCA aging-BBB/brain remains the biological scope.",
    ]
    (REPORT / "step4_process_omics_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_pca_qc() -> dict[str, Any]:
    if not PCA_QC_SCRIPT.exists():
        return {"status": "missing_pca_qc_script", "script": str(PCA_QC_SCRIPT)}
    proc = subprocess.run(
        [sys.executable, str(PCA_QC_SCRIPT)],
        cwd=PROJECT,
        text=True,
        capture_output=True,
        check=False,
    )
    return {
        "status": "completed" if proc.returncode == 0 else "pca_qc_error",
        "script": str(PCA_QC_SCRIPT.relative_to(PROJECT)),
        "returncode": proc.returncode,
        "stdout_tail": proc.stdout[-1000:],
        "stderr_tail": proc.stderr[-1000:],
    }


def main() -> None:
    for path in [OUT, REPORT, PROCESSED_OUT]:
        path.mkdir(parents=True, exist_ok=True)

    pca_qc = run_pca_qc()
    acquisition = pd.read_csv(ACQUISITION_REGISTRY, dtype=str).fillna("")
    omics_registry = pd.read_csv(OMICS_REGISTRY, dtype=str).fillna("")
    standardized, manifest = build_processed_outputs(acquisition, omics_registry)
    layer_summary = summarize_layers(standardized, manifest)

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "acquisition_registry": rel(ACQUISITION_REGISTRY),
        "omics_registry": rel(OMICS_REGISTRY),
        "standardized_results": rel(PROCESSED_OUT / "standardized_omics_results.csv"),
        "registry_rows": int(len(acquisition)),
        "processed_datasets": int((manifest["processing_status"] == "processed").sum()),
        "planned_not_enabled": int((manifest["processing_status"] == "planned_not_enabled").sum()),
        "standardized_rows": int(len(standardized)),
        "unique_genes": int(standardized["gene"].nunique()) if not standardized.empty else 0,
        "pca_qc": pca_qc,
    }

    standardized.to_csv(PROCESSED_OUT / "standardized_omics_results.csv", index=False, encoding="utf-8-sig")
    manifest.to_csv(PROCESSED_OUT / "processed_omics_manifest.csv", index=False, encoding="utf-8-sig")
    layer_summary.to_csv(PROCESSED_OUT / "processed_omics_layer_summary.csv", index=False, encoding="utf-8-sig")
    (PROCESSED_OUT / "process_omics_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    write_report(summary, manifest, layer_summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
