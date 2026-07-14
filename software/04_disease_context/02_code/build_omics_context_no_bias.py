#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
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
CONFIG = STEP_INPUTS["omics_config"]
REGISTRY = STEP_INPUTS["omics_dataset_registry"]
INPUT = REGISTRY.parent
OUT = STEP / "04_outputs"
REPORT = STEP / "06_report"
STRUCTURE_OUT = OUT / "structure_layers"

for path in [OUT, REPORT, STRUCTURE_OUT]:
    path.mkdir(parents=True, exist_ok=True)


DETAIL_COLS = [
    "Gene symbol",
    "target_set_id",
    "omics_layer",
    "source_type",
    "accession",
    "species",
    "structure_layer",
    "cell_layer",
    "sample_source_label",
    "context_scope",
    "directness_tier",
    "evidence_level",
    "observed_endpoints",
    "log2FC",
    "padj",
    "direction",
    "sample_source_match",
    "source_match_reason",
    "source_path",
]


def read_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(path)
    return json.loads(path.read_text(encoding="utf-8"))


def resolve_source(value: str) -> Path:
    raw = Path(str(value).strip())
    if raw.is_absolute():
        return raw
    return (INPUT / raw).resolve()


def parse_float(value: Any, default: float) -> float:
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def normalize_gene(value: Any) -> str:
    gene = str(value).strip()
    if not gene or gene.lower() == "nan":
        return ""
    return gene.upper()


def split_terms(value: Any) -> list[str]:
    return [term.strip() for term in str(value or "").split(";") if term.strip()]


def clean_layer_name(value: Any) -> str:
    text = str(value or "").strip()
    return "" if text.lower() in {"", "nan", "none", "null", "unassigned"} else text


def source_match_text(row: pd.Series) -> str:
    fields = [
        "target_set_id", "accession", "structure_layer", "cell_layer",
        "sample_source_label", "context_scope", "endpoint", "source_path", "notes",
    ]
    return " | ".join(str(row.get(field, "")) for field in fields).lower()


def validate_source_match(row: pd.Series) -> tuple[bool, str]:
    required = split_terms(row.get("source_match_terms", ""))
    excluded = split_terms(row.get("excluded_query_terms", ""))
    haystack = source_match_text(row)
    hit_terms = [term for term in required if term.lower() in haystack]
    blocked_terms = [term for term in excluded if term.lower() in haystack]
    if not required:
        return False, "missing source_match_terms for enabled target set"
    if blocked_terms:
        return False, "excluded source terms matched: " + "; ".join(blocked_terms)
    if not hit_terms:
        return False, "no required source_match_terms matched accession/context/source label"
    return True, "matched source terms: " + "; ".join(hit_terms)


def read_target_set(row: pd.Series, defaults: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, Any]]:
    source = resolve_source(row["source_path"])
    target_set_id = str(row["target_set_id"])
    source_ok, source_reason = validate_source_match(row)
    if not source_ok:
        return pd.DataFrame(columns=DETAIL_COLS), {
            "target_set_id": target_set_id,
            "status": "source_scope_mismatch",
            "source_path": str(source),
            "input_rows": 0,
            "retained_rows": 0,
            "structure_layer": row.get("structure_layer", ""),
            "cell_layer": row.get("cell_layer", ""),
            "sample_source_match": "No",
            "reason": source_reason,
        }
    if not source.exists():
        return pd.DataFrame(columns=DETAIL_COLS), {
            "target_set_id": target_set_id,
            "status": "missing_source",
            "source_path": str(source),
            "input_rows": 0,
            "retained_rows": 0,
            "structure_layer": row.get("structure_layer", ""),
            "cell_layer": row.get("cell_layer", ""),
            "sample_source_match": "Yes",
            "reason": "source file does not exist",
        }

    df = pd.read_csv(source)
    gene_col = str(row.get("gene_column", "gene") or "gene")
    logfc_col = str(row.get("log2fc_column", "log2FC") or "log2FC")
    padj_col = str(row.get("padj_column", "padj") or "padj")
    missing = [col for col in [gene_col, logfc_col, padj_col] if col not in df.columns]
    if missing:
        return pd.DataFrame(columns=DETAIL_COLS), {
            "target_set_id": target_set_id,
            "status": "invalid_source_schema",
            "source_path": str(source),
            "input_rows": int(len(df)),
            "retained_rows": 0,
            "structure_layer": row.get("structure_layer", ""),
            "cell_layer": row.get("cell_layer", ""),
            "sample_source_match": "Yes",
            "reason": f"missing columns: {', '.join(missing)}",
        }

    padj_threshold = parse_float(row.get("padj_threshold"), float(defaults["default_padj_threshold"]))
    abs_log2fc_threshold = parse_float(
        row.get("abs_log2fc_threshold"),
        float(defaults["default_abs_log2fc_threshold"]),
    )
    work = df.copy()
    work["Gene symbol"] = work[gene_col].map(normalize_gene)
    work["log2FC"] = pd.to_numeric(work[logfc_col], errors="coerce")
    work["padj"] = pd.to_numeric(work[padj_col], errors="coerce")
    keep = (
        work["Gene symbol"].ne("")
        & work["padj"].le(padj_threshold)
        & work["log2FC"].abs().ge(abs_log2fc_threshold)
    )
    kept = work.loc[keep, ["Gene symbol", "log2FC", "padj"]].copy()
    if kept.empty:
        detail = pd.DataFrame(columns=DETAIL_COLS)
    else:
        detail = kept.drop_duplicates("Gene symbol").copy()
        detail["target_set_id"] = target_set_id
        detail["omics_layer"] = row.get("omics_layer", "")
        detail["source_type"] = row.get("source_type", "")
        detail["accession"] = row.get("accession", "")
        detail["species"] = row.get("species", "")
        detail["structure_layer"] = row.get("structure_layer", "")
        detail["cell_layer"] = row.get("cell_layer", "")
        detail["sample_source_label"] = row.get("sample_source_label", "")
        detail["context_scope"] = row.get("context_scope", "")
        detail["directness_tier"] = row.get("directness_tier", "")
        detail["evidence_level"] = row.get("evidence_level", "omics_differential_signal")
        detail["observed_endpoints"] = row.get("endpoint", "")
        detail["direction"] = detail["log2FC"].map(lambda x: "up_in_model" if x > 0 else "down_in_model")
        detail["sample_source_match"] = "Yes"
        detail["source_match_reason"] = source_reason
        detail["source_path"] = str(source.relative_to(PROJECT)) if source.is_relative_to(PROJECT) else str(source)
        detail = detail[DETAIL_COLS]

    return detail, {
        "target_set_id": target_set_id,
        "status": "analyzed",
        "source_path": str(source.relative_to(PROJECT)) if source.is_relative_to(PROJECT) else str(source),
        "input_rows": int(len(df)),
        "retained_rows": int(len(detail)),
        "structure_layer": row.get("structure_layer", ""),
        "cell_layer": row.get("cell_layer", ""),
        "sample_source_match": "Yes",
        "padj_threshold": padj_threshold,
        "abs_log2fc_threshold": abs_log2fc_threshold,
        "reason": "filtered by adjusted P value and absolute log2 fold-change; " + source_reason,
    }


def summarize_targets(detail: pd.DataFrame, formal_levels: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    if detail.empty:
        empty_summary = pd.DataFrame(columns=[
            "Gene symbol", "omics_source", "supporting_ref_nos", "supporting_target_sets",
            "evidence_level", "observed_endpoints", "disease_background", "phenotype",
            "location", "structure_layers", "cell_layers", "sample_source_labels",
            "sample_source_match", "source_paths", "target_confidence",
            "target_confidence_reason", "supporting_omics_target_sets",
            "target_set_row_count",
        ])
        return empty_summary, empty_summary.copy()

    rows = []
    confidence_rows = []
    for gene, sub in detail.groupby("Gene symbol", sort=True):
        target_sets = sorted(set(sub["target_set_id"].astype(str)))
        layers = sorted(set(sub["omics_layer"].astype(str)))
        direct_rows = sub[sub["directness_tier"].astype(str).isin(["direct"])]
        if len(target_sets) >= 2 or len(layers) >= 2:
            confidence = "high_confidence"
            reason = ">=2 public omics target sets or >=2 omics layers support the gene"
        elif not direct_rows.empty:
            confidence = "medium_confidence"
            reason = "one direct BBB/BMEC/NVU public omics target set supports the gene"
        else:
            confidence = "exploratory"
            reason = "only supportive/proxy public omics target sets support the gene"

        record = {
            "Gene symbol": gene,
            "omics_source": "PublicOmics",
            "supporting_ref_nos": "; ".join(target_sets),
            "supporting_target_sets": "; ".join(target_sets),
            "evidence_level": "; ".join(sorted(set(sub["evidence_level"].astype(str)))),
            "observed_endpoints": "; ".join(sorted(set(sub["observed_endpoints"].astype(str)))),
            "disease_background": "aging; cellular senescence",
            "phenotype": "BBB/BMEC/NVU public omics differential signal",
            "location": "; ".join(sorted(set(sub["context_scope"].astype(str)))),
            "structure_layers": "; ".join(sorted(set(sub["structure_layer"].astype(str)))),
            "cell_layers": "; ".join(sorted(set(sub["cell_layer"].astype(str)))),
            "sample_source_labels": "; ".join(sorted(set(sub["sample_source_label"].astype(str)))),
            "sample_source_match": "; ".join(sorted(set(sub["sample_source_match"].astype(str)))),
            "source_paths": "; ".join(sorted(set(sub["source_path"].astype(str)))),
            "target_confidence": confidence,
            "target_confidence_reason": reason,
            "supporting_omics_target_sets": int(len(target_sets)),
            "target_set_row_count": int(len(sub)),
        }
        confidence_rows.append({
            "Gene symbol": gene,
            "target_confidence": confidence,
            "target_confidence_reason": reason,
            "supporting_omics_target_sets": len(target_sets),
            "supporting_omics_layers": len(layers),
            "target_sets": "; ".join(target_sets),
            "omics_layers": "; ".join(layers),
            "structure_layers": "; ".join(sorted(set(sub["structure_layer"].astype(str)))),
            "cell_layers": "; ".join(sorted(set(sub["cell_layer"].astype(str)))),
        })
        rows.append(record)

    summary_all = pd.DataFrame(rows).sort_values(
        ["target_confidence", "target_set_row_count", "Gene symbol"],
        ascending=[True, False, True],
    )
    formal = summary_all[summary_all["target_confidence"].isin(formal_levels)].copy()
    return summary_all, formal


def md_table(df: pd.DataFrame, max_rows: int = 20) -> str:
    if df.empty:
        return "None"
    text_df = df.head(max_rows).fillna("").astype(str)
    cols = list(text_df.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in text_df.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_report(meta: dict[str, Any], set_summary: pd.DataFrame, formal: pd.DataFrame, config: dict[str, Any]) -> None:
    preview_cols = [
        "Gene symbol", "supporting_ref_nos", "evidence_level",
        "target_confidence", "target_set_row_count",
    ]
    refs = pd.DataFrame(config.get("method_references", []))
    lines = [
        "# Step 4 public multi-omics disease/context target report",
        "",
        "Step 4 now uses public omics target sets as the main disease/context target source.",
        "The previous term-target retrieval route has been archived and is not used by this step.",
        "Enabled target sets must pass sample-source matching before genes are retained.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([meta])),
        "",
        "## Enabled Target Sets",
        "",
        md_table(set_summary[[
            "target_set_id", "status", "structure_layer", "cell_layer",
            "sample_source_match", "input_rows", "retained_rows", "reason",
        ]], max_rows=50),
        "",
        "## Structure Layer Policy",
        "",
        "Allowed expansions are constrained by `structure_layer_policy` in `omics_context_config.json`.",
        "Whole-brain entries must be explicitly labeled as whole brain or brain-wide bulk brain data.",
        "Glymphatic entries must explicitly match glymphatic/perivascular CSF-ISF/AQP4/meningeal lymphatic biology.",
        "",
        "## Formal Gene Preview",
        "",
        md_table(formal[preview_cols] if not formal.empty else formal, max_rows=30),
        "",
        "## Method References",
        "",
        md_table(refs, max_rows=20),
        "",
    ]
    REPORT.joinpath("step4_omics_context_report.md").write_text("\n".join(lines), encoding="utf-8")


def write_structure_layer_outputs(detail: pd.DataFrame, formal: pd.DataFrame) -> pd.DataFrame:
    if detail.empty:
        summary = pd.DataFrame(columns=[
            "structure_layer", "target_sets", "retained_rows", "genes",
            "up_in_model_genes", "down_in_model_genes",
        ])
        summary.to_csv(OUT / "structure_layer_summary.csv", index=False, encoding="utf-8-sig")
        return summary

    rows = []
    formal_genes = set(formal["Gene symbol"]) if not formal.empty else set()
    work = detail.copy()
    work["structure_layer"] = work["structure_layer"].map(clean_layer_name)
    work = work[work["structure_layer"].ne("")]
    if work.empty:
        summary = pd.DataFrame(columns=[
            "structure_layer", "target_sets", "retained_rows", "genes",
            "up_in_model_genes", "down_in_model_genes",
        ])
        summary.to_csv(OUT / "structure_layer_summary.csv", index=False, encoding="utf-8-sig")
        return summary

    for layer, sub in work.groupby("structure_layer", dropna=False, sort=True):
        layer_name = clean_layer_name(layer)
        safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in layer_name)
        layer_detail = sub.copy()
        layer_detail.to_csv(STRUCTURE_OUT / f"{safe}_omics_rows.csv", index=False, encoding="utf-8-sig")
        layer_formal = layer_detail[layer_detail["Gene symbol"].isin(formal_genes)].copy()
        layer_formal.to_csv(STRUCTURE_OUT / f"{safe}_formal_gene_rows.csv", index=False, encoding="utf-8-sig")
        rows.append({
            "structure_layer": layer_name,
            "target_sets": "; ".join(sorted(set(sub["target_set_id"].astype(str)))),
            "retained_rows": int(len(sub)),
            "genes": int(sub["Gene symbol"].nunique()),
            "up_in_model_genes": int(sub.loc[sub["direction"] == "up_in_model", "Gene symbol"].nunique()),
            "down_in_model_genes": int(sub.loc[sub["direction"] == "down_in_model", "Gene symbol"].nunique()),
        })
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "structure_layer_summary.csv", index=False, encoding="utf-8-sig")
    return summary


def main() -> None:
    for old in STRUCTURE_OUT.glob("*.csv"):
        old.unlink()
    config = read_json(CONFIG)
    registry = pd.read_csv(REGISTRY, dtype=str).fillna("")
    enabled = registry[registry["enabled"].str.lower() == "true"].copy()

    details = []
    target_set_rows = []
    for _, row in enabled.iterrows():
        detail, set_meta = read_target_set(row, config)
        details.append(detail)
        target_set_rows.append(set_meta)

    non_empty_details = [df for df in details if not df.empty]
    detail = pd.concat(non_empty_details, ignore_index=True) if non_empty_details else pd.DataFrame(columns=DETAIL_COLS)
    set_summary = pd.DataFrame(target_set_rows)
    formal_levels = set(config.get("formal_confidence_levels", ["high_confidence", "medium_confidence"]))
    summary_all, formal = summarize_targets(detail, formal_levels)
    structure_summary = write_structure_layer_outputs(detail, formal)

    confidence_cols = [
        "Gene symbol", "target_confidence", "target_confidence_reason",
        "supporting_omics_target_sets", "supporting_ref_nos", "evidence_level",
        "structure_layers", "cell_layers",
    ]
    confidence_df = (
        summary_all[confidence_cols]
        if not summary_all.empty else pd.DataFrame(columns=[
            "Gene symbol", "target_confidence", "target_confidence_reason",
            "supporting_omics_target_sets", "supporting_ref_nos", "evidence_level",
            "structure_layers", "cell_layers",
        ])
    )

    detail.to_csv(OUT / "no_bias_omics_context_target_rows.csv", index=False, encoding="utf-8-sig")
    set_summary.to_csv(OUT / "omics_target_set_summary.csv", index=False, encoding="utf-8-sig")
    summary_all.to_csv(OUT / "all_omics_context_targets.csv", index=False, encoding="utf-8-sig")
    confidence_df.to_csv(OUT / "target_confidence_tiers.csv", index=False, encoding="utf-8-sig")
    registry.to_csv(OUT / "omics_dataset_registry_runtime.csv", index=False, encoding="utf-8-sig")

    meta = {
        "query_id": config.get("query_id", ""),
        "enabled_omics_target_sets": int(len(enabled)),
        "analyzed_omics_target_sets": int((set_summary["status"] == "analyzed").sum()) if not set_summary.empty else 0,
        "omics_target_rows": int(len(detail)),
        "all_omics_context_genes": int(summary_all["Gene symbol"].nunique()) if not summary_all.empty else 0,
        "formal_high_medium_context_genes": int(formal["Gene symbol"].nunique()) if not formal.empty else 0,
        "high_confidence_target_genes": int((formal["target_confidence"] == "high_confidence").sum()) if not formal.empty else 0,
        "medium_confidence_target_genes": int((formal["target_confidence"] == "medium_confidence").sum()) if not formal.empty else 0,
        "external_term_target_sources_used": 0,
        "structure_layers": sorted(structure_summary["structure_layer"].astype(str).tolist()) if not structure_summary.empty else [],
        "archived_database_step4": "old_result/no_bias_pipeline_04_disease_context_database_archive_2026-05-20",
    }
    (OUT / "step4_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    write_report(meta, set_summary, formal, config)
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
