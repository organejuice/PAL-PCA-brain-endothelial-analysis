#!/usr/bin/env python3
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
STEP5_REFINED = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"
STEP04_OMICS_ROWS = ROOT / "04_disease_context" / "04_outputs" / "no_bias_omics_context_target_rows.csv"
STEP04_FORMAL = ROOT / "04_disease_context" / "04_outputs" / "processed_omics_rebuild" / "pca_qc" / "step04_formal_candidate_gene_table.csv"
OUT = ROOT / "06_network" / "04_outputs" / "replication_validation"
REPORT = ROOT / "06_network" / "06_report"

for path in [OUT, REPORT]:
    path.mkdir(parents=True, exist_ok=True)


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def normalize_direction(value: Any) -> str:
    text = str(value).strip().lower()
    if text in {"up_in_model", "up_in_disease_model", "up"}:
        return "up"
    if text in {"down_in_model", "down_in_disease_model", "down"}:
        return "down"
    return ""


def split_dataset_ids(value: Any) -> set[str]:
    tokens = []
    for item in str(value).replace(",", ";").split(";"):
        text = item.strip()
        if text and text.upper() not in {"NAN", "NONE", "NULL"}:
            tokens.append(text)
    return set(tokens)


def md_table(df: pd.DataFrame, max_rows: int = 80) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def read_step5_candidates() -> pd.DataFrame:
    if not STEP5_REFINED.exists():
        raise FileNotFoundError(f"Step05 refined candidates not found: {STEP5_REFINED}")
    df = pd.read_csv(STEP5_REFINED)
    df["gene"] = df["Gene symbol"].map(norm_gene)
    df["layer_type"] = "cell_layer"
    df["layer_name"] = df.get("cell_layer", "").fillna("").astype(str)
    df["analysis_unit"] = "cell_layer:" + df["layer_name"]
    df["candidate_direction"] = df.get("direction", "").map(normalize_direction)
    if "omics_target_sets" not in df.columns:
        df["omics_target_sets"] = ""
    return df[df["gene"].ne("")].copy()


def read_omics_rows() -> pd.DataFrame:
    parts = []
    if STEP04_OMICS_ROWS.exists():
        omics = pd.read_csv(STEP04_OMICS_ROWS)
        omics = omics.rename(columns={"Gene symbol": "gene"})
        parts.append(omics)
    if STEP04_FORMAL.exists():
        formal = pd.read_csv(STEP04_FORMAL)
        if "gene" in formal.columns:
            formal = formal.copy()
            if "target_set_id" not in formal.columns and "dataset_id" in formal.columns:
                formal["target_set_id"] = formal["dataset_id"]
            parts.append(formal)
    if not parts:
        return pd.DataFrame()
    df = pd.concat(parts, ignore_index=True, sort=False)
    df["gene"] = df["gene"].map(norm_gene)
    df = df[df["gene"].ne("")].copy()
    if "target_set_id" not in df.columns and "dataset_id" in df.columns:
        df["target_set_id"] = df["dataset_id"]
    if "dataset_id" not in df.columns and "target_set_id" in df.columns:
        df["dataset_id"] = df["target_set_id"]
    for col in ["cell_layer", "structure_layer", "direction", "dataset_id", "target_set_id"]:
        if col not in df.columns:
            df[col] = ""
    df["omics_direction"] = df["direction"].map(normalize_direction)
    df["target_set_id"] = df["target_set_id"].fillna("").astype(str)
    df["dataset_id"] = df["dataset_id"].fillna("").astype(str)
    missing_dataset = df["dataset_id"].str.strip().eq("")
    df.loc[missing_dataset, "dataset_id"] = df.loc[missing_dataset, "target_set_id"]
    df["padj"] = pd.to_numeric(df.get("padj", 1), errors="coerce").fillna(1.0)
    df["log2FC"] = pd.to_numeric(df.get("log2FC", 0), errors="coerce").fillna(0.0)
    return df.drop_duplicates(["gene", "dataset_id", "cell_layer", "structure_layer", "omics_direction", "padj", "log2FC"])


def tier_from_counts(same_sig: int, same_any: int, opposite_sig: int, total: int) -> str:
    if total == 0:
        return "unavailable"
    if opposite_sig > 0:
        return "conflicting"
    if same_sig >= 2:
        return "strong"
    if same_sig >= 1 and same_any >= 2:
        return "moderate"
    if same_sig >= 1 or same_any >= 1:
        return "single_dataset"
    return "weak"


def score_from_tier(tier: str) -> float:
    return {
        "strong": 1.0,
        "moderate": 0.75,
        "single_dataset": 0.45,
        "weak": 0.15,
        "conflicting": -0.5,
        "unavailable": 0.0,
    }.get(str(tier), 0.0)


def main() -> None:
    candidates = read_step5_candidates()
    omics = read_omics_rows()
    dataset_rows = []
    summary_rows = []
    for _, cand in candidates.iterrows():
        gene = cand["gene"]
        layer_name = str(cand.get("layer_name", ""))
        cand_dir = cand.get("candidate_direction", "")
        source_dataset_ids = split_dataset_ids(cand.get("omics_target_sets", ""))
        evidence = omics[omics["gene"].eq(gene)].copy()
        if layer_name:
            layer_specific = evidence[evidence["cell_layer"].fillna("").astype(str).eq(layer_name)]
            if not layer_specific.empty:
                evidence = layer_specific
        evidence["same_direction"] = evidence["omics_direction"].eq(cand_dir) & evidence["omics_direction"].ne("")
        evidence["opposite_direction"] = evidence["omics_direction"].ne(cand_dir) & evidence["omics_direction"].ne("") & (cand_dir != "")
        evidence["significant"] = evidence["padj"].le(0.05)
        evidence["source_dataset_used_for_step05"] = evidence["dataset_id"].astype(str).isin(source_dataset_ids)
        independent = evidence[~evidence["source_dataset_used_for_step05"]].copy()
        for _, ev in evidence.iterrows():
            dataset_rows.append({
                "analysis_unit": cand["analysis_unit"],
                "layer_type": cand["layer_type"],
                "layer_name": layer_name,
                "gene": gene,
                "candidate_direction": cand_dir,
                "dataset_id": ev.get("dataset_id", ""),
                "target_set_id": ev.get("target_set_id", ""),
                "cell_layer": ev.get("cell_layer", ""),
                "structure_layer": ev.get("structure_layer", ""),
                "omics_direction": ev.get("omics_direction", ""),
                "log2FC": ev.get("log2FC", 0.0),
                "padj": ev.get("padj", 1.0),
                "same_direction": bool(ev.get("same_direction", False)),
                "opposite_direction": bool(ev.get("opposite_direction", False)),
                "significant": bool(ev.get("significant", False)),
                "source_dataset_used_for_step05": bool(ev.get("source_dataset_used_for_step05", False)),
                "independent_validation_dataset": not bool(ev.get("source_dataset_used_for_step05", False)),
            })
        total = int(independent["dataset_id"].nunique()) if not independent.empty else 0
        same_sig = int(independent.loc[independent["same_direction"] & independent["significant"], "dataset_id"].nunique()) if not independent.empty else 0
        same_any = int(independent.loc[independent["same_direction"], "dataset_id"].nunique()) if not independent.empty else 0
        opposite_sig = int(independent.loc[independent["opposite_direction"] & independent["significant"], "dataset_id"].nunique()) if not independent.empty else 0
        opposite_any = int(independent.loc[independent["opposite_direction"], "dataset_id"].nunique()) if not independent.empty else 0
        tier = tier_from_counts(same_sig, same_any, opposite_sig, total)
        if total == 0 and not evidence.empty:
            tier = "not_independent_single_source"
        summary_rows.append({
            "analysis_unit": cand["analysis_unit"],
            "layer_type": cand["layer_type"],
            "layer_name": layer_name,
            "gene": gene,
            "candidate_direction": cand_dir,
            "supporting_dataset_count": same_sig,
            "same_direction_dataset_count": same_any,
            "opposite_dataset_count": opposite_sig,
            "opposite_any_dataset_count": opposite_any,
            "total_evaluated_dataset_count": total,
            "direction_consistency": same_any / total if total else 0.0,
            "derivation_source_dataset_count": int(evidence.loc[evidence["source_dataset_used_for_step05"], "dataset_id"].nunique()) if not evidence.empty else 0,
            "derivation_best_padj": float(evidence["padj"].min()) if not evidence.empty else 1.0,
            "best_replication_padj": float(independent["padj"].min()) if not independent.empty else 1.0,
            "replication_tier": tier,
            "replication_score": score_from_tier(tier),
        })
    dataset_level = pd.DataFrame(dataset_rows)
    summary = pd.DataFrame(summary_rows)
    dataset_level.to_csv(OUT / "candidate_dataset_level_evidence.csv", index=False, encoding="utf-8-sig")
    summary.to_csv(OUT / "candidate_replication_summary.csv", index=False, encoding="utf-8-sig")
    summary.to_csv(OUT / "replication_validation_summary.csv", index=False, encoding="utf-8-sig")
    meta = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "candidate_rows": int(len(candidates)),
        "dataset_level_rows": int(len(dataset_level)),
        "strong": int((summary["replication_tier"] == "strong").sum()) if not summary.empty else 0,
        "moderate": int((summary["replication_tier"] == "moderate").sum()) if not summary.empty else 0,
        "single_dataset": int((summary["replication_tier"] == "single_dataset").sum()) if not summary.empty else 0,
        "conflicting": int((summary["replication_tier"] == "conflicting").sum()) if not summary.empty else 0,
        "rule": "Replication supports Step09 weighting only; it does not delete Step05 candidates.",
    }
    (OUT / "replication_validation_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step6_replication_validation_report.md").write_text(
        "# Step 6c replication validation report\n\n"
        "This module checks whether Step05 cell-layer candidates have same-direction evidence "
        "in independent Step04 datasets or contrasts. Single-dataset support is retained as "
        "a lower replication tier and is not a deletion rule.\n\n"
        "## Summary\n\n"
        + md_table(summary)
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
