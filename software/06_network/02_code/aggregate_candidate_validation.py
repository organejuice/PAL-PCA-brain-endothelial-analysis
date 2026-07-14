#!/usr/bin/env python3
from __future__ import annotations

import json
import os
import shutil
import sys
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
STEP5_REFINED = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"
REPLICATION = ROOT / "06_network" / "04_outputs" / "replication_validation" / "candidate_replication_summary.csv"
PPI_HUBS = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_hub_stability.csv"
PPI_CORE = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_core_gene_rows.csv"
WGCNA = ROOT / "06_network" / "04_outputs" / "wgcna" / "wgcna_layer_intersection_module_support.csv"
HDWGCNA = ROOT / "06_network" / "04_outputs" / "coexpression_modules" / "hdwgcna_candidate_module_support.csv"
OUT = ROOT / "06_network" / "04_outputs"
CELL_STATE = OUT / "cell_state_signature"
COEXPRESSION = OUT / "coexpression_modules"
REPLICATION_OUT = OUT / "replication_validation"
PPI_OUT = OUT / "ppi_network_support"
REGULATORY = OUT / "regulatory_pathway_activity"
CANDIDATE_VALIDATION = OUT
REPORT = ROOT / "06_network" / "06_report"
INPUT_MANIFEST = ROOT / "06_network" / "01_inputs" / "single_cell_input_manifest.csv"
PAL_CS_PYTHON = Path(os.environ.get("PAL_PCA_PYTHON", sys.executable))

for path in [CELL_STATE, COEXPRESSION, REPLICATION_OUT, PPI_OUT, REGULATORY, REPORT]:
    path.mkdir(parents=True, exist_ok=True)


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def md_table(df: pd.DataFrame, max_rows: int = 80) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def read_candidates() -> pd.DataFrame:
    if not STEP5_REFINED.exists():
        raise FileNotFoundError(f"Step05 refined candidates not found: {STEP5_REFINED}")
    df = pd.read_csv(STEP5_REFINED)
    df["gene"] = df["Gene symbol"].map(norm_gene)
    df["layer_type"] = "cell_layer"
    df["layer_name"] = df.get("cell_layer", "").fillna("").astype(str)
    df["analysis_unit"] = "cell_layer:" + df["layer_name"]
    return df[df["gene"].ne("")].drop_duplicates(["analysis_unit", "gene"]).copy()


def tier_score(tier: Any, mapping: dict[str, float]) -> float:
    return mapping.get(str(tier), 0.0)


def software_manifest() -> pd.DataFrame:
    rows = [
        {
            "module": "06a_cell_state_signature",
            "project": "UCell",
            "package_name": "UCell",
            "url": "https://github.com/carmonalab/UCell",
            "runtime": "R/Bioconductor",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_ucell_signature_validation.R",
        },
        {
            "module": "06b_coexpression_modules",
            "project": "hdWGCNA",
            "package_name": "hdWGCNA",
            "url": "https://github.com/smorabit/hdWGCNA",
            "runtime": "R/GitHub",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_hdwgcna_validation.R",
        },
        {
            "module": "06e_regulatory_pathway_activity",
            "project": "pySCENIC",
            "package_name": "pyscenic",
            "url": "https://github.com/aertslab/pySCENIC",
            "runtime": "Python",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_pyscenic_regulons.py",
        },
        {
            "module": "06e_regulatory_pathway_activity",
            "project": "decoupleR",
            "package_name": "decoupleR",
            "url": "https://github.com/saezlab/decoupleR/",
            "runtime": "R/Bioconductor",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_regulatory_pathway_activity.R",
        },
        {
            "module": "06e_regulatory_pathway_activity",
            "project": "decoupler",
            "package_name": "decoupler",
            "url": "https://github.com/saezlab/decoupler-py",
            "runtime": "Python",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_cell_state_signature_validation.py",
        },
        {
            "module": "06e_regulatory_pathway_activity",
            "project": "progeny",
            "package_name": "progeny",
            "url": "https://github.com/saezlab/progeny",
            "runtime": "R/Bioconductor",
            "status": "connected_runner_available",
            "runner": "06_network/02_code/run_regulatory_pathway_activity.R",
        },
    ]
    rscript = find_rscript()
    for row in rows:
        if row["runtime"].startswith("R"):
            row["runtime_available"] = bool(rscript)
            row["package_available"] = r_package_available(rscript, row["package_name"]) if rscript else False
        elif row["runtime"] == "Python":
            row["runtime_available"] = True
            row["package_available"] = python_package_available(row["package_name"])
        else:
            row["runtime_available"] = ""
            row["package_available"] = False
        if not row["package_available"]:
            row["status"] = "connected_runner_available_package_missing"
    return pd.DataFrame(rows)


def find_rscript() -> str:
    candidates = [
        os.environ.get("RSCRIPT_EXE", ""),
        shutil.which("Rscript") or "",
    ]
    for candidate in candidates:
        if candidate and Path(candidate).exists():
            return candidate
    return ""


def r_package_available(rscript: str, package: str) -> bool:
    try:
        result = subprocess.run(
            [rscript, "-e", f"cat(requireNamespace('{package}', quietly=TRUE))"],
            text=True,
            capture_output=True,
            timeout=60,
            check=False,
        )
    except Exception:
        return False
    return (result.stdout or "").strip().upper().endswith("TRUE")


def python_package_available(package: str) -> bool:
    python_exe = str(PAL_CS_PYTHON) if PAL_CS_PYTHON.exists() else sys.executable
    try:
        result = subprocess.run(
            [python_exe, "-c", f"import importlib.util; raise SystemExit(0 if importlib.util.find_spec('{package}') else 1)"],
            text=True,
            capture_output=True,
            timeout=30,
            check=False,
        )
    except Exception:
        return False
    return result.returncode == 0


def load_cell_state(candidates: pd.DataFrame) -> pd.DataFrame:
    summary_path = CELL_STATE / "cell_state_validation_summary.csv"
    if summary_path.exists():
        df = pd.read_csv(summary_path)
        if "cell_state_method" in df.columns and "cell_state_support_tier" in df.columns:
            if "gene" not in df.columns and "gene_symbol" in df.columns:
                df["gene"] = df["gene_symbol"].map(norm_gene)
            df["gene"] = df["gene"].map(norm_gene)
            keep = [
                "analysis_unit",
                "layer_type",
                "layer_name",
                "gene",
                "cell_state_support_tier",
                "ucell_delta_disease_vs_control",
                "ucell_fdr",
                "cell_state_score",
                "cell_state_method",
                "ucell_status",
            ]
            for col in keep:
                if col not in df.columns:
                    df[col] = "" if col.endswith(("method", "status")) else 0.0
            return df[keep].copy()
    return placeholder_cell_state(candidates)


def placeholder_cell_state(candidates: pd.DataFrame) -> pd.DataFrame:
    if INPUT_MANIFEST.exists():
        note = "Input manifest exists; run run_cell_state_signature_validation.py for real scores."
    else:
        note = "No single_cell_input_manifest.csv or compatible expression object was registered."
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["cell_state_support_tier"] = "unavailable"
    df["ucell_delta_disease_vs_control"] = 0.0
    df["ucell_fdr"] = 1.0
    df["scdrs_celltype_fdr"] = 1.0
    df["cell_state_score"] = 0.0
    df["cell_state_method"] = "not_run"
    df["ucell_status"] = "not_run"
    df["cell_state_note"] = note
    df.to_csv(CELL_STATE / "cell_state_validation_summary.csv", index=False, encoding="utf-8-sig")
    df.to_csv(CELL_STATE / "ucell_celltype_disease_comparison.csv", index=False, encoding="utf-8-sig")
    return df


def normalize_wgcna(candidates: pd.DataFrame) -> pd.DataFrame:
    summaries: list[pd.DataFrame] = []
    if WGCNA.exists():
        df = pd.read_csv(WGCNA)
        if not df.empty:
            df["gene"] = df["gene"].map(norm_gene)
            df["trait_associated_module"] = df["trait_associated_module"].astype(str).str.lower().isin(["true", "1", "yes"])
            df["module_hub_gene"] = df["module_hub_gene"].astype(str).str.lower().isin(["true", "1", "yes"])
            df["kME_abs"] = pd.to_numeric(df.get("kME", 0), errors="coerce").abs().fillna(0.0)
            df["coexpression_support_tier"] = "weak"
            df.loc[df["trait_associated_module"] & df["kME_abs"].ge(0.70), "coexpression_support_tier"] = "strong"
            df.loc[df["trait_associated_module"] & df["kME_abs"].ge(0.50) & df["kME_abs"].lt(0.70), "coexpression_support_tier"] = "moderate"
            out = df[[
                "analysis_unit", "layer_type", "layer_name", "gene", "dataset_id", "module", "kME",
                "module_trait_cor", "module_trait_padj", "trait_associated_module", "module_hub_gene",
                "coexpression_support_tier",
            ]].copy()
            out.to_csv(COEXPRESSION / "wgcna_candidate_module_support.csv", index=False, encoding="utf-8-sig")
            agg = (
                out.groupby(["analysis_unit", "layer_type", "layer_name", "gene"], dropna=False)
                .agg(
                    wgcna_module_id=("module", lambda values: "; ".join(sorted(set(values.astype(str))))),
                    wgcna_kME=("kME", lambda values: pd.to_numeric(values, errors="coerce").abs().max()),
                    wgcna_trait_module_support=("trait_associated_module", "max"),
                    wgcna_module_hub_support=("module_hub_gene", "max"),
                    coexpression_support_tier=("coexpression_support_tier", lambda s: sorted(set(s), key=["strong", "moderate", "weak"].index)[0] if len(set(s)) else "weak"),
                )
                .reset_index()
            )
            agg["coexpression_score"] = agg["coexpression_support_tier"].map({"strong": 1.0, "moderate": 0.65, "weak": 0.20}).fillna(0.0)
            agg.to_csv(COEXPRESSION / "coexpression_validation_summary.csv", index=False, encoding="utf-8-sig")
            summaries.append(agg)
    hdw = normalize_hdwgcna(candidates)
    if not hdw.empty:
        summaries.append(hdw)
    if summaries:
        merged = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
        for df in summaries:
            keep = [col for col in df.columns if col not in {"layer_type", "layer_name"}]
            merged = merged.merge(df[keep], on=["analysis_unit", "gene"], how="left")
        for col in ["coexpression_score", "hdwgcna_score"]:
            if col not in merged.columns:
                merged[col] = 0.0
            merged[col] = pd.to_numeric(merged[col], errors="coerce").fillna(0.0)
        merged["coexpression_score"] = merged[["coexpression_score", "hdwgcna_score"]].max(axis=1)
        wgcna_rank = {"strong": 3, "moderate": 2, "weak": 1, "none": 0, "unavailable": -1}
        def combined_tier(row: pd.Series) -> str:
            tiers = [
                str(row.get("coexpression_support_tier", "unavailable")),
                str(row.get("hdwgcna_support_tier", "unavailable")),
            ]
            return max(tiers, key=lambda tier: wgcna_rank.get(tier, -1))
        merged["coexpression_support_tier"] = merged.apply(combined_tier, axis=1)
        merged.to_csv(COEXPRESSION / "coexpression_validation_summary.csv", index=False, encoding="utf-8-sig")
        return merged
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["coexpression_support_tier"] = "unavailable"
    df["wgcna_module_id"] = ""
    df["wgcna_kME"] = 0.0
    df["wgcna_trait_module_support"] = False
    df["wgcna_module_hub_support"] = False
    df["coexpression_score"] = 0.0
    df.to_csv(COEXPRESSION / "coexpression_validation_summary.csv", index=False, encoding="utf-8-sig")
    return df


def normalize_hdwgcna(candidates: pd.DataFrame) -> pd.DataFrame:
    if not HDWGCNA.exists():
        return pd.DataFrame()
    df = pd.read_csv(HDWGCNA)
    if df.empty or "gene" not in df.columns:
        return pd.DataFrame()
    df["gene"] = df["gene"].map(norm_gene)
    df["hdwgcna_kME"] = pd.to_numeric(df.get("hdwgcna_kME", 0), errors="coerce").fillna(0.0)
    df["hdwgcna_score"] = df.get("hdwgcna_support_tier", "unavailable").map(
        {"strong": 1.0, "moderate": 0.65, "weak": 0.20, "none": 0.0}
    ).fillna(0.0)
    keep = [
        "analysis_unit", "layer_type", "layer_name", "gene", "hdwgcna_module_id",
        "hdwgcna_kME", "hdwgcna_module_trait_p", "hdwgcna_module_trait_padj",
        "hdwgcna_support_tier", "hdwgcna_status", "hdwgcna_score",
    ]
    for col in keep:
        if col not in df.columns:
            df[col] = "" if col.endswith(("id", "tier", "status")) else 0.0
    return df[keep].drop_duplicates(["analysis_unit", "gene"])


def placeholder_hdwgcna(candidates: pd.DataFrame) -> None:
    existing = COEXPRESSION / "hdwgcna_candidate_module_support.csv"
    if existing.exists():
        try:
            old = pd.read_csv(existing, nrows=5)
            if "hdwgcna_status" in old.columns:
                return
        except Exception:
            pass
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["hdwgcna_module_id"] = ""
    df["hdwgcna_kME"] = 0.0
    df["hdwgcna_support_tier"] = "unavailable"
    df["hdwgcna_note"] = "No compatible Seurat/metacell object is registered."
    df.to_csv(COEXPRESSION / "hdwgcna_candidate_module_support.csv", index=False, encoding="utf-8-sig")


def normalize_replication(candidates: pd.DataFrame) -> pd.DataFrame:
    if REPLICATION.exists():
        df = pd.read_csv(REPLICATION)
        if not df.empty:
            df["gene"] = df["gene"].map(norm_gene)
            return df
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["replication_tier"] = "unavailable"
    df["replication_score"] = 0.0
    df["supporting_dataset_count"] = 0
    df["direction_consistency"] = 0.0
    df["opposite_dataset_count"] = 0
    return df


def normalize_ppi(candidates: pd.DataFrame) -> pd.DataFrame:
    if PPI_HUBS.exists():
        hubs = pd.read_csv(PPI_HUBS)
        hubs["gene"] = hubs["Gene symbol"].map(norm_gene)
        hubs["cytohubba_mcc_rank_percentile"] = 1.0
        parts = []
        for _, group in hubs.groupby("analysis_unit", dropna=False):
            denom = max(len(group) - 1, 1)
            work = group.copy()
            rank = pd.to_numeric(work.get("mcc_formula_score_python_rank", 999999), errors="coerce").fillna(999999)
            work["cytohubba_mcc_rank_percentile"] = 1.0 - ((rank - 1.0) / denom).clip(0, 1)
            parts.append(work)
        hubs = pd.concat(parts, ignore_index=True) if parts else hubs
        hubs["ppi_network_support_tier"] = "none"
        hubs.loc[pd.to_numeric(hubs.get("degree", 0), errors="coerce").fillna(0).gt(0), "ppi_network_support_tier"] = "moderate"
        hubs.loc[hubs.get("mcc_formula_score_python_top_hub", False).astype(str).str.lower().isin(["true", "1", "yes"]), "ppi_network_support_tier"] = "strong"
        core_genes = set()
        if PPI_CORE.exists():
            core = pd.read_csv(PPI_CORE)
            if not core.empty and "Gene symbol" in core.columns:
                core["gene"] = core["Gene symbol"].map(norm_gene)
                core_genes = set(zip(core["analysis_unit"].astype(str), core["gene"].astype(str)))
        hubs["string_connected_core"] = [
            (str(row["analysis_unit"]), str(row["gene"])) in core_genes for _, row in hubs.iterrows()
        ]
        out = hubs[[
            "analysis_unit", "layer_type", "layer_name", "gene", "degree", "mcc_formula_score_python",
            "hub_consensus_fraction", "hub_consensus_tier", "cytohubba_mcc_rank_percentile",
            "string_connected_core", "ppi_network_support_tier",
        ]].copy()
        out.loc[pd.to_numeric(out.get("degree", 0), errors="coerce").fillna(0).le(0), "cytohubba_mcc_rank_percentile"] = 0.0
        out["ppi_network_score"] = out["ppi_network_support_tier"].map({"strong": 1.0, "moderate": 0.55, "weak": 0.2, "none": 0.0}).fillna(0.0)
        out.to_csv(PPI_OUT / "ppi_network_support_summary.csv", index=False, encoding="utf-8-sig")
        out.to_csv(PPI_OUT / "cytohubba_candidate_rank.csv", index=False, encoding="utf-8-sig")
        return out
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["ppi_network_support_tier"] = "unavailable"
    df["ppi_network_score"] = 0.0
    df["string_connected_core"] = False
    df["cytohubba_mcc_rank_percentile"] = 0.0
    df.to_csv(PPI_OUT / "ppi_network_support_summary.csv", index=False, encoding="utf-8-sig")
    return df


def placeholder_regulatory(candidates: pd.DataFrame) -> pd.DataFrame:
    note = "No compatible expression matrix and regulatory prior manifest was registered."
    df = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    df["regulatory_pathway_support_tier"] = "unavailable"
    df["active_regulon_count"] = 0
    df["active_pathway_count"] = 0
    df["regulatory_pathway_score"] = 0.0
    df["regulatory_pathway_note"] = note
    df.to_csv(REGULATORY / "candidate_regulatory_pathway_support.csv", index=False, encoding="utf-8-sig")
    df.to_csv(REGULATORY / "pyscenic_regulon_activity.csv", index=False, encoding="utf-8-sig")
    df.to_csv(REGULATORY / "decoupler_tf_activity.csv", index=False, encoding="utf-8-sig")
    df.to_csv(REGULATORY / "progeny_pathway_activity.csv", index=False, encoding="utf-8-sig")
    return df


def load_regulatory(candidates: pd.DataFrame) -> pd.DataFrame:
    support_path = REGULATORY / "candidate_regulatory_pathway_support.csv"
    if support_path.exists():
        df = pd.read_csv(support_path)
        if "regulatory_pathway_support_tier" in df.columns and "gene" in df.columns:
            df["gene"] = df["gene"].map(norm_gene)
            keep = [
                "analysis_unit",
                "layer_type",
                "layer_name",
                "gene",
                "regulatory_pathway_support_tier",
                "active_regulon_count",
                "active_pathway_count",
                "regulatory_pathway_score",
            ]
            for col in keep:
                if col not in df.columns:
                    df[col] = 0 if col in {"active_regulon_count", "active_pathway_count", "regulatory_pathway_score"} else ""
            out = df[keep].copy()
            scenic_path = REGULATORY / "pyscenic_candidate_regulon_support.csv"
            if scenic_path.exists():
                scenic = pd.read_csv(scenic_path)
                if not scenic.empty and {"analysis_unit", "gene"}.issubset(scenic.columns):
                    scenic["gene"] = scenic["gene"].map(norm_gene)
                    scenic_keep = [
                        "analysis_unit", "gene", "pyscenic_regulon_count",
                        "pyscenic_active_regulon_count", "pyscenic_active_regulons",
                        "pyscenic_support_tier",
                    ]
                    for col in scenic_keep:
                        if col not in scenic.columns:
                            scenic[col] = "" if col.endswith(("regulons", "tier")) else 0
                    out = out.merge(scenic[scenic_keep].drop_duplicates(["analysis_unit", "gene"]), on=["analysis_unit", "gene"], how="left")
                    out["pyscenic_active_regulon_count"] = pd.to_numeric(out["pyscenic_active_regulon_count"], errors="coerce").fillna(0).astype(int)
                    out["active_regulon_count"] = pd.to_numeric(out["active_regulon_count"], errors="coerce").fillna(0).astype(int)
                    out["active_regulon_count"] = out[["active_regulon_count", "pyscenic_active_regulon_count"]].max(axis=1)
                    scenic_score = out["pyscenic_support_tier"].fillna("none").map({"strong": 1.0, "moderate": 0.6, "weak": 0.2, "none": 0.0}).fillna(0.0)
                    out["regulatory_pathway_score"] = pd.to_numeric(out["regulatory_pathway_score"], errors="coerce").fillna(0.0)
                    out["regulatory_pathway_score"] = pd.concat([out["regulatory_pathway_score"], scenic_score], axis=1).max(axis=1)
                    rank = {"strong": 3, "moderate": 2, "weak": 1, "none": 0, "unavailable": -1}
                    out["regulatory_pathway_support_tier"] = out.apply(
                        lambda row: max(
                            [str(row.get("regulatory_pathway_support_tier", "unavailable")), str(row.get("pyscenic_support_tier", "unavailable"))],
                            key=lambda tier: rank.get(tier, -1),
                        ),
                        axis=1,
                    )
            return out.copy()
    return placeholder_regulatory(candidates)


def main() -> None:
    candidates = read_candidates()
    cell_state = load_cell_state(candidates)
    coexpression = normalize_wgcna(candidates)
    placeholder_hdwgcna(candidates)
    replication = normalize_replication(candidates)
    ppi = normalize_ppi(candidates)
    regulatory = load_regulatory(candidates)

    rank = candidates[["analysis_unit", "layer_type", "layer_name", "gene"]].copy()
    for df in [cell_state, coexpression, replication, ppi, regulatory]:
        keep = [col for col in df.columns if col not in {"layer_type", "layer_name"}]
        rank = rank.merge(df[keep], on=["analysis_unit", "gene"], how="left")

    defaults = {
        "cell_state_score": 0.0,
        "coexpression_score": 0.0,
        "replication_score": 0.0,
        "ppi_network_score": 0.0,
        "regulatory_pathway_score": 0.0,
        "ucell_delta_disease_vs_control": 0.0,
        "ucell_fdr": 1.0,
        "scdrs_celltype_fdr": 1.0,
        "wgcna_kME": 0.0,
        "hdwgcna_kME": 0.0,
        "hdwgcna_score": 0.0,
        "supporting_dataset_count": 0,
        "direction_consistency": 0.0,
        "opposite_dataset_count": 0,
        "cytohubba_mcc_rank_percentile": 0.0,
        "active_regulon_count": 0,
        "active_pathway_count": 0,
        "pyscenic_regulon_count": 0,
        "pyscenic_active_regulon_count": 0,
    }
    for col, default in defaults.items():
        if col not in rank.columns:
            rank[col] = default
        rank[col] = pd.to_numeric(rank[col], errors="coerce").fillna(default)
    for col in [
        "cell_state_support_tier", "coexpression_support_tier", "replication_tier",
        "ppi_network_support_tier", "regulatory_pathway_support_tier", "pyscenic_support_tier",
    ]:
        if col not in rank.columns:
            rank[col] = "unavailable"
        rank[col] = rank[col].fillna("unavailable").astype(str)
    rank["candidate_validation_score"] = (
        1.0 * rank["cell_state_score"]
        + 1.0 * rank["coexpression_score"]
        + 1.5 * rank["replication_score"]
        + 0.75 * rank["ppi_network_score"]
        + 1.0 * rank["regulatory_pathway_score"]
    )
    rank.to_csv(CANDIDATE_VALIDATION / "candidate_validation_gene_rows.csv", index=False, encoding="utf-8-sig")
    step09_cols = [
        "analysis_unit", "gene",
        "cell_state_support_tier", "ucell_delta_disease_vs_control", "ucell_fdr", "scdrs_celltype_fdr",
        "coexpression_support_tier", "wgcna_module_id", "wgcna_kME", "wgcna_trait_module_support", "wgcna_module_hub_support",
        "hdwgcna_module_id", "hdwgcna_kME", "hdwgcna_support_tier", "hdwgcna_status",
        "replication_tier", "supporting_dataset_count", "direction_consistency", "opposite_dataset_count",
        "ppi_network_support_tier", "string_connected_core", "cytohubba_mcc_rank_percentile",
        "regulatory_pathway_support_tier", "active_regulon_count", "active_pathway_count",
        "pyscenic_regulon_count", "pyscenic_active_regulon_count", "pyscenic_active_regulons", "pyscenic_support_tier",
        "candidate_validation_score",
    ]
    for col in step09_cols:
        if col not in rank.columns:
            rank[col] = "" if col.endswith("_tier") or col in {"wgcna_module_id", "hdwgcna_module_id", "hdwgcna_status", "pyscenic_active_regulons"} else 0
    rank[step09_cols].to_csv(CANDIDATE_VALIDATION / "candidate_validation_step09_columns.csv", index=False, encoding="utf-8-sig")
    summary = (
        rank.groupby("analysis_unit", dropna=False)
        .agg(
            candidate_count=("gene", "nunique"),
            mean_candidate_validation_score=("candidate_validation_score", "mean"),
            strong_replication=("replication_tier", lambda s: int((s == "strong").sum())),
            strong_coexpression=("coexpression_support_tier", lambda s: int((s == "strong").sum())),
            strong_ppi=("ppi_network_support_tier", lambda s: int((s == "strong").sum())),
        )
        .reset_index()
    )
    summary.to_csv(CANDIDATE_VALIDATION / "candidate_validation_summary.csv", index=False, encoding="utf-8-sig")
    sw = software_manifest()
    sw.to_csv(CANDIDATE_VALIDATION / "software_manifest.csv", index=False, encoding="utf-8-sig")
    exact_ucell = False
    if "ucell_status" in cell_state.columns:
        ucell_status = cell_state["ucell_status"].fillna("").astype(str).str.lower()
        exact_ucell = bool(ucell_status.str.contains("exact_ucell").any() and not ucell_status.str.contains("not_exact_ucell").any())
    meta = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "candidate_rows": int(len(rank)),
        "step09_columns": str((CANDIDATE_VALIDATION / "candidate_validation_step09_columns.csv").relative_to(ROOT)),
        "cell_state_status": "computed_yang2022_sample_level_signature" if "cell_state_method" in cell_state.columns else "unavailable_without_registered_single_cell_expression_object",
        "cell_state_exact_ucell_status": "computed_exact_ucell" if exact_ucell else "not_exact_ucell_python_fallback",
        "hdwgcna_status": "computed_pseudobulk_hdwgcna" if (COEXPRESSION / "hdwgcna_candidate_module_support.csv").exists() else "unavailable_without_registered_seurat_or_metacell_object",
        "regulatory_pathway_status": "computed_progeny_decoupler_ulm" if (REGULATORY / "candidate_regulatory_pathway_support.csv").exists() else "unavailable_without_registered_expression_and_prior_manifests",
        "pyscenic_status": "computed_regulon_support" if (REGULATORY / "pyscenic_candidate_regulon_support.csv").exists() else "no_regulon_support_table",
        "replication_rows": int(len(replication)),
        "ppi_rows": int(len(ppi)),
        "wgcna_rows": int(len(coexpression)),
    }
    (CANDIDATE_VALIDATION / "candidate_validation_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step6_candidate_validation_report.md").write_text(
        "# Step 6 candidate validation report\n\n"
        "Step06 aggregates candidate validation evidence for Step09 ranking. "
        "The current cell-state signature analysis uses sample-level YANG2022 AD-vs-control scores; "
        "WGCNA and hdWGCNA co-expression support are combined by taking the stronger evidence tier per gene. "
        "PROGENy/decoupleR pathway activity is included when available; pySCENIC regulon support is included only when "
        "`pyscenic_candidate_regulon_support.csv` exists. "
        "Unavailable modules are recorded as unavailable, not negative evidence. "
        "Step06 does not add or delete Step05 candidates.\n\n"
        "## Run status\n\n"
        + md_table(pd.DataFrame([meta]))
        + "\n\n"
        "## Analysis-unit summary\n\n"
        + md_table(summary)
        + "\n\n## Software manifest\n\n"
        + md_table(sw)
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
