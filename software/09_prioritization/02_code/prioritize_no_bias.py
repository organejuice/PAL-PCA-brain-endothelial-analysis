#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
STEP5 = ROOT / "05_intersection" / "04_outputs" / "step5_summary.json"
LAYER_INTERSECTIONS = ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv"
NETWORK_SUMMARY = ROOT / "06_network" / "04_outputs" / "layer_network_summary.csv"
FORMAL_PPI_SUMMARY = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_summary.csv"
FORMAL_PPI_CORE_GENES = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_core_gene_rows.csv"
FORMAL_PPI_HUB_STABILITY = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_hub_stability.csv"
WGCNA_SUPPORT = ROOT / "06_network" / "04_outputs" / "wgcna" / "wgcna_layer_intersection_module_support.csv"
CANDIDATE_VALIDATION = ROOT / "06_network" / "04_outputs" / "candidate_validation_step09_columns.csv"
PATHWAY_SUMMARY = ROOT / "07_pathway_analysis" / "04_outputs" / "layer_pathway_input_summary.csv"
FORMAL_ENRICHMENT_SUMMARY = ROOT / "07_pathway_analysis" / "04_outputs" / "formal_enrichment_summary.csv"
FORMAL_ENRICHMENT_RESULTS = ROOT / "07_pathway_analysis" / "04_outputs" / "formal_enrichment" / "layered_gprofiler_all_results.csv"
STEP04_FORMAL_CANDIDATES = ROOT / "04_disease_context" / "04_outputs" / "processed_omics_rebuild" / "pca_qc" / "step04_formal_candidate_gene_table.csv"
OUT = ROOT / "09_prioritization" / "04_outputs"
REPORTS = ROOT / "10_reports"

for p in [OUT, REPORTS]:
    p.mkdir(parents=True, exist_ok=True)


def label_from_count(n: int) -> str:
    if n >= 30:
        return "discovery-supported"
    if n >= 15:
        return "supportive"
    if n > 0:
        return "annotation-only"
    return "not-supported"


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def norm_gene(value) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def split_genes(value) -> list[str]:
    return [gene for gene in (norm_gene(token) for token in str(value).split(";")) if gene]


def read_layer_gene_rows(layers: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for _, row in layers.iterrows():
        path = ROOT / str(row.get("input_path", ""))
        if not path.exists():
            continue
        df = pd.read_csv(path)
        if "Gene symbol" not in df.columns:
            continue
        work = df.copy()
        work["gene"] = work["Gene symbol"].map(norm_gene)
        work = work[work["gene"].ne("")]
        work["layer_type"] = str(row.get("layer_type", ""))
        work["layer_name"] = str(row.get("layer_name", ""))
        work["analysis_unit"] = f"{row.get('layer_type', '')}:{row.get('layer_name', '')}"
        parts.append(work)
    if not parts:
        return pd.DataFrame()
    return pd.concat(parts, ignore_index=True)


def aggregate_step04_omics() -> pd.DataFrame:
    if not STEP04_FORMAL_CANDIDATES.exists():
        return pd.DataFrame(columns=["gene", "omics_dataset_count", "best_omics_abs_log2FC", "best_omics_padj", "omics_target_sets"])
    df = pd.read_csv(STEP04_FORMAL_CANDIDATES)
    if df.empty or "gene" not in df.columns:
        return pd.DataFrame(columns=["gene", "omics_dataset_count", "best_omics_abs_log2FC", "best_omics_padj", "omics_target_sets"])
    df["gene"] = df["gene"].map(norm_gene)
    df["abs_log2FC"] = pd.to_numeric(df.get("abs_log2FC", df.get("log2FC", 0)), errors="coerce").abs()
    df["padj"] = pd.to_numeric(df.get("padj", 1), errors="coerce")
    agg = (
        df.groupby("gene", dropna=False)
        .agg(
            omics_dataset_count=("dataset_id", "nunique"),
            best_omics_abs_log2FC=("abs_log2FC", "max"),
            best_omics_padj=("padj", "min"),
            omics_target_sets=("dataset_id", lambda values: "; ".join(sorted(set(values.astype(str))))),
        )
        .reset_index()
    )
    return agg


def aggregate_ppi_core() -> pd.DataFrame:
    if not FORMAL_PPI_CORE_GENES.exists():
        return pd.DataFrame(columns=["analysis_unit", "gene", "ppi_core_set_count", "ppi_core_sets"])
    df = pd.read_csv(FORMAL_PPI_CORE_GENES)
    if df.empty or "Gene symbol" not in df.columns:
        return pd.DataFrame(columns=["analysis_unit", "gene", "ppi_core_set_count", "ppi_core_sets"])
    df["gene"] = df["Gene symbol"].map(norm_gene)
    return (
        df.groupby(["analysis_unit", "gene"], dropna=False)
        .agg(
            ppi_core_set_count=("core_set_id", "nunique"),
            ppi_core_sets=("core_set_id", lambda values: "; ".join(sorted(set(values.astype(str))))),
        )
        .reset_index()
    )


def aggregate_ppi_hubs() -> pd.DataFrame:
    if not FORMAL_PPI_HUB_STABILITY.exists():
        return pd.DataFrame(columns=["analysis_unit", "gene", "ppi_degree", "ppi_mcc", "ppi_hub_consensus_fraction", "ppi_hub_consensus_tier"])
    df = pd.read_csv(FORMAL_PPI_HUB_STABILITY)
    if df.empty or "Gene symbol" not in df.columns:
        return pd.DataFrame(columns=["analysis_unit", "gene", "ppi_degree", "ppi_mcc", "ppi_hub_consensus_fraction", "ppi_hub_consensus_tier"])
    df["gene"] = df["Gene symbol"].map(norm_gene)
    return df[[
        "analysis_unit",
        "gene",
        "degree",
        "mcc_formula_score_python",
        "hub_consensus_fraction",
        "hub_consensus_tier",
    ]].rename(columns={
        "degree": "ppi_degree",
        "mcc_formula_score_python": "ppi_mcc",
        "hub_consensus_fraction": "ppi_hub_consensus_fraction",
        "hub_consensus_tier": "ppi_hub_consensus_tier",
    })


def aggregate_wgcna() -> pd.DataFrame:
    if not WGCNA_SUPPORT.exists():
        return pd.DataFrame(columns=["analysis_unit", "gene", "wgcna_trait_module_support", "wgcna_module_hub_support"])
    df = pd.read_csv(WGCNA_SUPPORT)
    if df.empty:
        return pd.DataFrame(columns=["analysis_unit", "gene", "wgcna_trait_module_support", "wgcna_module_hub_support"])
    df["gene"] = df["gene"].map(norm_gene)
    df["trait_associated_module"] = df["trait_associated_module"].astype(str).str.lower().isin(["true", "1", "yes"])
    df["module_hub_gene"] = df["module_hub_gene"].astype(str).str.lower().isin(["true", "1", "yes"])
    return (
        df.groupby(["analysis_unit", "gene"], dropna=False)
        .agg(
            wgcna_dataset_count=("dataset_id", "nunique"),
            wgcna_trait_module_support=("trait_associated_module", "max"),
            wgcna_module_hub_support=("module_hub_gene", "max"),
            wgcna_modules=("module", lambda values: "; ".join(sorted(set(values.astype(str))))),
            best_abs_kME=("kME", lambda values: pd.to_numeric(values, errors="coerce").abs().max()),
            best_wgcna_module_trait_abs_cor=("module_trait_cor", lambda values: pd.to_numeric(values, errors="coerce").abs().max()),
        )
        .reset_index()
    )


def aggregate_pathway_hits() -> pd.DataFrame:
    if not FORMAL_ENRICHMENT_RESULTS.exists():
        return pd.DataFrame(columns=["analysis_unit", "gene", "pathway_formal_hit_count", "pathway_scopes"])
    df = pd.read_csv(FORMAL_ENRICHMENT_RESULTS, low_memory=False)
    if df.empty or "formal_priority_term" not in df.columns:
        return pd.DataFrame(columns=["analysis_unit", "gene", "pathway_formal_hit_count", "pathway_scopes"])
    formal = df[df["formal_priority_term"].astype(str).str.lower().isin(["true", "1", "yes"])].copy()
    rows = []
    for _, row in formal.iterrows():
        for gene in split_genes(row.get("hit_genes", "")):
            rows.append({
                "analysis_unit": str(row.get("analysis_unit", "")),
                "gene": gene,
                "analysis_scope": str(row.get("analysis_scope", "")),
                "term_name": str(row.get("term_name", "")),
            })
    if not rows:
        return pd.DataFrame(columns=["analysis_unit", "gene", "pathway_formal_hit_count", "pathway_scopes"])
    hits = pd.DataFrame(rows)
    return (
        hits.groupby(["analysis_unit", "gene"], dropna=False)
        .agg(
            pathway_formal_hit_count=("term_name", "nunique"),
            pathway_scopes=("analysis_scope", lambda values: "; ".join(sorted(set(values.astype(str))))),
            top_pathway_terms=("term_name", lambda values: "; ".join(list(dict.fromkeys(values.astype(str)))[:5])),
        )
        .reset_index()
    )


def aggregate_candidate_validation() -> pd.DataFrame:
    cols = [
        "analysis_unit", "gene",
        "cell_state_support_tier", "ucell_delta_disease_vs_control", "ucell_fdr", "scdrs_celltype_fdr",
        "coexpression_support_tier", "wgcna_module_id", "wgcna_kME",
        "hdwgcna_module_id", "hdwgcna_kME", "hdwgcna_support_tier", "hdwgcna_status",
        "replication_tier", "supporting_dataset_count", "direction_consistency", "opposite_dataset_count",
        "ppi_network_support_tier", "string_connected_core", "cytohubba_mcc_rank_percentile",
        "regulatory_pathway_support_tier", "active_regulon_count", "active_pathway_count",
        "pyscenic_regulon_count", "pyscenic_active_regulon_count", "pyscenic_active_regulons", "pyscenic_support_tier",
        "candidate_validation_score",
    ]
    if not CANDIDATE_VALIDATION.exists():
        return pd.DataFrame(columns=cols)
    df = pd.read_csv(CANDIDATE_VALIDATION)
    if df.empty:
        return pd.DataFrame(columns=cols)
    df["gene"] = df["gene"].map(norm_gene)
    for col in cols:
        if col not in df.columns:
            df[col] = ""
    return df[cols].drop_duplicates(["analysis_unit", "gene"])


def build_gene_level_rank(layers: pd.DataFrame) -> pd.DataFrame:
    genes = read_layer_gene_rows(layers)
    if genes.empty:
        return pd.DataFrame()
    base_cols = [
        "analysis_unit",
        "layer_type",
        "layer_name",
        "gene",
        "Compound support",
        "Target sources",
        "direction",
        "omics_target_sets",
    ]
    for col in base_cols:
        if col not in genes.columns:
            genes[col] = ""
    rank = genes[base_cols].drop_duplicates(["analysis_unit", "gene"]).copy()
    rank = rank.merge(aggregate_step04_omics(), on="gene", how="left")
    rank = rank.merge(aggregate_ppi_core(), on=["analysis_unit", "gene"], how="left")
    rank = rank.merge(aggregate_ppi_hubs(), on=["analysis_unit", "gene"], how="left")
    rank = rank.merge(aggregate_wgcna(), on=["analysis_unit", "gene"], how="left")
    rank = rank.merge(aggregate_pathway_hits(), on=["analysis_unit", "gene"], how="left")
    rank = rank.merge(aggregate_candidate_validation(), on=["analysis_unit", "gene"], how="left")

    numeric_defaults = {
        "omics_dataset_count": 0,
        "best_omics_abs_log2FC": 0,
        "best_omics_padj": 1,
        "ppi_core_set_count": 0,
        "ppi_degree": 0,
        "ppi_mcc": 0,
        "ppi_hub_consensus_fraction": 0,
        "wgcna_dataset_count": 0,
        "best_abs_kME": 0,
        "best_wgcna_module_trait_abs_cor": 0,
        "pathway_formal_hit_count": 0,
        "candidate_validation_score": 0,
        "ucell_delta_disease_vs_control": 0,
        "ucell_fdr": 1,
        "scdrs_celltype_fdr": 1,
        "wgcna_kME": 0,
        "hdwgcna_kME": 0,
        "supporting_dataset_count": 0,
        "direction_consistency": 0,
        "opposite_dataset_count": 0,
        "cytohubba_mcc_rank_percentile": 0,
        "active_regulon_count": 0,
        "active_pathway_count": 0,
        "pyscenic_regulon_count": 0,
        "pyscenic_active_regulon_count": 0,
    }
    for col, default in numeric_defaults.items():
        if col not in rank.columns:
            rank[col] = default
        rank[col] = pd.to_numeric(rank[col], errors="coerce").fillna(default)
    for col in ["wgcna_trait_module_support", "wgcna_module_hub_support"]:
        if col not in rank.columns:
            rank[col] = False
        rank[col] = rank[col].astype(str).str.lower().isin(["true", "1", "yes"])
    for col in ["string_connected_core"]:
        if col not in rank.columns:
            rank[col] = False
        rank[col] = rank[col].astype(str).str.lower().isin(["true", "1", "yes"])
    for col in [
        "cell_state_support_tier",
        "coexpression_support_tier",
        "hdwgcna_support_tier",
        "replication_tier",
        "ppi_network_support_tier",
        "regulatory_pathway_support_tier",
        "pyscenic_support_tier",
    ]:
        if col not in rank.columns:
            rank[col] = "unavailable"
        rank[col] = rank[col].fillna("unavailable").astype(str)
    rank["formal_omics_score"] = (rank["omics_dataset_count"] > 0).astype(float)
    rank["ppi_core_score"] = (rank["ppi_core_set_count"] > 0).astype(float)
    rank["ppi_hub_score"] = rank["ppi_hub_consensus_fraction"].clip(0, 1)
    rank["wgcna_module_score"] = rank["wgcna_trait_module_support"].astype(float)
    rank["wgcna_hub_score"] = rank["wgcna_module_hub_support"].astype(float)
    rank["pathway_score"] = (rank["pathway_formal_hit_count"].clip(0, 5) / 5.0)
    rank["compound_dual_support_score"] = rank["Compound support"].fillna("").astype(str).str.contains("PAL").astype(int) + rank["Compound support"].fillna("").astype(str).str.contains("PCA").astype(int)
    rank["compound_dual_support_score"] = (rank["compound_dual_support_score"] >= 2).astype(float)
    rank["multi_evidence_rank_score"] = (
        2.0 * rank["formal_omics_score"]
        + 1.5 * rank["ppi_core_score"]
        + 1.0 * rank["ppi_hub_score"]
        + 1.25 * rank["wgcna_module_score"]
        + 0.75 * rank["wgcna_hub_score"]
        + 1.0 * rank["pathway_score"]
        + 0.5 * rank["compound_dual_support_score"]
        + 1.0 * rank["candidate_validation_score"]
    )
    rank["evidence_count"] = (
        rank["formal_omics_score"].gt(0).astype(int)
        + rank["ppi_core_score"].gt(0).astype(int)
        + rank["ppi_hub_score"].gt(0).astype(int)
        + rank["wgcna_module_score"].gt(0).astype(int)
        + rank["pathway_score"].gt(0).astype(int)
        + rank["compound_dual_support_score"].gt(0).astype(int)
        + rank["candidate_validation_score"].gt(0).astype(int)
    )
    rank = rank.sort_values(
        ["multi_evidence_rank_score", "evidence_count", "best_omics_padj", "gene"],
        ascending=[False, False, True, True],
    )
    rank["rank_within_analysis_unit"] = rank.groupby("analysis_unit").cumcount() + 1
    return rank


def main() -> None:
    if not LAYER_INTERSECTIONS.exists():
        raise FileNotFoundError(f"Run Step 5 layered intersection first: {LAYER_INTERSECTIONS}")
    layers = pd.read_csv(LAYER_INTERSECTIONS)
    networks = pd.read_csv(NETWORK_SUMMARY) if NETWORK_SUMMARY.exists() else pd.DataFrame()
    formal_ppi = pd.read_csv(FORMAL_PPI_SUMMARY) if FORMAL_PPI_SUMMARY.exists() else pd.DataFrame()
    pathways = pd.read_csv(PATHWAY_SUMMARY) if PATHWAY_SUMMARY.exists() else pd.DataFrame()
    formal_enrichment = pd.read_csv(FORMAL_ENRICHMENT_SUMMARY) if FORMAL_ENRICHMENT_SUMMARY.exists() else pd.DataFrame()
    step5 = read_json(STEP5)

    summary = layers.copy()
    summary["evidence_layer"] = summary["layer_type"] + ":" + summary["layer_name"].astype(str)
    summary["interpretation"] = summary["gene_count"].map(lambda n: label_from_count(int(n)))
    if not networks.empty:
        summary = summary.merge(
            networks[["layer_type", "layer_name", "edge_count", "network_interpretation", "network_kind"]],
            on=["layer_type", "layer_name"],
            how="left",
        )
    if not formal_ppi.empty:
        ppi_cols = [
            "layer_type", "layer_name", "string_api_status", "edge_count",
            "connected_input_genes", "formal_ppi_interpretation", "top_mcc_genes",
            "network_kind",
        ]
        ppi = formal_ppi[ppi_cols].rename(columns={
            "edge_count": "formal_string_edge_count",
            "network_kind": "formal_string_network_kind",
        })
        summary = summary.merge(ppi, on=["layer_type", "layer_name"], how="left")
    if not pathways.empty:
        summary = summary.merge(
            pathways[[
                "layer_type", "layer_name", "all_gene_count", "up_in_model_gene_count",
                "down_in_model_gene_count", "mixed_direction_gene_count",
                "pathway_interpretation", "directional_interpretation",
            ]],
            on=["layer_type", "layer_name"],
            how="left",
        )
    if not formal_enrichment.empty:
        scope = formal_enrichment.get("analysis_scope", pd.Series(["layer_direction"] * len(formal_enrichment)))
        all_lists = formal_enrichment[
            (scope == "layer_direction") & (formal_enrichment["gene_list_type"] == "all")
        ].copy()
        all_lists = all_lists.rename(columns={
            "gprofiler_status": "formal_all_gene_enrichment_status",
            "significant_terms": "formal_all_gene_significant_terms",
            "formal_priority_terms": "formal_all_gene_priority_terms",
            "top_formal_terms": "formal_all_gene_top_terms",
        })
        summary = summary.merge(
            all_lists[[
                "layer_type", "layer_name", "formal_all_gene_enrichment_status",
                "formal_all_gene_significant_terms", "formal_all_gene_priority_terms",
                "formal_all_gene_top_terms",
            ]],
            on=["layer_type", "layer_name"],
            how="left",
        )
        core_lists = formal_enrichment[scope == "ppi_core"].copy()
        if not core_lists.empty:
            core_agg = (
                core_lists.groupby(["layer_type", "layer_name"], dropna=False)
                .agg(
                    ppi_core_gene_lists=("gene_list_type", "nunique"),
                    ppi_core_enrichment_successful=("gprofiler_status", lambda s: int((s == "ok").sum())),
                    ppi_core_formal_priority_terms=("formal_priority_terms", "sum"),
                    ppi_core_top_terms=("top_formal_terms", lambda s: "; ".join(
                        token for token in s.dropna().astype(str).tolist() if token
                    )),
                )
                .reset_index()
            )
            summary = summary.merge(core_agg, on=["layer_type", "layer_name"], how="left")
    summary["priority_use"] = summary["layer_type"].map({
        "disease_layer": "broad disease support",
        "structure_layer": "main structure-localized support",
        "cell_layer": "main cell-localized support",
    }).fillna("supporting evidence")

    gene_rank = build_gene_level_rank(layers)

    summary.to_csv(OUT / "no_bias_priority_summary.csv", index=False, encoding="utf-8-sig")
    gene_rank.to_csv(OUT / "gene_level_multi_evidence_rank.csv", index=False, encoding="utf-8-sig")
    with pd.ExcelWriter(OUT / "no_bias_priority_summary.xlsx", engine="openpyxl") as writer:
        summary.to_excel(writer, index=False, sheet_name="layer_priority_summary")
        if not gene_rank.empty:
            gene_rank.to_excel(writer, index=False, sheet_name="gene_level_rank")
        layers.to_excel(writer, index=False, sheet_name="step5_layers")
        if not networks.empty:
            networks.to_excel(writer, index=False, sheet_name="step6_networks")
        if not pathways.empty:
            pathways.to_excel(writer, index=False, sheet_name="step7_pathways")

    meta = {
        "broad_intersection_gene_count": int(step5.get("broad_intersection_genes", 0)),
        "refined_intersection_gene_count": int(step5.get("refined_intersection_genes", 0)),
        "layers_prioritized": int(len(summary)),
        "formal_ppi_layers": int((formal_ppi["string_api_status"] == "ok").sum()) if not formal_ppi.empty else 0,
        "formal_enrichment_gene_lists": int((formal_enrichment["gprofiler_status"] == "ok").sum()) if not formal_enrichment.empty else 0,
        "formal_all_gene_priority_terms": int(summary.get("formal_all_gene_priority_terms", pd.Series(dtype=float)).fillna(0).sum()),
        "ppi_core_formal_priority_terms": int(summary.get("ppi_core_formal_priority_terms", pd.Series(dtype=float)).fillna(0).sum()),
        "gene_level_rank_rows": int(len(gene_rank)),
        "top_gene_level_candidates": list(dict.fromkeys(gene_rank.head(40)["gene"].tolist()))[:20] if not gene_rank.empty else [],
        "best_supported_layers": summary.loc[
            summary["interpretation"].isin(["discovery-supported", "supportive"]),
            "evidence_layer",
        ].tolist(),
    }
    (OUT / "step9_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
