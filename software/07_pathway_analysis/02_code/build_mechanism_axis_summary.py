#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
ENRICHMENT_TERMS = ROOT / "07_pathway_analysis" / "04_outputs" / "formal_enrichment" / "layered_formal_pathway_priority_terms.csv"
GENE_RANK = ROOT / "09_prioritization" / "04_outputs" / "gene_level_multi_evidence_rank.csv"
OUT = ROOT / "07_pathway_analysis" / "04_outputs" / "mechanism_axis"
REPORT = ROOT / "07_pathway_analysis" / "06_report"

SIMILARITY_CUTOFF = 0.20
MIN_SHARED_GENES_FOR_EDGE = 2
MAX_TERMS_PER_UNIT = 250

AXIS_KEYWORDS = [
    (
        "BBB/endothelial stress",
        ["endothelial", "blood-brain barrier", "blood brain barrier", "vascular", "permeability", "junction"],
    ),
    ("Amyloid-beta response", ["amyloid", "beta-amyloid", "abeta", "amyloid-beta"]),
    ("Nuclear receptor / estrogen-related signaling", ["nuclear receptor", "estrogen", "steroid", "retinoid", "hormone"]),
    ("PI3K-Akt / growth signaling", ["pi3k", "akt", "growth", "insulin", "kinase", "phosphatidylinositol"]),
    ("Inflammatory / IL-17 / NF-kB-like signaling", ["inflamm", "interleukin", "il-17", "nf-k", "cytokine", "tnf"]),
    ("HSP90 / proteostasis stress", ["heat shock", "hsp90", "chaperone", "proteostasis", "protein folding"]),
    ("Circadian / metabolic regulation", ["circadian", "cholesterol", "lipid", "metabolic", "metabolism"]),
    ("Neurotransmitter / cholinergic signaling", ["acetylcholine", "cholinergic", "dopamine", "adrenergic", "neurotransmitter"]),
]


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip() or "unassigned")


def truthy(value: Any) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes", "y"}


def split_genes(value: Any) -> list[str]:
    if pd.isna(value):
        return []
    genes = []
    for part in re.split(r"[;,|/]+", str(value)):
        gene = part.strip().upper()
        if gene and gene not in {"NAN", "NONE", "NULL"}:
            genes.append(gene)
    return sorted(set(genes))


def axis_label(term_names: list[str], representative: str) -> str:
    rep_text = representative.lower()
    for label, keywords in AXIS_KEYWORDS:
        if any(keyword in rep_text for keyword in keywords):
            return label
    text = " ".join(term_names[:20]).lower()
    for label, keywords in AXIS_KEYWORDS:
        if any(keyword in text for keyword in keywords):
            return label
    clean = re.sub(r"\s+", " ", representative).strip()
    return clean[:90] if clean else "Unlabeled mechanism axis"


def jaccard(a: set[str], b: set[str]) -> tuple[float, int]:
    if not a or not b:
        return 0.0, 0
    shared = len(a & b)
    union = len(a | b)
    return (shared / union if union else 0.0), shared


def build_unit_axes(unit_df: pd.DataFrame, gene_rank: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    work = unit_df.copy()
    work["hit_gene_set"] = work["hit_genes"].map(lambda value: set(split_genes(value)))
    work = work[work["hit_gene_set"].map(bool)].copy()
    if work.empty:
        empty = pd.DataFrame()
        return empty, empty, empty, empty

    work = work.sort_values(["p_value", "intersection_size"], ascending=[True, False]).head(MAX_TERMS_PER_UNIT).copy()
    graph = nx.Graph()
    for idx, row in work.iterrows():
        graph.add_node(idx)
    rows = list(work.iterrows())
    edge_rows = []
    for i, (idx_a, row_a) in enumerate(rows):
        genes_a = row_a["hit_gene_set"]
        for idx_b, row_b in rows[i + 1:]:
            sim, shared = jaccard(genes_a, row_b["hit_gene_set"])
            if sim >= SIMILARITY_CUTOFF and shared >= MIN_SHARED_GENES_FOR_EDGE:
                graph.add_edge(idx_a, idx_b, weight=sim)
                edge_rows.append({
                    "analysis_unit": row_a["analysis_unit"],
                    "term_id_a": row_a["term_id"],
                    "term_id_b": row_b["term_id"],
                    "term_name_a": row_a["term_name"],
                    "term_name_b": row_b["term_name"],
                    "jaccard_similarity": sim,
                    "shared_gene_count": shared,
                    "shared_genes": "; ".join(sorted(genes_a & row_b["hit_gene_set"])),
                })

    if graph.number_of_edges():
        communities = list(nx.algorithms.community.greedy_modularity_communities(graph, weight="weight"))
        covered = set().union(*communities) if communities else set()
        communities.extend([{node} for node in graph.nodes if node not in covered])
        components = sorted((set(comm) for comm in communities), key=lambda comp: (-len(comp), min(comp)))
    else:
        components = sorted(nx.connected_components(graph), key=lambda comp: (-len(comp), min(comp)))
    unit = str(work["analysis_unit"].iloc[0])
    rank_unit = gene_rank[gene_rank.get("analysis_unit", pd.Series(dtype=str)).astype(str).eq(unit)].copy()
    rank_map = {}
    if not rank_unit.empty and {"gene", "multi_evidence_rank_score"}.issubset(rank_unit.columns):
        for _, row in rank_unit.iterrows():
            rank_map[str(row["gene"]).upper()] = float(row.get("multi_evidence_rank_score", 0) or 0)

    axis_rows = []
    membership_rows = []
    gene_rows = []
    for axis_i, component in enumerate(components, start=1):
        sub = work.loc[list(component)].copy()
        sub = sub.sort_values(["p_value", "intersection_size"], ascending=[True, False])
        representative = sub.iloc[0]
        axis_id = f"{safe_name(unit)}__AX{axis_i:03d}"
        genes = sorted(set().union(*sub["hit_gene_set"].tolist()))
        term_names = sub["term_name"].astype(str).tolist()
        ranked_genes = sorted(genes, key=lambda gene: (-rank_map.get(gene, 0.0), gene))
        pvals = pd.to_numeric(sub["p_value"], errors="coerce").dropna()
        min_p = float(pvals.min()) if not pvals.empty else 1.0
        axis_rows.append({
            "analysis_unit": unit,
            "layer_type": representative.get("layer_type", ""),
            "layer_name": representative.get("layer_name", ""),
            "axis_id": axis_id,
            "axis_label": axis_label(term_names, str(representative.get("term_name", ""))),
            "representative_term_id": representative.get("term_id", ""),
            "representative_term_name": representative.get("term_name", ""),
            "representative_source": representative.get("source", ""),
            "analysis_scopes": "; ".join(sorted(set(sub["analysis_scope"].astype(str)))),
            "sources": "; ".join(sorted(set(sub["source"].astype(str)))),
            "term_count": int(len(sub)),
            "hit_gene_count": int(len(genes)),
            "top_hit_genes": "; ".join(genes[:25]),
            "top_ranked_hit_genes": "; ".join(ranked_genes[:15]),
            "min_p_value": min_p,
            "axis_strength_score": round(-math.log10(max(min_p, 1e-300)) * math.log2(1 + len(sub)) * math.log2(1 + len(genes)), 4),
            "ppi_core_term_count": int(sub["analysis_scope"].astype(str).eq("ppi_core").sum()),
            "wgcna_module_term_count": int(sub["analysis_scope"].astype(str).eq("wgcna_trait_module").sum()),
            "up_in_model_hit_count": int(pd.to_numeric(sub.get("up_in_model_hit_count", 0), errors="coerce").fillna(0).sum()),
            "down_in_model_hit_count": int(pd.to_numeric(sub.get("down_in_model_hit_count", 0), errors="coerce").fillna(0).sum()),
            "direction_use": "post_enrichment_marker_only",
            "axis_use_policy": "interpretation_and_structural_validation_priority_only_not_target_rescue",
            "similarity_backend": "hit_gene_jaccard_weighted_modularity",
        })
        for _, term in sub.iterrows():
            membership_rows.append({
                "analysis_unit": unit,
                "axis_id": axis_id,
                "axis_label": axis_rows[-1]["axis_label"],
                "term_id": term.get("term_id", ""),
                "term_name": term.get("term_name", ""),
                "source": term.get("source", ""),
                "analysis_scope": term.get("analysis_scope", ""),
                "gene_list_type": term.get("gene_list_type", ""),
                "p_value": term.get("p_value", ""),
                "intersection_size": term.get("intersection_size", ""),
                "hit_genes": term.get("hit_genes", ""),
            })
        for gene in genes:
            gene_rows.append({
                "analysis_unit": unit,
                "axis_id": axis_id,
                "axis_label": axis_rows[-1]["axis_label"],
                "gene": gene,
                "in_axis": True,
                "multi_evidence_rank_score": rank_map.get(gene, 0.0),
            })

    return (
        pd.DataFrame(axis_rows).sort_values(["axis_strength_score", "term_count"], ascending=[False, False]),
        pd.DataFrame(membership_rows),
        pd.DataFrame(gene_rows),
        pd.DataFrame(edge_rows),
    )


def md_table(df: pd.DataFrame, max_rows: int = 40) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def plot_axes(summary: pd.DataFrame) -> str:
    if summary.empty:
        return ""
    plot_df = summary.sort_values("axis_strength_score", ascending=False).head(25).copy()
    plot_df["plot_label"] = plot_df["analysis_unit"] + " | " + plot_df["axis_label"]
    fig_h = max(4, len(plot_df) * 0.34)
    fig, ax = plt.subplots(figsize=(12, fig_h), dpi=180)
    y = range(len(plot_df))
    sizes = plot_df["hit_gene_count"].clip(3, 80) * 8
    colors = plot_df["term_count"]
    scatter = ax.scatter(plot_df["axis_strength_score"], y, s=sizes, c=colors, cmap="viridis", alpha=0.85)
    ax.set_yticks(list(y))
    ax.set_yticklabels(plot_df["plot_label"], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Axis strength score")
    ax.set_title("Top mechanism axes from formal enrichment")
    cbar = fig.colorbar(scatter, ax=ax)
    cbar.set_label("Term count")
    fig.tight_layout()
    path = OUT / "mechanism_axis_bubble.png"
    fig.savefig(path)
    plt.close(fig)
    return str(path.relative_to(ROOT))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    if not ENRICHMENT_TERMS.exists():
        raise FileNotFoundError(f"Run Step07 formal enrichment first: {ENRICHMENT_TERMS}")
    terms = pd.read_csv(ENRICHMENT_TERMS, low_memory=False)
    rank = pd.read_csv(GENE_RANK, low_memory=False) if GENE_RANK.exists() else pd.DataFrame()
    if "formal_priority_term" in terms.columns:
        terms = terms[terms["formal_priority_term"].map(truthy)].copy()
    terms = terms[terms.get("hit_genes", pd.Series(dtype=str)).fillna("").astype(str).str.strip().ne("")].copy()
    if terms.empty:
        axis_summary = pd.DataFrame()
        membership = pd.DataFrame()
        gene_matrix = pd.DataFrame()
        network = pd.DataFrame()
    else:
        axis_parts = []
        membership_parts = []
        gene_parts = []
        network_parts = []
        for _, unit_df in terms.groupby("analysis_unit", sort=True):
            axes, members, genes, edges = build_unit_axes(unit_df, rank)
            if not axes.empty:
                axis_parts.append(axes)
            if not members.empty:
                membership_parts.append(members)
            if not genes.empty:
                gene_parts.append(genes)
            if not edges.empty:
                network_parts.append(edges)
        axis_summary = pd.concat(axis_parts, ignore_index=True) if axis_parts else pd.DataFrame()
        membership = pd.concat(membership_parts, ignore_index=True) if membership_parts else pd.DataFrame()
        gene_matrix = pd.concat(gene_parts, ignore_index=True) if gene_parts else pd.DataFrame()
        network = pd.concat(network_parts, ignore_index=True) if network_parts else pd.DataFrame()

    if not axis_summary.empty:
        axis_summary = axis_summary.sort_values(["analysis_unit", "axis_strength_score"], ascending=[True, False])
    axis_summary.to_csv(OUT / "mechanism_axis_summary.csv", index=False, encoding="utf-8-sig")
    membership.to_csv(OUT / "mechanism_axis_term_membership.csv", index=False, encoding="utf-8-sig")
    gene_matrix.to_csv(OUT / "mechanism_axis_gene_matrix.csv", index=False, encoding="utf-8-sig")
    network.to_csv(OUT / "mechanism_axis_network.tsv", sep="\t", index=False, encoding="utf-8")
    plot_path = plot_axes(axis_summary)
    meta = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "terms_input": str(ENRICHMENT_TERMS.relative_to(ROOT)),
        "formal_priority_terms_used": int(len(terms)),
        "analysis_units": int(axis_summary["analysis_unit"].nunique()) if not axis_summary.empty else 0,
        "mechanism_axes": int(len(axis_summary)),
        "similarity_backend": "hit_gene_jaccard_weighted_modularity",
        "similarity_cutoff": SIMILARITY_CUTOFF,
        "min_shared_genes_for_edge": MIN_SHARED_GENES_FOR_EDGE,
        "axis_use_policy": "interpretation_and_structural_validation_priority_only_not_target_rescue",
        "plot": plot_path,
    }
    (OUT / "mechanism_axis_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    report_cols = [
        "analysis_unit", "axis_id", "axis_label", "representative_term_name",
        "sources", "term_count", "hit_gene_count", "top_ranked_hit_genes",
        "axis_strength_score", "axis_use_policy",
    ]
    REPORT.joinpath("step7_mechanism_axis_report.md").write_text(
        "# Step 7 mechanism-axis summary report\n\n"
        "This step clusters formal Step07 enrichment terms into interpretable mechanism axes. "
        "Mechanism axes are used only for interpretation and Step08 structural-validation prioritization. "
        "They must not be used for Step03/Step04/Step05 target rescue or retention.\n\n"
        f"Similarity backend: hit-gene Jaccard weighted modularity; cutoff={SIMILARITY_CUTOFF}; "
        f"minimum shared genes={MIN_SHARED_GENES_FOR_EDGE}.\n\n"
        + md_table(axis_summary[[col for col in report_cols if col in axis_summary.columns]], max_rows=80)
        + "\n\n## References\n\n"
        "| Use | Title | DOI |\n"
        "|---|---|---|\n"
        "| Enrichment interpretation | clusterProfiler 4.0: A universal enrichment tool for interpreting omics data | 10.1016/j.xinn.2021.100141 |\n"
        "| Pipeline upgrade pattern | Unveiling the toxicity secrets of eugenol-like compounds: from interaction mechanisms to treatment strategies | 10.1016/j.envint.2025.109797 |\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
