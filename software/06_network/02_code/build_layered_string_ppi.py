#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import re
import time
from pathlib import Path
from typing import Any

import networkx as nx
import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[2]
LAYER_SUMMARY = ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv"
OUT = ROOT / "06_network" / "04_outputs"
REPORT = ROOT / "06_network" / "06_report"
FORMAL = OUT / "formal_string_ppi"
RAW = FORMAL / "raw_string"
CORE_LISTS = FORMAL / "core_gene_lists"
CYTOSCAPE = FORMAL / "cytoscape"

STRING_API = "https://string-db.org/api/json/network"
CALLER_IDENTITY = "pal-pca-no-bias-step06"
SPECIES = 9606
REQUIRED_SCORE = 700

for path in [OUT, REPORT, FORMAL, RAW, CORE_LISTS, CYTOSCAPE]:
    path.mkdir(parents=True, exist_ok=True)


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip() or "unassigned")


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def read_genes(input_path: Path) -> list[str]:
    if not input_path.exists():
        return []
    df = pd.read_csv(input_path)
    if "Gene symbol" not in df.columns:
        return []
    genes = [norm_gene(value) for value in df["Gene symbol"]]
    return sorted({gene for gene in genes if gene})


def request_with_retries(url: str, data: dict[str, Any], attempts: int = 3) -> requests.Response:
    last_error: requests.RequestException | None = None
    for attempt in range(attempts):
        try:
            response = requests.post(url, data=data, timeout=90)
            response.raise_for_status()
            return response
        except requests.RequestException as exc:
            last_error = exc
            if attempt == attempts - 1:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Request failed without response: {url}") from last_error


def call_string(genes: list[str], prefix: str) -> tuple[pd.DataFrame, str, str]:
    if len(genes) < 2:
        return pd.DataFrame(), "skipped_too_few_genes", ""
    data = {
        "identifiers": "\r".join(genes),
        "species": SPECIES,
        "caller_identity": CALLER_IDENTITY,
        "required_score": REQUIRED_SCORE,
        "add_nodes": 0,
        "network_type": "functional",
    }
    try:
        response = request_with_retries(STRING_API, data)
        raw_path = RAW / f"{prefix}_string_network.json"
        raw_path.write_text(response.text, encoding="utf-8")
        records = response.json()
    except Exception as exc:
        return pd.DataFrame(), "api_failed:" + str(exc).replace("\n", " ")[:220], ""

    gene_set = set(genes)
    rows = []
    for rec in records:
        source = norm_gene(rec.get("preferredName_A", ""))
        target = norm_gene(rec.get("preferredName_B", ""))
        if not source or not target or source == target:
            continue
        if source not in gene_set or target not in gene_set:
            continue
        rows.append({
            "source": source,
            "target": target,
            "stringId_A": rec.get("stringId_A", ""),
            "stringId_B": rec.get("stringId_B", ""),
            "score": float(rec.get("score", 0.0) or 0.0),
            "nscore": float(rec.get("nscore", 0.0) or 0.0),
            "fscore": float(rec.get("fscore", 0.0) or 0.0),
            "pscore": float(rec.get("pscore", 0.0) or 0.0),
            "ascore": float(rec.get("ascore", 0.0) or 0.0),
            "escore": float(rec.get("escore", 0.0) or 0.0),
            "dscore": float(rec.get("dscore", 0.0) or 0.0),
            "tscore": float(rec.get("tscore", 0.0) or 0.0),
            "species": "Homo sapiens",
            "taxon": SPECIES,
            "required_score": REQUIRED_SCORE,
            "add_nodes": 0,
            "network_type": "functional",
        })
    return pd.DataFrame(rows), "ok", str(raw_path.relative_to(ROOT))


def mcc_formula_score(graph: nx.Graph, node: str, maximal_cliques: list[list[str]]) -> float:
    return float(sum(math.factorial(len(clique) - 1) for clique in maximal_cliques if node in clique))


def build_graph(genes: list[str], edges: pd.DataFrame) -> nx.Graph:
    graph = nx.Graph()
    graph.add_nodes_from(genes)
    for _, row in edges.iterrows():
        score = float(row.get("score", 0.0) or 0.0)
        graph.add_edge(
            str(row["source"]),
            str(row["target"]),
            weight=score,
            score=score,
            distance=1.0 / max(score, 1e-9),
        )
    return graph


def hub_table(graph: nx.Graph, genes: list[str]) -> pd.DataFrame:
    degree = dict(graph.degree())
    weighted_degree = dict(graph.degree(weight="weight"))
    if graph.number_of_nodes() > 1 and graph.number_of_edges() > 0:
        betweenness = nx.betweenness_centrality(graph, weight="distance", normalized=True)
        closeness = nx.closeness_centrality(graph, distance="distance")
        clustering = nx.clustering(graph, weight="weight")
    else:
        betweenness = {}
        closeness = {}
        clustering = {}
    maximal_cliques = list(nx.find_cliques(graph))
    rows = []
    for gene in sorted(graph.nodes):
        rows.append({
            "Gene symbol": gene,
            "input_gene": gene in genes,
            "degree": int(degree.get(gene, 0)),
            "weighted_degree": float(weighted_degree.get(gene, 0.0)),
            "betweenness_1_over_score": float(betweenness.get(gene, 0.0)),
            "closeness_1_over_score": float(closeness.get(gene, 0.0)),
            "clustering": float(clustering.get(gene, 0.0)),
            "mcc_formula_score_python": mcc_formula_score(graph, gene, maximal_cliques),
        })
    return pd.DataFrame(rows).sort_values(
        ["mcc_formula_score_python", "degree", "weighted_degree", "Gene symbol"],
        ascending=[False, False, False, True],
    )


def size_interpretation(gene_count: int, edge_count: int) -> str:
    if gene_count < 3:
        return "too-small-for-formal-ppi"
    if edge_count == 0:
        return "no-high-confidence-string-edges"
    if gene_count < 15:
        return "annotation-only"
    if gene_count < 30:
        return "supportive"
    return "discovery-supported"


def core_interpretation(n: int) -> str:
    if n >= 30:
        return "discovery-supported-core"
    if n >= 15:
        return "supportive-core"
    if n > 0:
        return "annotation-only-core"
    return "no-formal-ppi-core"


def write_core_list(path: Path, genes: list[str]) -> None:
    pd.DataFrame({"Gene symbol": sorted(dict.fromkeys(genes))}).to_csv(
        path,
        index=False,
        encoding="utf-8-sig",
    )


def select_core_sets(
    layer_type: str,
    layer_name: str,
    prefix: str,
    genes: list[str],
    edges: pd.DataFrame,
    hubs: pd.DataFrame,
) -> tuple[list[dict[str, Any]], pd.DataFrame]:
    if hubs.empty:
        return [], pd.DataFrame()

    core_sets: list[dict[str, Any]] = []
    core_gene_rows: list[pd.DataFrame] = []
    connected = hubs[pd.to_numeric(hubs["degree"], errors="coerce").fillna(0) > 0].copy()

    def add_core(core_set_id: str, rule: str, selected: pd.DataFrame) -> None:
        selected = selected.copy()
        selected = selected[selected["Gene symbol"].astype(str).str.strip().ne("")]
        selected = selected.drop_duplicates("Gene symbol")
        core_genes = selected["Gene symbol"].astype(str).tolist()
        list_path = CORE_LISTS / f"{prefix}__{core_set_id}.csv"
        write_core_list(list_path, core_genes)
        core_sets.append({
            "layer_type": layer_type,
            "layer_name": layer_name,
            "analysis_unit": f"{layer_type}:{layer_name}",
            "core_set_id": core_set_id,
            "core_rule": rule,
            "input_gene_count": len(genes),
            "string_edge_count": int(len(edges)),
            "core_gene_count": len(core_genes),
            "core_interpretation": core_interpretation(len(core_genes)),
            "core_gene_list": str(list_path.relative_to(ROOT)),
            "core_genes": "; ".join(core_genes),
        })
        if not selected.empty:
            rows = selected.copy()
            rows.insert(0, "layer_type", layer_type)
            rows.insert(1, "layer_name", layer_name)
            rows.insert(2, "analysis_unit", f"{layer_type}:{layer_name}")
            rows.insert(3, "core_set_id", core_set_id)
            rows.insert(4, "core_rule", rule)
            core_gene_rows.append(rows)

    if layer_type == "disease_layer":
        add_core(
            "top20_mcc",
            "Top 20 genes by Python MCC formula score from STRING add_nodes=0 network",
            hubs.head(20),
        )
        add_core(
            "top30_mcc",
            "Top 30 genes by Python MCC formula score from STRING add_nodes=0 network",
            hubs.head(30),
        )
        if not connected.empty:
            median_degree = float(pd.to_numeric(connected["degree"], errors="coerce").median())
            selected = connected[pd.to_numeric(connected["degree"], errors="coerce") > median_degree]
            add_core(
                "degree_gt_connected_median",
                f"Connected genes with degree greater than connected-gene median degree ({median_degree:g})",
                selected,
            )
    else:
        if not connected.empty:
            add_core(
                "string_connected_core",
                "All layer genes connected by at least one high-confidence STRING edge",
                connected,
            )
            add_core(
                "top_mcc_connected_core",
                "Connected layer genes ranked by Python MCC formula score",
                connected.sort_values(
                    ["mcc_formula_score_python", "degree", "weighted_degree", "Gene symbol"],
                    ascending=[False, False, False, True],
                ),
            )
        else:
            list_path = CORE_LISTS / f"{prefix}__no_high_confidence_string_core.csv"
            write_core_list(list_path, [])
            core_sets.append({
                "layer_type": layer_type,
                "layer_name": layer_name,
                "analysis_unit": f"{layer_type}:{layer_name}",
                "core_set_id": "no_high_confidence_string_core",
                "core_rule": "No layer genes were connected by high-confidence STRING edges",
                "input_gene_count": len(genes),
                "string_edge_count": int(len(edges)),
                "core_gene_count": 0,
                "core_interpretation": "no-formal-ppi-core",
                "core_gene_list": str(list_path.relative_to(ROOT)),
                "core_genes": "",
            })

    long_rows = pd.concat(core_gene_rows, ignore_index=True) if core_gene_rows else pd.DataFrame()
    return core_sets, long_rows


def add_rank_columns(hubs: pd.DataFrame) -> pd.DataFrame:
    work = hubs.copy()
    metric_cols = [
        "degree",
        "weighted_degree",
        "betweenness_1_over_score",
        "closeness_1_over_score",
        "mcc_formula_score_python",
    ]
    connected = pd.to_numeric(work["degree"], errors="coerce").fillna(0) > 0
    connected_count = int(connected.sum())
    top_n = max(5, math.ceil(connected_count * 0.2)) if connected_count else 0
    consensus_flags = []
    for metric in metric_cols:
        numeric = pd.to_numeric(work[metric], errors="coerce").fillna(0.0)
        rank_col = f"{metric}_rank"
        top_col = f"{metric}_top_hub"
        work[rank_col] = numeric.rank(method="min", ascending=False).astype(int)
        work[top_col] = connected & work[rank_col].le(top_n)
        consensus_flags.append(top_col)
    work["hub_consensus_score"] = work[consensus_flags].sum(axis=1).astype(int)
    work["hub_consensus_fraction"] = work["hub_consensus_score"] / len(consensus_flags)
    work["hub_consensus_tier"] = pd.cut(
        work["hub_consensus_score"],
        bins=[-1, 0, 1, 3, len(consensus_flags)],
        labels=["not_connected_or_not_top", "single_metric_hub", "multi_metric_hub", "stable_multi_metric_hub"],
    ).astype(str)
    return work


def write_cytoscape_tables(
    layer_type: str,
    layer_name: str,
    prefix: str,
    hubs: pd.DataFrame,
    edges: pd.DataFrame,
    core_gene_rows: pd.DataFrame,
) -> tuple[str, str]:
    node_path = CYTOSCAPE / f"{prefix}_cytoscape_nodes.csv"
    edge_path = CYTOSCAPE / f"{prefix}_cytoscape_edges.tsv"
    nodes = hubs.copy()
    nodes.insert(0, "id", nodes["Gene symbol"].astype(str))
    nodes["label"] = nodes["Gene symbol"].astype(str)
    nodes["layer_type"] = layer_type
    nodes["layer_name"] = layer_name
    nodes["analysis_unit"] = f"{layer_type}:{layer_name}"
    if not core_gene_rows.empty:
        core_map = (
            core_gene_rows.groupby("Gene symbol")["core_set_id"]
            .apply(lambda values: "; ".join(sorted(set(values.astype(str)))))
            .to_dict()
        )
        nodes["ppi_core_sets"] = nodes["Gene symbol"].map(core_map).fillna("")
    else:
        nodes["ppi_core_sets"] = ""
    node_cols = [
        "id",
        "label",
        "layer_type",
        "layer_name",
        "analysis_unit",
        "input_gene",
        "degree",
        "weighted_degree",
        "betweenness_1_over_score",
        "closeness_1_over_score",
        "clustering",
        "mcc_formula_score_python",
        "hub_consensus_score",
        "hub_consensus_fraction",
        "hub_consensus_tier",
        "ppi_core_sets",
    ]
    nodes[node_cols].to_csv(node_path, index=False, encoding="utf-8-sig")

    edge_cols = ["source", "target", "score", "nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"]
    edge_table = edges.copy()
    if edge_table.empty:
        edge_table = pd.DataFrame(columns=edge_cols + ["interaction", "layer_type", "layer_name", "analysis_unit"])
    else:
        edge_table["interaction"] = "STRING_high_confidence_functional_association"
        edge_table["layer_type"] = layer_type
        edge_table["layer_name"] = layer_name
        edge_table["analysis_unit"] = f"{layer_type}:{layer_name}"
    edge_table.to_csv(edge_path, index=False, sep="\t", encoding="utf-8")
    return str(node_path.relative_to(ROOT)), str(edge_path.relative_to(ROOT))


def md_table(df: pd.DataFrame) -> str:
    if df.empty:
        return "None"
    work = df.fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/") for col in cols) + " |")
    return "\n".join(lines)


def analyze_layer(row: pd.Series) -> tuple[dict[str, Any], list[dict[str, Any]], pd.DataFrame]:
    layer_type = str(row["layer_type"])
    layer_name = str(row["layer_name"])
    analysis_unit = f"{layer_type}:{layer_name}"
    prefix = f"{safe_name(layer_type)}__{safe_name(layer_name)}"
    genes = read_genes(ROOT / str(row["input_path"]))
    edges, api_status, raw_snapshot = call_string(genes, prefix)
    graph = build_graph(genes, edges)
    hubs = add_rank_columns(hub_table(graph, genes))

    edge_path = FORMAL / f"{prefix}_string_edges.tsv"
    hub_path = FORMAL / f"{prefix}_string_hub_metrics.csv"
    node_path = FORMAL / f"{prefix}_string_nodes.csv"
    edges.to_csv(edge_path, index=False, sep="\t", encoding="utf-8")
    hubs.to_csv(hub_path, index=False, encoding="utf-8-sig")
    hubs[["Gene symbol", "degree", "weighted_degree", "mcc_formula_score_python"]].to_csv(
        node_path,
        index=False,
        encoding="utf-8-sig",
    )
    core_sets, core_gene_rows = select_core_sets(layer_type, layer_name, prefix, genes, edges, hubs)
    cytoscape_node_table, cytoscape_edge_table = write_cytoscape_tables(
        layer_type, layer_name, prefix, hubs, edges, core_gene_rows
    )
    connected = int((hubs["degree"] > 0).sum()) if not hubs.empty else 0
    top = "; ".join(hubs.head(5)["Gene symbol"].tolist()) if not hubs.empty else ""
    summary = {
        "layer_type": layer_type,
        "layer_name": layer_name,
        "analysis_unit": analysis_unit,
        "gene_count": len(genes),
        "string_api_status": api_status,
        "required_score": REQUIRED_SCORE,
        "species": "Homo sapiens",
        "taxon": SPECIES,
        "edge_count": int(len(edges)),
        "connected_input_genes": connected,
        "formal_ppi_interpretation": size_interpretation(len(genes), int(len(edges))),
        "top_mcc_genes": top,
        "edge_table": str(edge_path.relative_to(ROOT)),
        "node_table": str(node_path.relative_to(ROOT)),
        "hub_metrics": str(hub_path.relative_to(ROOT)),
        "raw_snapshot": raw_snapshot,
        "cytoscape_node_table": cytoscape_node_table,
        "cytoscape_edge_table": cytoscape_edge_table,
        "network_kind": "STRING high-confidence functional association; add_nodes=0",
        "source_pooling_policy": "no cross-category pooling; one STRING query per layer_type:layer_name",
        "ppi_core_sets": "; ".join(core["core_set_id"] for core in core_sets),
    }
    return summary, core_sets, core_gene_rows


def validate_analysis_units(layers: pd.DataFrame) -> None:
    duplicated = layers.duplicated(["layer_type", "layer_name"], keep=False)
    if duplicated.any():
        duplicates = layers.loc[duplicated, ["layer_type", "layer_name", "input_path"]]
        raise ValueError(
            "Duplicate Step05 analysis units would mix different biological categories:\n"
            + duplicates.to_string(index=False)
        )


def main() -> None:
    if not LAYER_SUMMARY.exists():
        raise FileNotFoundError(f"Run Step 5 layered intersection first: {LAYER_SUMMARY}")
    for old in FORMAL.glob("*"):
        if old.is_file():
            old.unlink()
    for old in CORE_LISTS.glob("*.csv"):
        old.unlink()
    for old in CYTOSCAPE.glob("*"):
        if old.is_file():
            old.unlink()
    RAW.mkdir(parents=True, exist_ok=True)
    CORE_LISTS.mkdir(parents=True, exist_ok=True)
    layers = pd.read_csv(LAYER_SUMMARY)
    validate_analysis_units(layers)
    summaries: list[dict[str, Any]] = []
    core_sets: list[dict[str, Any]] = []
    core_gene_parts: list[pd.DataFrame] = []
    hub_stability_parts: list[pd.DataFrame] = []
    for _, row in layers.iterrows():
        layer_summary, layer_core_sets, layer_core_gene_rows = analyze_layer(row)
        summaries.append(layer_summary)
        core_sets.extend(layer_core_sets)
        if not layer_core_gene_rows.empty:
            core_gene_parts.append(layer_core_gene_rows)
        hub_path = ROOT / layer_summary["hub_metrics"]
        if hub_path.exists():
            hub_stability = pd.read_csv(hub_path)
            hub_stability.insert(0, "layer_type", layer_summary["layer_type"])
            hub_stability.insert(1, "layer_name", layer_summary["layer_name"])
            hub_stability.insert(2, "analysis_unit", layer_summary["analysis_unit"])
            hub_stability_parts.append(hub_stability)
    summary = pd.DataFrame(summaries)
    core_summary = pd.DataFrame(core_sets)
    core_gene_rows = pd.concat(core_gene_parts, ignore_index=True) if core_gene_parts else pd.DataFrame()
    hub_stability = pd.concat(hub_stability_parts, ignore_index=True) if hub_stability_parts else pd.DataFrame()
    summary.to_csv(OUT / "formal_string_ppi_summary.csv", index=False, encoding="utf-8-sig")
    core_summary.to_csv(OUT / "formal_string_ppi_core_targets.csv", index=False, encoding="utf-8-sig")
    core_gene_rows.to_csv(OUT / "formal_string_ppi_core_gene_rows.csv", index=False, encoding="utf-8-sig")
    hub_stability.to_csv(OUT / "formal_string_ppi_hub_stability.csv", index=False, encoding="utf-8-sig")
    meta = {
        "layers_analyzed": int(len(summary)),
        "string_required_score": REQUIRED_SCORE,
        "species": "Homo sapiens",
        "network_kind": "STRING high-confidence functional association; add_nodes=0",
        "source_pooling_policy": "no cross-category pooling; one STRING query per layer_type:layer_name",
        "successful_layers": int((summary["string_api_status"] == "ok").sum()) if not summary.empty else 0,
        "ppi_core_sets": int(len(core_summary)),
        "supportive_or_discovery_core_sets": int(
            core_summary["core_interpretation"].isin(["supportive-core", "discovery-supported-core"]).sum()
        ) if not core_summary.empty else 0,
    }
    (OUT / "step6_formal_string_summary.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    REPORT.joinpath("step6_formal_string_ppi_report.md").write_text(
        "# Step 6 formal layered STRING PPI report\n\n"
        "Each Step05 analysis unit (`layer_type:layer_name`) is queried separately against STRING human "
        "functional associations with required_score=700 and add_nodes=0. "
        "Different biological source categories, such as blood, BBB, frontal lobe, whole brain, "
        "and cell-type groups, must not be pooled into one STRING query. "
        "Expanded first-neighbour networks are not used for formal hub calls.\n\n"
        + md_table(summary)
        + "\n\n## PPI Core Target Sets\n\n"
        + md_table(core_summary)
        + "\n\n## Method References\n\n"
        + "| Use | Title | DOI |\n"
        + "|---|---|---|\n"
        + "| STRING high-confidence functional association network | STRING v11: protein-protein association networks with increased coverage, supporting functional discovery in genome-wide experimental datasets | 10.1093/nar/gky1131 |\n"
        + "| Cytoscape-ready network tables | Cytoscape: a software environment for integrated models of biomolecular interaction networks | 10.1101/gr.1239303 |\n"
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
