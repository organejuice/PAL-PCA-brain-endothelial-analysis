#!/usr/bin/env python3
from __future__ import annotations

import itertools
import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
LAYER_SUMMARY = ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv"
OUT = ROOT / "06_network" / "04_outputs"
REPORT = ROOT / "06_network" / "06_report"
NETWORKS = OUT / "layer_networks"

for path in [OUT, REPORT, NETWORKS]:
    path.mkdir(parents=True, exist_ok=True)


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip() or "unassigned")


def interpretation(n: int) -> str:
    if n < 3:
        return "single_gene_or_too_small_for_network"
    if n < 15:
        return "annotation-only"
    if n < 30:
        return "supportive"
    return "discovery-supported"


def join_unique(values: pd.Series) -> str:
    tokens: set[str] = set()
    for value in values.dropna().astype(str):
        for token in re.split(r";\s*", value):
            token = token.strip()
            if token and token.lower() != "nan":
                tokens.add(token)
    return "; ".join(sorted(tokens))


def md_table(df: pd.DataFrame) -> str:
    if df.empty:
        return "None"
    text = df.fillna("").astype(str)
    cols = list(text.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in text.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/") for col in cols) + " |")
    return "\n".join(lines)


def build_layer_network(layer_meta: pd.Series) -> dict[str, object]:
    input_path = ROOT / str(layer_meta["input_path"])
    layer_type = str(layer_meta["layer_type"])
    layer_name = str(layer_meta["layer_name"])
    analysis_unit = f"{layer_type}:{layer_name}"
    prefix = f"{safe_name(layer_type)}__{safe_name(layer_name)}"
    if not input_path.exists():
        nodes = pd.DataFrame(columns=["Gene symbol"])
    else:
        nodes = pd.read_csv(input_path)
    if nodes.empty:
        node_table = pd.DataFrame(columns=[
            "Gene symbol", "layer_type", "layer_name", "direction", "degree",
            "Compound support", "Target sources",
        ])
        edge_table = pd.DataFrame(columns=["source", "target", "edge_type", "shared_context", "weight"])
    else:
        nodes["Gene symbol"] = nodes["Gene symbol"].astype(str).str.upper().str.strip()
        direction_col = "direction" if "direction" in nodes.columns else None
        grouped_rows = []
        for gene, sub in nodes.groupby("Gene symbol", sort=True):
            grouped_rows.append({
                "Gene symbol": gene,
                "layer_type": layer_type,
                "layer_name": layer_name,
                "analysis_unit": analysis_unit,
                "direction": join_unique(sub[direction_col]) if direction_col else "no_direction_available",
                "Compound support": join_unique(sub.get("Compound support", pd.Series(dtype=str))),
                "Target sources": join_unique(sub.get("Target sources", pd.Series(dtype=str))),
                "Disease/context confidence": join_unique(sub.get("Disease/context confidence", pd.Series(dtype=str))),
                "omics_target_sets": join_unique(sub.get("omics_target_sets", pd.Series(dtype=str))),
                "observed_endpoints": join_unique(sub.get("observed_endpoints", pd.Series(dtype=str))),
            })
        node_table = pd.DataFrame(grouped_rows)

        edge_rows = []
        context_cols = [col for col in ["omics_target_sets", "Disease/context databases", "direction"] if col in nodes.columns]
        if context_cols:
            context_key = nodes[["Gene symbol"] + context_cols].drop_duplicates()
            context_key["shared_context"] = context_key[context_cols].fillna("").astype(str).agg(" | ".join, axis=1)
            for context, sub in context_key.groupby("shared_context"):
                genes = sorted(set(sub["Gene symbol"]))
                if len(genes) < 2:
                    continue
                for a, b in itertools.combinations(genes, 2):
                    edge_rows.append({
                        "source": a,
                        "target": b,
                        "edge_type": "shared_layer_evidence",
                        "shared_context": context,
                        "weight": 1,
                    })
        edge_table = pd.DataFrame(edge_rows, columns=["source", "target", "edge_type", "shared_context", "weight"])
        if not edge_table.empty:
            degree = pd.concat([edge_table["source"], edge_table["target"]]).value_counts().to_dict()
            node_table["degree"] = node_table["Gene symbol"].map(degree).fillna(0).astype(int)
        else:
            node_table["degree"] = 0

    node_path = NETWORKS / f"{prefix}_nodes.csv"
    edge_path = NETWORKS / f"{prefix}_edges.tsv"
    hub_path = NETWORKS / f"{prefix}_hub_metrics.csv"
    node_table.to_csv(node_path, index=False, encoding="utf-8-sig")
    edge_table.to_csv(edge_path, index=False, sep="\t", encoding="utf-8")
    node_table.sort_values(["degree", "Gene symbol"], ascending=[False, True]).to_csv(
        hub_path,
        index=False,
        encoding="utf-8-sig",
    )
    gene_count = int(node_table["Gene symbol"].nunique()) if not node_table.empty else 0
    return {
        "layer_type": layer_type,
        "layer_name": layer_name,
        "analysis_unit": analysis_unit,
        "gene_count": gene_count,
        "edge_count": int(len(edge_table)),
        "network_interpretation": interpretation(gene_count),
        "node_table": str(node_path.relative_to(ROOT)),
        "edge_table": str(edge_path.relative_to(ROOT)),
        "hub_metrics": str(hub_path.relative_to(ROOT)),
        "network_kind": "shared evidence co-membership; not a PPI network",
        "source_pooling_policy": "no cross-category pooling; one network per layer_type:layer_name",
    }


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
    for old in NETWORKS.glob("*"):
        if old.is_file():
            old.unlink()
    layers = pd.read_csv(LAYER_SUMMARY)
    validate_analysis_units(layers)
    summaries = [build_layer_network(row) for _, row in layers.iterrows()]
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / "layer_network_summary.csv", index=False, encoding="utf-8-sig")
    meta = {
        "layers_analyzed": int(len(summary)),
        "network_kind": "shared evidence co-membership; not STRING/PPI",
        "ppi_note": "STRING/Cytoscape PPI expansion should remain auxiliary unless explicitly generated from these layer gene lists.",
    }
    (OUT / "step6_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step6_layered_network_report.md").write_text(
        "# Step 6 layered network report\n\n"
        "Networks are evidence co-membership networks generated from no-bias analysis units "
        "defined as `layer_type:layer_name`. "
        "Different biological source categories, such as blood, BBB, frontal lobe, whole brain, "
        "and cell-type groups, must not be pooled into one network. "
        "They are not STRING/PPI networks and should not be interpreted as physical interactions.\n\n"
        + md_table(summary)
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
