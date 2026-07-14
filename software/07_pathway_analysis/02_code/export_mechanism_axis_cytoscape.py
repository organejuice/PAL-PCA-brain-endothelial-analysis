#!/usr/bin/env python3
from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
AXES = ROOT / "07_pathway_analysis" / "04_outputs" / "mechanism_axis" / "mechanism_axis_summary.csv"
TERMS = ROOT / "07_pathway_analysis" / "04_outputs" / "mechanism_axis" / "mechanism_axis_term_membership.csv"
EDGES = ROOT / "07_pathway_analysis" / "04_outputs" / "mechanism_axis" / "mechanism_axis_network.tsv"
OUT = ROOT / "07_pathway_analysis" / "04_outputs" / "mechanism_axis" / "cytoscape"
REPORT = ROOT / "07_pathway_analysis" / "06_report"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    axes = pd.read_csv(AXES) if AXES.exists() else pd.DataFrame()
    terms = pd.read_csv(TERMS) if TERMS.exists() else pd.DataFrame()
    edges = pd.read_csv(EDGES, sep="\t") if EDGES.exists() else pd.DataFrame()

    axis_nodes = axes.rename(columns={"axis_id": "id"}).copy()
    axis_nodes["node_type"] = "mechanism_axis"
    if not terms.empty:
        term_nodes = terms.rename(columns={"term_id": "id"}).copy()
        term_nodes["node_type"] = "enrichment_term"
        term_nodes = term_nodes.drop_duplicates("id")
        membership_edges = terms[["axis_id", "term_id", "analysis_unit"]].copy()
        membership_edges = membership_edges.rename(columns={"axis_id": "source", "term_id": "target"})
        membership_edges["interaction"] = "axis_contains_term"
    else:
        term_nodes = pd.DataFrame()
        membership_edges = pd.DataFrame()
    if not edges.empty:
        term_edges = edges.rename(columns={"term_id_a": "source", "term_id_b": "target"}).copy()
        term_edges["interaction"] = "term_gene_overlap"
    else:
        term_edges = pd.DataFrame()

    nodes = pd.concat([axis_nodes, term_nodes], ignore_index=True, sort=False)
    edge_table = pd.concat([membership_edges, term_edges], ignore_index=True, sort=False)
    nodes.to_csv(OUT / "mechanism_axis_cytoscape_nodes.csv", index=False, encoding="utf-8-sig")
    edge_table.to_csv(OUT / "mechanism_axis_cytoscape_edges.tsv", sep="\t", index=False, encoding="utf-8")

    cy_status = "not_attempted"
    cy_error = ""
    session_path = OUT / "mechanism_axis_network.cys"
    session_saved = False
    try:
        import py4cytoscape as p4c

        if os.environ.get("NO_BIAS_TRY_CYTOSCAPE", "").strip().lower() not in {"1", "true", "yes"}:
            cy_status = "cytoscape_session_skipped_not_requested"
        elif edge_table.empty:
            cy_status = "skipped_empty_edges"
        else:
            p4c.cytoscape_ping()
            p4c.create_network_from_data_frames(
                nodes=nodes,
                edges=edge_table,
                title="No-bias mechanism axes",
                collection="no_bias_pipeline",
            )
            p4c.save_session(str(session_path))
            session_saved = session_path.exists()
            cy_status = "cytoscape_session_saved"
    except Exception as exc:
        cy_status = "cytoscape_not_running_or_py4cytoscape_failed"
        cy_error = str(exc)

    meta = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "nodes": int(len(nodes)),
        "edges": int(len(edge_table)),
        "cytoscape_status": cy_status,
        "cytoscape_error": cy_error,
        "node_table": str((OUT / "mechanism_axis_cytoscape_nodes.csv").relative_to(ROOT)),
        "edge_table": str((OUT / "mechanism_axis_cytoscape_edges.tsv").relative_to(ROOT)),
        "session_path": str(session_path.relative_to(ROOT)),
        "session_saved": session_saved,
        "reproduce_command": "python no_bias_pipeline/07_pathway_analysis/02_code/export_mechanism_axis_cytoscape.py",
    }
    (OUT / "mechanism_axis_cytoscape_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step7_mechanism_axis_cytoscape_report.md").write_text(
        "# Step 7 mechanism-axis Cytoscape export report\n\n"
        "This step writes Cytoscape-ready node and edge tables. If Cytoscape/CyREST is running, it also saves a session.\n\n"
        "The Cytoscape session is optional for the main pipeline because it depends on a local Cytoscape/CyREST process. "
        "The node and edge tables are always the canonical reproducible export.\n\n"
        "```json\n" + json.dumps(meta, ensure_ascii=False, indent=2) + "\n```\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
