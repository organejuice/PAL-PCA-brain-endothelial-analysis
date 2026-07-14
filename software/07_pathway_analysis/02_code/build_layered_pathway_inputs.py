#!/usr/bin/env python3
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
LAYER_SUMMARY = ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv"
OUT = ROOT / "07_pathway_analysis" / "04_outputs"
REPORT = ROOT / "07_pathway_analysis" / "06_report"
GENE_LISTS = OUT / "layer_gene_lists"

for path in [OUT, REPORT, GENE_LISTS]:
    path.mkdir(parents=True, exist_ok=True)


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip() or "unassigned")


def classify_gene_count(n: int) -> str:
    if n >= 30:
        return "discovery-supported-input"
    if n >= 15:
        return "supportive-input"
    if n > 0:
        return "annotation-only-input"
    return "not-supported"


def write_gene_list(path: Path, genes: list[str]) -> None:
    pd.DataFrame({"Gene symbol": sorted(set(genes))}).to_csv(path, index=False, encoding="utf-8-sig")


def layer_direction_lists(layer_meta: pd.Series) -> dict[str, object]:
    input_path = ROOT / str(layer_meta["input_path"])
    layer_type = str(layer_meta["layer_type"])
    layer_name = str(layer_meta["layer_name"])
    analysis_unit = f"{layer_type}:{layer_name}"
    prefix = f"{safe_name(layer_type)}__{safe_name(layer_name)}"
    if not input_path.exists():
        df = pd.DataFrame(columns=["Gene symbol"])
    else:
        df = pd.read_csv(input_path)
    if df.empty:
        genes: list[str] = []
        up: list[str] = []
        down: list[str] = []
        mixed: list[str] = []
    else:
        df["Gene symbol"] = df["Gene symbol"].astype(str).str.upper().str.strip()
        genes = sorted(set(df["Gene symbol"]))
        if "direction" in df.columns:
            up = sorted(set(df.loc[df["direction"] == "up_in_disease_model", "Gene symbol"]))
            down = sorted(set(df.loc[df["direction"] == "down_in_disease_model", "Gene symbol"]))
            mixed = sorted(set(df.loc[df["direction"] == "mixed_direction", "Gene symbol"]))
        else:
            up = []
            down = []
            mixed = []

    all_path = GENE_LISTS / f"{prefix}_all_genes.csv"
    up_path = GENE_LISTS / f"{prefix}_up_in_model_genes.csv"
    down_path = GENE_LISTS / f"{prefix}_down_in_model_genes.csv"
    mixed_path = GENE_LISTS / f"{prefix}_mixed_direction_genes.csv"
    write_gene_list(all_path, genes)
    write_gene_list(up_path, up)
    write_gene_list(down_path, down)
    write_gene_list(mixed_path, mixed)

    return {
        "layer_type": layer_type,
        "layer_name": layer_name,
        "analysis_unit": analysis_unit,
        "all_gene_count": len(set(genes)),
        "up_in_model_gene_count": len(set(up)),
        "down_in_model_gene_count": len(set(down)),
        "mixed_direction_gene_count": len(set(mixed)),
        "pathway_interpretation": classify_gene_count(len(set(genes))),
        "directional_interpretation": (
            "directional_enrichment_ready"
            if len(set(up)) >= 3 or len(set(down)) >= 3
            else "directional_annotation_only"
        ),
        "all_gene_list": str(all_path.relative_to(ROOT)),
        "up_gene_list": str(up_path.relative_to(ROOT)),
        "down_gene_list": str(down_path.relative_to(ROOT)),
        "mixed_gene_list": str(mixed_path.relative_to(ROOT)),
        "notes": "Prepared for direction annotation; formal mechanism enrichment uses Step06 PPI-core lists plus contextual WGCNA module lists.",
    }


def md_table(df: pd.DataFrame) -> str:
    if df.empty:
        return "None"
    text = df.fillna("").astype(str)
    cols = list(text.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in text.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/") for col in cols) + " |")
    return "\n".join(lines)


def main() -> None:
    if not LAYER_SUMMARY.exists():
        raise FileNotFoundError(f"Run Step 5 layered intersection first: {LAYER_SUMMARY}")
    for old in GENE_LISTS.glob("*.csv"):
        old.unlink()
    layers = pd.read_csv(LAYER_SUMMARY)
    duplicated = layers.duplicated(["layer_type", "layer_name"], keep=False)
    if duplicated.any():
        duplicates = layers.loc[duplicated, ["layer_type", "layer_name", "input_path"]]
        raise ValueError(
            "Duplicate Step07 pathway analysis units would mix different biological categories:\n"
            + duplicates.to_string(index=False)
        )
    summary = pd.DataFrame([layer_direction_lists(row) for _, row in layers.iterrows()])
    summary.to_csv(OUT / "layer_pathway_input_summary.csv", index=False, encoding="utf-8-sig")
    meta = {
        "layers_analyzed": int(len(summary)),
        "formal_enrichment_status": "gene-list preparation complete; directions are markers; formal enrichment uses Step06 PPI-core inputs plus contextual WGCNA module inputs",
        "size_rule": "<15 annotation-only; 15-29 supportive; >=30 discovery-supported after formal FDR/hit checks",
    }
    (OUT / "step7_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step7_layered_pathway_report.md").write_text(
        "# Step 7 layered pathway input report\n\n"
        "This step prepares layer-specific and direction-specific gene lists. "
        "Each row is one biological analysis unit (`layer_type:layer_name`); source categories "
        "such as blood, BBB, frontal lobe, whole brain, and cell-type groups must remain separate. "
        "These direction lists are not submitted as independent mechanism-enrichment inputs. "
        "They are used to annotate hit genes in Step06 PPI-core and WGCNA module enrichment results.\n\n"
        + md_table(summary)
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
