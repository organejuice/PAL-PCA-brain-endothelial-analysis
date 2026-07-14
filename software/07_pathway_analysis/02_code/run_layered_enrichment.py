#!/usr/bin/env python3
from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[2]
PATHWAY_INPUT_SUMMARY = ROOT / "07_pathway_analysis" / "04_outputs" / "layer_pathway_input_summary.csv"
PPI_CORE_SUMMARY = ROOT / "06_network" / "04_outputs" / "formal_string_ppi_core_targets.csv"
WGCNA_MODULE_LISTS = ROOT / "06_network" / "04_outputs" / "wgcna" / "wgcna_trait_associated_module_gene_lists.csv"
LAYER_INPUT_DIR = ROOT / "05_intersection" / "04_outputs" / "layer_inputs"
OUT = ROOT / "07_pathway_analysis" / "04_outputs"
REPORT = ROOT / "07_pathway_analysis" / "06_report"
FORMAL = OUT / "formal_enrichment"
RAW = FORMAL / "raw_gprofiler"

GPROFILER_API = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
SOURCES = ["GO:BP", "KEGG", "REAC", "WP"]
FDR_CUTOFF = 0.05
MIN_INPUT_HITS = 3
MIN_TERM_SIZE = 10
MAX_TERM_SIZE = 500

for path in [OUT, REPORT, FORMAL, RAW]:
    path.mkdir(parents=True, exist_ok=True)


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip() or "unassigned")


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def read_gene_list(path: Path) -> list[str]:
    if not path.exists():
        return []
    df = pd.read_csv(path)
    if "Gene symbol" not in df.columns:
        return []
    return sorted({gene for gene in df["Gene symbol"].map(norm_gene) if gene})


def normalize_direction(value: Any) -> str:
    text = str(value).strip().lower()
    if text.startswith("up"):
        return "up_in_model"
    if text.startswith("down"):
        return "down_in_model"
    if "mixed" in text:
        return "mixed_direction"
    return "no_direction_available"


def layer_key_from_input(path: Path, df: pd.DataFrame) -> tuple[str, str] | None:
    name = path.stem
    if name.startswith("structure_"):
        return ("structure_layer", name.removeprefix("structure_").removesuffix("_genes"))
    if name.startswith("cell_"):
        return ("cell_layer", name.removeprefix("cell_").removesuffix("_genes"))
    if name.startswith("disease_"):
        return ("disease_layer", "disease_phenotype")
    if "Disease layer" in df.columns:
        values = [str(value).strip() for value in df["Disease layer"].dropna().unique() if str(value).strip()]
        return ("disease_layer", values[0] if values else "disease_phenotype")
    if "structure_layer" in df.columns:
        values = [str(value).strip() for value in df["structure_layer"].dropna().unique() if str(value).strip()]
        if values:
            return ("structure_layer", values[0])
    if "cell_layer" in df.columns:
        values = [str(value).strip() for value in df["cell_layer"].dropna().unique() if str(value).strip()]
        if values:
            return ("cell_layer", values[0])
    return None


def build_direction_lookup() -> dict[tuple[str, str], dict[str, str]]:
    lookup: dict[tuple[str, str], dict[str, str]] = {}
    if not LAYER_INPUT_DIR.exists():
        return lookup
    for path in LAYER_INPUT_DIR.glob("*_genes.csv"):
        df = pd.read_csv(path)
        if "Gene symbol" not in df.columns:
            continue
        key = layer_key_from_input(path, df)
        if key is None:
            continue
        gene_directions: dict[str, set[str]] = {}
        for _, row in df.iterrows():
            gene = norm_gene(row.get("Gene symbol", ""))
            if not gene:
                continue
            direction = normalize_direction(row.get("direction", ""))
            gene_directions.setdefault(gene, set()).add(direction)
        lookup[key] = {
            gene: next(iter(values)) if len(values) == 1 else "mixed_direction"
            for gene, values in gene_directions.items()
        }
    return lookup


def classify_input(n: int) -> str:
    if n >= 30:
        return "discovery-supported-input"
    if n >= 15:
        return "supportive-input"
    if n > 0:
        return "annotation-only-input"
    return "not-supported"


def request_with_retries(payload: dict[str, Any], attempts: int = 3) -> requests.Response:
    last_error: requests.RequestException | None = None
    for attempt in range(attempts):
        try:
            response = requests.post(GPROFILER_API, json=payload, timeout=120)
            response.raise_for_status()
            return response
        except requests.RequestException as exc:
            last_error = exc
            if attempt == attempts - 1:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("g:Profiler request failed without response") from last_error


def query_genes_from_response(data: dict[str, Any], fallback_genes: list[str]) -> list[str]:
    queries = (
        data.get("meta", {})
        .get("query_metadata", {})
        .get("queries", {})
    )
    query = queries.get("query_1") if isinstance(queries, dict) else None
    if isinstance(query, list) and query:
        return [norm_gene(gene) for gene in query if norm_gene(gene)]
    return [norm_gene(gene) for gene in fallback_genes if norm_gene(gene)]


def hit_genes_from_intersections(intersections: list[Any], query_genes: list[str]) -> list[str]:
    if len(intersections) == len(query_genes):
        hits = []
        for gene, marker in zip(query_genes, intersections):
            if isinstance(marker, list) and marker:
                hits.append(gene)
            elif isinstance(marker, str) and marker.strip():
                hits.append(gene)
            elif isinstance(marker, (int, float)) and marker:
                hits.append(gene)
        return hits
    query_set = set(query_genes)
    hits = [norm_gene(value) for value in intersections if norm_gene(value) in query_set]
    return sorted(set(hits), key=query_genes.index) if hits else []


def call_gprofiler(genes: list[str], prefix: str) -> tuple[pd.DataFrame, str, str]:
    if len(genes) < MIN_INPUT_HITS:
        return pd.DataFrame(), "skipped_too_few_genes", ""
    payload = {
        "organism": "hsapiens",
        "query": genes,
        "sources": SOURCES,
        "user_threshold": FDR_CUTOFF,
        "all_results": True,
        "ordered": False,
        "no_iea": False,
        "domain_scope": "annotated",
        "significance_threshold_method": "g_SCS",
    }
    try:
        response = request_with_retries(payload)
        raw_path = RAW / f"{prefix}_gprofiler.json"
        raw_path.write_text(response.text, encoding="utf-8")
        data = response.json()
    except Exception as exc:
        return pd.DataFrame(), "api_failed:" + str(exc).replace("\n", " ")[:220], ""

    query_genes = query_genes_from_response(data, genes)
    rows = []
    for rec in data.get("result", []):
        intersections = rec.get("intersections", []) or []
        hit_genes = hit_genes_from_intersections(intersections, query_genes)
        rows.append({
            "source": rec.get("source", ""),
            "term_id": rec.get("native", ""),
            "term_name": rec.get("name", ""),
            "p_value": float(rec.get("p_value", 1.0) or 1.0),
            "significant": bool(rec.get("significant", False)),
            "term_size": int(rec.get("term_size", 0) or 0),
            "query_size": int(rec.get("query_size", 0) or 0),
            "intersection_size": int(rec.get("intersection_size", 0) or 0),
            "effective_domain_size": int(rec.get("effective_domain_size", 0) or 0),
            "precision": float(rec.get("precision", 0.0) or 0.0),
            "recall": float(rec.get("recall", 0.0) or 0.0),
            "hit_genes": "; ".join(hit_genes),
        })
    return pd.DataFrame(rows), "ok", str(raw_path.relative_to(ROOT))


def is_formal_result(row: pd.Series, input_gene_count: int) -> bool:
    return (
        input_gene_count >= 15
        and bool(row.get("significant", False))
        and float(row.get("p_value", 1.0)) <= FDR_CUTOFF
        and int(row.get("intersection_size", 0)) >= MIN_INPUT_HITS
        and MIN_TERM_SIZE <= int(row.get("term_size", 0)) <= MAX_TERM_SIZE
    )


def md_table(df: pd.DataFrame, max_rows: int = 30) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def split_genes(value: Any) -> list[str]:
    return [norm_gene(token) for token in str(value).split(";") if norm_gene(token)]


def annotate_direction_columns(
    results: pd.DataFrame,
    layer_type: str,
    layer_name: str,
    direction_lookup: dict[tuple[str, str], dict[str, str]],
) -> pd.DataFrame:
    direction_map = direction_lookup.get((layer_type, layer_name), {})
    categories = ["up_in_model", "down_in_model", "mixed_direction", "no_direction_available"]
    for category in categories:
        results[f"{category}_hit_genes"] = ""
        results[f"{category}_hit_count"] = 0

    balances: list[str] = []
    for idx, row in results.iterrows():
        by_category = {category: [] for category in categories}
        for gene in split_genes(row.get("hit_genes", "")):
            direction = direction_map.get(gene, "no_direction_available")
            if direction not in by_category:
                direction = "no_direction_available"
            by_category[direction].append(gene)
        for category, genes in by_category.items():
            results.at[idx, f"{category}_hit_genes"] = "; ".join(genes)
            results.at[idx, f"{category}_hit_count"] = len(genes)
        up_count = len(by_category["up_in_model"])
        down_count = len(by_category["down_in_model"])
        mixed_count = len(by_category["mixed_direction"])
        if up_count and down_count:
            balance = "mixed_up_down_hits"
        elif up_count:
            balance = "up_only_hits"
        elif down_count:
            balance = "down_only_hits"
        elif mixed_count:
            balance = "mixed_direction_hits"
        else:
            balance = "no_direction_available"
        balances.append(balance)
    results["direction_balance"] = balances
    results["direction_use"] = "post_enrichment_marker_only"
    return results


def analyze_gene_list(
    row: pd.Series,
    list_type: str,
    path_col: str,
    analysis_scope: str = "layer_direction",
    direction_lookup: dict[tuple[str, str], dict[str, str]] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    layer_type = str(row["layer_type"])
    layer_name = str(row["layer_name"])
    analysis_unit = f"{layer_type}:{layer_name}"
    core_set_id = str(row.get("core_set_id", ""))
    core_rule = str(row.get("core_rule", ""))
    core_interpretation = str(row.get("core_interpretation", ""))
    prefix_parts = [safe_name(layer_type), safe_name(layer_name), safe_name(analysis_scope), safe_name(list_type)]
    if core_set_id:
        prefix_parts.append(safe_name(core_set_id))
    prefix = "__".join(prefix_parts)
    genes = read_gene_list(ROOT / str(row[path_col]))
    if analysis_scope == "layer_direction":
        return pd.DataFrame(), {
            "analysis_scope": analysis_scope,
            "layer_type": layer_type,
            "layer_name": layer_name,
            "analysis_unit": analysis_unit,
            "gene_list_type": list_type,
            "core_set_id": core_set_id,
            "core_interpretation": core_interpretation,
            "core_rule": core_rule,
            "input_gene_count": len(genes),
            "input_size_interpretation": classify_input(len(genes)),
            "gprofiler_status": "skipped_direction_marker_only_use_ppi_core_enrichment",
            "raw_terms": 0,
            "significant_terms": 0,
            "formal_priority_terms": 0,
            "top_formal_terms": "",
            "raw_snapshot": "",
        }
    results, api_status, raw_snapshot = call_gprofiler(genes, prefix)
    if not results.empty:
        results.insert(0, "analysis_scope", analysis_scope)
        results.insert(1, "layer_type", layer_type)
        results.insert(2, "layer_name", layer_name)
        results.insert(3, "analysis_unit", analysis_unit)
        results.insert(4, "gene_list_type", list_type)
        results.insert(5, "core_set_id", core_set_id)
        results.insert(6, "core_interpretation", core_interpretation)
        results.insert(7, "core_rule", core_rule)
        results.insert(8, "input_gene_count", len(genes))
        results["input_size_interpretation"] = classify_input(len(genes))
        results = annotate_direction_columns(results, layer_type, layer_name, direction_lookup or {})
        results["formal_priority_term"] = results.apply(lambda rec: is_formal_result(rec, len(genes)), axis=1)
        results = results.sort_values(["formal_priority_term", "p_value", "source", "term_name"], ascending=[False, True, True, True])
    formal_terms = int(results["formal_priority_term"].sum()) if not results.empty else 0
    significant_terms = int(results["significant"].sum()) if not results.empty and "significant" in results else 0
    top_terms = "; ".join(results.loc[results["formal_priority_term"], "term_name"].head(5).astype(str)) if formal_terms else ""
    summary = {
        "analysis_scope": analysis_scope,
        "layer_type": layer_type,
        "layer_name": layer_name,
        "analysis_unit": analysis_unit,
        "gene_list_type": list_type,
        "core_set_id": core_set_id,
        "core_interpretation": core_interpretation,
        "core_rule": core_rule,
        "input_gene_count": len(genes),
        "input_size_interpretation": classify_input(len(genes)),
        "gprofiler_status": api_status,
        "raw_terms": int(len(results)),
        "significant_terms": significant_terms,
        "formal_priority_terms": formal_terms,
        "top_formal_terms": top_terms,
        "raw_snapshot": raw_snapshot,
    }
    return results, summary


def main() -> None:
    if not PATHWAY_INPUT_SUMMARY.exists():
        raise FileNotFoundError(f"Run Step 7 pathway input preparation first: {PATHWAY_INPUT_SUMMARY}")
    for old in FORMAL.glob("*"):
        if old.is_file():
            old.unlink()
    RAW.mkdir(parents=True, exist_ok=True)
    for old in RAW.glob("*"):
        if old.is_file():
            old.unlink()
    direction_lookup = build_direction_lookup()
    inputs = pd.read_csv(PATHWAY_INPUT_SUMMARY)
    duplicated = inputs.duplicated(["layer_type", "layer_name"], keep=False)
    if duplicated.any():
        duplicates = inputs.loc[duplicated, ["layer_type", "layer_name"]]
        raise ValueError(
            "Duplicate Step07 analysis units would mix different biological categories:\n"
            + duplicates.to_string(index=False)
        )
    list_specs = [
        ("all", "all_gene_list"),
        ("up_in_model", "up_gene_list"),
        ("down_in_model", "down_gene_list"),
        ("mixed_direction", "mixed_gene_list"),
    ]
    result_parts: list[pd.DataFrame] = []
    summaries: list[dict[str, Any]] = []
    for _, row in inputs.iterrows():
        for list_type, path_col in list_specs:
            results, summary = analyze_gene_list(
                row,
                list_type,
                path_col,
                analysis_scope="layer_direction",
                direction_lookup=direction_lookup,
            )
            if not results.empty:
                result_parts.append(results)
            summaries.append(summary)
    if PPI_CORE_SUMMARY.exists():
        core_inputs = pd.read_csv(PPI_CORE_SUMMARY)
        core_inputs = core_inputs[
            (pd.to_numeric(core_inputs.get("core_gene_count", 0), errors="coerce").fillna(0) > 0)
            & (core_inputs.get("core_interpretation", "") != "no-formal-ppi-core")
        ].copy()
        seen_core_gene_sets: set[tuple[str, str, tuple[str, ...]]] = set()
        for _, row in core_inputs.iterrows():
            genes = read_gene_list(ROOT / str(row.get("core_gene_list", "")))
            signature = (
                str(row.get("layer_type", "")),
                str(row.get("layer_name", "")),
                tuple(sorted(set(genes))),
            )
            if signature in seen_core_gene_sets:
                summaries.append({
                    "analysis_scope": "ppi_core",
                    "layer_type": str(row.get("layer_type", "")),
                    "layer_name": str(row.get("layer_name", "")),
                    "analysis_unit": f"{row.get('layer_type', '')}:{row.get('layer_name', '')}",
                    "gene_list_type": f"ppi_core_{row.get('core_set_id', '')}",
                    "core_set_id": str(row.get("core_set_id", "")),
                    "core_interpretation": str(row.get("core_interpretation", "")),
                    "core_rule": str(row.get("core_rule", "")),
                    "input_gene_count": len(genes),
                    "input_size_interpretation": classify_input(len(genes)),
                    "gprofiler_status": "skipped_duplicate_ppi_core_gene_set",
                    "raw_terms": 0,
                    "significant_terms": 0,
                    "formal_priority_terms": 0,
                    "top_formal_terms": "",
                    "raw_snapshot": "",
                })
                continue
            seen_core_gene_sets.add(signature)
            results, summary = analyze_gene_list(
                row,
                list_type=f"ppi_core_{row.get('core_set_id', '')}",
                path_col="core_gene_list",
                analysis_scope="ppi_core",
                direction_lookup=direction_lookup,
            )
            if not results.empty:
                result_parts.append(results)
            summaries.append(summary)

    if WGCNA_MODULE_LISTS.exists():
        wgcna_inputs = pd.read_csv(WGCNA_MODULE_LISTS)
        if not wgcna_inputs.empty:
            seen_wgcna_gene_sets: set[tuple[str, str, str, tuple[str, ...]]] = set()
            for _, row in wgcna_inputs.iterrows():
                genes = read_gene_list(ROOT / str(row.get("gene_list", "")))
                signature = (
                    str(row.get("dataset_id", "")),
                    str(row.get("layer_type", "")),
                    str(row.get("layer_name", "")),
                    tuple(sorted(set(genes))),
                )
                list_type = f"wgcna_{row.get('dataset_id', '')}_{row.get('module', '')}"
                if signature in seen_wgcna_gene_sets:
                    summaries.append({
                        "analysis_scope": "wgcna_trait_module",
                        "layer_type": str(row.get("layer_type", "")),
                        "layer_name": str(row.get("layer_name", "")),
                        "analysis_unit": f"{row.get('layer_type', '')}:{row.get('layer_name', '')}",
                        "gene_list_type": list_type,
                        "core_set_id": str(row.get("module", "")),
                        "core_interpretation": "wgcna_trait_associated_module",
                        "core_rule": "Skipped duplicate WGCNA module gene set for this dataset/layer.",
                        "input_gene_count": len(genes),
                        "input_size_interpretation": classify_input(len(genes)),
                        "gprofiler_status": "skipped_duplicate_wgcna_module_gene_set",
                        "raw_terms": 0,
                        "significant_terms": 0,
                        "formal_priority_terms": 0,
                        "top_formal_terms": "",
                        "raw_snapshot": "",
                    })
                    continue
                seen_wgcna_gene_sets.add(signature)
                row = row.copy()
                row["core_set_id"] = str(row.get("module", ""))
                row["core_interpretation"] = "wgcna_trait_associated_module"
                row["core_rule"] = (
                    "Trait-associated weighted co-expression module; enrichment is contextual "
                    "and does not expand Step05 intersections."
                )
                row["analysis_unit"] = f"{row.get('layer_type', '')}:{row.get('layer_name', '')}"
                results, summary = analyze_gene_list(
                    row,
                    list_type=list_type,
                    path_col="gene_list",
                    analysis_scope="wgcna_trait_module",
                    direction_lookup=direction_lookup,
                )
                if not results.empty:
                    result_parts.append(results)
                summaries.append(summary)

    all_results = pd.concat(result_parts, ignore_index=True) if result_parts else pd.DataFrame()
    summary_df = pd.DataFrame(summaries)
    priority = (
        all_results[all_results["formal_priority_term"]].copy()
        if not all_results.empty and "formal_priority_term" in all_results
        else pd.DataFrame()
    )
    all_results.to_csv(FORMAL / "layered_gprofiler_all_results.csv", index=False, encoding="utf-8-sig")
    priority.to_csv(FORMAL / "layered_formal_pathway_priority_terms.csv", index=False, encoding="utf-8-sig")
    summary_df.to_csv(OUT / "formal_enrichment_summary.csv", index=False, encoding="utf-8-sig")
    with pd.ExcelWriter(FORMAL / "layered_formal_enrichment.xlsx", engine="openpyxl") as writer:
        summary_df.to_excel(writer, index=False, sheet_name="summary")
        if not priority.empty:
            priority.to_excel(writer, index=False, sheet_name="formal_priority_terms")
        if not all_results.empty:
            all_results.to_excel(writer, index=False, sheet_name="all_gprofiler_results")

    meta = {
        "gene_lists_analyzed": int(len(summary_df)),
        "api": "g:Profiler gost/profile",
        "sources": SOURCES,
        "fdr_cutoff": FDR_CUTOFF,
        "min_input_hits": MIN_INPUT_HITS,
        "formal_term_size_range": [MIN_TERM_SIZE, MAX_TERM_SIZE],
        "direction_specific_enrichment": "skipped_marker_only",
        "ppi_core_enrichment": "enabled_as_primary_formal_target_set_enrichment",
        "wgcna_module_enrichment": "enabled_as_contextual_module_mechanism_enrichment",
        "successful_gene_lists": int((summary_df["gprofiler_status"] == "ok").sum()) if not summary_df.empty else 0,
        "formal_priority_terms": int(len(priority)),
        "ppi_core_formal_priority_terms": int(
            priority.loc[priority["analysis_scope"] == "ppi_core"].shape[0]
        ) if not priority.empty and "analysis_scope" in priority else 0,
        "wgcna_module_formal_priority_terms": int(
            priority.loc[priority["analysis_scope"] == "wgcna_trait_module"].shape[0]
        ) if not priority.empty and "analysis_scope" in priority else 0,
    }
    (OUT / "step7_formal_enrichment_summary.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    report_cols = [
        "analysis_scope", "layer_type", "layer_name", "analysis_unit", "gene_list_type",
        "core_set_id", "input_gene_count",
        "input_size_interpretation", "gprofiler_status", "raw_terms",
        "significant_terms", "formal_priority_terms", "top_formal_terms",
    ]
    REPORT.joinpath("step7_formal_enrichment_report.md").write_text(
        "# Step 7 formal layered enrichment report\n\n"
        "Formal mechanism enrichment is run on Step06 PPI core target sets, and WGCNA trait-associated "
        "module enrichment is included as contextual module-mechanism support. "
        "Each enrichment input remains one biological analysis unit (`layer_type:layer_name`); "
        "blood, BBB, frontal lobe, whole brain, and cell-type categories must not be pooled. "
        "Step05 up/down/mixed gene lists are retained as direction markers and are not submitted "
        "as independent enrichment inputs. "
        "For each enriched PPI-core pathway, hit genes are annotated post hoc as up, down, mixed, "
        "or no-direction-available so pathway plausibility can be judged biologically. "
        "Formal priority terms require input size >=15, adjusted p <= 0.05, "
        "at least 3 input hits, and term size 10-500. Smaller lists remain annotation-only.\n\n"
        + md_table(summary_df[report_cols], max_rows=100)
        + "\n\n## Method References\n\n"
        + "| Use | Title | DOI |\n"
        + "|---|---|---|\n"
        + "| Functional enrichment API and adjusted p-value workflow | g:Profiler: a web server for functional enrichment analysis and conversions of gene lists (2019 update) | 10.1093/nar/gkz369 |\n"
        + "| WGCNA contextual module inputs | WGCNA: an R package for weighted correlation network analysis | 10.1186/1471-2105-9-559 |\n"
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
