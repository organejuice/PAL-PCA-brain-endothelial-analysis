#!/usr/bin/env python3
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
STEP04_SET_SUMMARY = ROOT / "04_disease_context" / "04_outputs" / "omics_target_set_summary.csv"
STEP04_ROWS = ROOT / "04_disease_context" / "04_outputs" / "no_bias_omics_context_target_rows.csv"
STEP04_MANIFEST = ROOT / "04_disease_context" / "04_outputs" / "processed_omics" / "processed_omics_manifest.csv"
STEP03_TARGETS = ROOT / "03_target_prediction" / "04_outputs" / "no_bias_retained_targets.csv"
STEP05_BROAD = ROOT / "05_intersection" / "04_outputs" / "broad_disease_intersection.csv"
STEP05_REFINED = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"
STEP09_SUMMARY = ROOT / "09_prioritization" / "04_outputs" / "step9_summary.json"

OUT = ROOT / "07_pathway_analysis" / "04_outputs" / "supportive_multiomics"
REPORT = ROOT / "07_pathway_analysis" / "06_report"
TOP_REPORT = ROOT / "10_reports"

for path in [OUT, REPORT, TOP_REPORT]:
    path.mkdir(parents=True, exist_ok=True)


METHOD_REFERENCES = [
    {
        "method_area": "formal_differential_expression",
        "title": "limma powers differential expression analyses for RNA-sequencing and microarray studies",
        "doi": "10.1093/nar/gkv007",
        "pmid": "25605792",
        "supports": "moderated differential-expression statistics for formal omics rows",
        "boundary": "does not justify target rescue from non-intersecting omics rows",
    },
    {
        "method_area": "formal_differential_expression",
        "title": "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2",
        "doi": "10.1186/s13059-014-0550-8",
        "pmid": "25516281",
        "supports": "moderated RNA-seq dispersion and fold-change estimation",
        "boundary": "does not convert exploratory thresholds into formal targets",
    },
    {
        "method_area": "ranked_pathway_support",
        "title": "Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles",
        "doi": "10.1073/pnas.0506580102",
        "pmid": "16199517",
        "supports": "ranked gene-list pathway analysis when single genes do not pass hard cutoffs",
        "boundary": "pathway support is not direct target evidence",
    },
    {
        "method_area": "ranked_pathway_support",
        "title": "Camera: a competitive gene set test accounting for inter-gene correlation",
        "doi": "10.1093/nar/gks461",
        "pmid": "22638577",
        "supports": "gene-set testing that accounts for inter-gene correlation",
        "boundary": "gene-set significance does not add genes to Step05 intersections",
    },
    {
        "method_area": "network_module_support",
        "title": "WGCNA: an R package for weighted correlation network analysis",
        "doi": "10.1186/1471-2105-9-559",
        "pmid": "19114008",
        "supports": "module-level omics support and hub context",
        "boundary": "module membership is not causal or binding evidence",
    },
    {
        "method_area": "ppi_context_support",
        "title": "The STRING database in 2021: customizable protein-protein networks, and functional characterization of user-uploaded gene/measurement sets",
        "doi": "10.1093/nar/gkaa1074",
        "pmid": "33237311",
        "supports": "protein functional association and PPI-proximity context",
        "boundary": "STRING functional association is not drug-target binding proof",
    },
    {
        "method_area": "functional_enrichment_support",
        "title": "g:Profiler: a web server for functional enrichment analysis and conversions of gene lists (2019 update)",
        "doi": "10.1093/nar/gkz369",
        "pmid": "31066453",
        "supports": "functional enrichment for supportive mechanism annotation",
        "boundary": "enrichment does not create formal targets",
    },
    {
        "method_area": "multiomics_integration",
        "title": "DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays",
        "doi": "10.1093/bioinformatics/bty1054",
        "pmid": "30657866",
        "supports": "supervised multi-omics driver discovery as sensitivity analysis",
        "boundary": "public non-paired datasets should be reported as exploratory support only",
    },
]


def read_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path)


def normalize_gene(value: object) -> str:
    return str(value).strip().upper()


def gene_column(df: pd.DataFrame) -> str | None:
    for col in ["Gene symbol", "gene", "Gene", "gene_symbol"]:
        if col in df.columns:
            return col
    return None


def gene_set(df: pd.DataFrame) -> set[str]:
    col = gene_column(df)
    if col is None or df.empty:
        return set()
    return {normalize_gene(value) for value in df[col].dropna() if str(value).strip()}


def refined_sources(refined: pd.DataFrame) -> dict[str, set[str]]:
    if refined.empty or "omics_target_sets" not in refined.columns:
        return {}
    gcol = gene_column(refined) or "Gene symbol"
    mapping: dict[str, set[str]] = {}
    for _, row in refined.iterrows():
        gene = normalize_gene(row.get(gcol, ""))
        for source in str(row.get("omics_target_sets", "")).replace(",", ";").split(";"):
            source = source.strip()
            if source:
                mapping.setdefault(source, set()).add(gene)
    return mapping


def numeric(value: object, default: int = 0) -> int:
    try:
        if pd.isna(value):
            return default
        return int(float(value))
    except Exception:
        return default


def dataset_recommendation(row: pd.Series) -> tuple[str, str, str, str, str]:
    dataset = str(row.get("dataset_id", ""))
    layer = str(row.get("omics_layer", ""))
    retained = numeric(row.get("retained_rows", 0))
    refined = numeric(row.get("refined_gene_count", 0))
    enabled = str(row.get("enabled_in_omics_registry", "")).lower() == "true"
    step04_status = str(row.get("step04_status", ""))

    if not enabled:
        return (
            "not_enabled",
            "not_entered_step04",
            "The slot is retained in the registry as a future extension but has no processed, enabled evidence in the current run.",
            "Add auditable processed data before use.",
            "No evidence can be interpreted until the slot is enabled and processed.",
        )
    if refined > 0:
        return (
            "formal_downstream_layer",
            "entered_step05_refined_and_step09",
            "The dataset produced genes that passed Step04 thresholds and also intersected Step03/Step04a evidence in Step05 refined analysis.",
            "Keep as formal target-ranking evidence.",
            "Current downstream evidence remains conditional on Step03 and Step04a intersections.",
        )
    if retained == 0:
        return (
            "supportive_ranked_only",
            "analyzed_but_no_retained_rows",
            "The contrast is source-matched and processed, but no gene passed the current formal Step04 thresholds; only ranked or pathway-level sensitivity use is defensible.",
            "Use ranked GSEA/CAMERA sensitivity analysis only; do not add targets.",
            "No retained gene-level rows passed the formal Step04 threshold.",
        )
    if "proteomics" in layer or "PXD057192" in dataset:
        return (
            "supportive_context_only",
            "retained_in_step04_absent_from_step05",
            "The dataset provides BBB/brain-microvessel protein-level context, but its retained proteins do not overlap the formal PAL/PCA disease intersection.",
            "Use protein-level enrichment or STRING proximity as supportive mechanism context.",
            "Protein abundance does not imply PAL/PCA target engagement.",
        )
    if "metabol" in layer or "ST001637" in dataset:
        return (
            "supportive_context_only",
            "retained_in_step04_absent_from_step05",
            "The dataset provides brain-aging metabolic context mapped to genes, but the mapping is indirect and does not intersect the formal PAL/PCA disease layer.",
            "Use metabolite-pathway or metabolite-gene mapping as supportive metabolic context.",
            "Metabolite-gene mapping is indirect and must not create formal targets.",
        )
    if retained < 3:
        return (
            "supportive_proxy_only",
            "retained_in_step04_absent_from_step05",
            "The dataset has a very small retained set and does not pass Step05 refined intersection.",
            "Use only as low-weight supportive context.",
            "Proxy perturbation and very small retained sets are not sufficient for ranking rescue.",
        )
    if step04_status == "analyzed":
        return (
            "supportive_context_only",
            "retained_in_step04_absent_from_step05",
            "The dataset has retained Step04 context rows but did not contribute formal Step05 refined genes.",
            "Use as supportive pathway/module context only.",
            "Absent Step05 intersection means no change to formal ranking.",
        )
    return (
        "review_required",
        "unclear",
        "The dataset role cannot be assigned from the current manifest and Step04/Step05 outputs.",
        "Review registry and retained rows before interpretation.",
        "No formal downstream use without an auditable role.",
    )


def build_dataset_policy() -> pd.DataFrame:
    manifest = read_csv(STEP04_MANIFEST)
    summary = read_csv(STEP04_SET_SUMMARY)
    refined = read_csv(STEP05_REFINED)
    source_to_genes = refined_sources(refined)

    if manifest.empty:
        raise FileNotFoundError(f"Missing Step04 processed omics manifest: {STEP04_MANIFEST}")

    manifest = manifest.rename(columns={"dataset_id": "dataset_id"})
    if not summary.empty:
        summary = summary.rename(columns={"target_set_id": "dataset_id", "status": "step04_status"})
        summary_cols = [
            "dataset_id", "step04_status", "input_rows", "retained_rows", "structure_layer",
            "cell_layer", "sample_source_match", "padj_threshold", "abs_log2fc_threshold", "reason",
        ]
        summary = summary[[col for col in summary_cols if col in summary.columns]]
    else:
        summary = pd.DataFrame(columns=["dataset_id"])

    merged = manifest.merge(summary, on="dataset_id", how="left")
    if "retained_rows" not in merged.columns:
        merged["retained_rows"] = 0
    merged["retained_rows"] = merged["retained_rows"].apply(numeric)
    merged["refined_gene_count"] = merged["dataset_id"].map(lambda x: len(source_to_genes.get(str(x), set())))
    merged["refined_genes"] = merged["dataset_id"].map(
        lambda x: "; ".join(sorted(source_to_genes.get(str(x), set())))
    )

    roles = merged.apply(dataset_recommendation, axis=1, result_type="expand")
    roles.columns = [
        "supportive_layer_role",
        "downstream_status",
        "side_validation_reason",
        "recommended_use",
        "limitation",
    ]
    out = pd.concat([merged, roles], axis=1)

    keep = [
        "dataset_id", "accession", "omics_layer", "registry_status", "enabled_in_omics_registry",
        "processing_status", "step04_status", "input_rows", "retained_rows", "refined_gene_count",
        "refined_genes", "structure_layer", "cell_layer", "supportive_layer_role",
        "downstream_status", "side_validation_reason", "recommended_use", "limitation",
    ]
    return out[[col for col in keep if col in out.columns]].sort_values(["supportive_layer_role", "dataset_id"])


def build_gene_context_rows(dataset_policy: pd.DataFrame) -> pd.DataFrame:
    rows = read_csv(STEP04_ROWS)
    if rows.empty:
        return pd.DataFrame()

    refined = read_csv(STEP05_REFINED)
    broad = read_csv(STEP05_BROAD)
    targets = read_csv(STEP03_TARGETS)

    refined_genes = gene_set(refined)
    broad_genes = gene_set(broad)
    target_genes = gene_set(targets)
    supportive_sets = set(
        dataset_policy.loc[
            dataset_policy["supportive_layer_role"].astype(str).str.startswith("supportive"),
            "dataset_id",
        ].astype(str)
    )
    if "target_set_id" not in rows.columns:
        return pd.DataFrame()
    rows = rows[rows["target_set_id"].astype(str).isin(supportive_sets)].copy()
    if rows.empty:
        return rows

    gcol = gene_column(rows)
    if gcol is None:
        return pd.DataFrame()
    rows["gene_normalized"] = rows[gcol].map(normalize_gene)
    rows["present_in_step03_targets"] = rows["gene_normalized"].isin(target_genes)
    rows["present_in_step05_broad"] = rows["gene_normalized"].isin(broad_genes)
    rows["present_in_step05_refined"] = rows["gene_normalized"].isin(refined_genes)
    rows["supportive_use_policy"] = (
        "supportive_context_only_not_formal_target_ranking"
    )
    rows["formal_ranking_effect"] = "no_change_to_current_step09"
    cols = [
        "target_set_id", "gene_normalized", "omics_layer", "accession", "structure_layer", "cell_layer",
        "log2FC", "padj", "direction", "present_in_step03_targets", "present_in_step05_broad",
        "present_in_step05_refined", "supportive_use_policy", "formal_ranking_effect",
        "source_path",
    ]
    return rows[[col for col in cols if col in rows.columns]].sort_values(["target_set_id", "gene_normalized"])


def md_table(df: pd.DataFrame) -> str:
    if df.empty:
        return "None"
    text = df.fillna("").astype(str)
    cols = list(text.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in text.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/") for col in cols) + " |")
    return "\n".join(lines)


def write_plot(policy: pd.DataFrame) -> str:
    try:
        import matplotlib.pyplot as plt
    except Exception:
        return ""

    plot_path = OUT / "supportive_multiomics_dataset_roles.png"
    role_counts = policy["supportive_layer_role"].value_counts().sort_index()
    retained = policy.set_index("dataset_id")["retained_rows"].astype(int)
    refined = policy.set_index("dataset_id")["refined_gene_count"].astype(int)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    role_counts.plot(kind="bar", ax=axes[0], color="#4C78A8")
    axes[0].set_title("Dataset roles")
    axes[0].set_ylabel("dataset count")
    axes[0].tick_params(axis="x", labelrotation=35)

    compare = pd.DataFrame({"Step04 retained": retained, "Step05 refined": refined})
    compare.plot(kind="bar", ax=axes[1], color=["#72B7B2", "#F58518"])
    axes[1].set_title("Retained vs refined genes")
    axes[1].set_ylabel("gene count")
    axes[1].tick_params(axis="x", labelrotation=80)
    fig.tight_layout()
    fig.savefig(plot_path, dpi=200)
    plt.close(fig)
    return str(plot_path.relative_to(ROOT))


def write_reports(policy: pd.DataFrame, gene_rows: pd.DataFrame, meta: dict[str, object]) -> None:
    compact_policy = policy[
        [
            "dataset_id", "omics_layer", "retained_rows", "refined_gene_count",
            "supportive_layer_role", "downstream_status", "side_validation_reason",
            "recommended_use", "limitation",
        ]
    ].copy()
    refs = pd.DataFrame(METHOD_REFERENCES)
    report = (
        "# Supportive multi-omics evidence layer\n\n"
        "This is a non-formal side layer. It reads Step04 and Step05 outputs, then classifies "
        "multi-omics datasets that did not enter Step05 refined intersections. It does not write "
        "to Step05, Step06, Step08, or Step09 formal outputs and must not change current target ranking.\n\n"
        "## Dataset policy\n\n"
        + md_table(compact_policy)
        + "\n\n## Supportive gene rows\n\n"
        f"- supportive gene rows: {len(gene_rows)}\n"
        f"- rows present in Step05 broad: {int(gene_rows.get('present_in_step05_broad', pd.Series(dtype=bool)).sum()) if not gene_rows.empty else 0}\n"
        f"- rows present in Step05 refined: {int(gene_rows.get('present_in_step05_refined', pd.Series(dtype=bool)).sum()) if not gene_rows.empty else 0}\n\n"
        "## Interpretation boundary\n\n"
        "- Formal target ranking remains restricted to strict Step05 intersections.\n"
        "- Supportive rows can be used for mechanism annotation, pathway figures, network proximity, and sensitivity analysis.\n"
        "- Supportive rows cannot add or rescue PAL/PCA targets.\n\n"
        "## Method references\n\n"
        + md_table(refs[["method_area", "title", "doi", "pmid", "supports", "boundary"]])
        + "\n\n## Output files\n\n"
        f"- `{meta['dataset_policy']}`\n"
        f"- `{meta['gene_context_rows']}`\n"
        f"- `{meta['method_references']}`\n"
        f"- `{meta['summary_json']}`\n"
    )
    if meta.get("plot"):
        report += f"- `{meta['plot']}`\n"
    REPORT.joinpath("step7_supportive_multiomics_layer_report.md").write_text(report, encoding="utf-8")
    TOP_REPORT.joinpath("supportive_multiomics_evidence_layer_report.md").write_text(report, encoding="utf-8")


def main() -> None:
    policy = build_dataset_policy()
    gene_rows = build_gene_context_rows(policy)
    refs = pd.DataFrame(METHOD_REFERENCES)

    dataset_policy_path = OUT / "supportive_multiomics_dataset_policy.csv"
    gene_rows_path = OUT / "supportive_multiomics_gene_context_rows.csv"
    refs_path = OUT / "supportive_multiomics_method_references.csv"

    policy.to_csv(dataset_policy_path, index=False, encoding="utf-8-sig")
    gene_rows.to_csv(gene_rows_path, index=False, encoding="utf-8-sig")
    refs.to_csv(refs_path, index=False, encoding="utf-8-sig")

    role_counts = policy["supportive_layer_role"].value_counts().to_dict()
    plot = write_plot(policy)
    step09 = {}
    if STEP09_SUMMARY.exists():
        step09 = json.loads(STEP09_SUMMARY.read_text(encoding="utf-8"))

    meta = {
        "policy": "supportive_multiomics_layer_only_not_formal_target_rescue",
        "does_not_modify_current_results": True,
        "formal_target_ranking_effect": "no_change",
        "datasets_in_policy": int(len(policy)),
        "role_counts": {str(k): int(v) for k, v in role_counts.items()},
        "supportive_gene_rows": int(len(gene_rows)),
        "supportive_gene_rows_in_step05_broad": int(gene_rows.get("present_in_step05_broad", pd.Series(dtype=bool)).sum()) if not gene_rows.empty else 0,
        "supportive_gene_rows_in_step05_refined": int(gene_rows.get("present_in_step05_refined", pd.Series(dtype=bool)).sum()) if not gene_rows.empty else 0,
        "current_step09_refined_intersection_gene_count": step09.get("refined_intersection_gene_count"),
        "current_step09_top_gene_level_candidates": step09.get("top_gene_level_candidates", []),
        "dataset_policy": str(dataset_policy_path.relative_to(ROOT)),
        "gene_context_rows": str(gene_rows_path.relative_to(ROOT)),
        "method_references": str(refs_path.relative_to(ROOT)),
        "summary_json": str((OUT / "supportive_multiomics_summary.json").relative_to(ROOT)),
        "plot": plot,
    }
    (OUT / "supportive_multiomics_summary.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    write_reports(policy, gene_rows, meta)
    print(json.dumps(meta, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
