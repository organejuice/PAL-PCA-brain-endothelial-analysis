#!/usr/bin/env python3
from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
STEP = ROOT / "04_disease_context"
OUT = STEP / "04_outputs" / "processed_omics_rebuild" / "pca_qc"
FIG = OUT / "figures"
REPORT = STEP / "06_report"
ACQUISITION_REGISTRY = STEP / "01_inputs" / "external_omics_acquisition_registry.csv"
ACTIVE_STATUS = "active_processed_available"

MAX_VARIABLE_GENES = 5000
TOP_CANDIDATES_PER_DATASET = 100
PADJ_THRESHOLD = 0.05
ABS_LOG2FC_THRESHOLD = 0.25
GROUPS = {"control", "model"}


BULK_DATASETS = [
    {
        "dataset_id": "GSE216004_bulk_BMEC_aging",
        "accession": "GSE216004",
        "omics_layer": "bulk_transcriptome",
        "expression_path": PROJECT / "J" / "03_intermediate" / "normalized_data" / "GSE216004_gene_expression_matrix.csv",
        "metadata_path": PROJECT / "J" / "01_inputs" / "raw" / "raw_data" / "GSE216004_sample_group_auto.csv",
    },
    {
        "dataset_id": "GSE212336_bulk_brain_aging",
        "accession": "GSE212336",
        "omics_layer": "bulk_transcriptome",
        "expression_path": PROJECT / "J" / "03_intermediate" / "normalized_data" / "GSE212336_gene_expression_matrix.csv",
        "metadata_path": PROJECT / "J" / "01_inputs" / "raw" / "raw_data" / "GSE212336_sample_group_auto.csv",
    },
]


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(PROJECT))
    except ValueError:
        return str(path)


def read_expression_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str).str.strip()
    df = df[df.index != ""]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.replace([np.inf, -np.inf], np.nan).dropna(axis=0, how="all")
    df = df.loc[:, df.notna().any(axis=0)]
    if df.index.has_duplicates:
        df = df.groupby(level=0).mean()
    return df


def read_metadata(path: Path) -> pd.DataFrame:
    meta = pd.read_csv(path, dtype=str).fillna("")
    if "sample_id" not in meta.columns:
        if "sample" in meta.columns:
            meta = meta.rename(columns={"sample": "sample_id"})
        elif meta.columns.size:
            meta = meta.rename(columns={meta.columns[0]: "sample_id"})
    if "group" not in meta.columns:
        meta["group"] = ""
    meta["sample_id"] = meta["sample_id"].astype(str).str.strip()
    meta["group"] = meta["group"].astype(str).str.strip().str.lower()
    return meta


def sample_name_from_text(text: str, sample_columns: set[str]) -> str:
    fields = [field.strip() for field in text.split("|")]
    for field in fields:
        if field in sample_columns:
            return field
    for sample in sorted(sample_columns, key=len, reverse=True):
        pattern = rf"(?<![A-Za-z0-9_]){re.escape(sample)}(?![A-Za-z0-9_])"
        if sample and re.search(pattern, text):
            return sample
    match = re.search(r"sample name:\s*\|\s*([^|]+)", text, flags=re.IGNORECASE)
    if match:
        candidate = match.group(1).strip()
        if candidate in sample_columns:
            return candidate
    return ""


def infer_group_from_sample(dataset_id: str, sample_id: str) -> str:
    sample = sample_id.lower()
    return ""


def align_metadata(dataset_id: str, expr: pd.DataFrame, metadata_path: Path) -> pd.DataFrame:
    sample_columns = set(map(str, expr.columns))
    if metadata_path.exists():
        meta = read_metadata(metadata_path)
    else:
        meta = pd.DataFrame(columns=["sample_id", "group", "text"])

    direct = meta[meta["sample_id"].isin(sample_columns)].copy()
    text_rows = []
    if "text" in meta.columns:
        for _, row in meta.iterrows():
            mapped = sample_name_from_text(str(row.get("text", "")), sample_columns)
            if mapped:
                item = row.copy()
                item["sample_id"] = mapped
                text_rows.append(item)
    mapped = pd.DataFrame(text_rows) if text_rows else pd.DataFrame(columns=meta.columns)

    aligned = pd.concat([direct, mapped], ignore_index=True)
    if aligned.empty:
        aligned = pd.DataFrame({"sample_id": list(expr.columns)})
        aligned["group"] = [infer_group_from_sample(dataset_id, sample) for sample in aligned["sample_id"]]

    aligned = aligned.drop_duplicates(subset=["sample_id"], keep="first")
    aligned = aligned[aligned["sample_id"].isin(sample_columns)].copy()
    if "group" not in aligned.columns:
        aligned["group"] = ""
    aligned["group"] = aligned["group"].astype(str).str.lower()
    missing_group = ~aligned["group"].isin(GROUPS)
    if missing_group.any():
        aligned.loc[missing_group, "group"] = [
            infer_group_from_sample(dataset_id, sample)
            for sample in aligned.loc[missing_group, "sample_id"]
        ]
    aligned = aligned[aligned["group"].isin(GROUPS)].copy()
    return aligned


def transform_expression(expr: pd.DataFrame) -> tuple[pd.DataFrame, str]:
    values = expr.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return expr, "none_empty"
    if np.nanmin(finite) >= 0 and np.nanpercentile(finite, 99) > 20:
        return np.log2(expr + 1.0), "log2_plus_1"
    return expr.copy(), "as_is_centered"


def run_pca(expr: pd.DataFrame, meta: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, str]:
    sample_ids = [sample for sample in meta["sample_id"] if sample in expr.columns]
    expr = expr.loc[:, sample_ids]
    meta = meta.set_index("sample_id").loc[sample_ids].reset_index()
    expr, transform = transform_expression(expr)
    gene_var = expr.var(axis=1, skipna=True)
    keep = gene_var[gene_var > 0].sort_values(ascending=False).head(MAX_VARIABLE_GENES).index
    expr = expr.loc[keep].fillna(expr.loc[keep].mean(axis=1), axis=0)
    x = expr.T.to_numpy(dtype=float)
    x = x - x.mean(axis=0, keepdims=True)
    _, singular_values, vt = np.linalg.svd(x, full_matrices=False)
    max_components = min(2, x.shape[0] - 1, x.shape[1])
    scores = x @ vt[:max_components].T
    eigenvalues = (singular_values ** 2) / max(x.shape[0] - 1, 1)
    variance_ratio = eigenvalues / eigenvalues.sum() if eigenvalues.sum() else eigenvalues

    coords = pd.DataFrame({
        "sample_id": sample_ids,
        "group": list(meta["group"]),
        "PC1": scores[:, 0] if max_components >= 1 else 0.0,
        "PC2": scores[:, 1] if max_components >= 2 else 0.0,
    })
    variance = pd.DataFrame({
        "component": [f"PC{i + 1}" for i in range(min(5, len(variance_ratio)))],
        "variance_fraction": variance_ratio[:5],
    })
    corr = pd.DataFrame(np.corrcoef(expr.T), index=sample_ids, columns=sample_ids)
    return coords, variance, corr, transform


def plot_pca(coords: pd.DataFrame, variance: pd.DataFrame, title: str, path: Path) -> None:
    colors = {"control": "#2166ac", "model": "#b2182b"}
    fig, ax = plt.subplots(figsize=(6.5, 5.2), dpi=180)
    for group, group_df in coords.groupby("group"):
        ax.scatter(
            group_df["PC1"],
            group_df["PC2"],
            s=55,
            color=colors.get(group, "#4d4d4d"),
            label=group,
            edgecolor="white",
            linewidth=0.8,
        )
    for _, row in coords.iterrows():
        ax.annotate(row["sample_id"], (row["PC1"], row["PC2"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    pc1 = variance.loc[variance["component"].eq("PC1"), "variance_fraction"]
    pc2 = variance.loc[variance["component"].eq("PC2"), "variance_fraction"]
    ax.set_xlabel(f"PC1 ({float(pc1.iloc[0]) * 100:.1f}%)" if not pc1.empty else "PC1")
    ax.set_ylabel(f"PC2 ({float(pc2.iloc[0]) * 100:.1f}%)" if not pc2.empty else "PC2")
    ax.set_title(title)
    ax.axhline(0, color="#d9d9d9", linewidth=0.7)
    ax.axvline(0, color="#d9d9d9", linewidth=0.7)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_correlation(corr: pd.DataFrame, title: str, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 5.6), dpi=180)
    image = ax.imshow(corr.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(corr.columns)))
    ax.set_xticklabels(corr.columns, rotation=90, fontsize=6)
    ax.set_yticks(range(len(corr.index)))
    ax.set_yticklabels(corr.index, fontsize=6)
    ax.set_title(title)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="Pearson r")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def dataset_expression_config(dataset_id: str) -> dict[str, Any] | None:
    for config in BULK_DATASETS:
        if config["dataset_id"] == dataset_id:
            return config
    return None


def mean_expression_for_dataset(dataset_id: str) -> tuple[pd.Series | None, str]:
    config = dataset_expression_config(dataset_id)
    if config is None:
        return None, "missing_expression_matrix"
    expr_path = Path(config["expression_path"])
    if not expr_path.exists():
        return None, "missing_expression_matrix"
    expr = read_expression_matrix(expr_path)
    meta = align_metadata(dataset_id, expr, Path(config["metadata_path"]))
    sample_ids = [sample for sample in meta["sample_id"] if sample in expr.columns]
    if len(sample_ids) < 2:
        return None, "insufficient_grouped_samples"
    expr = expr.loc[:, sample_ids]
    expr, transform = transform_expression(expr)
    means = expr.mean(axis=1, skipna=True)
    means.index = means.index.astype(str).str.upper()
    means = means.groupby(level=0).mean()
    return means, transform


def first_existing_column(df: pd.DataFrame, candidates: list[str]) -> str | None:
    lookup = {col.lower(): col for col in df.columns}
    for candidate in candidates:
        found = lookup.get(candidate.lower())
        if found is not None:
            return found
    return None


def read_de_table(path: Path, dataset_id: str) -> tuple[pd.DataFrame, str]:
    df = pd.read_csv(path).fillna("")
    gene_col = first_existing_column(df, ["gene", "Gene symbol", "gene_symbol", "Gene", "symbol", "protein_gene"])
    logfc_col = first_existing_column(df, ["log2FC", "log2FoldChange", "logFC", "estimate", "effect_size"])
    pvalue_col = first_existing_column(df, ["pvalue", "p_value", "P.Value", "pval", "p"])
    padj_col = first_existing_column(df, ["padj", "adj.P.Val", "FDR", "qvalue", "q_value"])
    direction_col = first_existing_column(df, ["direction", "Direction"])
    missing = [name for name, col in {"gene": gene_col, "log2FC": logfc_col, "padj": padj_col}.items() if col is None]
    if missing:
        return pd.DataFrame(), "invalid_de_schema:" + ",".join(missing)
    work = pd.DataFrame({
        "dataset_id": dataset_id,
        "gene": df[gene_col].astype(str).str.strip(),
        "log2FC": pd.to_numeric(df[logfc_col], errors="coerce"),
        "padj": pd.to_numeric(df[padj_col], errors="coerce"),
    })
    work["pvalue"] = pd.to_numeric(df[pvalue_col], errors="coerce") if pvalue_col else np.nan
    work["direction"] = df[direction_col].astype(str) if direction_col else ""
    work["gene_key"] = work["gene"].astype(str).str.upper()
    work = work[work["gene"].ne("") & work["log2FC"].notna() & work["padj"].notna()].copy()
    work["abs_log2FC"] = work["log2FC"].abs()
    work["retained_for_targeting"] = work["padj"].le(PADJ_THRESHOLD) & work["abs_log2FC"].ge(ABS_LOG2FC_THRESHOLD)
    work["fdr_only"] = work["padj"].le(PADJ_THRESHOLD) & ~work["abs_log2FC"].ge(ABS_LOG2FC_THRESHOLD)
    work["fc_only"] = ~work["padj"].le(PADJ_THRESHOLD) & work["abs_log2FC"].ge(ABS_LOG2FC_THRESHOLD)
    work["candidate_tier"] = np.select(
        [work["retained_for_targeting"], work["fdr_only"], work["fc_only"]],
        ["formal_retained", "fdr_only_qc", "fold_change_only_qc"],
        default="ranked_background_qc",
    )
    return work, "processed"


def label_top_genes(ax: plt.Axes, df: pd.DataFrame, x_col: str, y_col: str, n: int = 8) -> None:
    label_df = df.sort_values(["retained_for_targeting", "padj", "abs_log2FC"], ascending=[False, True, False]).head(n)
    for _, row in label_df.iterrows():
        ax.annotate(str(row["gene"])[:18], (row[x_col], row[y_col]), fontsize=6, xytext=(3, 3), textcoords="offset points")


def plot_volcano(df: pd.DataFrame, title: str, path: Path) -> None:
    plot_df = df.copy()
    plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"].clip(lower=1e-300))
    colors = {
        "formal_retained": "#b2182b",
        "fdr_only_qc": "#ef8a62",
        "fold_change_only_qc": "#4393c3",
        "ranked_background_qc": "#bdbdbd",
    }
    fig, ax = plt.subplots(figsize=(6.6, 5.2), dpi=180)
    for tier, tier_df in plot_df.groupby("candidate_tier"):
        ax.scatter(
            tier_df["log2FC"],
            tier_df["neg_log10_padj"],
            s=10,
            c=colors.get(tier, "#bdbdbd"),
            label=tier,
            alpha=0.75,
            linewidth=0,
        )
    ax.axvline(ABS_LOG2FC_THRESHOLD, color="#444444", linewidth=0.8, linestyle="--")
    ax.axvline(-ABS_LOG2FC_THRESHOLD, color="#444444", linewidth=0.8, linestyle="--")
    ax.axhline(-np.log10(PADJ_THRESHOLD), color="#444444", linewidth=0.8, linestyle="--")
    label_top_genes(ax, plot_df, "log2FC", "neg_log10_padj")
    ax.set_title(title)
    ax.set_xlabel("log2FC")
    ax.set_ylabel("-log10(FDR)")
    ax.legend(frameon=False, fontsize=7, markerscale=1.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_ma(df: pd.DataFrame, title: str, path: Path) -> bool:
    plot_df = df[df["mean_expression"].notna()].copy()
    if plot_df.empty:
        return False
    x = plot_df["mean_expression"].clip(lower=0)
    plot_df["A"] = np.log2(x + 1.0)
    colors = {
        "formal_retained": "#b2182b",
        "fdr_only_qc": "#ef8a62",
        "fold_change_only_qc": "#4393c3",
        "ranked_background_qc": "#bdbdbd",
    }
    fig, ax = plt.subplots(figsize=(6.6, 5.2), dpi=180)
    for tier, tier_df in plot_df.groupby("candidate_tier"):
        ax.scatter(
            tier_df["A"],
            tier_df["log2FC"],
            s=10,
            c=colors.get(tier, "#bdbdbd"),
            label=tier,
            alpha=0.75,
            linewidth=0,
        )
    ax.axhline(0, color="#444444", linewidth=0.8)
    ax.axhline(ABS_LOG2FC_THRESHOLD, color="#444444", linewidth=0.8, linestyle="--")
    ax.axhline(-ABS_LOG2FC_THRESHOLD, color="#444444", linewidth=0.8, linestyle="--")
    label_top_genes(ax, plot_df, "A", "log2FC")
    ax.set_title(title)
    ax.set_xlabel("A = log2(mean expression + 1)")
    ax.set_ylabel("M = log2FC")
    ax.legend(frameon=False, fontsize=7, markerscale=1.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return True


def ranked_candidate_table(df: pd.DataFrame, top_n: int = TOP_CANDIDATES_PER_DATASET) -> pd.DataFrame:
    sort_df = df.copy()
    sort_df["padj_rank_value"] = sort_df["padj"].fillna(1.0)
    sort_df = sort_df.sort_values(
        ["dataset_id", "retained_for_targeting", "padj_rank_value", "abs_log2FC"],
        ascending=[True, False, True, False],
    )
    sort_df["dataset_rank"] = sort_df.groupby("dataset_id").cumcount() + 1
    return sort_df[sort_df["dataset_rank"].le(top_n)].drop(columns=["padj_rank_value"])


def active_de_configs() -> list[dict[str, Any]]:
    if not ACQUISITION_REGISTRY.exists():
        return []
    registry = pd.read_csv(ACQUISITION_REGISTRY, dtype=str).fillna("")
    rows = []
    for _, row in registry.iterrows():
        if row.get("status", "") != ACTIVE_STATUS:
            continue
        path_text = str(row.get("expected_processed_path", "")).strip()
        if not path_text or path_text.upper() in {"NA", "TBD"}:
            continue
        path = Path(path_text)
        if not path.is_absolute():
            path = (PROJECT / path).resolve()
        rows.append({
            "dataset_id": row.get("dataset_id", ""),
            "accession": row.get("accession", ""),
            "omics_layer": row.get("omics_layer", ""),
            "path": path,
        })
    return rows


def process_de_visuals() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    manifest_rows = []
    de_parts = []
    for config in active_de_configs():
        dataset_id = config["dataset_id"]
        path = Path(config["path"])
        row = {
            "dataset_id": dataset_id,
            "omics_layer": config.get("omics_layer", ""),
            "source_path": rel(path),
            "status": "not_run",
            "input_rows": 0,
            "formal_retained_rows": 0,
            "ranked_candidate_rows": 0,
            "volcano_plot": "",
            "ma_plot": "",
            "note": "",
        }
        if not path.exists():
            row["status"] = "missing_de_table"
            manifest_rows.append(row)
            continue
        df, status = read_de_table(path, dataset_id)
        if status != "processed" or df.empty:
            row["status"] = status if status != "processed" else "empty_de_table"
            manifest_rows.append(row)
            continue
        mean_expr, expr_note = mean_expression_for_dataset(dataset_id)
        if mean_expr is not None:
            df["mean_expression"] = df["gene_key"].map(mean_expr)
        else:
            df["mean_expression"] = np.nan
        volcano_path = FIG / f"{dataset_id}_volcano.png"
        ma_path = FIG / f"{dataset_id}_ma.png"
        plot_volcano(df, f"{dataset_id} volcano QC", volcano_path)
        ma_ok = plot_ma(df, f"{dataset_id} MA QC", ma_path)
        de_parts.append(df)
        row.update({
            "status": "processed",
            "input_rows": int(len(df)),
            "formal_retained_rows": int(df["retained_for_targeting"].sum()),
            "ranked_candidate_rows": int(min(TOP_CANDIDATES_PER_DATASET, len(df))),
            "volcano_plot": rel(volcano_path),
            "ma_plot": rel(ma_path) if ma_ok else "",
            "note": "MA uses matched sample expression matrix." if ma_ok else f"MA skipped: {expr_note}.",
        })
        manifest_rows.append(row)
    all_de = pd.concat(de_parts, ignore_index=True) if de_parts else pd.DataFrame()
    if not all_de.empty:
        output_cols = [
            "dataset_id",
            "gene",
            "log2FC",
            "pvalue",
            "padj",
            "direction",
            "abs_log2FC",
            "mean_expression",
            "candidate_tier",
            "retained_for_targeting",
            "fdr_only",
            "fc_only",
        ]
        formal = all_de[all_de["retained_for_targeting"]].copy()
        ranked = ranked_candidate_table(all_de)
        formal[output_cols].to_csv(OUT / "step04_formal_candidate_gene_table.csv", index=False, encoding="utf-8-sig")
        ranked[output_cols + ["dataset_rank"]].to_csv(OUT / "step04_ranked_candidate_gene_table.csv", index=False, encoding="utf-8-sig")
    else:
        formal = pd.DataFrame()
        ranked = pd.DataFrame()
        pd.DataFrame().to_csv(OUT / "step04_formal_candidate_gene_table.csv", index=False, encoding="utf-8-sig")
        pd.DataFrame().to_csv(OUT / "step04_ranked_candidate_gene_table.csv", index=False, encoding="utf-8-sig")
    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(OUT / "step04_de_visual_qc_manifest.csv", index=False, encoding="utf-8-sig")
    summary = {
        "de_datasets_evaluated": int(len(manifest)),
        "de_datasets_processed": int((manifest["status"] == "processed").sum()) if not manifest.empty else 0,
        "formal_candidate_rows": int(len(formal)),
        "ranked_candidate_rows": int(len(ranked)),
        "volcano_plots": int(manifest["volcano_plot"].astype(str).ne("").sum()) if not manifest.empty else 0,
        "ma_plots": int(manifest["ma_plot"].astype(str).ne("").sum()) if not manifest.empty else 0,
    }
    return manifest, ranked, summary


def process_dataset(config: dict[str, Any]) -> dict[str, Any]:
    dataset_id = config["dataset_id"]
    expr_path = Path(config["expression_path"])
    meta_path = Path(config["metadata_path"])
    row = {
        "dataset_id": dataset_id,
        "accession": config.get("accession", ""),
        "omics_layer": config.get("omics_layer", ""),
        "expression_path": rel(expr_path),
        "metadata_path": rel(meta_path),
        "status": "not_run",
        "samples_used": 0,
        "genes_used": 0,
        "transform": "",
        "pca_coordinates": "",
        "pca_plot": "",
        "correlation_plot": "",
        "note": "",
    }
    if not expr_path.exists():
        row["status"] = "missing_expression_matrix"
        return row
    try:
        expr = read_expression_matrix(expr_path)
        meta = align_metadata(dataset_id, expr, meta_path)
        if meta["sample_id"].nunique() < 3 or meta["group"].nunique() < 2:
            row["status"] = "insufficient_grouped_samples"
            row["samples_used"] = int(meta["sample_id"].nunique())
            row["note"] = "Need at least three grouped samples and two groups for QC PCA."
            return row
        coords, variance, corr, transform = run_pca(expr, meta)
        genes_used = min(MAX_VARIABLE_GENES, int((expr.var(axis=1, skipna=True) > 0).sum()))
        coords_path = OUT / f"{dataset_id}_pca_coordinates.csv"
        variance_path = OUT / f"{dataset_id}_pca_variance.csv"
        corr_path = OUT / f"{dataset_id}_sample_correlation.csv"
        pca_plot_path = FIG / f"{dataset_id}_pca.png"
        corr_plot_path = FIG / f"{dataset_id}_sample_correlation.png"
        coords.to_csv(coords_path, index=False, encoding="utf-8-sig")
        variance.to_csv(variance_path, index=False, encoding="utf-8-sig")
        corr.to_csv(corr_path, encoding="utf-8-sig")
        plot_pca(coords, variance, f"{dataset_id} PCA QC", pca_plot_path)
        plot_correlation(corr, f"{dataset_id} sample correlation", corr_plot_path)
        row.update({
            "status": "processed",
            "samples_used": int(len(coords)),
            "genes_used": int(genes_used),
            "transform": transform,
            "pca_coordinates": rel(coords_path),
            "pca_plot": rel(pca_plot_path),
            "correlation_plot": rel(corr_plot_path),
            "note": "QC-only PCA; not used as gene-level Step04 target evidence.",
        })
        return row
    except Exception as exc:  # noqa: BLE001
        row["status"] = "processing_error"
        row["note"] = str(exc)
        return row


def md_table(df: pd.DataFrame, max_rows: int = 100) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_report(manifest: pd.DataFrame, de_manifest: pd.DataFrame, summary: dict[str, Any]) -> None:
    report_rows = manifest[[
        "dataset_id",
        "omics_layer",
        "status",
        "samples_used",
        "genes_used",
        "transform",
        "pca_plot",
        "correlation_plot",
        "note",
    ]]
    de_report_rows = de_manifest[[
        "dataset_id",
        "omics_layer",
        "status",
        "input_rows",
        "formal_retained_rows",
        "ranked_candidate_rows",
        "volcano_plot",
        "ma_plot",
        "note",
    ]] if not de_manifest.empty else pd.DataFrame()
    lines = [
        "# Step04 QC visualization report",
        "",
        "This report is generated by `run_step04_pca_qc.py` for retained bulk and non-cell omics datasets.",
        "",
        "PCA, sample correlation, volcano plots, MA plots, and ranked candidate tables are used here only for QC and biological interpretability. They do not alter `padj <= 0.05` and `abs(log2FC) >= 0.25` gene-level target retention.",
        "",
        "Implementation choices: use grouped samples only (`control` and `model`), transform high-count non-negative matrices with `log2(x + 1)`, keep up to the top 5000 most variable genes, center genes, and run SVD PCA on samples. Low-scale already-normalized matrices are centered as-is.",
        "",
        "Volcano plots use `log2FC` versus `-log10(FDR)`. MA plots use `log2(mean expression + 1)` versus `log2FC` and are generated only when a matched sample-level expression matrix exists.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([summary])),
        "",
        "## Dataset QC Outputs",
        "",
        md_table(report_rows, max_rows=100),
        "",
        "## DEG / DEP / Mapping QC Outputs",
        "",
        md_table(de_report_rows, max_rows=100),
        "",
        "Candidate tables:",
        "",
        "- `no_bias_pipeline/04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/step04_formal_candidate_gene_table.csv`",
        "- `no_bias_pipeline/04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/step04_ranked_candidate_gene_table.csv`",
        "",
        "## Method References",
        "",
        "| Use | Title | DOI |",
        "|---|---|---|",
        "| RNA-seq exploratory PCA / sample distances | RNA-Seq workflow: gene-level exploratory analysis and differential expression | 10.12688/f1000research.7035.2 |",
        "| variance-stabilized expression for sample QC | Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2 | 10.1186/s13059-014-0550-8 |",
        "| MA and volcano-style differential-expression visualization | RNA-seq: Basic Bioinformatics Analysis | 10.1002/cpmb.68 |",
        "| external workflow pattern | BioScriptHub/Easy_RNAseq_pipeline GitHub workflow uses PCA/correlation QC after DESeq2 | https://github.com/BioScriptHub/Easy_RNAseq_pipeline |",
    ]
    (REPORT / "step4_pca_qc_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)
    configs = BULK_DATASETS
    manifest = pd.DataFrame([process_dataset(config) for config in configs])
    de_manifest, _, de_summary = process_de_visuals()
    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "datasets_evaluated": int(len(manifest)),
        "datasets_processed": int((manifest["status"] == "processed").sum()) if not manifest.empty else 0,
        "max_variable_genes": MAX_VARIABLE_GENES,
        "output_dir": rel(OUT),
        **de_summary,
    }
    manifest.to_csv(OUT / "step04_pca_qc_manifest.csv", index=False, encoding="utf-8-sig")
    (OUT / "step04_pca_qc_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    write_report(manifest, de_manifest, summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
