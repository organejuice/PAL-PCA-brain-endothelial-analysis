#!/usr/bin/env python3
"""Analyze lightweight processed proteomics/metabolomics tables for Step04.

The script intentionally consumes already processed public matrices only. It does
not download or process raw MS files.
"""

from __future__ import annotations

import json
import math
import re
import subprocess
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats


ROOT = Path(__file__).resolve().parents[3]
STEP = ROOT / "no_bias_pipeline" / "04_disease_context"
PROVENANCE = STEP / "01_inputs" / "provenance_rebuild"
PXD_DIR = PROVENANCE / "PXD057192" / "processed_candidates"
METAB_DIR = PROVENANCE / "mouse_brain_metabolome_atlas" / "processed_candidates"
OUT = STEP / "04_outputs" / "processed_omics_rebuild"
REPORT = STEP / "06_report"


PROTEIN_FILE = PXD_DIR / "BBB_proteome_protein_expression_list.xlsx"
PROTEIN_METADATA_COLS = {
    "Unnamed: 0",
    "Age_days",
    "AGEYEARS",
    "AGEDAYS",
    "Intensity #",
    "Id",
    "Sex",
    "Age_Group",
    "Bin",
    "Bin1",
    "Bin2",
}

METABOLOMICS_ANALYSES = {
    "AN002675": "HILIC_positive",
    "AN002676": "HILIC_negative",
    "AN002677": "RP_positive",
    "AN002678": "RP_negative",
    "AN002679": "GC_positive",
}


@dataclass
class ResultSummary:
    dataset_id: str
    feature_count: int
    tested_count: int
    significant_count: int
    up_count: int
    down_count: int
    contrast: str
    method: str


def ensure_dirs() -> None:
    for path in [
        OUT,
        OUT / "proteomics",
        OUT / "metabolomics",
        OUT / "summary",
        OUT / "figures",
        REPORT,
    ]:
        path.mkdir(parents=True, exist_ok=True)


def bh_fdr(pvalues: pd.Series) -> pd.Series:
    p = pd.to_numeric(pvalues, errors="coerce").astype(float)
    out = pd.Series(np.nan, index=p.index, dtype=float)
    valid = p.dropna()
    if valid.empty:
        return out
    order = np.argsort(valid.values)
    ranked = valid.values[order]
    m = len(ranked)
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    out.loc[valid.index[order]] = adjusted
    return out


def direction(log2fc: float, padj: float, padj_threshold: float = 0.05, lfc_threshold: float = 0.25) -> str:
    if pd.isna(padj) or pd.isna(log2fc) or padj > padj_threshold or abs(log2fc) < lfc_threshold:
        return "not_significant"
    return "up_in_old" if log2fc > 0 else "down_in_old"


def finite_log2(matrix: pd.DataFrame) -> pd.DataFrame:
    values = matrix.apply(pd.to_numeric, errors="coerce")
    positive = values.where(values > 0).stack()
    pseudocount = float(positive.min() / 2) if not positive.empty else 1e-9
    return np.log2(values.fillna(0) + pseudocount)


def welch_by_feature(log_matrix: pd.DataFrame, group: pd.Series, feature_cols: list[str]) -> pd.DataFrame:
    rows = []
    old_mask = group == "old"
    adult_mask = group == "adult"
    for feature in feature_cols:
        old = log_matrix.loc[old_mask, feature].dropna().astype(float)
        adult = log_matrix.loc[adult_mask, feature].dropna().astype(float)
        if len(old) < 3 or len(adult) < 3:
            rows.append((feature, np.nan, np.nan, len(old), len(adult), np.nan, np.nan))
            continue
        log2fc = float(old.mean() - adult.mean())
        statistic, pvalue = stats.ttest_ind(old, adult, equal_var=False, nan_policy="omit")
        rows.append((feature, log2fc, float(pvalue), len(old), len(adult), float(old.mean()), float(adult.mean())))
    result = pd.DataFrame(
        rows,
        columns=["feature_id", "log2FC", "pvalue", "n_old", "n_adult", "mean_log2_old", "mean_log2_adult"],
    )
    result["padj"] = bh_fdr(result["pvalue"])
    result["direction"] = [direction(fc, padj) for fc, padj in zip(result["log2FC"], result["padj"])]
    return result.sort_values(["padj", "pvalue"], na_position="last")


def analyze_proteomics() -> tuple[pd.DataFrame, ResultSummary]:
    df = pd.read_excel(PROTEIN_FILE, sheet_name="Quantified_protein_list")
    df = df.dropna(how="all").copy()
    df["AGEYEARS"] = pd.to_numeric(df["AGEYEARS"], errors="coerce")
    group = pd.Series("exclude", index=df.index)
    group[df["Age_Group"].astype(str).str.lower().eq("adult")] = "adult"
    group[(df["AGEYEARS"] >= 60) | df["Age_Group"].astype(str).str.upper().eq("CTRL")] = "old"

    keep = group.isin(["adult", "old"])
    analysis_df = df.loc[keep].copy()
    group = group.loc[keep]
    feature_cols = [c for c in analysis_df.columns if c not in PROTEIN_METADATA_COLS]
    log_matrix = finite_log2(analysis_df[feature_cols])
    result = welch_by_feature(log_matrix, group, feature_cols)
    result.insert(0, "dataset_id", "PXD057192")
    result.insert(1, "omics_layer", "proteomics")
    result["gene"] = result["feature_id"].astype(str).str.replace(r"\.\d+$", "", regex=True)
    result["contrast"] = "old_human_BMV_or_CTRL_AGEYEARS_ge_60_vs_adult_12_to_30"
    result["method"] = "log2_TPA_with_half_min_positive_pseudocount; Welch_t_test; Benjamini-Hochberg_FDR"
    result["evidence_scope"] = "supportive_human_BMV_BBB_proteomics"

    out = OUT / "proteomics" / "PXD057192_differential_protein_abundance.csv"
    result.to_csv(out, index=False, encoding="utf-8-sig")
    step04 = result[
        [
            "dataset_id",
            "omics_layer",
            "gene",
            "feature_id",
            "log2FC",
            "pvalue",
            "padj",
            "direction",
            "contrast",
            "method",
            "evidence_scope",
        ]
    ].copy()
    step04.to_csv(OUT / "proteomics" / "PXD057192_step04_candidate_rows.csv", index=False, encoding="utf-8-sig")

    summary = summarize_result(result, "PXD057192", result["contrast"].iloc[0], result["method"].iloc[0])
    return result, summary


def parse_factor(class_value: str, key: str) -> str:
    match = re.search(rf"{re.escape(key)}:([^|]+)", str(class_value))
    return match.group(1).strip() if match else ""


def parse_age_weeks(class_value: str) -> float:
    match = re.search(r"Age:([0-9.]+)\s*weeks", str(class_value))
    return float(match.group(1)) if match else math.nan


def design_matrix(metadata: pd.DataFrame, old_age: float = 59.0, ref_age: float = 16.0) -> tuple[np.ndarray, pd.Index]:
    model_meta = metadata[metadata["age_weeks"].isin([old_age, ref_age])].copy()
    model_meta["old_indicator"] = (model_meta["age_weeks"] == old_age).astype(float)
    covars = pd.get_dummies(model_meta[["brain_region", "gender"]], drop_first=True, dtype=float)
    x = pd.concat(
        [
            pd.Series(1.0, index=model_meta.index, name="intercept"),
            model_meta["old_indicator"],
            covars,
        ],
        axis=1,
    )
    return x.to_numpy(dtype=float), model_meta.index


def ols_age_effect(log_data: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    x, rows = design_matrix(metadata)
    y_df = log_data.loc[rows]
    feature_rows = []
    xtx_inv = np.linalg.pinv(x.T @ x)
    df_resid = x.shape[0] - np.linalg.matrix_rank(x)
    for feature in y_df.columns:
        y = y_df[feature].astype(float).to_numpy()
        valid = np.isfinite(y)
        if valid.sum() <= x.shape[1] + 2:
            feature_rows.append((feature, np.nan, np.nan, np.nan, int(valid.sum())))
            continue
        xv = x[valid, :]
        yv = y[valid]
        beta = np.linalg.pinv(xv.T @ xv) @ xv.T @ yv
        resid = yv - xv @ beta
        local_df = len(yv) - np.linalg.matrix_rank(xv)
        if local_df <= 0:
            feature_rows.append((feature, np.nan, np.nan, np.nan, int(valid.sum())))
            continue
        sigma2 = float((resid @ resid) / local_df)
        cov_beta = sigma2 * np.linalg.pinv(xv.T @ xv)
        se = math.sqrt(max(float(cov_beta[1, 1]), 0))
        if se == 0:
            pvalue = np.nan
            t_stat = np.nan
        else:
            t_stat = float(beta[1] / se)
            pvalue = float(2 * stats.t.sf(abs(t_stat), local_df))
        feature_rows.append((feature, float(beta[1]), t_stat, pvalue, int(valid.sum())))
    result = pd.DataFrame(feature_rows, columns=["feature_id", "log2FC", "t_statistic", "pvalue", "n_samples"])
    result["padj"] = bh_fdr(result["pvalue"])
    result["direction"] = [direction(fc, padj) for fc, padj in zip(result["log2FC"], result["padj"])]
    return result.sort_values(["padj", "pvalue"], na_position="last")


def read_metabolomics_datatable(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    raw = pd.read_csv(path, sep="\t", dtype=str, encoding="utf-8", encoding_errors="replace")
    raw = raw.rename(columns={raw.columns[0]: "sample_id", raw.columns[1]: "class"})
    metadata = pd.DataFrame(
        {
            "sample_id": raw["sample_id"],
            "class": raw["class"],
            "brain_region": raw["class"].map(lambda x: parse_factor(x, "Brain region")),
            "gender": raw["class"].map(lambda x: parse_factor(x, "Gender")),
            "age_weeks": raw["class"].map(parse_age_weeks),
        }
    ).set_index("sample_id")
    data = raw.drop(columns=["sample_id", "class"]).apply(pd.to_numeric, errors="coerce")
    data.index = metadata.index
    return data, metadata


def analyze_metabolomics() -> tuple[pd.DataFrame, list[ResultSummary]]:
    all_results = []
    summaries = []
    for analysis_id, label in METABOLOMICS_ANALYSES.items():
        path = METAB_DIR / f"ST001637_{analysis_id}_{label}_datatable.txt"
        data, metadata = read_metabolomics_datatable(path)
        log_data = finite_log2(data)
        result = ols_age_effect(log_data, metadata)
        result.insert(0, "dataset_id", "ST001637")
        result.insert(1, "analysis_id", analysis_id)
        result.insert(2, "analysis_label", label)
        result.insert(3, "omics_layer", "metabolomics")
        result["contrast"] = "59_week_old_vs_16_week_adult_mouse_brain"
        result["method"] = "log2_peak_height_with_half_min_positive_pseudocount; OLS_age_effect_adjusted_for_brain_region_and_gender; Benjamini-Hochberg_FDR"
        result["evidence_scope"] = "supportive_mouse_brain_region_aging_metabolomics"
        result.to_csv(
            OUT / "metabolomics" / f"ST001637_{analysis_id}_{label}_differential_metabolites.csv",
            index=False,
            encoding="utf-8-sig",
        )
        all_results.append(result)
        summaries.append(summarize_result(result, f"ST001637_{analysis_id}_{label}", result["contrast"].iloc[0], result["method"].iloc[0]))

    combined = pd.concat(all_results, ignore_index=True)
    combined.to_csv(OUT / "metabolomics" / "ST001637_differential_metabolites_all.csv", index=False, encoding="utf-8-sig")
    return combined, summaries


def summarize_result(df: pd.DataFrame, dataset_id: str, contrast: str, method: str) -> ResultSummary:
    sig = df["direction"] != "not_significant"
    up = df["direction"].eq("up_in_old")
    down = df["direction"].eq("down_in_old")
    return ResultSummary(
        dataset_id=dataset_id,
        feature_count=len(df),
        tested_count=int(df["pvalue"].notna().sum()),
        significant_count=int(sig.sum()),
        up_count=int(up.sum()),
        down_count=int(down.sum()),
        contrast=contrast,
        method=method,
    )


def plot_volcano(df: pd.DataFrame, title: str, path: Path) -> None:
    plot_df = df.copy()
    plot_df["neg_log10_padj"] = -np.log10(pd.to_numeric(plot_df["padj"], errors="coerce").clip(lower=1e-300))
    plot_df["significant"] = plot_df["direction"] != "not_significant"
    plt.figure(figsize=(7, 5))
    sns.scatterplot(
        data=plot_df,
        x="log2FC",
        y="neg_log10_padj",
        hue="significant",
        palette={False: "#8f8f8f", True: "#b23a48"},
        s=12,
        linewidth=0,
        legend=False,
    )
    plt.axvline(0.25, color="#444444", linewidth=0.8, linestyle="--")
    plt.axvline(-0.25, color="#444444", linewidth=0.8, linestyle="--")
    plt.axhline(-math.log10(0.05), color="#444444", linewidth=0.8, linestyle="--")
    plt.title(title)
    plt.xlabel("log2FC old vs adult")
    plt.ylabel("-log10(FDR)")
    plt.tight_layout()
    plt.savefig(path, dpi=180)
    plt.close()


def plot_summary(summaries: list[ResultSummary]) -> None:
    df = pd.DataFrame([s.__dict__ for s in summaries])
    long = df.melt(id_vars="dataset_id", value_vars=["up_count", "down_count"], var_name="direction", value_name="count")
    plt.figure(figsize=(9, 4.8))
    sns.barplot(data=long, x="dataset_id", y="count", hue="direction", palette=["#b23a48", "#2f6f73"])
    plt.xticks(rotation=35, ha="right")
    plt.xlabel("")
    plt.ylabel("Significant features")
    plt.title("Step04 processed proteomics/metabolomics differential features")
    plt.tight_layout()
    plt.savefig(OUT / "figures" / "processed_omics_rebuild_significant_counts.png", dpi=180)
    plt.close()


def write_report(summaries: list[ResultSummary]) -> None:
    summary_df = pd.DataFrame([s.__dict__ for s in summaries])
    summary_df.to_csv(OUT / "summary" / "processed_omics_rebuild_summary.csv", index=False, encoding="utf-8-sig")
    (OUT / "summary" / "processed_omics_rebuild_summary.json").write_text(
        json.dumps([s.__dict__ for s in summaries], indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    lines = [
        "# Step04 processed proteomics/metabolomics rebuild report",
        "",
        "This run uses lightweight processed public matrices only; raw MS files were not downloaded or processed.",
        "",
        "## Methods",
        "",
        "- PXD057192 proteomics: log2 transformed TPA table, old/CTRL samples versus adult samples, Welch t-test per protein, Benjamini-Hochberg FDR.",
        "- ST001637 metabolomics: log2 transformed peak-height matrices from Metabolomics Workbench REST datatable files; 59-week versus 16-week samples, OLS age effect adjusted for brain region and gender, Benjamini-Hochberg FDR.",
        "",
        "## Summary",
        "",
        dataframe_to_markdown(summary_df),
        "",
        "## Key outputs",
        "",
        "- `04_outputs/processed_omics_rebuild/proteomics/PXD057192_differential_protein_abundance.csv`",
        "- `04_outputs/processed_omics_rebuild/metabolomics/ST001637_differential_metabolites_all.csv`",
        "- `04_outputs/processed_omics_rebuild/summary/processed_omics_rebuild_summary.csv`",
        "- `04_outputs/processed_omics_rebuild/figures/`",
        "",
    ]
    (REPORT / "step4_processed_proteomics_metabolomics_rebuild_report.md").write_text("\n".join(lines), encoding="utf-8")


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    header = "| " + " | ".join(cols) + " |"
    sep = "| " + " | ".join(["---"] * len(cols)) + " |"
    rows = []
    for _, row in df.iterrows():
        rows.append("| " + " | ".join(str(row[col]) for col in cols) + " |")
    return "\n".join([header, sep] + rows)


def main() -> None:
    warnings.filterwarnings("ignore", category=RuntimeWarning, module=r"scipy\.stats")
    ensure_dirs()
    protein_results, protein_summary = analyze_proteomics()
    metabolite_results, metabolite_summaries = analyze_metabolomics()
    plot_volcano(
        protein_results,
        "PXD057192 protein abundance: old vs adult",
        OUT / "figures" / "PXD057192_protein_volcano.png",
    )
    for analysis_id, label in METABOLOMICS_ANALYSES.items():
        subset = metabolite_results[metabolite_results["analysis_id"].eq(analysis_id)]
        plot_volcano(
            subset,
            f"ST001637 {label}: 59w vs 16w",
            OUT / "figures" / f"ST001637_{analysis_id}_{label}_volcano.png",
        )
    summaries = [protein_summary] + metabolite_summaries
    plot_summary(summaries)
    write_report(summaries)
    mapping_script = Path(__file__).with_name("map_significant_metabolites_to_gene_targets.py")
    if mapping_script.exists():
        subprocess.run([sys.executable, str(mapping_script)], check=True)
    print(json.dumps([s.__dict__ for s in summaries], indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
