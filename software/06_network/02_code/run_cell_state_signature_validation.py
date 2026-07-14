#!/usr/bin/env python
"""Sample-aware cell-state signature validation for Step06.

This script reads registered single-cell inputs and tests whether Step05
cell-layer candidate signatures shift in the expected disease direction.
The implemented primary analysis uses YANG2022/GSE163577 VINE-seq 10x archives.

It is deliberately sample-level: cell scores are averaged per donor/sample before
AD-vs-control testing to avoid treating cells as independent biological samples.
"""

from __future__ import annotations

import gzip
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy import sparse
from scipy.stats import ttest_ind


ROOT = Path(__file__).resolve().parents[2]
CANDIDATE_PATH = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"
MANIFEST_PATH = ROOT / "06_network" / "01_inputs" / "single_cell_input_manifest.csv"
OUT_DIR = ROOT / "06_network" / "04_outputs" / "cell_state_signature"
SUMMARY_PATH = OUT_DIR / "cell_state_validation_summary.csv"
SAMPLE_SCORE_PATH = OUT_DIR / "cell_state_sample_signature_scores.csv"
COMPARISON_PATH = OUT_DIR / "ucell_celltype_disease_comparison.csv"


CELL_TYPE_MAP = {
    "brain_endothelial": ["Capillary", "Veinous", "Arterial"],
    "brain_endothelial_capillary": ["Capillary"],
    "brain_endothelial_venous": ["Veinous"],
    "brain_pericyte": ["Pericyte"],
}


@dataclass(frozen=True)
class Signature:
    analysis_unit: str
    up_genes: tuple[str, ...]
    down_genes: tuple[str, ...]


def canonical_gene(value: str) -> str:
    return str(value).strip().upper()


def bh_fdr(p_values: Iterable[float]) -> np.ndarray:
    p = np.asarray([1.0 if pd.isna(x) else float(x) for x in p_values], dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / (np.arange(n) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adjusted, 0, 1)
    return out


def find_member(tf: tarfile.TarFile, suffix: str) -> tarfile.TarInfo:
    matches = [m for m in tf.getmembers() if m.name.endswith(suffix)]
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one tar member ending with {suffix}, found {len(matches)}")
    return matches[0]


def read_10x_tar(path: Path) -> tuple[sparse.csc_matrix, pd.Series, pd.Series]:
    with tarfile.open(path, "r:gz") as tf:
        matrix_member = find_member(tf, "matrix.mtx.gz")
        feature_member = find_member(tf, "features.tsv.gz")
        barcode_member = find_member(tf, "barcodes.tsv.gz")

        with gzip.GzipFile(fileobj=tf.extractfile(matrix_member)) as fh:
            matrix = mmread(fh).tocsc()
        with gzip.GzipFile(fileobj=tf.extractfile(feature_member)) as fh:
            features = pd.read_csv(fh, sep="\t", header=None)
        with gzip.GzipFile(fileobj=tf.extractfile(barcode_member)) as fh:
            barcodes = pd.read_csv(fh, sep="\t", header=None)[0].astype(str)

    gene_col = 1 if features.shape[1] > 1 else 0
    genes = features[gene_col].astype(str).map(canonical_gene)
    return matrix, genes, barcodes


def load_signatures(candidates: pd.DataFrame) -> list[Signature]:
    signatures: list[Signature] = []
    for unit, group in candidates.groupby("analysis_unit", sort=False):
        up = tuple(sorted(set(group.loc[group["cell_logfc"] > 0, "gene_symbol"].map(canonical_gene))))
        down = tuple(sorted(set(group.loc[group["cell_logfc"] < 0, "gene_symbol"].map(canonical_gene))))
        signatures.append(Signature(unit, up, down))
    return signatures


def read_candidates() -> pd.DataFrame:
    if not CANDIDATE_PATH.exists():
        raise FileNotFoundError(f"Step05 refined candidates not found: {CANDIDATE_PATH}")
    raw = pd.read_csv(CANDIDATE_PATH)
    df = pd.DataFrame(
        {
            "gene_symbol": raw["Gene symbol"].map(canonical_gene),
            "layer_type": "cell_layer",
            "layer_name": raw["cell_layer"].fillna("").astype(str),
            "cell_logfc": pd.to_numeric(raw["mean_log2FC"], errors="coerce").fillna(0.0),
            "cell_adj_p_value": pd.to_numeric(raw["min_padj"], errors="coerce").fillna(1.0),
        }
    )
    df["analysis_unit"] = "cell_layer:" + df["layer_name"]
    return df[df["gene_symbol"].ne("")].drop_duplicates(["analysis_unit", "gene_symbol"]).copy()


def signature_score(
    matrix: sparse.csc_matrix,
    genes: pd.Series,
    gene_index: dict[str, list[int]],
    up_genes: tuple[str, ...],
    down_genes: tuple[str, ...],
) -> tuple[np.ndarray, int, int]:
    lib_size = np.asarray(matrix.sum(axis=0)).ravel()
    lib_size[lib_size <= 0] = 1
    scale = 1e4 / lib_size

    def mean_log_cpm(symbols: tuple[str, ...]) -> tuple[np.ndarray, int]:
        row_indices: list[int] = []
        for gene in symbols:
            row_indices.extend(gene_index.get(gene, []))
        if not row_indices:
            return np.zeros(matrix.shape[1], dtype=float), 0
        sub = matrix[row_indices, :].tocoo(copy=True)
        sub.data = np.log1p(sub.data * scale[sub.col])
        summed = np.asarray(sub.tocsr().sum(axis=0)).ravel()
        return summed / len(row_indices), len(set(row_indices))

    up_score, n_up = mean_log_cpm(up_genes)
    down_score, n_down = mean_log_cpm(down_genes)
    return up_score - down_score, n_up, n_down


def infer_suffix_metadata(meta: pd.DataFrame) -> pd.DataFrame:
    suffix = meta["Cell"].astype(str).str.extract(r"_(\d+)$", expand=False).astype(int)
    mapping = (
        meta.assign(source_suffix=suffix)
        .groupby("source_suffix", as_index=False)
        .agg(
            Sample=("Sample", "first"),
            Treat=("Treat", "first"),
            Region=("Region", "first"),
            n_cells=("Cell", "size"),
        )
        .sort_values("source_suffix")
    )
    return mapping


def run_yang_signature_validation(manifest: pd.DataFrame, candidates: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    row = manifest.loc[manifest["dataset_id"] == "YANG2022_GSE163577_VINESEQ_AD"].iloc[0]
    data_dir = ROOT.parent / row["matrix_path"] if not Path(row["matrix_path"]).is_absolute() else Path(row["matrix_path"])
    meta_path = ROOT.parent / row["metadata_path"] if not Path(row["metadata_path"]).is_absolute() else Path(row["metadata_path"])
    meta = pd.read_csv(meta_path, sep="\t")
    meta["source_suffix"] = meta["Cell"].astype(str).str.extract(r"_(\d+)$", expand=False).astype(int)
    suffix_info = infer_suffix_metadata(meta)

    tar_files = sorted(data_dir.glob("*filtered_feature_bc_matrix.tar.gz"))
    if len(tar_files) != len(suffix_info):
        raise RuntimeError(f"YANG tar count ({len(tar_files)}) does not match metadata suffix count ({len(suffix_info)})")

    signatures = load_signatures(candidates)
    sample_rows: list[dict[str, object]] = []

    for tar_path, suffix_row in zip(tar_files, suffix_info.itertuples(index=False)):
        source_suffix = int(suffix_row.source_suffix)
        sample_meta = meta.loc[meta["source_suffix"] == source_suffix].copy()
        matrix, genes, barcodes = read_10x_tar(tar_path)
        full_cell_ids = pd.Series(barcodes + f"_{source_suffix}")
        cell_to_col = pd.Series(np.arange(len(full_cell_ids)), index=full_cell_ids).to_dict()
        sample_meta["matrix_col"] = sample_meta["Cell"].map(cell_to_col)
        sample_meta = sample_meta.dropna(subset=["matrix_col"]).copy()
        sample_meta["matrix_col"] = sample_meta["matrix_col"].astype(int)
        gene_index = genes.groupby(genes).indices

        for sig in signatures:
            layer_name = sig.analysis_unit.replace("cell_layer:", "", 1)
            mapped_types = CELL_TYPE_MAP.get(layer_name)
            if not mapped_types:
                continue
            cols = sample_meta.loc[sample_meta["Cell_Type"].isin(mapped_types), "matrix_col"].to_numpy(dtype=int)
            if len(cols) == 0:
                continue
            direction_score, n_up, n_down = signature_score(matrix, genes, gene_index, sig.up_genes, sig.down_genes)
            selected = direction_score[cols]
            sample_rows.append(
                {
                    "dataset_id": "YANG2022_GSE163577_VINESEQ_AD",
                    "analysis_unit": sig.analysis_unit,
                    "sample": suffix_row.Sample,
                    "condition": suffix_row.Treat,
                    "region": suffix_row.Region,
                    "cell_type_set": ";".join(mapped_types),
                    "cell_count": len(cols),
                    "signature_score_mean": float(np.mean(selected)),
                    "signature_score_median": float(np.median(selected)),
                    "n_up_genes_present": n_up,
                    "n_down_genes_present": n_down,
                    "n_up_genes_requested": len(sig.up_genes),
                    "n_down_genes_requested": len(sig.down_genes),
                    "source_tar": tar_path.name,
                    "cell_state_method": "sample_level_log1p_cpm_directional_signature",
                    "ucell_status": "not_exact_ucell_python_fallback",
                }
            )

    sample_df = pd.DataFrame(sample_rows)
    comparisons: list[dict[str, object]] = []
    for unit, group in sample_df.groupby("analysis_unit", sort=False):
        case = group.loc[group["condition"] == "AD", "signature_score_mean"].astype(float)
        ctrl = group.loc[group["condition"] == "Control", "signature_score_mean"].astype(float)
        if len(case) >= 2 and len(ctrl) >= 2:
            stat = ttest_ind(case, ctrl, equal_var=False, nan_policy="omit")
            p_value = float(stat.pvalue) if not pd.isna(stat.pvalue) else 1.0
        else:
            p_value = 1.0
        delta = float(case.mean() - ctrl.mean()) if len(case) and len(ctrl) else np.nan
        comparisons.append(
            {
                "dataset_id": "YANG2022_GSE163577_VINESEQ_AD",
                "analysis_unit": unit,
                "case_n_samples": int(len(case)),
                "control_n_samples": int(len(ctrl)),
                "case_mean": float(case.mean()) if len(case) else np.nan,
                "control_mean": float(ctrl.mean()) if len(ctrl) else np.nan,
                "ucell_delta_disease_vs_control": delta,
                "ucell_p_value": p_value,
                "cell_state_method": "sample_level_log1p_cpm_directional_signature",
                "ucell_status": "not_exact_ucell_python_fallback",
            }
        )
    comparison_df = pd.DataFrame(comparisons)
    comparison_df["ucell_fdr"] = bh_fdr(comparison_df["ucell_p_value"])

    def tier(row: pd.Series) -> str:
        if row["ucell_delta_disease_vs_control"] <= 0:
            return "opposite_or_none"
        if row["ucell_fdr"] < 0.05:
            return "strong"
        if row["ucell_p_value"] < 0.05:
            return "moderate"
        return "weak"

    comparison_df["cell_state_support_tier"] = comparison_df.apply(tier, axis=1)
    return sample_df, comparison_df


def build_gene_summary(candidates: pd.DataFrame, comparison_df: pd.DataFrame) -> pd.DataFrame:
    merged = candidates.merge(
        comparison_df[
            [
                "dataset_id",
                "analysis_unit",
                "case_n_samples",
                "control_n_samples",
                "ucell_delta_disease_vs_control",
                "ucell_p_value",
                "ucell_fdr",
                "cell_state_support_tier",
                "cell_state_method",
                "ucell_status",
            ]
        ],
        on="analysis_unit",
        how="left",
    )
    merged["cell_state_score"] = merged["cell_state_support_tier"].map(
        {"strong": 1.0, "moderate": 0.6, "weak": 0.2, "opposite_or_none": 0.0}
    ).fillna(0.0)
    merged["gene"] = merged["gene_symbol"]
    return merged[
        [
            "gene_symbol",
            "gene",
            "layer_type",
            "layer_name",
            "analysis_unit",
            "cell_logfc",
            "cell_adj_p_value",
            "dataset_id",
            "cell_state_method",
            "ucell_status",
            "case_n_samples",
            "control_n_samples",
            "ucell_delta_disease_vs_control",
            "ucell_p_value",
            "ucell_fdr",
            "cell_state_support_tier",
            "cell_state_score",
        ]
    ]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    candidates = read_candidates()
    manifest = pd.read_csv(MANIFEST_PATH)
    sample_df, comparison_df = run_yang_signature_validation(manifest, candidates)
    summary = build_gene_summary(candidates, comparison_df)
    sample_df.to_csv(SAMPLE_SCORE_PATH, index=False)
    comparison_df.to_csv(COMPARISON_PATH, index=False)
    summary.to_csv(SUMMARY_PATH, index=False)
    print(f"Wrote {SAMPLE_SCORE_PATH} ({len(sample_df)} rows)")
    print(f"Wrote {COMPARISON_PATH} ({len(comparison_df)} rows)")
    print(f"Wrote {SUMMARY_PATH} ({len(summary)} rows)")


if __name__ == "__main__":
    main()
