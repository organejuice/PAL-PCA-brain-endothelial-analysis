#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import tarfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

if not hasattr(np, "object"):
    np.object = object  # pySCENIC 0.12.x compatibility with NumPy >= 1.24

import pandas as pd
import loompy
from distributed import Client, LocalCluster
from scipy import sparse
from scipy.io import mmread
from scipy.stats import ttest_ind

from arboreto.algo import grnboost2
from arboreto.utils import load_tf_names
from ctxcore.rnkdb import FeatherRankingDatabase
from pyscenic.aucell import aucell
from pyscenic.prune import df2regulons, prune2df
from pyscenic.utils import modules_from_adjacencies


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
MANIFEST = ROOT / "06_network" / "01_inputs" / "single_cell_input_manifest.csv"
CANDIDATES = ROOT / "05_intersection" / "04_outputs" / "refined_structure_cell_intersection.csv"
OUT = ROOT / "06_network" / "04_outputs" / "regulatory_pathway_activity"
RES = ROOT / "06_network" / "01_inputs" / "pyscenic_resources"

OUT.mkdir(parents=True, exist_ok=True)

CELL_TYPE_MAP = {
    "cell_layer:brain_endothelial": ["Capillary", "Veinous", "Arterial"],
    "cell_layer:brain_endothelial_capillary": ["Capillary"],
    "cell_layer:brain_endothelial_venous": ["Veinous"],
    "cell_layer:brain_pericyte": ["Pericyte"],
}


@dataclass
class ScenicResources:
    tf_list: Path
    motif_annotations: Path
    ranking_db: Path


def canonical_gene(value: str) -> str:
    return str(value).strip().upper()


def bh_fdr(values: pd.Series) -> pd.Series:
    p = values.fillna(1.0).astype(float).to_numpy()
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / (np.arange(n) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adjusted, 0, 1)
    return pd.Series(out, index=values.index)


def resolve_path(value: str) -> Path:
    path = Path(str(value))
    return path if path.is_absolute() else PROJECT / path


def find_resources() -> ScenicResources:
    resources = ScenicResources(
        tf_list=RES / "allTFs_hg38.txt",
        motif_annotations=RES / "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl",
        ranking_db=RES / "hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather",
    )
    missing = [str(p) for p in [resources.tf_list, resources.motif_annotations, resources.ranking_db] if not p.exists()]
    if missing:
        raise FileNotFoundError("Missing pySCENIC resources: " + "; ".join(missing))
    return resources


def read_candidates() -> pd.DataFrame:
    raw = pd.read_csv(CANDIDATES)
    out = pd.DataFrame(
        {
            "gene": raw["Gene symbol"].map(canonical_gene),
            "layer_type": "cell_layer",
            "layer_name": raw["cell_layer"].astype(str),
        }
    )
    out["analysis_unit"] = "cell_layer:" + out["layer_name"]
    return out.drop_duplicates(["analysis_unit", "gene"])


def find_member(tf: tarfile.TarFile, suffix: str) -> tarfile.TarInfo:
    hits = [m for m in tf.getmembers() if m.name.endswith(suffix)]
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected one {suffix}; found {len(hits)}")
    return hits[0]


def read_10x_tar(path: Path) -> tuple[sparse.csc_matrix, pd.Series, pd.Series]:
    with tarfile.open(path, "r:gz") as tf:
        with gzip.GzipFile(fileobj=tf.extractfile(find_member(tf, "matrix.mtx.gz"))) as fh:
            matrix = mmread(fh).tocsc()
        with gzip.GzipFile(fileobj=tf.extractfile(find_member(tf, "features.tsv.gz"))) as fh:
            features = pd.read_csv(fh, sep="\t", header=None)
        with gzip.GzipFile(fileobj=tf.extractfile(find_member(tf, "barcodes.tsv.gz"))) as fh:
            barcodes = pd.read_csv(fh, sep="\t", header=None)[0].astype(str)
    gene_col = 1 if features.shape[1] > 1 else 0
    genes = features[gene_col].astype(str).map(canonical_gene)
    return matrix, genes, barcodes


def sample_cells(meta: pd.DataFrame, max_cells: int = 2400) -> pd.DataFrame:
    vascular = sorted(set(sum(CELL_TYPE_MAP.values(), [])))
    work = meta.loc[meta["Cell_Type"].isin(vascular)].copy()
    strata = ["Treat", "Region", "Cell_Type"]
    parts = []
    per_stratum = max(20, max_cells // max(1, work.groupby(strata).ngroups))
    rng = np.random.default_rng(20260615)
    for _, group in work.groupby(strata, dropna=False):
        take = min(len(group), per_stratum)
        parts.append(group.iloc[rng.choice(len(group), size=take, replace=False)])
    sampled = pd.concat(parts, ignore_index=True)
    if len(sampled) > max_cells:
        sampled = sampled.iloc[rng.choice(len(sampled), size=max_cells, replace=False)].copy()
    return sampled


def build_expression_matrix(max_cells: int = 2400, max_genes: int = 2600) -> tuple[pd.DataFrame, pd.DataFrame]:
    manifest = pd.read_csv(MANIFEST)
    row = manifest.loc[manifest["dataset_id"] == "YANG2022_GSE163577_VINESEQ_AD"].iloc[0]
    data_dir = resolve_path(row["matrix_path"])
    meta = pd.read_csv(resolve_path(row["metadata_path"]), sep="\t")
    meta["source_suffix"] = meta["Cell"].astype(str).str.extract(r"_(\d+)$", expand=False).astype(int)
    sampled = sample_cells(meta, max_cells=max_cells)
    wanted_by_suffix = {suffix: set(g["Cell"]) for suffix, g in sampled.groupby("source_suffix")}
    tar_files = sorted(data_dir.glob("*filtered_feature_bc_matrix.tar.gz"))
    matrices = []
    cell_rows = []
    genes_ref: pd.Series | None = None
    for suffix, tar_path in enumerate(tar_files, start=1):
        wanted = wanted_by_suffix.get(suffix, set())
        if not wanted:
            continue
        matrix, genes, barcodes = read_10x_tar(tar_path)
        full_ids = pd.Series(barcodes + f"_{suffix}")
        cols = np.flatnonzero(full_ids.isin(wanted).to_numpy())
        if len(cols) == 0:
            continue
        if genes_ref is None:
            genes_ref = genes
        matrices.append(matrix[:, cols].T.tocsr())
        cell_rows.extend(full_ids.iloc[cols].tolist())
    if not matrices or genes_ref is None:
        raise RuntimeError("No sampled cells were found in YANG2022 matrices.")
    x = sparse.vstack(matrices).tocsr()
    cell_meta = sampled.set_index("Cell").loc[cell_rows].reset_index()

    lib = np.asarray(x.sum(axis=1)).ravel()
    lib[lib <= 0] = 1
    x = x.tocoo(copy=True)
    x.data = np.log1p(x.data * (1e4 / lib[x.row]))
    x = x.tocsr()

    expressed = np.asarray((x > 0).sum(axis=0)).ravel()
    keep = expressed >= max(10, int(0.01 * x.shape[0]))
    gene_names = genes_ref.to_numpy()
    candidate_genes = set(read_candidates()["gene"])
    tfs = set(canonical_gene(tf) for tf in load_tf_names(str(find_resources().tf_list)))
    variances = np.asarray(x.power(2).mean(axis=0)).ravel() - np.square(np.asarray(x.mean(axis=0)).ravel())
    ranked = np.argsort(-variances)
    selected = []
    for idx in ranked:
        gene = gene_names[idx]
        if keep[idx] and (gene in candidate_genes or gene in tfs or len(selected) < max_genes):
            selected.append(idx)
        if len(selected) >= max_genes:
            break
    must_keep = [i for i, gene in enumerate(gene_names) if keep[i] and (gene in candidate_genes or gene in tfs)]
    selected = np.array(sorted(set(selected).union(must_keep[: max_genes // 2])), dtype=int)
    if len(selected) > max_genes:
        selected = selected[:max_genes]
    expr = pd.DataFrame(x[:, selected].toarray(), index=cell_rows, columns=gene_names[selected])
    expr = expr.loc[:, ~expr.columns.duplicated()].copy()
    return expr, cell_meta


def regulon_targets(regulon) -> set[str]:
    if hasattr(regulon, "gene2weight"):
        return set(canonical_gene(g) for g in regulon.gene2weight.keys())
    if hasattr(regulon, "genes"):
        return set(canonical_gene(g) for g in regulon.genes)
    return set()


def summarize_regulons(auc: pd.DataFrame, regulons, meta: pd.DataFrame, candidates: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    meta = meta.set_index("Cell").loc[auc.index].reset_index()
    regulon_to_targets = {reg.name: regulon_targets(reg) for reg in regulons}
    activity_rows = []
    for unit, cell_types in CELL_TYPE_MAP.items():
        unit_cells = meta.loc[meta["Cell_Type"].isin(cell_types), "Cell"]
        if len(unit_cells) == 0:
            continue
        unit_auc = auc.loc[unit_cells]
        unit_meta = meta.set_index("Cell").loc[unit_cells].reset_index()
        unit_meta["sample_region"] = unit_meta["Sample"].astype(str) + "|" + unit_meta["Region"].astype(str)
        for regulon_name in unit_auc.columns:
            sample_scores = (
                pd.DataFrame({"score": unit_auc[regulon_name]})
                .join(unit_meta.set_index("Cell")[["Treat", "sample_region"]])
                .groupby(["sample_region", "Treat"], as_index=False)["score"]
                .mean()
            )
            case = sample_scores.loc[sample_scores["Treat"] == "AD", "score"].astype(float)
            ctrl = sample_scores.loc[sample_scores["Treat"] == "Control", "score"].astype(float)
            p = float(ttest_ind(case, ctrl, equal_var=False, nan_policy="omit").pvalue) if len(case) >= 2 and len(ctrl) >= 2 else 1.0
            if np.isnan(p):
                p = 1.0
            activity_rows.append(
                {
                    "analysis_unit": unit,
                    "regulon": regulon_name,
                    "target_count": len(regulon_to_targets.get(regulon_name, set())),
                    "case_n_samples": len(case),
                    "control_n_samples": len(ctrl),
                    "regulon_auc_delta_disease_vs_control": float(case.mean() - ctrl.mean()) if len(case) and len(ctrl) else np.nan,
                    "regulon_auc_p_value": p,
                }
            )
    activity = pd.DataFrame(activity_rows)
    if not activity.empty:
        activity["regulon_auc_fdr"] = activity.groupby("analysis_unit", group_keys=False)["regulon_auc_p_value"].apply(bh_fdr)
        activity["regulon_activity_status"] = np.where(
            activity["regulon_auc_fdr"] < 0.05,
            "active_fdr_0.05",
            np.where(activity["regulon_auc_p_value"] < 0.05, "nominal_active", "not_significant"),
        )

    support_rows = []
    for _, row in candidates.iterrows():
        unit = row["analysis_unit"]
        gene = row["gene"]
        reg_hits = [name for name, targets in regulon_to_targets.items() if gene in targets]
        active = activity.loc[
            (activity["analysis_unit"] == unit)
            & (activity["regulon"].isin(reg_hits))
            & (activity["regulon_activity_status"] != "not_significant"),
            "regulon",
        ].tolist() if not activity.empty else []
        support_rows.append(
            {
                "analysis_unit": unit,
                "gene": gene,
                "pyscenic_regulon_count": len(reg_hits),
                "pyscenic_active_regulon_count": len(active),
                "pyscenic_active_regulons": ";".join(active),
                "pyscenic_support_tier": "strong" if len(active) else ("weak" if len(reg_hits) else "none"),
            }
        )
    return activity, pd.DataFrame(support_rows)


def correlation_adjacencies(expr: pd.DataFrame, tf_names: list[str], top_n: int = 50) -> pd.DataFrame:
    """Fallback GRN seed when arboreto/dask is unavailable in the local env."""
    numeric = expr.astype(float)
    values = numeric.to_numpy(dtype=float)
    values = values - values.mean(axis=0, keepdims=True)
    sd = values.std(axis=0, ddof=1)
    sd[sd == 0] = np.nan
    z = values / sd
    columns = list(numeric.columns)
    index = {gene: i for i, gene in enumerate(columns)}
    candidate_genes = set(read_candidates()["gene"])
    rows: list[dict[str, object]] = []
    denom = max(z.shape[0] - 1, 1)
    for tf in tf_names:
        tf_idx = index.get(canonical_gene(tf))
        if tf_idx is None:
            continue
        corr = np.nan_to_num(np.dot(z[:, tf_idx], z) / denom, nan=0.0, posinf=0.0, neginf=0.0)
        corr[tf_idx] = 0.0
        ranked = np.argsort(-np.abs(corr))[:top_n]
        keep = set(ranked.tolist())
        keep.update(index[gene] for gene in candidate_genes if gene in index and abs(corr[index[gene]]) >= 0.05)
        for target_idx in keep:
            importance = abs(float(corr[target_idx]))
            if importance <= 0:
                continue
            rows.append({"TF": canonical_gene(tf), "target": columns[target_idx], "importance": importance})
    return pd.DataFrame(rows).sort_values("importance", ascending=False).reset_index(drop=True)


def infer_adjacencies(expr: pd.DataFrame, tf_names: list[str]) -> tuple[pd.DataFrame, str]:
    cluster = LocalCluster(
        n_workers=1,
        threads_per_worker=4,
        processes=False,
        dashboard_address=None,
    )
    client = Client(cluster)
    try:
        adj = grnboost2(expr, tf_names=tf_names, client_or_address=client, seed=20260615, verbose=False)
        return adj, "grnboost2"
    except Exception as exc:
        fallback = correlation_adjacencies(expr, tf_names)
        if fallback.empty:
            raise RuntimeError("GRNBoost2 failed and correlation fallback produced no TF-target edges.") from exc
        fallback["grn_inference_note"] = f"GRNBoost2 unavailable: {type(exc).__name__}: {exc}"
        return fallback, "correlation_fallback_after_grnboost2_failure"
    finally:
        client.close()
        cluster.close()


def write_expression_loom(expr: pd.DataFrame, meta: pd.DataFrame, path: Path) -> None:
    meta_indexed = meta.set_index("Cell").loc[expr.index]
    row_attrs = {"Gene": np.asarray(expr.columns, dtype=object)}
    col_attrs = {
        "CellID": np.asarray(expr.index, dtype=object),
        "Sample": np.asarray(meta_indexed["Sample"].astype(str), dtype=object),
        "Treat": np.asarray(meta_indexed["Treat"].astype(str), dtype=object),
        "Region": np.asarray(meta_indexed["Region"].astype(str), dtype=object),
        "Cell_Type": np.asarray(meta_indexed["Cell_Type"].astype(str), dtype=object),
    }
    if path.exists():
        path.unlink()
    loompy.create(str(path), expr.T.to_numpy(dtype=np.float32), row_attrs, col_attrs)


def summarize_adjacency_membership(adj: pd.DataFrame, candidates: pd.DataFrame) -> pd.DataFrame:
    if adj.empty:
        candidates = candidates.copy()
        candidates["pyscenic_regulon_count"] = 0
        candidates["pyscenic_active_regulon_count"] = 0
        candidates["pyscenic_active_regulons"] = ""
        candidates["pyscenic_support_tier"] = "none"
        return candidates[[
            "analysis_unit", "gene", "pyscenic_regulon_count",
            "pyscenic_active_regulon_count", "pyscenic_active_regulons", "pyscenic_support_tier",
        ]]
    work = adj.copy()
    work["TF"] = work["TF"].map(canonical_gene)
    work["target"] = work["target"].map(canonical_gene)
    target_to_tfs = work.groupby("target")["TF"].apply(lambda values: sorted(set(values))).to_dict()
    tf_to_targets = work.groupby("TF")["target"].nunique().to_dict()
    rows = []
    for _, row in candidates.iterrows():
        gene = row["gene"]
        regulators = target_to_tfs.get(gene, [])
        outgoing = int(tf_to_targets.get(gene, 0))
        regulon_count = len(regulators) + (1 if outgoing > 0 else 0)
        rows.append(
            {
                "analysis_unit": row["analysis_unit"],
                "gene": gene,
                "pyscenic_regulon_count": regulon_count,
                "pyscenic_active_regulon_count": 0,
                "pyscenic_active_regulons": "",
                "pyscenic_support_tier": "weak" if regulon_count > 0 else "none",
                "pyscenic_support_note": "TF-target adjacency membership only; motif pruning/AUCell was not completed in this environment.",
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    resources = find_resources()
    candidates = read_candidates()
    expr, meta = build_expression_matrix()
    expr_path = OUT / "pyscenic_expression_sample.csv"
    expr.to_csv(expr_path)
    write_expression_loom(expr, meta, OUT / "pyscenic_expression_sample.loom")
    tf_names = [tf for tf in load_tf_names(str(resources.tf_list)) if canonical_gene(tf) in set(expr.columns)]
    if len(tf_names) < 50:
        raise RuntimeError(f"Too few TFs in expression matrix for pySCENIC: {len(tf_names)}")

    adj, grn_method = infer_adjacencies(expr, tf_names)
    adj.to_csv(OUT / "pyscenic_adjacencies.tsv", sep="\t", index=False)
    if grn_method != "grnboost2":
        support = summarize_adjacency_membership(adj, candidates)
        support.to_csv(OUT / "pyscenic_candidate_regulon_support.csv", index=False)
        pd.DataFrame(
            [
                {
                    "module": "06e_regulatory_pathway_activity",
                    "project": "pySCENIC",
                    "status": "computed_adjacency_membership_fallback",
                    "grn_inference_method": grn_method,
                    "note": "GRNBoost2/dask or full motif-pruning/AUCell was not available; candidate support is weak regulon-membership evidence only.",
                }
            ]
        ).to_csv(OUT / "pyscenic_regulon_activity.csv", index=False)
        print(
            json.dumps(
                {
                    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
                    "project": "pySCENIC",
                    "status": "computed_adjacency_membership_fallback",
                    "cells": int(expr.shape[0]),
                    "genes": int(expr.shape[1]),
                    "tfs": int(len(tf_names)),
                    "adjacencies": int(len(adj)),
                    "candidate_rows": int(len(support)),
                    "grn_inference_method": grn_method,
                },
                ensure_ascii=False,
                indent=2,
            )
        )
        return
    modules = modules_from_adjacencies(adj, expr, min_genes=10, thresholds=(0.75, 0.9), top_n_targets=(20, 50), top_n_regulators=(5, 10))
    db = FeatherRankingDatabase(str(resources.ranking_db), name="hg38_500bp_v10")
    motif_df = prune2df(
        [db],
        modules,
        str(resources.motif_annotations),
        rank_threshold=1500,
        auc_threshold=0.05,
        nes_threshold=3.0,
        client_or_address="custom_multiprocessing",
        num_workers=1,
        module_chunksize=50,
    )
    motif_df.to_csv(OUT / "pyscenic_motif_enrichment.csv", index=False)
    regulons = df2regulons(motif_df)
    auc = aucell(expr, regulons, auc_threshold=0.05, num_workers=1)
    auc.to_csv(OUT / "pyscenic_regulon_auc.csv")
    activity, support = summarize_regulons(auc, regulons, meta, candidates)
    activity.to_csv(OUT / "pyscenic_regulon_activity.csv", index=False)
    support.to_csv(OUT / "pyscenic_candidate_regulon_support.csv", index=False)
    print(
        json.dumps(
            {
                "generated_at_utc": datetime.now(timezone.utc).isoformat(),
                "project": "pySCENIC",
                "status": "computed_subsampled_yang2022_pyscenic",
                "cells": int(expr.shape[0]),
                "genes": int(expr.shape[1]),
                "tfs": int(len(tf_names)),
                "adjacencies": int(len(adj)),
                "regulons": int(len(regulons)),
                "grn_inference_method": grn_method,
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
