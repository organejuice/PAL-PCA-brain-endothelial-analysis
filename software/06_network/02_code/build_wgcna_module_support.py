#!/usr/bin/env python3
from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr, t


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
STEP5_LAYERS = ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv"
OUT = ROOT / "06_network" / "04_outputs" / "wgcna"
FIG = OUT / "figures"
REPORT = ROOT / "06_network" / "06_report"
R_BACKEND_SCRIPT = ROOT / "06_network" / "02_code" / "run_wgcna_backend.R"
R_BACKEND_WORK = OUT / "r_backend_work"

MAX_VARIABLE_GENES = 3000
MIN_MODULE_SIZE = 30
MODULE_CUT_HEIGHT = 0.75
WGCNA_MERGE_CUT_HEIGHT = 1.0 - MODULE_CUT_HEIGHT
TRAIT_COR_CUTOFF = 0.50
TRAIT_FDR_CUTOFF = 0.10
KMODULE_HUB_CUTOFF = 0.70
SOFT_POWERS = [1, 2, 4, 6, 8, 10, 12]
BACKEND_MODE = os.environ.get("NO_BIAS_WGCNA_BACKEND", "auto").strip().lower()


DATASETS = [
    {
        "dataset_id": "GSE216004_bulk_BMEC_aging",
        "accession": "GSE216004",
        "expression_path": PROJECT / "J" / "03_intermediate" / "normalized_data" / "GSE216004_gene_expression_matrix.csv",
        "metadata_path": PROJECT / "J" / "01_inputs" / "raw" / "raw_data" / "GSE216004_sample_group_auto.csv",
        "analysis_units": [
            ("cell_layer", "brain_endothelial"),
        ],
    },
    {
        "dataset_id": "GSE212336_bulk_brain_aging",
        "accession": "GSE212336",
        "expression_path": PROJECT / "J" / "03_intermediate" / "normalized_data" / "GSE212336_gene_expression_matrix.csv",
        "metadata_path": PROJECT / "J" / "01_inputs" / "raw" / "raw_data" / "GSE212336_sample_group_auto.csv",
        "analysis_units": [
            ("structure_layer", "whole_brain"),
        ],
    },
]


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        try:
            return str(path.relative_to(PROJECT))
        except ValueError:
            return str(path)


def norm_gene(value: Any) -> str:
    text = str(value).strip().upper()
    return "" if text in {"", "NAN", "NONE", "NULL"} else text


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value).strip() or "unassigned")


def bh_fdr(values: list[float]) -> list[float]:
    p = np.asarray(values, dtype=float)
    n = len(p)
    if n == 0:
        return []
    order = np.argsort(p)
    ranked = p[order]
    adjusted = np.empty(n, dtype=float)
    running = 1.0
    for i in range(n - 1, -1, -1):
        running = min(running, ranked[i] * n / (i + 1))
        adjusted[order[i]] = min(running, 1.0)
    return adjusted.tolist()


def find_rscript() -> str:
    candidates = [
        os.environ.get("RSCRIPT_EXE", ""),
        shutil.which("Rscript") or "",
    ]
    for candidate in candidates:
        if candidate and Path(candidate).exists():
            return candidate
    return ""


def r_wgcna_available(rscript: str) -> tuple[bool, str]:
    if not rscript or not R_BACKEND_SCRIPT.exists():
        return False, ""
    try:
        probe = subprocess.run(
            [rscript, "-e", "cat(as.character(requireNamespace('WGCNA', quietly=TRUE))); if (requireNamespace('WGCNA', quietly=TRUE)) cat('|', as.character(packageVersion('WGCNA')), sep='')"],
            cwd=ROOT,
            text=True,
            capture_output=True,
            check=False,
            timeout=120,
        )
    except Exception:
        return False, ""
    output = (probe.stdout or "").strip()
    if output.startswith("TRUE"):
        version = output.split("|", 1)[1] if "|" in output else ""
        return True, version
    return False, ""


def read_expression_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str).str.strip()
    df = df[df.index != ""]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.replace([np.inf, -np.inf], np.nan).dropna(axis=0, how="all")
    df = df.loc[:, df.notna().any(axis=0)]
    if df.index.has_duplicates:
        df = df.groupby(level=0).mean()
    df.index = [norm_gene(value) for value in df.index]
    df = df[df.index != ""]
    if df.index.has_duplicates:
        df = df.groupby(level=0).mean()
    return df


def sample_name_from_text(text: str, sample_columns: set[str]) -> str:
    fields = [field.strip() for field in text.split("|")]
    for field in fields:
        if field in sample_columns:
            return field
    for sample in sorted(sample_columns, key=len, reverse=True):
        pattern = rf"(?<![A-Za-z0-9_]){re.escape(sample)}(?![A-Za-z0-9_])"
        if sample and re.search(pattern, text):
            return sample
    return ""


def infer_group_from_sample(dataset_id: str, sample_id: str) -> str:
    sample = sample_id.lower()
    return ""


def align_metadata(dataset_id: str, expr: pd.DataFrame, metadata_path: Path) -> pd.DataFrame:
    sample_columns = set(map(str, expr.columns))
    if metadata_path.exists():
        meta = pd.read_csv(metadata_path, dtype=str).fillna("")
    else:
        meta = pd.DataFrame(columns=["sample", "group", "text"])
    if "sample_id" not in meta.columns:
        if "sample" in meta.columns:
            meta = meta.rename(columns={"sample": "sample_id"})
        elif len(meta.columns):
            meta = meta.rename(columns={meta.columns[0]: "sample_id"})
    if "group" not in meta.columns:
        meta["group"] = ""
    meta["sample_id"] = meta["sample_id"].astype(str).str.strip()
    meta["group"] = meta["group"].astype(str).str.lower().str.strip()
    direct = meta[meta["sample_id"].isin(sample_columns)].copy()
    mapped_rows = []
    if "text" in meta.columns:
        for _, row in meta.iterrows():
            mapped = sample_name_from_text(str(row.get("text", "")), sample_columns)
            if mapped:
                item = row.copy()
                item["sample_id"] = mapped
                mapped_rows.append(item)
    mapped = pd.DataFrame(mapped_rows) if mapped_rows else pd.DataFrame(columns=meta.columns)
    aligned = pd.concat([direct, mapped], ignore_index=True)
    if aligned.empty:
        aligned = pd.DataFrame({"sample_id": list(expr.columns)})
        aligned["group"] = [infer_group_from_sample(dataset_id, sample) for sample in aligned["sample_id"]]
    aligned = aligned.drop_duplicates("sample_id", keep="first")
    aligned = aligned[aligned["sample_id"].isin(sample_columns)].copy()
    missing = ~aligned["group"].isin(["control", "model"])
    if missing.any():
        aligned.loc[missing, "group"] = [
            infer_group_from_sample(dataset_id, sample)
            for sample in aligned.loc[missing, "sample_id"]
        ]
    aligned = aligned[aligned["group"].isin(["control", "model"])].copy()
    aligned["trait_model"] = aligned["group"].map({"control": 0.0, "model": 1.0})
    return aligned


def read_layer_genes() -> dict[tuple[str, str], set[str]]:
    if not STEP5_LAYERS.exists():
        return {}
    layers = pd.read_csv(STEP5_LAYERS)
    result: dict[tuple[str, str], set[str]] = {}
    for _, row in layers.iterrows():
        path = ROOT / str(row.get("input_path", ""))
        genes: set[str] = set()
        if path.exists():
            df = pd.read_csv(path)
            if "Gene symbol" in df.columns:
                genes = {gene for gene in df["Gene symbol"].map(norm_gene) if gene}
        result[(str(row.get("layer_type", "")), str(row.get("layer_name", "")))] = genes
    return result


def transform_expression(expr: pd.DataFrame) -> pd.DataFrame:
    values = expr.to_numpy(dtype=float)
    finite = values[np.isfinite(values)]
    if finite.size and np.nanmin(finite) >= 0 and np.nanpercentile(finite, 99) > 20:
        return np.log2(expr + 1.0)
    return expr.copy()


def select_genes(expr: pd.DataFrame, layer_genes: set[str]) -> pd.DataFrame:
    variances = expr.var(axis=1, skipna=True)
    variable = set(variances[variances > 0].sort_values(ascending=False).head(MAX_VARIABLE_GENES).index)
    selected = sorted(variable | (layer_genes & set(expr.index)))
    return expr.loc[selected].dropna(axis=0, how="all")


def scale_free_fit(adjacency: np.ndarray) -> float:
    degrees = adjacency.sum(axis=0)
    degrees = degrees[np.isfinite(degrees) & (degrees > 0)]
    if len(degrees) < 20:
        return 0.0
    hist, bin_edges = np.histogram(degrees, bins=min(20, max(5, len(degrees) // 10)))
    mids = (bin_edges[:-1] + bin_edges[1:]) / 2
    keep = (hist > 0) & (mids > 0)
    if keep.sum() < 3:
        return 0.0
    x = np.log10(mids[keep])
    y = np.log10(hist[keep] / hist.sum())
    slope, intercept = np.polyfit(x, y, 1)
    fitted = slope * x + intercept
    ss_res = float(np.sum((y - fitted) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot else 0.0


def choose_soft_power(corr: np.ndarray) -> tuple[int, pd.DataFrame]:
    rows = []
    abs_corr = np.nan_to_num(np.abs(corr), nan=0.0)
    np.fill_diagonal(abs_corr, 0.0)
    for power in SOFT_POWERS:
        adjacency = abs_corr ** power
        rows.append({
            "soft_power": power,
            "scale_free_r2": scale_free_fit(adjacency),
            "mean_connectivity": float(adjacency.sum(axis=0).mean()),
        })
    fit = pd.DataFrame(rows)
    passing = fit[fit["scale_free_r2"] >= 0.80]
    if not passing.empty:
        return int(passing.iloc[0]["soft_power"]), fit
    best = fit.sort_values(["scale_free_r2", "mean_connectivity"], ascending=[False, False]).iloc[0]
    return int(best["soft_power"]), fit


def module_eigengene(x: np.ndarray) -> np.ndarray:
    centered = x - x.mean(axis=0, keepdims=True)
    if centered.shape[1] == 1:
        return centered[:, 0]
    u, s, _ = np.linalg.svd(centered, full_matrices=False)
    return u[:, 0] * s[0]


def pearson_with_p(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    if len(x) < 3 or np.nanstd(x) == 0 or np.nanstd(y) == 0:
        return 0.0, 1.0
    r = float(np.corrcoef(x, y)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    df = len(x) - 2
    t_value = abs(r) * math.sqrt(df / max(1e-12, 1 - r * r))
    p = float(2 * t.sf(t_value, df))
    return r, p


def build_modules_python(expr: pd.DataFrame, trait: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    gene_sample = expr.fillna(expr.mean(axis=1), axis=0)
    x = gene_sample.T.to_numpy(dtype=float)
    x = x - x.mean(axis=0, keepdims=True)
    std = x.std(axis=0, ddof=1)
    keep = std > 0
    genes = np.asarray(gene_sample.index)[keep]
    x = x[:, keep]
    corr = np.corrcoef(x, rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0)
    power, power_fit = choose_soft_power(corr)
    adjacency = np.abs(corr) ** power
    np.fill_diagonal(adjacency, 0.0)
    distance = np.clip(1.0 - adjacency, 0.0, 1.0)
    condensed = squareform(distance, checks=False)
    tree = linkage(condensed, method="average")
    raw_labels = fcluster(tree, t=MODULE_CUT_HEIGHT, criterion="distance")
    label_counts = pd.Series(raw_labels).value_counts().to_dict()
    modules = []
    module_ids = {}
    next_id = 1
    for label in raw_labels:
        if label_counts.get(label, 0) < MIN_MODULE_SIZE:
            modules.append("grey")
        else:
            if label not in module_ids:
                module_ids[label] = f"M{next_id:03d}"
                next_id += 1
            modules.append(module_ids[label])

    membership = pd.DataFrame({"gene": genes, "module": modules})
    module_rows = []
    eigengenes: dict[str, np.ndarray] = {}
    for module in sorted(set(modules)):
        if module == "grey":
            continue
        idx = np.where(membership["module"].to_numpy() == module)[0]
        eigengene = module_eigengene(x[:, idx])
        if np.corrcoef(eigengene, x[:, idx].mean(axis=1))[0, 1] < 0:
            eigengene = -eigengene
        eigengenes[module] = eigengene
        r, p = pearson_with_p(eigengene, trait)
        module_rows.append({
            "module": module,
            "module_gene_count": int(len(idx)),
            "trait": "model_vs_control",
            "module_trait_cor": r,
            "module_trait_pvalue": p,
            "soft_power": power,
        })
    module_trait = pd.DataFrame(module_rows)
    if not module_trait.empty:
        module_trait["module_trait_padj"] = bh_fdr(module_trait["module_trait_pvalue"].tolist())
        module_trait["trait_associated"] = (
            module_trait["module_trait_padj"].le(TRAIT_FDR_CUTOFF)
            & module_trait["module_trait_cor"].abs().ge(TRAIT_COR_CUTOFF)
        )
    else:
        module_trait["module_trait_padj"] = []
        module_trait["trait_associated"] = []

    kmes = []
    module_trait_map = module_trait.set_index("module").to_dict("index") if not module_trait.empty else {}
    for i, gene in enumerate(genes):
        module = modules[i]
        if module == "grey" or module not in eigengenes:
            kme, kme_p = 0.0, 1.0
        else:
            kme, kme_p = pearson_with_p(x[:, i], eigengenes[module])
        trait_row = module_trait_map.get(module, {})
        kmes.append({
            "gene": gene,
            "module": module,
            "kME": kme,
            "kME_pvalue": kme_p,
            "module_trait_cor": trait_row.get("module_trait_cor", np.nan),
            "module_trait_pvalue": trait_row.get("module_trait_pvalue", np.nan),
            "module_trait_padj": trait_row.get("module_trait_padj", np.nan),
            "trait_associated_module": bool(trait_row.get("trait_associated", False)),
            "module_hub_gene": abs(kme) >= KMODULE_HUB_CUTOFF and bool(trait_row.get("trait_associated", False)),
        })
    return pd.DataFrame(kmes), module_trait, power_fit


def build_modules_r_wgcna(
    expr: pd.DataFrame,
    trait: np.ndarray,
    sample_ids: list[str],
    dataset_id: str,
    rscript: str,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    work_dir = R_BACKEND_WORK / safe_name(dataset_id)
    work_dir.mkdir(parents=True, exist_ok=True)
    expr_path = work_dir / "expression_gene_by_sample.csv"
    trait_path = work_dir / "trait.csv"
    expr.to_csv(expr_path, encoding="utf-8-sig")
    pd.DataFrame({"sample_id": sample_ids, "trait_model": trait}).to_csv(trait_path, index=False, encoding="utf-8-sig")
    cmd = [
        rscript,
        str(R_BACKEND_SCRIPT),
        str(expr_path),
        str(trait_path),
        str(work_dir),
        str(MIN_MODULE_SIZE),
        str(TRAIT_FDR_CUTOFF),
        str(TRAIT_COR_CUTOFF),
        str(KMODULE_HUB_CUTOFF),
        str(WGCNA_MERGE_CUT_HEIGHT),
        ",".join(map(str, SOFT_POWERS)),
    ]
    completed = subprocess.run(cmd, cwd=ROOT, text=True, capture_output=True, check=False, timeout=900)
    log_path = work_dir / "run_wgcna_backend.log"
    log_path.write_text((completed.stdout or "") + "\n--- STDERR ---\n" + (completed.stderr or ""), encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"R/WGCNA backend failed for {dataset_id}; see {rel(log_path)}")
    membership = pd.read_csv(work_dir / "membership.csv")
    module_trait = pd.read_csv(work_dir / "module_trait.csv")
    power_fit = pd.read_csv(work_dir / "power_fit.csv")
    for col in ["trait_associated_module", "module_hub_gene"]:
        if col in membership.columns:
            membership[col] = membership[col].astype(str).str.upper().eq("TRUE") | membership[col].eq(True)
    if "trait_associated" in module_trait.columns:
        module_trait["trait_associated"] = module_trait["trait_associated"].astype(str).str.upper().eq("TRUE") | module_trait["trait_associated"].eq(True)
    return membership, module_trait, power_fit


def build_modules(
    expr: pd.DataFrame,
    trait: np.ndarray,
    sample_ids: list[str],
    dataset_id: str,
    rscript: str,
    r_backend_enabled: bool,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, str, str]:
    if BACKEND_MODE == "python":
        membership, module_trait, power_fit = build_modules_python(expr, trait)
        return membership, module_trait, power_fit, "python_wgcna_style", ""
    if r_backend_enabled and BACKEND_MODE in {"auto", "r", "rwgcna", "r_wgcna"}:
        try:
            membership, module_trait, power_fit = build_modules_r_wgcna(expr, trait, sample_ids, dataset_id, rscript)
            return membership, module_trait, power_fit, "r_wgcna", ""
        except Exception as exc:
            if BACKEND_MODE in {"r", "rwgcna", "r_wgcna"}:
                raise
            membership, module_trait, power_fit = build_modules_python(expr, trait)
            return membership, module_trait, power_fit, "python_wgcna_style_fallback", str(exc)
    membership, module_trait, power_fit = build_modules_python(expr, trait)
    return membership, module_trait, power_fit, "python_wgcna_style_fallback", "R/WGCNA backend unavailable"


def plot_module_trait(module_trait: pd.DataFrame, dataset_id: str) -> str:
    path = FIG / f"{dataset_id}_module_trait_correlation.png"
    if module_trait.empty:
        return ""
    fig, ax = plt.subplots(figsize=(7, max(3, len(module_trait) * 0.28)), dpi=180)
    work = module_trait.sort_values("module_trait_cor")
    colors = ["#b2182b" if flag else "#4d4d4d" for flag in work["trait_associated"]]
    ax.barh(work["module"], work["module_trait_cor"], color=colors)
    ax.axvline(0, color="#555555", linewidth=0.8)
    ax.set_xlabel("Module-trait Pearson r (model vs control)")
    ax.set_ylabel("Module")
    ax.set_title(dataset_id)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return rel(path)


def process_dataset(
    config: dict[str, Any],
    layer_genes: dict[tuple[str, str], set[str]],
    rscript: str,
    r_backend_enabled: bool,
    r_wgcna_version: str,
) -> tuple[dict[str, Any], pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    dataset_id = config["dataset_id"]
    expr_path = Path(config["expression_path"])
    meta_path = Path(config["metadata_path"])
    row = {
        "dataset_id": dataset_id,
        "accession": config.get("accession", ""),
        "status": "not_run",
        "samples_used": 0,
        "genes_used": 0,
        "modules_detected": 0,
        "trait_associated_modules": 0,
        "soft_power": "",
        "analysis_units": "; ".join(f"{a}:{b}" for a, b in config.get("analysis_units", [])),
        "backend": "",
        "r_wgcna_version": r_wgcna_version if r_backend_enabled else "",
        "plot": "",
        "note": "",
    }
    if not expr_path.exists():
        row["status"] = "missing_expression_matrix"
        return row, pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    expr = read_expression_matrix(expr_path)
    meta = align_metadata(dataset_id, expr, meta_path)
    if meta["sample_id"].nunique() < 6 or meta["group"].nunique() < 2:
        row["status"] = "insufficient_grouped_samples"
        row["samples_used"] = int(meta["sample_id"].nunique())
        row["note"] = "Need at least six grouped samples and two groups for module-trait support."
        return row, pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), pd.DataFrame()
    sample_ids = [sample for sample in meta["sample_id"] if sample in expr.columns]
    expr = transform_expression(expr.loc[:, sample_ids])
    unit_genes: set[str] = set()
    for unit in config.get("analysis_units", []):
        unit_genes |= layer_genes.get(unit, set())
    expr = select_genes(expr, unit_genes)
    trait = meta.set_index("sample_id").loc[sample_ids, "trait_model"].to_numpy()
    membership, module_trait, power_fit, backend, backend_note = build_modules(
        expr,
        trait,
        sample_ids,
        dataset_id,
        rscript,
        r_backend_enabled,
    )
    membership.insert(0, "dataset_id", dataset_id)
    module_trait.insert(0, "dataset_id", dataset_id)
    power_fit.insert(0, "dataset_id", dataset_id)

    support_rows = []
    module_gene_lists = []
    membership_by_gene = membership.set_index("gene")
    for layer_type, layer_name in config.get("analysis_units", []):
        genes = sorted(layer_genes.get((layer_type, layer_name), set()) & set(membership["gene"]))
        for gene in genes:
            rec = membership_by_gene.loc[gene].to_dict()
            support_rows.append({
                "dataset_id": dataset_id,
                "layer_type": layer_type,
                "layer_name": layer_name,
                "analysis_unit": f"{layer_type}:{layer_name}",
                "gene": gene,
                "module": rec.get("module", ""),
                "kME": rec.get("kME", np.nan),
                "module_trait_cor": rec.get("module_trait_cor", np.nan),
                "module_trait_padj": rec.get("module_trait_padj", np.nan),
                "trait_associated_module": rec.get("trait_associated_module", False),
                "module_hub_gene": rec.get("module_hub_gene", False),
                "support_role": "Step05 intersection gene projected into expression module context",
            })
        if not module_trait.empty:
            for _, mod in module_trait[module_trait["trait_associated"]].iterrows():
                mod_genes = membership.loc[membership["module"].eq(mod["module"]), "gene"].tolist()
                list_path = OUT / "module_gene_lists" / f"{safe_name(dataset_id)}__{safe_name(layer_type)}__{safe_name(layer_name)}__{safe_name(mod['module'])}.csv"
                list_path.parent.mkdir(parents=True, exist_ok=True)
                pd.DataFrame({"Gene symbol": mod_genes}).to_csv(list_path, index=False, encoding="utf-8-sig")
                module_gene_lists.append({
                    "dataset_id": dataset_id,
                    "layer_type": layer_type,
                    "layer_name": layer_name,
                    "analysis_unit": f"{layer_type}:{layer_name}",
                    "module": mod["module"],
                    "module_gene_count": int(len(mod_genes)),
                    "module_trait_cor": float(mod["module_trait_cor"]),
                    "module_trait_padj": float(mod["module_trait_padj"]),
                    "gene_list": rel(list_path),
                    "analysis_scope": "wgcna_trait_module",
                    "interpretation": "expression-module contextual support; does not alter Step05 intersection membership",
                })
    plot = plot_module_trait(module_trait, dataset_id)
    row.update({
        "status": "processed",
        "samples_used": int(len(sample_ids)),
        "genes_used": int(len(membership)),
        "modules_detected": int(module_trait.shape[0]),
        "trait_associated_modules": int(module_trait["trait_associated"].sum()) if not module_trait.empty else 0,
        "soft_power": int(module_trait["soft_power"].iloc[0]) if not module_trait.empty else "",
        "backend": backend,
        "plot": plot,
        "note": (
            "Formal R/WGCNA module-trait support; Step05 gene sets are projected into modules, not expanded."
            if backend == "r_wgcna"
            else "Weighted-correlation module-trait support; Step05 gene sets are projected into modules, not expanded."
        ) + (f" Fallback note: {backend_note}" if backend_note else ""),
    })
    return row, membership, module_trait, pd.DataFrame(support_rows), pd.DataFrame(module_gene_lists)


def md_table(df: pd.DataFrame, max_rows: int = 60) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def main() -> None:
    for path in [OUT, FIG, REPORT, OUT / "module_gene_lists", R_BACKEND_WORK]:
        path.mkdir(parents=True, exist_ok=True)
    for old in (OUT / "module_gene_lists").glob("*.csv"):
        old.unlink()
    rscript = find_rscript()
    r_backend_enabled, r_wgcna_version = r_wgcna_available(rscript)
    layer_genes = read_layer_genes()
    manifests = []
    membership_parts = []
    trait_parts = []
    support_parts = []
    module_list_parts = []
    for config in DATASETS:
        row, membership, traits, support, module_lists = process_dataset(
            config,
            layer_genes,
            rscript,
            r_backend_enabled,
            r_wgcna_version,
        )
        manifests.append(row)
        if not membership.empty:
            membership_parts.append(membership)
        if not traits.empty:
            trait_parts.append(traits)
        if not support.empty:
            support_parts.append(support)
        if not module_lists.empty:
            module_list_parts.append(module_lists)

    manifest = pd.DataFrame(manifests)
    membership = pd.concat(membership_parts, ignore_index=True) if membership_parts else pd.DataFrame()
    traits = pd.concat(trait_parts, ignore_index=True) if trait_parts else pd.DataFrame()
    support = pd.concat(support_parts, ignore_index=True) if support_parts else pd.DataFrame()
    module_lists = pd.concat(module_list_parts, ignore_index=True) if module_list_parts else pd.DataFrame()

    manifest.to_csv(OUT / "wgcna_module_support_manifest.csv", index=False, encoding="utf-8-sig")
    membership.to_csv(OUT / "wgcna_module_membership.csv", index=False, encoding="utf-8-sig")
    traits.to_csv(OUT / "wgcna_module_trait_correlations.csv", index=False, encoding="utf-8-sig")
    support.to_csv(OUT / "wgcna_layer_intersection_module_support.csv", index=False, encoding="utf-8-sig")
    module_lists.to_csv(OUT / "wgcna_trait_associated_module_gene_lists.csv", index=False, encoding="utf-8-sig")

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "datasets_evaluated": int(len(manifest)),
        "datasets_processed": int((manifest["status"] == "processed").sum()),
        "max_variable_genes": MAX_VARIABLE_GENES,
        "min_module_size": MIN_MODULE_SIZE,
        "module_cut_height": MODULE_CUT_HEIGHT,
        "backend_mode": BACKEND_MODE,
        "rscript": rscript,
        "r_wgcna_available": bool(r_backend_enabled),
        "r_wgcna_version": r_wgcna_version,
        "trait_associated_rule": f"padj <= {TRAIT_FDR_CUTOFF} and abs(r) >= {TRAIT_COR_CUTOFF}",
        "step05_projection_rule": "Step05 layer genes are projected into modules only; modules do not expand Step05 intersections.",
    }
    (OUT / "wgcna_module_support_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step6_wgcna_module_trait_report.md").write_text(
        "# Step 6 WGCNA module-trait support report\n\n"
        "This step evaluates whether Step05 compound-disease intersection genes are embedded in "
        "trait-associated expression modules. It does not add WGCNA module genes to Step05 intersections. "
        "When the local R `WGCNA` package is available, the fixed workflow uses the formal R/WGCNA backend "
        "with `pickSoftThreshold`, `blockwiseModules`, module eigengenes, module-trait correlation, "
        "and gene-module membership (`kME`). If R/WGCNA is unavailable, the script falls back to the "
        "deterministic Python weighted-correlation backend and records that fallback in the manifest.\n\n"
        "Trait-associated module rule: adjusted module-trait p <= 0.10 and abs(Pearson r) >= 0.50. "
        "Module hub rule for Step09 support: abs(kME) >= 0.70 within a trait-associated module.\n\n"
        "## Manifest\n\n"
        + md_table(manifest, max_rows=20)
        + "\n\n## Trait-Associated Modules\n\n"
        + md_table(traits[traits.get("trait_associated", pd.Series(dtype=bool)).astype(bool)] if not traits.empty else pd.DataFrame(), max_rows=80)
        + "\n\n## Method References\n\n"
        "| Use | Title | DOI |\n"
        "|---|---|---|\n"
        "| WGCNA module-trait framework | WGCNA: an R package for weighted correlation network analysis | 10.1186/1471-2105-9-559 |\n"
        "| RNA-seq exploratory expression matrices | RNA-Seq workflow: gene-level exploratory analysis and differential expression | 10.12688/f1000research.7035.2 |\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
