#!/usr/bin/env python3
from __future__ import annotations

import gzip
import json
import re
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
STEP = ROOT / "04_disease_context"
RAW = (
    STEP
    / "01_inputs"
    / "cell_layer_datasets"
    / "02_raw_public_downloads"
    / "YANG2022_GSE163577_VINESEQ_AD"
    / "extracted_GSE163577_RAW"
)
META_DIR = (
    STEP
    / "01_inputs"
    / "cell_layer_datasets"
    / "03_cell_metadata"
    / "YANG2022_GSE163577_VINESEQ_AD"
)
OUT = STEP / "04_outputs" / "processed_omics_rebuild" / "cell_layer_freeze"


REQUIRED_COLUMNS = {
    "Cell",
    "Treat",
    "Sample",
    "Region",
    "Sample_Region",
    "Seurat_Clusters",
    "Cell_Type",
}


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(PROJECT))
    except ValueError:
        return str(path)


def sha256(path: Path) -> str:
    import hashlib

    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_gzip_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return [line.rstrip("\n") for line in fh]


def tar_barcodes(path: Path) -> list[str]:
    with tarfile.open(path, "r:gz") as tar:
        member = next((m for m in tar.getmembers() if m.name.endswith("barcodes.tsv.gz")), None)
        if member is None:
            raise FileNotFoundError(f"No barcodes.tsv.gz in {path}")
        extracted = tar.extractfile(member)
        if extracted is None:
            raise FileNotFoundError(f"Could not extract {member.name} from {path}")
        with gzip.GzipFile(fileobj=extracted, mode="rb") as fh:
            return [line.decode("utf-8").rstrip("\n") for line in fh]


def gsm_from_name(path: Path) -> str:
    match = re.match(r"^(GSM\d+)_", path.name)
    return match.group(1) if match else ""


def parse_cell_id(cell: str) -> tuple[str, int | None]:
    match = re.match(r"^(.+)_([0-9]+)$", cell)
    if not match:
        return cell, None
    return match.group(1), int(match.group(2))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    meta_path = META_DIR / "meta.tsv"
    cb_barcodes_path = META_DIR / "barcodes.tsv.gz"
    dataset_path = META_DIR / "dataset.json"
    desc_path = META_DIR / "desc.json"
    for path in [meta_path, cb_barcodes_path, dataset_path, desc_path]:
        if not path.exists():
            raise FileNotFoundError(path)

    meta = pd.read_csv(meta_path, sep="\t", dtype=str).fillna("")
    missing = sorted(REQUIRED_COLUMNS - set(meta.columns))
    parsed = meta["Cell"].map(parse_cell_id)
    meta["barcode_base"] = [x[0] for x in parsed]
    meta["sample_suffix"] = [x[1] for x in parsed]

    cellbrowser_barcodes = read_gzip_lines(cb_barcodes_path)
    cb_barcode_match = (
        len(cellbrowser_barcodes) == len(meta)
        and list(meta["Cell"].astype(str)) == cellbrowser_barcodes
    )

    tar_files = sorted(RAW.glob("GSM*_filtered_feature_bc_matrix.tar.gz"))
    local_barcode_sets = {
        tar_path: set(tar_barcodes(tar_path))
        for tar_path in tar_files
    }
    suffix_rows = []
    matched_tar_paths: set[Path] = set()
    for suffix in sorted(x for x in meta["sample_suffix"].dropna().unique()):
        sub = meta[meta["sample_suffix"].eq(suffix)]
        meta_barcodes = set(sub["barcode_base"])
        exact_tar = None
        for tar_path, local in local_barcode_sets.items():
            if local == meta_barcodes:
                exact_tar = tar_path
                break
        if exact_tar is not None:
            matched_tar_paths.add(exact_tar)
            local = local_barcode_sets[exact_tar]
        else:
            exact_tar = Path("")
            best_path = max(
                local_barcode_sets,
                key=lambda candidate: len(local_barcode_sets[candidate] & meta_barcodes),
            )
            local = local_barcode_sets[best_path]
            exact_tar = best_path
        matched = local == meta_barcodes
        suffix_rows.append(
            {
                "sample_suffix": int(suffix),
                "gsm": gsm_from_name(exact_tar),
                "local_tar": rel(exact_tar) if str(exact_tar) else "",
                "metadata_rows": int(len(sub)),
                "local_barcodes": int(len(local)),
                "matched_barcodes": int(len(local & meta_barcodes)),
                "missing_from_metadata": int(len(local - meta_barcodes)),
                "extra_in_metadata": int(len(meta_barcodes - local)),
                "barcode_set_exact_match": matched,
                "metadata_is_local_10x_subset": len(meta_barcodes - local) == 0,
                "treat_values": "; ".join(sorted(sub["Treat"].unique())),
                "sample_values": "; ".join(sorted(sub["Sample"].unique())),
                "region_values": "; ".join(sorted(sub["Region"].unique())),
                "sample_region_values": "; ".join(sorted(sub["Sample_Region"].unique())),
            }
        )

    suffix_map = pd.DataFrame(suffix_rows)
    cell_type_counts = (
        meta.groupby(["Cell_Type", "Treat"], dropna=False)
        .size()
        .reset_index(name="cells")
        .sort_values(["Cell_Type", "Treat"])
    )
    sample_cell_type_counts = (
        meta.groupby(["Sample_Region", "Treat", "Sample", "Region", "Cell_Type"], dropna=False)
        .size()
        .reset_index(name="cells")
        .sort_values(["Sample_Region", "Cell_Type"])
    )

    suffix_map_path = OUT / "YANG2022_cellbrowser_sample_suffix_map.csv"
    cell_type_counts_path = OUT / "YANG2022_cellbrowser_cell_type_counts.csv"
    sample_cell_type_counts_path = OUT / "YANG2022_cellbrowser_sample_cell_type_counts.csv"
    summary_path = OUT / "YANG2022_cellbrowser_metadata_validation_summary.json"
    suffix_map.to_csv(suffix_map_path, index=False, encoding="utf-8-sig")
    cell_type_counts.to_csv(cell_type_counts_path, index=False, encoding="utf-8-sig")
    sample_cell_type_counts.to_csv(sample_cell_type_counts_path, index=False, encoding="utf-8-sig")

    formal_candidate_cell_types = []
    for cell_type, sub in sample_cell_type_counts.groupby("Cell_Type"):
        sample_counts = sub[sub["cells"].ge(20)]
        treat_sample_counts = sample_counts.groupby("Treat")["Sample_Region"].nunique().to_dict()
        if treat_sample_counts.get("AD", 0) >= 3 and treat_sample_counts.get("Control", 0) >= 3:
            formal_candidate_cell_types.append(str(cell_type))

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": {
            "cellbrowser_dataset": "https://cells-test.gi.ucsc.edu/?ds=brain-vasc-atlas",
            "metadata_url": "https://cells-test.gi.ucsc.edu/brain-vasc-atlas/meta.tsv",
            "barcodes_url": "https://cells-test.gi.ucsc.edu/brain-vasc-atlas/barcodes.tsv.gz",
            "dataset_json_url": "https://cells-test.gi.ucsc.edu/brain-vasc-atlas/dataset.json",
        },
        "input_files": {
            "meta_tsv": rel(meta_path),
            "barcodes_tsv_gz": rel(cb_barcodes_path),
            "dataset_json": rel(dataset_path),
            "desc_json": rel(desc_path),
        },
        "sha256": {
            "meta_tsv": sha256(meta_path),
            "barcodes_tsv_gz": sha256(cb_barcodes_path),
            "dataset_json": sha256(dataset_path),
            "desc_json": sha256(desc_path),
        },
        "required_columns_missing": missing,
        "metadata_rows": int(len(meta)),
        "unique_cells": int(meta["Cell"].nunique()),
        "unique_cell_types": int(meta["Cell_Type"].nunique()),
        "unique_sample_regions": int(meta["Sample_Region"].nunique()),
        "unique_donors_samples": int(meta["Sample"].nunique()),
        "treat_counts": meta["Treat"].value_counts().sort_index().to_dict(),
        "cell_type_counts_total": meta["Cell_Type"].value_counts().sort_index().to_dict(),
        "cellbrowser_barcode_order_exact_match": cb_barcode_match,
        "local_10x_tar_count": int(len(tar_files)),
        "suffix_groups": int(meta["sample_suffix"].nunique()),
        "suffix_groups_exactly_matched_to_local_10x": int(
            pd.DataFrame(suffix_rows)["barcode_set_exact_match"].sum()
        ),
        "suffix_groups_metadata_subset_of_local_10x": int(
            pd.DataFrame(suffix_rows)["metadata_is_local_10x_subset"].sum()
        ),
        "all_suffix_groups_match_local_10x_barcodes": bool(
            len(matched_tar_paths) == len(tar_files) == meta["sample_suffix"].nunique()
        ),
        "all_suffix_groups_are_local_10x_qc_subsets": bool(
            pd.DataFrame(suffix_rows)["metadata_is_local_10x_subset"].all()
        ),
        "formal_candidate_cell_types_min20cells_per_sample_region_min3per_group": formal_candidate_cell_types,
        "outputs": {
            "sample_suffix_map": rel(suffix_map_path),
            "cell_type_counts": rel(cell_type_counts_path),
            "sample_cell_type_counts": rel(sample_cell_type_counts_path),
        },
    }
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
