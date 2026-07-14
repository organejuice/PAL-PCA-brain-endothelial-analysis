#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


STEP_INPUTS = get_step_inputs("04", project_root=PROJECT)
STEP = ROOT / "04_disease_context"
ACQUISITION_REGISTRY = STEP_INPUTS["external_omics_acquisition_registry"]
OUT = STEP / "04_outputs"
REPORT = STEP / "06_report"
PACKAGE = OUT / "external_download_package"
SNAPSHOT_DIR = PACKAGE / "source_metadata_snapshots"

ACTIVE_STATUS = "active_processed_available"
MAX_METADATA_BYTES = 300_000


def rel(path: Path) -> str:
    try:
        return str(path.relative_to(PROJECT))
    except ValueError:
        return str(path)


def project_path(value: Any) -> Path | None:
    text = str(value or "").strip()
    if not text or text.upper() in {"NA", "TBD"}:
        return None
    path = Path(text)
    if path.is_absolute():
        return path
    return (PROJECT / path).resolve()


def clean_filename(value: str) -> str:
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    return text.strip("_") or "dataset"


def is_active(row: pd.Series) -> bool:
    return str(row.get("status", "")).strip() == ACTIVE_STATUS


def legacy_auto_route(row: pd.Series) -> str:
    accession = str(row.get("accession", "")).strip()
    source = str(row.get("source_database", "")).strip()
    if source != "GEO" or not accession.startswith("GSE"):
        return "manual_source_selection_required"
    return "J/02_code/scripts/stepJ_public_transcriptome.R"


def manual_action(row: pd.Series) -> str:
    if not is_active(row):
        return (
            "Select an auditable public source first, then add raw and processed paths "
            "before enabling this candidate layer."
        )
    source = str(row.get("source_database", "")).strip()
    accession = str(row.get("accession", "")).strip()
    if source == "GEO":
        return (
            f"Use the GEO accession page for {accession} and supplementary files. "
            "The current automated route is retained in Step J via GEOquery."
        )
    return "Use the source URL and database-specific export tools; do not enable until processed locally."


def fetch_small_metadata(row: pd.Series) -> tuple[str, str]:
    url = str(row.get("source_url", "")).strip()
    dataset_id = str(row.get("dataset_id", "")).strip()
    if not url.lower().startswith(("http://", "https://")):
        return "", "skipped_non_http_url"
    target = SNAPSHOT_DIR / f"{clean_filename(dataset_id)}.html"
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "PAL-PCA-Step04-metadata-audit/1.0"},
    )
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            payload = response.read(MAX_METADATA_BYTES + 1)
            if len(payload) > MAX_METADATA_BYTES:
                payload = payload[:MAX_METADATA_BYTES]
                note = "fetched_truncated_metadata"
            else:
                note = "fetched_metadata"
        target.write_bytes(payload)
        return rel(target), note
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        return "", f"metadata_fetch_failed: {exc}"


def build_manifest(df: pd.DataFrame, allow_metadata_fetch: bool) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for _, row in df.iterrows():
        raw_path = project_path(row.get("local_raw_path", ""))
        processed_path = project_path(row.get("expected_processed_path", ""))
        snapshot_path = ""
        metadata_status = "not_requested"
        if allow_metadata_fetch and is_active(row):
            snapshot_path, metadata_status = fetch_small_metadata(row)

        local_raw_exists = bool(raw_path and raw_path.exists())
        expected_processed_exists = bool(processed_path and processed_path.exists())
        if is_active(row) and local_raw_exists and expected_processed_exists:
            local_status = "ready"
        elif is_active(row):
            local_status = "missing_local_input"
        else:
            local_status = "planned_not_enabled"

        rows.append({
            "dataset_id": str(row.get("dataset_id", "")),
            "source_database": str(row.get("source_database", "")),
            "accession": str(row.get("accession", "")),
            "omics_layer": str(row.get("omics_layer", "")),
            "registry_status": str(row.get("status", "")),
            "local_status": local_status,
            "source_url": str(row.get("source_url", "")),
            "local_raw_path": str(row.get("local_raw_path", "")),
            "local_raw_exists": str(local_raw_exists),
            "expected_processed_path": str(row.get("expected_processed_path", "")),
            "expected_processed_exists": str(expected_processed_exists),
            "download_method": str(row.get("download_method", "")),
            "manual_action": manual_action(row),
            "legacy_auto_route": legacy_auto_route(row),
            "metadata_snapshot_path": snapshot_path,
            "metadata_status": metadata_status,
        })
    return pd.DataFrame(rows)


def write_source_urls(manifest: pd.DataFrame) -> None:
    lines = []
    for _, row in manifest.iterrows():
        url = str(row.get("source_url", "")).strip()
        if url and url.upper() != "TBD":
            lines.append(f"{row['dataset_id']}\t{row['accession']}\t{url}")
    (PACKAGE / "source_urls.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_geo_commands(manifest: pd.DataFrame) -> None:
    geo = manifest[
        (manifest["source_database"] == "GEO")
        & (manifest["accession"].astype(str).str.startswith("GSE"))
    ].copy()
    lines = [
        "# Manual GEO fallback commands for Step04 acquisition audit.",
        "# These commands are not executed by download_external_omics.py.",
        "# Existing automated GEO routes remain in Step J.",
        "",
        'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")',
        'if (!requireNamespace("GEOquery", quietly = TRUE)) BiocManager::install("GEOquery")',
        "library(GEOquery)",
        "",
    ]
    for _, row in geo.iterrows():
        accession = str(row["accession"])
        outdir = str(row["local_raw_path"]).replace("\\", "/")
        lines.extend([
            f"# {row['dataset_id']}",
            f'dir.create("{outdir}", recursive = TRUE, showWarnings = FALSE)',
            f'gse <- getGEO("{accession}", GSEMatrix = TRUE, getGPL = FALSE)',
            f'getGEOSuppFiles("{accession}", makeDirectory = FALSE, baseDir = "{outdir}")',
            "",
        ])
    (PACKAGE / "geo_download_commands.R").write_text("\n".join(lines), encoding="utf-8")


def write_legacy_routes(manifest: pd.DataFrame) -> None:
    cols = ["dataset_id", "accession", "legacy_auto_route", "download_method"]
    lines = [
        "# Step04 legacy Step J automated routes",
        "",
        "The Step04 crawler wrapper does not remove or replace existing Step J auto-download logic.",
        "Active GEO rows below are already routed through Step J scripts.",
        "",
        "| dataset_id | accession | legacy_auto_route | download_method |",
        "| --- | --- | --- | --- |",
    ]
    for _, row in manifest[manifest["registry_status"] == ACTIVE_STATUS][cols].iterrows():
        lines.append(
            "| "
            + " | ".join(str(row[col]).replace("|", "/") for col in cols)
            + " |"
        )
    (PACKAGE / "legacy_stepJ_auto_routes.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def md_table(df: pd.DataFrame, max_rows: int = 50) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_instructions(manifest: pd.DataFrame, summary: dict[str, Any]) -> None:
    active = manifest[manifest["registry_status"] == ACTIVE_STATUS]
    planned = manifest[manifest["registry_status"] != ACTIVE_STATUS]
    lines = [
        "# Step04 external omics manual download package",
        "",
        "This package records acquisition routes only. It does not perform large raw data downloads by default.",
        "",
        "## Outputs",
        "",
        "- `manual_download_manifest.csv`: auditable per-dataset download/status table.",
        "- `source_urls.txt`: source URL list for manual checking.",
        "- `geo_download_commands.R`: optional GEO fallback commands.",
        "- `legacy_stepJ_auto_routes.md`: current Step J automated route map.",
        "- `source_metadata_snapshots/`: small source-page snapshots when `--allow-small-metadata-fetch` is used.",
        "",
        "## Active datasets",
        "",
        md_table(active[[
            "dataset_id",
            "accession",
            "omics_layer",
            "local_status",
            "legacy_auto_route",
            "source_url",
        ]]),
        "",
        "## Planned not-enabled layers",
        "",
        md_table(planned[[
            "dataset_id",
            "omics_layer",
            "local_status",
            "manual_action",
        ]]),
        "",
        "## Boundary",
        "",
        "The HCC lactylation paper is used as a data-organization reference only. The current project remains aging / BBB / brain.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([summary])),
    ]
    (PACKAGE / "manual_download_instructions.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_report(manifest: pd.DataFrame, summary: dict[str, Any]) -> None:
    lines = [
        "# Step04 external omics download package report",
        "",
        "This report was generated from the acquisition registry. It does not confirm biological suitability beyond the registry fields.",
        "",
        md_table(pd.DataFrame([summary])),
        "",
        "## Manifest status",
        "",
        md_table(manifest[[
            "dataset_id",
            "accession",
            "omics_layer",
            "registry_status",
            "local_status",
            "metadata_status",
        ]], max_rows=100),
    ]
    (REPORT / "step4_external_omics_download_package_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def summarize(manifest: pd.DataFrame, allow_metadata_fetch: bool) -> dict[str, Any]:
    active = manifest[manifest["registry_status"] == ACTIVE_STATUS]
    missing_active = active[
        (active["local_raw_exists"] != "True") | (active["expected_processed_exists"] != "True")
    ]
    return {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "registry_path": rel(ACQUISITION_REGISTRY),
        "download_package_dir": rel(PACKAGE),
        "rows": int(len(manifest)),
        "active_rows": int(len(active)),
        "planned_rows": int(len(manifest) - len(active)),
        "active_missing_local_paths": int(len(missing_active)),
        "small_metadata_fetch": bool(allow_metadata_fetch),
        "raw_bulk_download_performed": False,
        "passed_local_check": bool(missing_active.empty),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build Step04 external omics manual download package.")
    parser.add_argument("--check-local", action="store_true", help="Fail if active raw or processed paths are missing.")
    parser.add_argument(
        "--allow-small-metadata-fetch",
        action="store_true",
        help="Fetch small source-page metadata snapshots only; never downloads raw matrices.",
    )
    parser.add_argument(
        "--no-write-manual-package",
        action="store_true",
        help="Only print status summary; do not rewrite the manual package files.",
    )
    args = parser.parse_args()

    for path in [OUT, REPORT, PACKAGE, SNAPSHOT_DIR]:
        path.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(ACQUISITION_REGISTRY, dtype=str).fillna("")
    manifest = build_manifest(df, args.allow_small_metadata_fetch)
    summary = summarize(manifest, args.allow_small_metadata_fetch)

    if not args.no_write_manual_package:
        manifest.to_csv(PACKAGE / "manual_download_manifest.csv", index=False, encoding="utf-8-sig")
        write_source_urls(manifest)
        write_geo_commands(manifest)
        write_legacy_routes(manifest)
        write_instructions(manifest, summary)
        write_report(manifest, summary)
        (PACKAGE / "download_status_summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    if args.check_local and not summary["passed_local_check"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
