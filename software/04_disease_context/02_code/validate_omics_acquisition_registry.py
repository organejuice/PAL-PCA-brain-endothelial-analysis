#!/usr/bin/env python3
from __future__ import annotations

import json
import sys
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
OMICS_REGISTRY = STEP_INPUTS["omics_dataset_registry"]
OUT = STEP / "04_outputs"
REPORT = STEP / "06_report"

for path in [OUT, REPORT]:
    path.mkdir(parents=True, exist_ok=True)

REQUIRED_COLUMNS = [
    "dataset_id",
    "source_database",
    "accession",
    "omics_layer",
    "species",
    "tissue_or_cell_source",
    "disease_context",
    "contrast",
    "role",
    "download_method",
    "source_url",
    "local_raw_path",
    "expected_processed_path",
    "status",
    "inclusion_reason",
    "exclusion_reason",
    "reference_title",
    "reference_doi",
]

ACTIVE_STATUS = "active_processed_available"


def project_path(value: Any) -> Path | None:
    text = str(value or "").strip()
    if not text or text.upper() in {"NA", "TBD"}:
        return None
    path = Path(text)
    if path.is_absolute():
        return path
    return (PROJECT / path).resolve()


def issue(row: pd.Series, severity: str, check: str, message: str) -> dict[str, str]:
    return {
        "dataset_id": str(row.get("dataset_id", "")),
        "accession": str(row.get("accession", "")),
        "status": str(row.get("status", "")),
        "severity": severity,
        "check": check,
        "message": message,
    }


def validate_schema(df: pd.DataFrame) -> list[dict[str, str]]:
    missing = [col for col in REQUIRED_COLUMNS if col not in df.columns]
    if not missing:
        return []
    placeholder = pd.Series({"dataset_id": "__schema__", "status": "invalid"})
    return [issue(placeholder, "error", "required_columns", f"Missing columns: {', '.join(missing)}")]


def validate_rows(df: pd.DataFrame, omics_registry: pd.DataFrame) -> list[dict[str, str]]:
    issues: list[dict[str, str]] = []
    for _, row in df.iterrows():
        dataset_id = str(row.get("dataset_id", "")).strip()
        status = str(row.get("status", "")).strip()
        for col in REQUIRED_COLUMNS:
            value = str(row.get(col, "")).strip()
            if not value:
                issues.append(issue(row, "error", "blank_required_cell", f"Required field `{col}` is blank."))

        if status == ACTIVE_STATUS:
            for col in ["source_url", "local_raw_path", "expected_processed_path", "inclusion_reason"]:
                value = str(row.get(col, "")).strip()
                if not value or value.upper() in {"NA", "TBD"}:
                    issues.append(issue(row, "error", "active_required_field", f"Active row missing `{col}`."))
            for col in ["local_raw_path", "expected_processed_path"]:
                path = project_path(row.get(col, ""))
                if path is None:
                    continue
                if not path.exists():
                    issues.append(issue(row, "error", "active_path_exists", f"`{col}` does not exist: {path}"))
        else:
            reason = str(row.get("exclusion_reason", "")).strip()
            if not reason or reason.upper() in {"NA", "TBD"}:
                issues.append(issue(row, "error", "inactive_exclusion_reason", "Inactive row needs a specific exclusion_reason."))
            if str(row.get("expected_processed_path", "")).strip().upper() not in {"", "TBD"}:
                path = project_path(row.get("expected_processed_path", ""))
                if path is not None and not path.exists():
                    issues.append(issue(row, "warning", "planned_processed_path", f"Planned processed path is not present yet: {path}"))

        if dataset_id and df["dataset_id"].astype(str).str.strip().eq(dataset_id).sum() > 1:
            issues.append(issue(row, "error", "unique_dataset_id", "dataset_id is duplicated."))

    active_keys = {
        (str(row["dataset_id"]).strip(), str(row["accession"]).strip())
        for _, row in df[df["status"].astype(str).str.strip() == ACTIVE_STATUS].iterrows()
    }
    for _, row in omics_registry.iterrows():
        if str(row.get("enabled", "")).strip().lower() != "true":
            continue
        key = (str(row.get("target_set_id", "")).strip(), str(row.get("accession", "")).strip())
        if key not in active_keys:
            placeholder = pd.Series({
                "dataset_id": key[0],
                "accession": key[1],
                "status": "enabled_in_omics_registry",
            })
            issues.append(issue(
                placeholder,
                "error",
                "omics_registry_crosscheck",
                "Enabled omics target set is missing from active acquisition registry rows.",
            ))
    return issues


def summarize(df: pd.DataFrame, issues: pd.DataFrame) -> dict[str, Any]:
    active = df[df["status"].astype(str).str.strip() == ACTIVE_STATUS]
    planned = df[df["status"].astype(str).str.strip() != ACTIVE_STATUS]
    return {
        "registry_path": str(ACQUISITION_REGISTRY.relative_to(PROJECT)),
        "rows": int(len(df)),
        "active_processed_available": int(len(active)),
        "planned_not_enabled": int(len(planned)),
        "omics_layers": sorted(df["omics_layer"].dropna().astype(str).unique().tolist()) if "omics_layer" in df else [],
        "errors": int((issues["severity"] == "error").sum()) if not issues.empty else 0,
        "warnings": int((issues["severity"] == "warning").sum()) if not issues.empty else 0,
        "passed": bool(issues.empty or not (issues["severity"] == "error").any()),
    }


def md_table(df: pd.DataFrame, max_rows: int = 30) -> str:
    if df.empty:
        return "None"
    work = df.head(max_rows).fillna("").astype(str)
    cols = list(work.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in work.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_report(df: pd.DataFrame, issues: pd.DataFrame, meta: dict[str, Any]) -> None:
    active_cols = [
        "dataset_id",
        "source_database",
        "accession",
        "omics_layer",
        "role",
        "status",
        "expected_processed_path",
    ]
    planned_cols = ["dataset_id", "omics_layer", "role", "status", "exclusion_reason"]
    active = df[df["status"].astype(str).str.strip() == ACTIVE_STATUS]
    planned = df[df["status"].astype(str).str.strip() != ACTIVE_STATUS]
    lines = [
        "# Step 4 external omics acquisition registry validation",
        "",
        "This report validates the first-phase acquisition manifest only. It does not download data, run differential expression, or change Step 05 inputs.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([meta])),
        "",
        "## Active Processed Datasets",
        "",
        md_table(active[active_cols], max_rows=50),
        "",
        "## Planned Not-Enabled Omics Slots",
        "",
        md_table(planned[planned_cols], max_rows=50),
        "",
        "## Issues",
        "",
        md_table(issues, max_rows=100),
        "",
        "## Reference Boundary",
        "",
        "The HCC lactylation article is recorded as a workflow organization reference only. The current project remains PAL/PCA aging-BBB/brain.",
    ]
    (REPORT / "step4_external_omics_acquisition_validation.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    df = pd.read_csv(ACQUISITION_REGISTRY, dtype=str).fillna("")
    omics_registry = pd.read_csv(OMICS_REGISTRY, dtype=str).fillna("")
    issues = validate_schema(df)
    if not issues:
        issues = validate_rows(df, omics_registry)
    issues_df = pd.DataFrame(issues, columns=["dataset_id", "accession", "status", "severity", "check", "message"])
    meta = summarize(df, issues_df)

    df.to_csv(OUT / "external_omics_acquisition_registry_runtime.csv", index=False, encoding="utf-8-sig")
    issues_df.to_csv(OUT / "external_omics_acquisition_validation_issues.csv", index=False, encoding="utf-8-sig")
    (OUT / "external_omics_acquisition_validation_summary.json").write_text(
        json.dumps(meta, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    write_report(df, issues_df, meta)
    print(json.dumps(meta, ensure_ascii=False, indent=2))
    if not meta["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
