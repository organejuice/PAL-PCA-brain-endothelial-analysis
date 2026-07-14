#!/usr/bin/env python3
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
FORBIDDEN_REPORT_PATTERNS = [
    r"legacy_hypothesis_overlap",
    r"old-module",
    r"post hoc sensitivity",
]
MECHANISM_INCLUSION_PATTERNS = [
    r"axis[-_ ]rescue",
    r"mechanism[-_ ]axis-only",
]
MECHANISM_AXIS_COLUMNS = {
    "mechanism_axis",
    "mechanism_axes",
    "mechanism_axis_ids",
    "axis_label",
    "axis_id",
}
DOCKING_OVERCLAIM_PATTERNS = [
    r"direct binding proof",
    r"proved direct binding",
    r"proves direct binding",
    r"confirmed direct binding",
    r"confirms direct binding",
    r"structural (?:evidence|validation).{0,40}rescue",
]


def scan_text_files() -> list[str]:
    failures = []
    for path in list((ROOT / "10_reports").glob("*.md")) + list((ROOT / "README.md",)):
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        for pattern in FORBIDDEN_REPORT_PATTERNS:
            if re.search(pattern, text, flags=re.I):
                failures.append(f"{path}: forbidden report pattern `{pattern}`")
    return failures


def check_targets() -> list[str]:
    path = ROOT / "03_target_prediction" / "04_outputs" / "no_bias_retained_targets.csv"
    if not path.exists():
        return [f"Missing target output: {path}"]
    df = pd.read_csv(path)
    failures = []
    if "SEA_axis_rescue" in df.columns and df["SEA_axis_rescue"].astype(str).str.lower().isin(["true", "yes", "1"]).any():
        failures.append("No-bias retained targets include SEA_axis_rescue rows.")
    if "Evidence_strength" in df.columns and df["Evidence_strength"].astype(str).str.startswith("E").any():
        failures.append("No-bias retained targets include SEA axis-rescue-only rows.")
    return failures


def check_mechanism_axis_boundary() -> list[str]:
    failures = []
    upstream_paths = [
        ROOT / "03_target_prediction" / "04_outputs" / "no_bias_retained_targets.csv",
        ROOT / "04_disease_context" / "04_outputs" / "omics_context_retained_targets.csv",
        ROOT / "05_intersection" / "04_outputs" / "layer_intersection_summary.csv",
    ]
    for path in upstream_paths:
        if not path.exists():
            continue
        try:
            df = pd.read_csv(path, nrows=5)
        except Exception as exc:
            failures.append(f"Could not inspect upstream no-bias boundary file {path}: {exc}")
            continue
        cols = {str(col).strip() for col in df.columns}
        bad_cols = sorted(cols & MECHANISM_AXIS_COLUMNS)
        if bad_cols:
            failures.append(f"{path}: mechanism-axis columns are not allowed upstream: {bad_cols}")
        scan_cols = [
            col for col in df.columns
            if str(col).strip() not in {"SEA_axis_rescue"}
            and any(token in str(col).lower() for token in ["reason", "rule", "source", "evidence", "policy"])
        ]
        if scan_cols:
            text = " ".join(df[scan_cols].fillna("").astype(str).head(100).to_numpy().ravel().tolist())
            for pattern in MECHANISM_INCLUSION_PATTERNS:
                if re.search(pattern, text, flags=re.I):
                    failures.append(f"{path}: mechanism-axis rescue pattern appears in upstream evidence text: `{pattern}`")
    return failures


def check_structural_validation_claims() -> list[str]:
    warnings = []
    reports = [
        ROOT / "08_structural_validation" / "06_report" / "step8_structural_validation_report.md",
        ROOT
        / "08_structural_validation"
        / "04_outputs"
        / "structural_followup"
        / "reports"
        / "step08b_f_structural_followup_report.md",
    ]
    for report in reports:
        if not report.exists():
            continue
        text = report.read_text(encoding="utf-8", errors="ignore")
        for pattern in DOCKING_OVERCLAIM_PATTERNS:
            if re.search(pattern, text, flags=re.I):
                warnings.append(f"{report}: docking/MD overclaim pattern found: `{pattern}`")
        if "cannot create, rescue, retain, or remove upstream targets" not in text:
            warnings.append(f"{report}: missing explicit no-bias structural follow-up boundary statement")
    panel = ROOT / "08_structural_validation" / "04_outputs" / "docking_priority_panel.csv"
    if panel.exists():
        try:
            df = pd.read_csv(panel)
            required = {"structural_validation_policy", "qc_required_before_claim", "docking_priority_tier"}
            missing = sorted(required - set(df.columns))
            if missing:
                warnings.append(f"{panel}: missing structural validation audit columns: {missing}")
        except Exception as exc:
            warnings.append(f"Could not inspect Step08 docking priority panel: {exc}")
    followup = ROOT / "08_structural_validation" / "04_outputs" / "structural_followup" / "step08d_md_priority_panel" / "md_priority_panel.csv"
    if followup.exists():
        try:
            df = pd.read_csv(followup)
            required = {"md_priority_call", "recommended_md_protocol", "md_decision_reason"}
            missing = sorted(required - set(df.columns))
            if missing:
                warnings.append(f"{followup}: missing Step08b-f audit columns: {missing}")
        except Exception as exc:
            warnings.append(f"Could not inspect Step08b-f MD priority panel: {exc}")
    return warnings


def check_literature() -> list[str]:
    path = ROOT / "01_literature_corpus" / "04_outputs" / "all_references_metadata.csv"
    if not path.exists():
        return [f"Missing literature output: {path}"]
    df = pd.read_csv(path)
    failures = []
    if "pubmed_query" in df.columns:
        query = df["pubmed_query"].fillna("").astype(str)
        nonempty = query.str.strip() != ""
        doi_like = query.str.contains(r"10\.\d{4,9}/", regex=True)
        aid_lookup = query.str.contains(r"\[AID\]", regex=True)
        exact_title = query.str.strip().str.startswith('"')
        bad_lookup = nonempty & ~(doi_like | aid_lookup | exact_title)
        if bad_lookup.any():
            failures.append("Metadata PubMed queries include non-DOI/non-title searches.")
    return failures


def main() -> None:
    failures = scan_text_files() + check_literature() + check_targets() + check_mechanism_axis_boundary()
    warnings = check_structural_validation_claims()
    out = ROOT / "99_audit" / "no_bias_rule_check.json"
    out.write_text(
        json.dumps({"passed": not failures, "failures": failures, "warnings": warnings}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    if failures:
        raise SystemExit("\n".join(failures))
    print("No-bias rule check passed.")


if __name__ == "__main__":
    main()
