#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import html
import http.client
import json
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


STEP_INPUTS = get_step_inputs("04a", project_root=PROJECT)
STEP = ROOT / "04a_disease_context_database"
CONFIG_PATH = STEP_INPUTS["database_query_config"]
REGISTRY_PATH = STEP_INPUTS["database_registry"]
TERM_POLICY_PATH = STEP_INPUTS["matched_term_policy"]
INPUT = CONFIG_PATH.parent
OUT = STEP / "04_outputs"
REPORT = STEP / "06_report"
RAW_INPUT = STEP_INPUTS["raw_snapshot_dir"]
SNAPSHOT_DIR = RAW_INPUT
for path in [OUT, REPORT, RAW_INPUT]:
    path.mkdir(parents=True, exist_ok=True)

LEGACY_OUTPUTS = [
    OUT / "no_bias_disease_context_all_context_targets.csv",
    OUT / "raw_database_snapshots",
]

OPEN_TARGETS_GRAPHQL = "https://api.platform.opentargets.org/api/v4/graphql"
OLS_BASE = "https://www.ebi.ac.uk/ols4/api"
QUICKGO_BASE = "https://www.ebi.ac.uk/QuickGO/services"
GWAS_BASE = "https://www.ebi.ac.uk/gwas/rest/api/v2"
DEFAULT_MANUAL_GO_EVIDENCE = {"EXP", "IDA", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP", "TAS", "IC"}
API_ENDPOINTS = {
    "OpenTargets": OPEN_TARGETS_GRAPHQL,
    "EFO_OLS": OLS_BASE,
    "QuickGO": QUICKGO_BASE,
    "GWASCatalog": GWAS_BASE,
}


def configure_api_endpoints(registry: pd.DataFrame) -> None:
    for _, row in registry.iterrows():
        database = str(row.get("database", "")).strip()
        base_url = str(row.get("base_url", "")).strip().rstrip("/")
        if database and base_url:
            API_ENDPOINTS[database] = base_url


def endpoint(database: str) -> str:
    return API_ENDPOINTS[database].rstrip("/")


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def slug(value: str, max_len: int = 90) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value.strip())
    cleaned = re.sub(r"_+", "_", cleaned).strip("_")
    return cleaned[:max_len] or "empty"


def read_json(path: Path) -> dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Missing Step 4 query config: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def read_registry(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing Step 4 database registry: {path}")
    df = pd.read_csv(path, dtype=str).fillna("")
    required = {"database", "enabled", "adapter", "scope", "base_url", "source_page", "reason"}
    missing = required - set(df.columns)
    if missing:
        raise RuntimeError(f"Database registry missing columns: {sorted(missing)}")
    return df


def read_term_policy(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Missing Step 4 matched term policy: {path}")
    df = pd.read_csv(path, dtype=str).fillna("")
    required = {"Database", "matched_database_term_id", "term_label", "term_class", "formal_use", "rejection_reason"}
    missing = required - set(df.columns)
    if missing:
        raise RuntimeError(f"Matched term policy missing columns: {sorted(missing)}")
    return df


def http_json(url: str, snapshot_meta: dict[str, Any], data: bytes | None = None, headers: dict[str, str] | None = None) -> tuple[dict[str, Any], str]:
    started = utc_now()
    raw = b""
    status = 0
    content_type = ""
    last_error = ""
    for attempt in range(3):
        request = urllib.request.Request(
            url,
            data=data,
            headers=headers or {"Accept": "application/json", "User-Agent": "no-bias-pipeline/1.0"},
        )
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                raw = response.read()
                status = response.status
                content_type = response.headers.get("content-type", "")
                last_error = ""
                break
        except urllib.error.HTTPError as exc:
            raw = exc.read()
            status = exc.code
            content_type = exc.headers.get("content-type", "") if exc.headers else ""
            last_error = str(exc)
            break
        except (urllib.error.URLError, TimeoutError, OSError, http.client.IncompleteRead) as exc:
            last_error = str(exc)
            if attempt < 2:
                time.sleep(2 + attempt)
    if status == 0:
        payload = {
            "snapshot_meta": snapshot_meta,
            "request": {"url": url, "method": "POST" if data else "GET"},
            "retrieved_at": started,
            "ok": False,
            "error": last_error,
        }
        path = write_snapshot(snapshot_meta, payload)
        return payload, path

    text = raw.decode("utf-8", errors="replace")
    try:
        parsed: Any = json.loads(text)
    except json.JSONDecodeError:
        parsed = {"raw_text": text}

    payload = {
        "snapshot_meta": snapshot_meta,
        "request": {
            "url": url,
            "method": "POST" if data else "GET",
            "headers": headers or {"Accept": "application/json"},
            "body_sha256": hashlib.sha256(data).hexdigest() if data else "",
        },
        "retrieved_at": started,
        "status_code": status,
        "content_type": content_type,
        "ok": 200 <= status < 300,
        "response": parsed,
    }
    path = write_snapshot(snapshot_meta, payload)
    return payload, path


def write_snapshot(meta: dict[str, Any], payload: dict[str, Any]) -> str:
    db = slug(str(meta.get("database", "unknown")))
    context = slug(str(meta.get("context_id", "context")), 48)
    label = slug(str(meta.get("label", "snapshot")), 36)
    digest = hashlib.sha1(json.dumps(meta, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()[:10]
    target_dir = SNAPSHOT_DIR / db / context / "api_snapshots"
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / f"{label}_{digest}.json"
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return str(path.relative_to(ROOT))


def write_csv_with_fallback(df: pd.DataFrame, path: Path) -> tuple[Path, bool]:
    try:
        df.to_csv(path, index=False, encoding="utf-8-sig")
        return path, False
    except PermissionError:
        fallback = path.with_suffix(path.suffix + ".pending_replace.csv")
        df.to_csv(fallback, index=False, encoding="utf-8-sig")
        return fallback, True


def write_target_set_archives(detail: pd.DataFrame) -> None:
    if detail.empty or "Database" not in detail.columns:
        return
    for (database, context_id), sub in detail.groupby(["Database", "context_id"], dropna=False):
        target_dir = RAW_INPUT / slug(str(database)) / slug(str(context_id), 48)
        target_dir.mkdir(parents=True, exist_ok=True)
        sub.to_csv(target_dir / "target_set_rows.csv", index=False, encoding="utf-8-sig")
    for database, sub in detail.groupby("Database", dropna=False):
        target_dir = RAW_INPUT / slug(str(database))
        target_dir.mkdir(parents=True, exist_ok=True)
        sub.to_csv(target_dir / "all_context_target_set_rows.csv", index=False, encoding="utf-8-sig")


def context_target_summary(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty:
        return pd.DataFrame(columns=[
            "Database", "disease_background", "phenotype", "location", "context_id",
            "database_row_count", "unique_target_genes", "database_record_count",
            "api_snapshot_count", "source_page_count",
        ])
    rows = []
    for keys, sub in detail.groupby(["Database", "disease_background", "phenotype", "location", "context_id"], dropna=False):
        database, disease_background, phenotype, location, context_id = keys
        rows.append({
            "Database": database,
            "disease_background": disease_background,
            "phenotype": phenotype,
            "location": location,
            "context_id": context_id,
            "database_row_count": int(len(sub)),
            "unique_target_genes": int(sub["Gene symbol"].nunique()),
            "database_record_count": int(sub["supporting_ref_nos"].nunique()),
            "api_snapshot_count": int(sub["snapshot_path"].nunique()),
            "source_page_count": int(sub["source_page_snapshot_path"].nunique()) if "source_page_snapshot_path" in sub.columns else 0,
        })
    return pd.DataFrame(rows).sort_values(["Database", "context_id"])


def database_id_target_index(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty:
        return pd.DataFrame(columns=[
            "Database", "disease_background", "phenotype", "location", "context_id",
            "database_record_id", "matched_database_term_id", "matched_database_term_label",
            "evidence_level", "query_strings", "unique_target_genes", "target_genes",
            "source_url", "api_snapshot_paths", "source_page_snapshot_paths",
        ])
    group_cols = [
        "Database", "disease_background", "phenotype", "location", "context_id",
        "supporting_ref_nos", "matched_database_term_id", "matched_database_term_label",
        "evidence_level", "source_url",
    ]
    rows = []
    for keys, sub in detail.groupby(group_cols, dropna=False):
        (
            database, disease_background, phenotype, location, context_id,
            database_record_id, matched_id, matched_label, evidence_level, source_url,
        ) = keys
        rows.append({
            "Database": database,
            "disease_background": disease_background,
            "phenotype": phenotype,
            "location": location,
            "context_id": context_id,
            "database_record_id": database_record_id,
            "matched_database_term_id": matched_id,
            "matched_database_term_label": matched_label,
            "evidence_level": evidence_level,
            "query_strings": "; ".join(sorted(set(sub["query_string"].astype(str)))),
            "unique_target_genes": int(sub["Gene symbol"].nunique()),
            "target_genes": "; ".join(sorted(set(sub["Gene symbol"].astype(str)))),
            "source_url": source_url,
            "api_snapshot_paths": "; ".join(sorted(set(sub["snapshot_path"].astype(str)))),
            "source_page_snapshot_paths": "; ".join(sorted(set(sub["source_page_snapshot_path"].fillna("").astype(str)))) if "source_page_snapshot_path" in sub.columns else "",
        })
    return pd.DataFrame(rows).sort_values(["Database", "context_id", "database_record_id"])


def target_gene_index(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty:
        return pd.DataFrame(columns=[
            "Database", "Gene symbol", "target_id", "target_name", "contexts",
            "database_record_ids", "matched_database_terms", "source_urls",
        ])
    rows = []
    for (database, gene), sub in detail.groupby(["Database", "Gene symbol"], dropna=False):
        rows.append({
            "Database": database,
            "Gene symbol": gene,
            "target_id": "; ".join(sorted(set(sub["target_id"].astype(str)) - {""})),
            "target_name": "; ".join(sorted(set(sub["target_name"].astype(str)) - {""})),
            "contexts": "; ".join(sorted(set(sub["observed_endpoints"].astype(str)))),
            "database_record_ids": "; ".join(sorted(set(sub["supporting_ref_nos"].astype(str)))),
            "matched_database_terms": "; ".join(sorted(set(sub["matched_database_term_id"].astype(str) + ":" + sub["matched_database_term_label"].astype(str)))),
            "source_urls": "; ".join(sorted(set(sub["source_url"].astype(str)))),
        })
    return pd.DataFrame(rows).sort_values(["Database", "Gene symbol"])


def parse_float(value: Any) -> float:
    try:
        if value is None or str(value).strip() == "":
            return float("nan")
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def go_evidence_code(evidence_detail: str) -> str:
    match = re.search(r"goEvidence=([^;]+)", str(evidence_detail))
    return match.group(1).strip() if match else ""


def apply_term_review(detail: pd.DataFrame, term_policy: pd.DataFrame, config: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    if detail.empty:
        reviewed = detail.copy()
        for col in ["term_review_class", "term_formal_use", "term_review_reason", "row_retention_status", "row_retention_reason", "target_confidence"]:
            reviewed[col] = ""
        return reviewed, reviewed.copy(), reviewed.copy(), pd.DataFrame()

    policy = term_policy.copy()
    policy["policy_key"] = policy["Database"].astype(str) + "||" + policy["matched_database_term_id"].astype(str)
    policy_map = policy.set_index("policy_key").to_dict(orient="index")

    rules = config.get("confidence_rules", {})
    open_targets_medium_score = float(rules.get("open_targets_medium_score", 0.2))
    gwas_genome_wide_p = float(rules.get("gwas_genome_wide_p", 5e-8))
    manual_go_evidence = set(rules.get("manual_go_evidence_codes", sorted(DEFAULT_MANUAL_GO_EVIDENCE)))

    reviewed = detail.copy()
    term_classes = []
    formal_uses = []
    reasons = []
    row_statuses = []
    row_reasons = []
    row_evidence_strengths = []

    for _, row in reviewed.iterrows():
        key = f"{row.get('Database', '')}||{row.get('matched_database_term_id', '')}"
        record = policy_map.get(key)
        if record is None:
            term_class = "rejected_unreviewed"
            formal_use = False
            reason = "matched term is not explicitly accepted in matched_term_policy.csv"
        else:
            term_class = str(record.get("term_class", ""))
            formal_use = str(record.get("formal_use", "")).lower() == "true"
            reason = str(record.get("rejection_reason", ""))

        database = str(row.get("Database", ""))
        score = parse_float(row.get("score", ""))
        evidence_code = go_evidence_code(str(row.get("evidence_detail", "")))
        row_status = "rejected"
        row_reason = reason or "term is not eligible for formal target set"
        evidence_strength = "none"

        if formal_use:
            if database == "OpenTargets":
                if score >= open_targets_medium_score:
                    row_status = "accepted"
                    row_reason = f"accepted_direct term and Open Targets score >= {open_targets_medium_score}"
                    evidence_strength = "strong_open_targets"
                else:
                    row_reason = f"Open Targets score below {open_targets_medium_score}"
            elif database == "GWASCatalog":
                if score <= gwas_genome_wide_p:
                    row_status = "accepted"
                    row_reason = f"accepted_direct term and GWAS P <= {gwas_genome_wide_p}"
                    evidence_strength = "genome_wide_gwas"
                else:
                    row_reason = f"GWAS P above {gwas_genome_wide_p}"
            elif database == "QuickGO":
                if evidence_code in manual_go_evidence:
                    row_status = "accepted"
                    row_reason = f"accepted_direct GO term and manual/non-IEA evidence code {evidence_code}"
                    evidence_strength = "manual_go_annotation"
                else:
                    row_reason = f"GO evidence code {evidence_code or 'missing'} is not allowed in strict main analysis"
            else:
                row_reason = "database has no strict formal retention rule"

        term_classes.append(term_class)
        formal_uses.append(formal_use)
        reasons.append(reason)
        row_statuses.append(row_status)
        row_reasons.append(row_reason)
        row_evidence_strengths.append(evidence_strength)

    reviewed["term_review_class"] = term_classes
    reviewed["term_formal_use"] = formal_uses
    reviewed["term_review_reason"] = reasons
    reviewed["row_retention_status"] = row_statuses
    reviewed["row_retention_reason"] = row_reasons
    reviewed["row_evidence_strength"] = row_evidence_strengths

    accepted = reviewed[reviewed["row_retention_status"] == "accepted"].copy()
    if accepted.empty:
        reviewed["target_confidence"] = ""
        reviewed["supporting_formal_databases"] = 0
        return reviewed, accepted, reviewed.copy(), build_matched_term_review(reviewed)

    confidence_by_gene: dict[str, dict[str, Any]] = {}
    for gene, sub in accepted.groupby("Gene symbol"):
        databases = set(sub["Database"].astype(str))
        has_gwas = any(sub["row_evidence_strength"] == "genome_wide_gwas")
        if len(databases) >= 2 or has_gwas:
            confidence = "high_confidence"
            reason = ">=2 independent accepted databases" if len(databases) >= 2 else f"accepted GWAS P <= {gwas_genome_wide_p}"
        else:
            confidence = "medium_confidence"
            reason = "single accepted database with strict evidence rule"
        confidence_by_gene[str(gene)] = {
            "target_confidence": confidence,
            "target_confidence_reason": reason,
            "supporting_formal_databases": len(databases),
        }

    for col in ["target_confidence", "target_confidence_reason", "supporting_formal_databases"]:
        accepted[col] = accepted["Gene symbol"].map(lambda gene: confidence_by_gene.get(str(gene), {}).get(col, ""))
        reviewed[col] = reviewed["Gene symbol"].map(lambda gene: confidence_by_gene.get(str(gene), {}).get(col, ""))

    retained = accepted[accepted["target_confidence"].isin(["high_confidence", "medium_confidence"])].copy()
    rejected = reviewed[reviewed["row_retention_status"] != "accepted"].copy()
    term_review = build_matched_term_review(reviewed)
    return reviewed, retained, rejected, term_review


def allowed_terms_for_database(term_policy: pd.DataFrame, database: str) -> set[str]:
    if term_policy.empty:
        return set()
    policy = term_policy.copy()
    policy = policy[
        (policy["Database"].astype(str) == database)
        & (policy["formal_use"].astype(str).str.lower() == "true")
    ]
    return {str(value).strip() for value in policy["matched_database_term_id"] if str(value).strip()}


def build_matched_term_review(reviewed: pd.DataFrame) -> pd.DataFrame:
    if reviewed.empty:
        return pd.DataFrame(columns=[
            "Database", "matched_database_term_id", "matched_database_term_label",
            "term_review_class", "term_formal_use", "row_retention_status",
            "raw_rows", "unique_target_genes", "row_retention_reason",
        ])
    records = []
    for keys, sub in reviewed.groupby([
        "Database", "matched_database_term_id", "matched_database_term_label",
        "term_review_class", "term_formal_use", "row_retention_status",
    ], dropna=False):
        database, term_id, term_label, term_class, formal_use, status = keys
        records.append({
            "Database": database,
            "matched_database_term_id": term_id,
            "matched_database_term_label": term_label,
            "term_review_class": term_class,
            "term_formal_use": formal_use,
            "row_retention_status": status,
            "raw_rows": int(len(sub)),
            "unique_target_genes": int(sub["Gene symbol"].nunique()),
            "row_retention_reason": "; ".join(sorted(set(sub["row_retention_reason"].astype(str)))),
        })
    return pd.DataFrame(records).sort_values(["row_retention_status", "Database", "matched_database_term_id"])


def write_raw_archive_indexes(
    detail: pd.DataFrame,
    summary: pd.DataFrame,
    term_df: pd.DataFrame,
    snapshot_df: pd.DataFrame,
    source_page_df: pd.DataFrame,
    registry_out: pd.DataFrame,
) -> None:
    context_summary = context_target_summary(detail)
    id_index = database_id_target_index(detail)
    gene_index = target_gene_index(detail)

    detail.to_csv(RAW_INPUT / "all_databases_disease_phenotype_target_rows.csv", index=False, encoding="utf-8-sig")
    summary.to_csv(RAW_INPUT / "all_databases_disease_phenotype_target_summary.csv", index=False, encoding="utf-8-sig")
    context_summary.to_csv(RAW_INPUT / "database_context_target_summary.csv", index=False, encoding="utf-8-sig")
    id_index.to_csv(RAW_INPUT / "database_id_target_index.csv", index=False, encoding="utf-8-sig")
    gene_index.to_csv(RAW_INPUT / "target_gene_index.csv", index=False, encoding="utf-8-sig")

    actual_databases: set[str] = set()
    if not detail.empty:
        actual_databases.update(detail["Database"].astype(str))
    if not snapshot_df.empty:
        actual_databases.update(snapshot_df["Database"].astype(str))
    if not term_df.empty and "source_database" in term_df.columns:
        actual_databases.update(term_df["source_database"].astype(str))
    for database in sorted(actual_databases):
        db_dir = RAW_INPUT / slug(database)
        db_dir.mkdir(parents=True, exist_ok=True)
        db_detail = detail[detail["Database"] == database] if not detail.empty else pd.DataFrame()
        db_context = context_summary[context_summary["Database"] == database] if not context_summary.empty else pd.DataFrame()
        db_id_index = id_index[id_index["Database"] == database] if not id_index.empty else pd.DataFrame()
        db_gene_index = gene_index[gene_index["Database"] == database] if not gene_index.empty else pd.DataFrame()
        db_snapshots = snapshot_df[snapshot_df["Database"] == database] if not snapshot_df.empty else pd.DataFrame()
        db_pages = source_page_df[source_page_df["Database"] == database] if not source_page_df.empty else pd.DataFrame()

        if not db_context.empty:
            db_context.to_csv(db_dir / "context_target_summary.csv", index=False, encoding="utf-8-sig")
        if not db_id_index.empty:
            db_id_index.to_csv(db_dir / "database_id_target_index.csv", index=False, encoding="utf-8-sig")
        if not db_gene_index.empty:
            db_gene_index.to_csv(db_dir / "target_gene_index.csv", index=False, encoding="utf-8-sig")
        if database == "EFO_OLS" and not term_df.empty:
            term_df.to_csv(db_dir / "ontology_term_expansion_index.csv", index=False, encoding="utf-8-sig")

        description = database_description(database)
        lines = [
            f"# {database} raw archive",
            "",
            description,
            "",
            "## Contents",
            "",
            "- `api_snapshots/`: raw JSON API responses, inside each context folder.",
            "- `target_set_rows.csv`: raw disease/phenotype target rows for one context, inside each context folder when this database returns targets.",
            "- `all_context_target_set_rows.csv`: all target rows from this database, when this database returns targets.",
            "- `database_id_target_index.csv`: database record or term IDs mapped to the target genes they contributed.",
            "- `context_target_summary.csv`: row and target counts by disease background, phenotype, and location.",
            "- `target_gene_index.csv`: unique target genes with database IDs and source URLs.",
            "- `source_pages/`: fixed HTML snapshots for source URLs, inside each context folder when source URLs exist.",
        ]
        if database == "EFO_OLS":
            lines.append("- `ontology_term_expansion_index.csv`: ontology terms used for non-hard-coded query expansion; this database does not directly return target genes.")
        lines.extend([
            "",
            "## Counts",
            "",
            f"- Raw target rows: {len(db_detail)}",
            f"- Unique target genes: {db_detail['Gene symbol'].nunique() if not db_detail.empty else 0}",
            f"- Contexts with target rows: {db_detail['context_id'].nunique() if not db_detail.empty else 0}",
            f"- API raw snapshots: {len(db_snapshots)}",
            f"- Source page HTML snapshots: {len(db_pages)}",
            "",
            "## Database ID Semantics",
            "",
            database_id_description(database),
            "",
        ])
        (db_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")

    root_lines = [
        "# Step 04a fixed raw disease/phenotype target archive",
        "",
        "This directory fixes the raw database-derived disease/phenotype target set used by Step 04a.",
        "Rows are classified by database, disease background, phenotype, and location.",
        "",
        "## Main Tables",
        "",
        "- `all_databases_disease_phenotype_target_rows.csv`: combined raw target rows from all target-returning databases.",
        "- `all_databases_disease_phenotype_target_summary.csv`: combined unique-gene summary used as the formal disease/phenotype target set.",
        "- `database_context_target_summary.csv`: target counts by database and context.",
        "- `database_id_target_index.csv`: database record or ontology IDs mapped to target genes.",
        "- `target_gene_index.csv`: unique target genes with database IDs and source URLs.",
        "",
        "## Counts",
        "",
        f"- Combined raw target rows: {len(detail)}",
        f"- Combined unique target genes: {summary['Gene symbol'].nunique() if not summary.empty else 0}",
        f"- API raw snapshots: {len(snapshot_df)}",
        f"- Source page HTML snapshots: {len(source_page_df)}",
        "",
    ]
    (RAW_INPUT / "README.md").write_text("\n".join(root_lines), encoding="utf-8")


def database_description(database: str) -> str:
    descriptions = {
        "OpenTargets": "Open Targets contributes disease-to-target association rows after disease/trait term search.",
        "GWASCatalog": "GWAS Catalog contributes mapped genes from genetic association records returned by trait queries.",
        "QuickGO": "QuickGO contributes human gene annotations for GO terms found from disease/phenotype/location queries.",
        "EFO_OLS": "EFO/OLS contributes ontology term expansion only, so it is used to expand search terms rather than to define target genes directly.",
    }
    return descriptions.get(database, "Registered database archive.")


def database_id_description(database: str) -> str:
    descriptions = {
        "OpenTargets": "`database_record_id` is `OpenTargets:<disease_id>`; `matched_database_term_id` is the EFO/MONDO/HP disease or phenotype identifier used for associated-target retrieval.",
        "GWASCatalog": "`database_record_id` is `GWASCatalog:<association_id>`; `matched_database_term_id` stores the EFO trait ID returned for the association.",
        "QuickGO": "`database_record_id` is `QuickGO:<GO_ID>`; `matched_database_term_id` stores the GO term used for human annotation retrieval.",
        "EFO_OLS": "No target rows are generated. Ontology IDs are stored in `ontology_term_expansion_index.csv` as expanded term IDs.",
    }
    return descriptions.get(database, "`database_record_id` follows the adapter-specific source identifier.")


def fetch_source_page(url: str, database: str, context_id: str) -> dict[str, str]:
    page_dir = RAW_INPUT / slug(database) / slug(context_id, 48) / "source_pages"
    page_dir.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha1(url.encode("utf-8")).hexdigest()[:12]
    path = page_dir / f"source_{digest}.html"
    started = utc_now()
    if database == "GWASCatalog" and "/associations/" in url:
        page_text = (
            "<!doctype html>\n<html><head><meta charset=\"utf-8\">"
            f"<title>GWAS Catalog association source {html.escape(url)}</title></head><body>"
            "<h1>GWAS Catalog association source</h1>"
            f"<p><b>URL:</b> {html.escape(url)}</p>"
            f"<p><b>Recorded at:</b> {html.escape(started)}</p>"
            "<p>The association payload is preserved in the paginated GWAS Catalog API raw snapshots. "
            "This lightweight source pointer avoids re-querying one URL per association row.</p>"
            "</body></html>"
        )
        path.write_text(page_text, encoding="utf-8")
        return {
            "Database": database,
            "context_id": context_id,
            "source_url": url,
            "source_page_snapshot_path": str(path.relative_to(ROOT)),
            "retrieved_at": started,
            "status_code": "local_pointer",
            "content_type": "text/html",
            "ok": "true",
            "final_url": url,
            "error": "",
        }
    status = ""
    content_type = ""
    ok = False
    error = ""
    final_url = url
    for attempt in range(3):
        try:
            request = urllib.request.Request(
                url,
                headers={
                    "Accept": "text/html,application/xhtml+xml,application/json,text/plain;q=0.9,*/*;q=0.8",
                    "User-Agent": "no-bias-pipeline-source-snapshot/1.0",
                },
            )
            with urllib.request.urlopen(request, timeout=60) as response:
                body = response.read()
                status = str(response.status)
                content_type = response.headers.get("content-type", "")
                final_url = response.geturl()
                ok = 200 <= response.status < 300
                error = ""
                break
        except urllib.error.HTTPError as exc:
            body = exc.read()
            status = str(exc.code)
            content_type = exc.headers.get("content-type", "") if exc.headers else ""
            final_url = exc.geturl()
            error = str(exc)
            break
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            body = b""
            error = str(exc)
            if attempt < 2:
                time.sleep(1 + attempt)

    text = body.decode("utf-8", errors="replace")
    if "html" in content_type.lower() and text.strip():
        page_text = text
    else:
        page_text = (
            "<!doctype html>\n<html><head><meta charset=\"utf-8\">"
            f"<title>Source snapshot {html.escape(url)}</title></head><body>"
            f"<h1>Source snapshot</h1><p><b>URL:</b> {html.escape(url)}</p>"
            f"<p><b>Retrieved at:</b> {html.escape(started)}</p>"
            f"<p><b>Status:</b> {html.escape(status)}</p>"
            f"<p><b>Content-Type:</b> {html.escape(content_type)}</p>"
            f"<pre>{html.escape(text)}</pre></body></html>"
        )
    path.write_text(page_text, encoding="utf-8")
    return {
        "Database": database,
        "context_id": context_id,
        "source_url": url,
        "source_page_snapshot_path": str(path.relative_to(ROOT)),
        "retrieved_at": started,
        "status_code": status,
        "content_type": content_type,
        "ok": str(ok),
        "final_url": final_url,
        "error": error,
    }


def write_source_page_snapshots(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty or "source_url" not in detail.columns:
        return pd.DataFrame(columns=[
            "Database", "context_id", "source_url", "source_page_snapshot_path",
            "retrieved_at", "status_code", "content_type", "ok", "final_url", "error",
        ])
    url_rows = (
        detail[["Database", "context_id", "source_url"]]
        .dropna()
        .drop_duplicates()
    )
    records = []
    for _, row in url_rows.iterrows():
        url = str(row["source_url"]).strip()
        if not url:
            continue
        records.append(fetch_source_page(url, str(row["Database"]), str(row["context_id"])))
        time.sleep(0.05)
    return pd.DataFrame(records)


def request_ols_search(query: str, ontology: str, context: dict[str, str], max_terms: int) -> tuple[list[dict[str, Any]], str]:
    params = urllib.parse.urlencode({"q": query, "ontology": ontology, "rows": str(max_terms)})
    url = f"{endpoint('EFO_OLS')}/search?{params}"
    payload, path = http_json(url, {
        "database": "EFO_OLS",
        "context_id": context["context_id"],
        "label": f"{ontology}_{query}",
        "disease_background": context["disease_background"],
        "phenotype": context["phenotype"],
        "location": context["location"],
        "query": query,
    })
    docs = payload.get("response", {}).get("response", {}).get("docs", []) if payload.get("ok") else []
    return docs, path


def request_quickgo_search(query: str, context: dict[str, str], max_terms: int) -> tuple[list[dict[str, Any]], str]:
    all_results: list[dict[str, Any]] = []
    paths: list[str] = []
    page = 1
    while True:
        params = urllib.parse.urlencode({"query": query, "limit": str(max_terms), "page": str(page)})
        url = f"{endpoint('QuickGO')}/ontology/go/search?{params}"
        payload, path = http_json(url, {
            "database": "QuickGO",
            "context_id": context["context_id"],
            "label": f"go_search_{query}_page_{page}",
            "disease_background": context["disease_background"],
            "phenotype": context["phenotype"],
            "location": context["location"],
            "query": query,
            "page": page,
        })
        paths.append(path)
        if not payload.get("ok"):
            break
        response = payload.get("response", {})
        results = response.get("results", [])
        all_results.extend(results)
        page_info = response.get("pageInfo") or {}
        total = int(page_info.get("total") or len(all_results))
        if len(all_results) >= total or not results:
            break
        page += 1
    return all_results, "; ".join(paths)


def request_quickgo_annotations(go_id: str, context: dict[str, str], limit: int) -> tuple[list[dict[str, Any]], str]:
    all_results: list[dict[str, Any]] = []
    paths: list[str] = []
    page = 1
    page_limit = min(limit, 200)
    while True:
        params = urllib.parse.urlencode({"goId": go_id, "taxonId": "9606", "limit": str(page_limit), "page": str(page)})
        url = f"{endpoint('QuickGO')}/annotation/search?{params}"
        payload, path = http_json(url, {
            "database": "QuickGO",
            "context_id": context["context_id"],
            "label": f"go_annotations_{go_id}_page_{page}",
            "disease_background": context["disease_background"],
            "phenotype": context["phenotype"],
            "location": context["location"],
            "query": go_id,
            "page": page,
        })
        paths.append(path)
        if not payload.get("ok"):
            break
        response = payload.get("response", {})
        results = response.get("results", [])
        all_results.extend(results)
        page_info = response.get("pageInfo") or {}
        total = int(page_info.get("total") or len(all_results))
        if len(all_results) >= total or not results:
            break
        page += 1
    return all_results, "; ".join(paths)


def graphql(query: str, variables: dict[str, Any], meta: dict[str, Any]) -> tuple[dict[str, Any], str]:
    body = json.dumps({"query": query, "variables": variables}).encode("utf-8")
    return http_json(
        endpoint("OpenTargets"),
        meta,
        data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
    )


def opentargets_search(query: str, context: dict[str, str], max_hits: int) -> tuple[list[dict[str, Any]], str]:
    gql = """
    query Search($q: String!, $size: Int!) {
      search(queryString: $q, entityNames: ["disease"], page: {index: 0, size: $size}) {
        hits { id name entity }
      }
    }
    """
    payload, path = graphql(gql, {"q": query, "size": max_hits}, {
        "database": "OpenTargets",
        "context_id": context["context_id"],
        "label": f"search_{query}",
        "disease_background": context["disease_background"],
        "phenotype": context["phenotype"],
        "location": context["location"],
        "query": query,
    })
    hits = payload.get("response", {}).get("data", {}).get("search", {}).get("hits", []) if payload.get("ok") else []
    return hits, path


def opentargets_targets(
    disease_id: str,
    disease_name: str,
    context: dict[str, str],
    page_size: int,
    max_pages: int | None = None,
) -> tuple[list[dict[str, Any]], str]:
    gql = """
    query DiseaseTargets($id: String!, $index: Int!, $size: Int!) {
      disease(efoId: $id) {
        id
        name
        associatedTargets(page: {index: $index, size: $size}) {
          count
          rows {
            score
            target { id approvedSymbol approvedName }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    all_rows: list[dict[str, Any]] = []
    paths: list[str] = []
    page_index = 0
    total_count: int | None = None
    while True:
        payload, path = graphql(gql, {"id": disease_id, "index": page_index, "size": page_size}, {
            "database": "OpenTargets",
            "context_id": context["context_id"],
            "label": f"targets_{disease_id}_{disease_name}_page_{page_index}",
            "disease_background": context["disease_background"],
            "phenotype": context["phenotype"],
            "location": context["location"],
            "query": disease_id,
            "page_index": page_index,
        })
        paths.append(path)
        disease = payload.get("response", {}).get("data", {}).get("disease") if payload.get("ok") else None
        associated = disease.get("associatedTargets", {}) if disease else {}
        rows = associated.get("rows", [])
        if total_count is None:
            total_count = int(associated.get("count") or 0)
        all_rows.extend(rows)
        if not rows or (total_count is not None and len(all_rows) >= total_count):
            break
        page_index += 1
        if max_pages is not None and page_index >= max_pages:
            break
    return all_rows, "; ".join(paths)


def gwas_associations(
    query: str,
    context: dict[str, str],
    page_size: int,
    max_pages: int | None = None,
) -> tuple[list[dict[str, Any]], str]:
    all_rows: list[dict[str, Any]] = []
    paths: list[str] = []
    page = 0
    while True:
        params = urllib.parse.urlencode({"efo_trait": query, "size": str(page_size), "page": str(page)})
        url = f"{endpoint('GWASCatalog')}/associations?{params}"
        payload, path = http_json(url, {
            "database": "GWASCatalog",
            "context_id": context["context_id"],
            "label": f"associations_{query}_page_{page}",
            "disease_background": context["disease_background"],
            "phenotype": context["phenotype"],
            "location": context["location"],
            "query": query,
            "page": page,
        })
        paths.append(path)
        if not payload.get("ok"):
            break
        response = payload.get("response", {})
        rows = response.get("_embedded", {}).get("associations", [])
        all_rows.extend(rows)
        page_meta = response.get("page") or {}
        total_pages = int(page_meta.get("totalPages") or page + 1)
        if not rows or page + 1 >= total_pages:
            break
        page += 1
        if max_pages is not None and page >= max_pages:
            break
    return all_rows, "; ".join(paths)


def query_contexts(config: dict[str, Any]) -> list[dict[str, str]]:
    explicit = config.get("contexts") or []
    if explicit:
        contexts = []
        use_pairs = bool(config.get("term_expansion", {}).get("include_pairwise_combinations", True))
        use_triples = bool(config.get("term_expansion", {}).get("include_triple_combinations", True))
        for item in explicit:
            bg = str(item.get("disease_background", "")).strip()
            phenotype = str(item.get("phenotype", "")).strip()
            location = str(item.get("location", "")).strip()
            configured_terms = item.get("query_terms") or []
            if configured_terms:
                terms = {str(term).strip() for term in configured_terms}
            else:
                terms = {bg, phenotype, location}
                if use_pairs:
                    terms.update({
                        f"{bg} {phenotype}",
                        f"{phenotype} {location}",
                        f"{bg} {location}",
                    })
                if use_triples:
                    terms.add(f"{bg} {phenotype} {location}")
            contexts.append({
                "context_id": slug(f"{bg}__{phenotype}__{location}", 140),
                "disease_background": bg,
                "phenotype": phenotype,
                "location": location,
                "query_terms": "||".join(sorted(t for t in terms if t)),
            })
        return contexts

    contexts = []
    backgrounds = config.get("disease_background", [])
    phenotypes = config.get("phenotype", [])
    locations = config.get("location", [])
    use_pairs = bool(config.get("term_expansion", {}).get("include_pairwise_combinations", True))
    use_triples = bool(config.get("term_expansion", {}).get("include_triple_combinations", True))

    for bg in backgrounds:
        for phenotype in phenotypes:
            for location in locations:
                terms = {bg, phenotype, location}
                if use_pairs:
                    terms.update({
                        f"{bg} {phenotype}",
                        f"{phenotype} {location}",
                        f"{bg} {location}",
                    })
                if use_triples:
                    terms.add(f"{bg} {phenotype} {location}")
                contexts.append({
                    "context_id": slug(f"{bg}__{phenotype}__{location}", 140),
                    "disease_background": bg,
                    "phenotype": phenotype,
                    "location": location,
                    "query_terms": "||".join(sorted(t for t in terms if t)),
                })
    return contexts


def add_row(rows: list[dict[str, Any]], **kwargs: Any) -> None:
    symbol = str(kwargs.get("Gene symbol", "")).upper().strip()
    if not symbol or symbol in {"NAN", "NONE", "NA", "NULL"}:
        return
    kwargs["Gene symbol"] = symbol
    rows.append(kwargs)


def run() -> None:
    if SNAPSHOT_DIR.exists():
        shutil.rmtree(SNAPSHOT_DIR)
    SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
    for path in LEGACY_OUTPUTS:
        if path.exists():
            if path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()

    config = read_json(CONFIG_PATH)
    registry = read_registry(REGISTRY_PATH)
    configure_api_endpoints(registry)
    term_policy = read_term_policy(TERM_POLICY_PATH)
    opentargets_allowed_terms = allowed_terms_for_database(term_policy, "OpenTargets")
    opentargets_label_by_id = (
        term_policy[
            (term_policy["Database"].astype(str) == "OpenTargets")
            & (term_policy["formal_use"].astype(str).str.lower() == "true")
        ]
        .drop_duplicates("matched_database_term_id")
        .set_index("matched_database_term_id")["term_label"]
        .to_dict()
    )
    enabled = set(registry.loc[registry["enabled"].str.lower() == "true", "database"])
    retrieval = config.get("retrieval", {})
    max_ontology = int(config.get("term_expansion", {}).get("max_ontology_terms_per_query", 5))
    min_ot_score = float(retrieval.get("open_targets_min_association_score", 0.05))
    ot_page_size = int(retrieval.get("open_targets_targets_page_size", retrieval.get("open_targets_max_targets_per_disease", 200)))
    ot_max_pages = retrieval.get("open_targets_max_target_pages")
    ot_max_pages = int(ot_max_pages) if ot_max_pages not in (None, "", 0, "0") else None
    gwas_page_size = int(retrieval.get("gwas_catalog_page_size", retrieval.get("gwas_catalog_max_associations_per_query", 200)))
    gwas_max_pages = retrieval.get("gwas_catalog_max_pages")
    gwas_max_pages = int(gwas_max_pages) if gwas_max_pages not in (None, "", 0, "0") else None

    rows: list[dict[str, Any]] = []
    term_rows: list[dict[str, Any]] = []
    snapshot_rows: list[dict[str, Any]] = []
    seen_ot_diseases: set[tuple[str, str]] = set()
    seen_go_terms: set[tuple[str, str]] = set()
    seen_gwas_queries: set[tuple[str, str]] = set()

    for context in query_contexts(config):
        query_terms = context["query_terms"].split("||")
        for query in query_terms:
            if "EFO_OLS" in enabled:
                for ontology in config.get("term_expansion", {}).get("ontology_searches", ["efo", "mondo"]):
                    docs, snap = request_ols_search(query, ontology, context, max_ontology)
                    snapshot_rows.append(snapshot_manifest_row("EFO_OLS", context, query, snap))
                    for doc in docs:
                        term_rows.append({
                            **context_fields(context),
                            "source_database": "EFO_OLS",
                            "query_string": query,
                            "expanded_term_id": doc.get("obo_id") or doc.get("short_form"),
                            "expanded_term_label": doc.get("label"),
                            "expanded_term_iri": doc.get("iri"),
                            "ontology": ontology,
                            "snapshot_path": snap,
                        })

            if "OpenTargets" in enabled:
                disease_hits, search_snap = opentargets_search(
                    query,
                    context,
                    int(retrieval.get("open_targets_max_disease_hits_per_query", 5)),
                )
                snapshot_rows.append(snapshot_manifest_row("OpenTargets", context, query, search_snap))
                for hit in disease_hits:
                    hit_id = str(hit.get("id", ""))
                    if opentargets_allowed_terms and hit_id not in opentargets_allowed_terms:
                        continue
                    disease_key = (context["context_id"], hit.get("id", ""))
                    if disease_key in seen_ot_diseases:
                        continue
                    seen_ot_diseases.add(disease_key)
                    target_rows, target_snap = opentargets_targets(
                        hit.get("id", ""),
                        hit.get("name", ""),
                        context,
                        ot_page_size,
                        ot_max_pages,
                    )
                    snapshot_rows.append(snapshot_manifest_row("OpenTargets", context, hit.get("id", ""), target_snap))
                    for item in target_rows:
                        score = float(item.get("score") or 0)
                        if score < min_ot_score:
                            continue
                        target = item.get("target") or {}
                        add_row(rows, **{
                            **context_fields(context),
                            "Database": "OpenTargets",
                            "Gene symbol": target.get("approvedSymbol", ""),
                            "target_id": target.get("id", ""),
                            "target_name": target.get("approvedName", ""),
                            "query_string": query,
                            "matched_database_term_id": hit.get("id", ""),
                            "matched_database_term_label": hit.get("name", ""),
                            "score": score,
                            "evidence_level": "database_target_disease_association",
                            "evidence_detail": json.dumps(item.get("datatypeScores", []), ensure_ascii=False),
                            "supporting_ref_nos": f"OpenTargets:{hit.get('id', '')}",
                            "observed_endpoints": f"{context['disease_background']} / {context['phenotype']} / {context['location']}",
                            "source_url": f"https://platform.opentargets.org/disease/{hit.get('id', '')}",
                            "snapshot_path": target_snap,
                        })

            if "GWASCatalog" in enabled:
                gwas_key = (context["context_id"], query.lower())
                if gwas_key not in seen_gwas_queries:
                    seen_gwas_queries.add(gwas_key)
                    associations, gwas_snap = gwas_associations(
                        query,
                        context,
                        gwas_page_size,
                        gwas_max_pages,
                    )
                    snapshot_rows.append(snapshot_manifest_row("GWASCatalog", context, query, gwas_snap))
                    for assoc in associations:
                        mapped = assoc.get("mapped_genes") or []
                        if isinstance(mapped, str):
                            mapped = [mapped]
                        for gene in mapped:
                            add_row(rows, **{
                                **context_fields(context),
                                "Database": "GWASCatalog",
                                "Gene symbol": gene,
                                "target_id": "",
                                "target_name": "",
                                "query_string": query,
                                "matched_database_term_id": "; ".join(t.get("efo_id", "") for t in assoc.get("efo_traits", [])),
                                "matched_database_term_label": "; ".join(t.get("efo_trait", "") for t in assoc.get("efo_traits", [])),
                                "score": assoc.get("p_value", ""),
                                "evidence_level": "database_genetic_association",
                                "evidence_detail": f"association_id={assoc.get('association_id', '')}; pubmed_id={assoc.get('pubmed_id', '')}; reported_trait={'; '.join(assoc.get('reported_trait', []))}",
                                "supporting_ref_nos": f"GWASCatalog:{assoc.get('association_id', '')}",
                                "observed_endpoints": f"{context['disease_background']} / {context['phenotype']} / {context['location']}",
                                "source_url": f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations/{assoc.get('association_id', '')}",
                                "snapshot_path": gwas_snap,
                            })

            if "QuickGO" in enabled:
                go_terms, go_search_snap = request_quickgo_search(
                    query,
                    context,
                    int(retrieval.get("quickgo_max_go_terms_per_query", 8)),
                )
                snapshot_rows.append(snapshot_manifest_row("QuickGO", context, query, go_search_snap))
                for go_term in go_terms:
                    go_id = go_term.get("id", "")
                    if not go_id:
                        continue
                    term_key = (context["context_id"], go_id)
                    if term_key in seen_go_terms:
                        continue
                    seen_go_terms.add(term_key)
                    annotations, anno_snap = request_quickgo_annotations(
                        go_id,
                        context,
                        int(retrieval.get("quickgo_max_annotations_per_go_term", 300)),
                    )
                    snapshot_rows.append(snapshot_manifest_row("QuickGO", context, go_id, anno_snap))
                    for anno in annotations:
                        add_row(rows, **{
                            **context_fields(context),
                            "Database": "QuickGO",
                            "Gene symbol": anno.get("symbol", ""),
                            "target_id": anno.get("geneProductId", ""),
                            "target_name": "",
                            "query_string": query,
                            "matched_database_term_id": go_id,
                            "matched_database_term_label": go_term.get("name", ""),
                            "score": "",
                            "evidence_level": "database_go_annotation",
                            "evidence_detail": f"goEvidence={anno.get('goEvidence', '')}; evidenceCode={anno.get('evidenceCode', '')}; reference={anno.get('reference', '')}",
                            "supporting_ref_nos": f"QuickGO:{go_id}",
                            "observed_endpoints": f"{context['disease_background']} / {context['phenotype']} / {context['location']}",
                            "source_url": f"https://www.ebi.ac.uk/QuickGO/term/{go_id}",
                            "snapshot_path": anno_snap,
                        })

            time.sleep(0.05)

        if "OpenTargets" in enabled:
            for disease_id in sorted(opentargets_allowed_terms):
                disease_key = (context["context_id"], disease_id)
                if disease_key in seen_ot_diseases:
                    continue
                seen_ot_diseases.add(disease_key)
                disease_name = str(opentargets_label_by_id.get(disease_id, disease_id))
                target_rows, target_snap = opentargets_targets(
                    disease_id,
                    disease_name,
                    context,
                    ot_page_size,
                    ot_max_pages,
                )
                snapshot_rows.append(snapshot_manifest_row("OpenTargets", context, disease_id, target_snap))
                for item in target_rows:
                    score = float(item.get("score") or 0)
                    if score < min_ot_score:
                        continue
                    target = item.get("target") or {}
                    add_row(rows, **{
                        **context_fields(context),
                        "Database": "OpenTargets",
                        "Gene symbol": target.get("approvedSymbol", ""),
                        "target_id": target.get("id", ""),
                        "target_name": target.get("approvedName", ""),
                        "query_string": "matched_term_policy",
                        "matched_database_term_id": disease_id,
                        "matched_database_term_label": disease_name,
                        "score": score,
                        "evidence_level": "database_target_disease_association",
                        "evidence_detail": json.dumps(item.get("datatypeScores", []), ensure_ascii=False),
                        "supporting_ref_nos": f"OpenTargets:{disease_id}",
                        "observed_endpoints": f"{context['disease_background']} / {context['phenotype']} / {context['location']}",
                        "source_url": f"https://platform.opentargets.org/disease/{disease_id}",
                        "snapshot_path": target_snap,
                    })

    detail = pd.DataFrame(rows)
    if detail.empty:
        detail = empty_detail_frame()
    else:
        detail = detail.drop_duplicates(
            ["Database", "Gene symbol", "disease_background", "phenotype", "location", "matched_database_term_id"]
        ).sort_values(["Database", "Gene symbol", "disease_background", "phenotype", "location"])

    source_page_df = write_source_page_snapshots(detail)
    if not source_page_df.empty and not detail.empty:
        detail = detail.merge(
            source_page_df[["Database", "context_id", "source_url", "source_page_snapshot_path"]],
            on=["Database", "context_id", "source_url"],
            how="left",
        )
    elif "source_page_snapshot_path" not in detail.columns:
        detail["source_page_snapshot_path"] = ""

    write_target_set_archives(detail)
    raw_summary = summarize_targets(detail)
    term_df = pd.DataFrame(term_rows).drop_duplicates() if term_rows else pd.DataFrame()
    snapshot_df = pd.DataFrame(snapshot_rows).drop_duplicates() if snapshot_rows else pd.DataFrame()
    registry_out = registry.copy()
    registry_out["retrieval_status"] = registry_out["enabled"].str.lower().map(lambda x: "enabled" if x == "true" else "registered_not_enabled")
    reviewed_detail, retained_detail, rejected_detail, term_review_df = apply_term_review(detail, term_policy, config)
    summary = summarize_targets(retained_detail)
    confidence_df = (
        summary[["Gene symbol", "target_confidence", "target_confidence_reason", "supporting_formal_databases", "Database", "database_row_count"]].copy()
        if not summary.empty
        else pd.DataFrame(columns=["Gene symbol", "target_confidence", "target_confidence_reason", "supporting_formal_databases", "Database", "database_row_count"])
    )
    write_raw_archive_indexes(detail, raw_summary, term_df, snapshot_df, source_page_df, registry_out)

    detail.to_csv(OUT / "no_bias_disease_context_database_rows.csv", index=False, encoding="utf-8-sig")
    reviewed_detail.to_csv(OUT / "reviewed_disease_context_database_rows.csv", index=False, encoding="utf-8-sig")
    retained_detail.to_csv(OUT / "accepted_disease_context_database_rows.csv", index=False, encoding="utf-8-sig")
    rejected_detail.to_csv(OUT / "rejected_disease_context_database_rows.csv", index=False, encoding="utf-8-sig")
    retained_detail.to_csv(OUT / "no_bias_disease_context_target_details.csv", index=False, encoding="utf-8-sig")
    summary.to_csv(OUT / "accepted_disease_context_targets.csv", index=False, encoding="utf-8-sig")
    formal_target_path, formal_target_locked = write_csv_with_fallback(summary, OUT / "no_bias_disease_context_targets.csv")
    term_review_df.to_csv(OUT / "matched_term_review.csv", index=False, encoding="utf-8-sig")
    confidence_df.to_csv(OUT / "target_confidence_tiers.csv", index=False, encoding="utf-8-sig")
    term_df.to_csv(OUT / "term_expansion_results.csv", index=False, encoding="utf-8-sig")
    snapshot_df.to_csv(OUT / "source_snapshot_manifest.csv", index=False, encoding="utf-8-sig")
    source_page_df.to_csv(OUT / "source_page_snapshot_manifest.csv", index=False, encoding="utf-8-sig")
    registry_out.to_csv(OUT / "database_registry_runtime.csv", index=False, encoding="utf-8-sig")

    with pd.ExcelWriter(OUT / "no_bias_disease_context_targets.xlsx", engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="database_target_summary", index=False)
        retained_detail.to_excel(writer, sheet_name="accepted_target_rows", index=False)
        rejected_detail.to_excel(writer, sheet_name="rejected_target_rows", index=False)
        term_review_df.to_excel(writer, sheet_name="matched_term_review", index=False)
        confidence_df.to_excel(writer, sheet_name="target_confidence", index=False)
        detail.to_excel(writer, sheet_name="database_raw_rows", index=False)
        term_df.to_excel(writer, sheet_name="term_expansion", index=False)
        snapshot_df.to_excel(writer, sheet_name="source_snapshots", index=False)
        source_page_df.to_excel(writer, sheet_name="source_page_snapshots", index=False)
        registry_out.to_excel(writer, sheet_name="database_registry", index=False)

    meta = {
        "query_id": config.get("query_id"),
        "enabled_databases": sorted(enabled),
        "database_raw_rows": int(len(detail)),
        "raw_database_target_genes": int(detail["Gene symbol"].nunique()) if not detail.empty else 0,
        "accepted_database_rows": int(len(retained_detail)),
        "rejected_database_rows": int(len(rejected_detail)),
        "database_target_genes": int(summary["Gene symbol"].nunique()) if not summary.empty else 0,
        "high_confidence_target_genes": int((summary["target_confidence"] == "high_confidence").sum()) if not summary.empty and "target_confidence" in summary.columns else 0,
        "medium_confidence_target_genes": int((summary["target_confidence"] == "medium_confidence").sum()) if not summary.empty and "target_confidence" in summary.columns else 0,
        "term_expansion_rows": int(len(term_df)),
        "source_snapshots": int(len(snapshot_df)),
        "source_page_snapshots": int(len(source_page_df)),
        "literature_sources_used": 0,
        "transcriptome_used_in_step4": False,
    }
    if formal_target_locked:
        meta["formal_target_file_pending_replace"] = (
            "no_bias_disease_context_targets.csv is locked by another process; "
            f"strict table was written to {formal_target_path.name}"
        )
    (OUT / "step4_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    (OUT / "step04a_summary.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step4_disease_context_report.md").write_text(render_report(meta, registry_out, summary), encoding="utf-8")
    print(json.dumps(meta, ensure_ascii=False, indent=2))


def context_fields(context: dict[str, str]) -> dict[str, str]:
    return {
        "disease_background": context["disease_background"],
        "phenotype": context["phenotype"],
        "location": context["location"],
        "context_id": context["context_id"],
    }


def snapshot_manifest_row(database: str, context: dict[str, str], query: str, path: str) -> dict[str, str]:
    return {
        "Database": database,
        "disease_background": context["disease_background"],
        "phenotype": context["phenotype"],
        "location": context["location"],
        "query_string": query,
        "snapshot_path": path,
        "retrieved_at": utc_now(),
    }


def empty_detail_frame() -> pd.DataFrame:
    return pd.DataFrame(columns=[
        "Database", "Gene symbol", "target_id", "target_name", "disease_background",
        "phenotype", "location", "context_id", "query_string",
        "matched_database_term_id", "matched_database_term_label", "score",
        "evidence_level", "evidence_detail", "supporting_ref_nos",
        "observed_endpoints", "source_url", "snapshot_path", "source_page_snapshot_path",
    ])


def summarize_targets(detail: pd.DataFrame) -> pd.DataFrame:
    if detail.empty:
        return pd.DataFrame(columns=[
            "Gene symbol", "Database", "supporting_ref_nos", "evidence_level",
            "observed_endpoints", "disease_background", "phenotype", "location",
            "matched_database_terms", "source_urls", "snapshot_paths",
            "source_page_snapshot_paths", "target_confidence",
            "target_confidence_reason", "supporting_formal_databases",
        ])
    records = []
    for gene, sub in detail.groupby("Gene symbol", sort=True):
        records.append({
            "Gene symbol": gene,
            "Database": "; ".join(sorted(set(sub["Database"].astype(str)))),
            "supporting_ref_nos": "; ".join(sorted(set(sub["supporting_ref_nos"].astype(str)))),
            "evidence_level": "; ".join(sorted(set(sub["evidence_level"].astype(str)))),
            "observed_endpoints": "; ".join(sorted(set(sub["observed_endpoints"].astype(str)))),
            "disease_background": "; ".join(sorted(set(sub["disease_background"].astype(str)))),
            "phenotype": "; ".join(sorted(set(sub["phenotype"].astype(str)))),
            "location": "; ".join(sorted(set(sub["location"].astype(str)))),
            "matched_database_terms": "; ".join(sorted(set(sub["matched_database_term_id"].astype(str) + ":" + sub["matched_database_term_label"].astype(str)))),
            "source_urls": "; ".join(sorted(set(sub["source_url"].astype(str)))),
            "snapshot_paths": "; ".join(sorted(set(sub["snapshot_path"].astype(str)))),
            "source_page_snapshot_paths": "; ".join(sorted(set(sub["source_page_snapshot_path"].fillna("").astype(str)))) if "source_page_snapshot_path" in sub.columns else "",
            "target_confidence": "; ".join(sorted(set(sub["target_confidence"].fillna("").astype(str)) - {""})) if "target_confidence" in sub.columns else "",
            "target_confidence_reason": "; ".join(sorted(set(sub["target_confidence_reason"].fillna("").astype(str)) - {""})) if "target_confidence_reason" in sub.columns else "",
            "supporting_formal_databases": max([int(x) for x in sub["supporting_formal_databases"].fillna(0).astype(int)]) if "supporting_formal_databases" in sub.columns and not sub.empty else 0,
            "database_row_count": int(len(sub)),
        })
    return pd.DataFrame(records).sort_values(["database_row_count", "Gene symbol"], ascending=[False, True])


def md_table(df: pd.DataFrame, max_rows: int = 20) -> str:
    if df.empty:
        return "None"
    text_df = df.head(max_rows).fillna("").astype(str)
    cols = list(text_df.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in text_df.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def render_report(meta: dict[str, Any], registry: pd.DataFrame, summary: pd.DataFrame) -> str:
    db_counts = (
        pd.read_csv(OUT / "no_bias_disease_context_database_rows.csv")
        .groupby("Database")["Gene symbol"].nunique()
        .reset_index(name="unique_genes")
        if (OUT / "no_bias_disease_context_database_rows.csv").exists() and meta["database_raw_rows"]
        else pd.DataFrame()
    )
    preview = summary[["Gene symbol", "Database", "evidence_level", "database_row_count"]].head(30) if not summary.empty else summary
    lines = [
        "# Step 04a database-only disease/context target report",
        "",
        f"Generated at: {utc_now()}",
        "",
        "## Scope",
        "",
        "Step 04a uses database retrieval only. Literature records are not used as target evidence in this step.",
        "Input search dimensions are disease background, phenotype, and location.",
        "",
        "## Summary",
        "",
        md_table(pd.DataFrame([
            {"Metric": "Enabled databases", "Value": ', '.join(meta["enabled_databases"])},
            {"Metric": "Database raw rows", "Value": meta["database_raw_rows"]},
            {"Metric": "Raw database target genes", "Value": meta.get("raw_database_target_genes", "")},
            {"Metric": "Accepted high/medium rows", "Value": meta.get("accepted_database_rows", "")},
            {"Metric": "Rejected raw rows", "Value": meta.get("rejected_database_rows", "")},
            {"Metric": "Formal high/medium target genes", "Value": meta["database_target_genes"]},
            {"Metric": "High-confidence target genes", "Value": meta.get("high_confidence_target_genes", "")},
            {"Metric": "Medium-confidence target genes", "Value": meta.get("medium_confidence_target_genes", "")},
            {"Metric": "Term expansion rows", "Value": meta["term_expansion_rows"]},
            {"Metric": "API raw snapshots", "Value": meta["source_snapshots"]},
            {"Metric": "Source page HTML snapshots", "Value": meta["source_page_snapshots"]},
            {"Metric": "Literature sources used", "Value": meta["literature_sources_used"]},
            {"Metric": "Transcriptome used in Step 04a", "Value": meta["transcriptome_used_in_step4"]},
        ])),
        "",
        "## Database Gene Counts",
        "",
        md_table(db_counts),
        "",
        "## Target Preview",
        "",
        md_table(preview),
        "",
        "## Registry",
        "",
        md_table(registry[["database", "enabled", "adapter", "scope", "reason"]], max_rows=50),
        "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    run()
