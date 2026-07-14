#!/usr/bin/env python3
"""Map significant processed metabolite signals to enzyme/transporter genes.

The mapping is deliberately policy-driven: metabolite names, canonical aliases,
gene mappings, and Step04 inclusion decisions live in
`01_inputs/metabolite_gene_mapping_policy.csv`, not in code.
"""

from __future__ import annotations

import json
import re
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[3]
STEP = ROOT / "no_bias_pipeline" / "04_disease_context"
INPUT = STEP / "01_inputs"
OUT = STEP / "04_outputs" / "processed_omics_rebuild" / "metabolite_gene_mapping"
REPORT = STEP / "06_report"
DIFF = STEP / "04_outputs" / "processed_omics_rebuild" / "metabolomics" / "ST001637_differential_metabolites_all.csv"
POLICY = INPUT / "metabolite_gene_mapping_policy.csv"

PADJ_THRESHOLD = 0.05
ABS_LOG2FC_THRESHOLD = 0.25


def ensure_dirs() -> None:
    (OUT / "cache").mkdir(parents=True, exist_ok=True)
    REPORT.mkdir(parents=True, exist_ok=True)


def safe_name(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")[:120]


def cached_get_text(url: str, cache_key: str, timeout: int = 30) -> dict[str, Any]:
    path = OUT / "cache" / f"{safe_name(cache_key)}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    payload: dict[str, Any] = {"url": url, "ok": False, "status_code": None, "text": "", "error": ""}
    try:
        response = requests.get(url, timeout=timeout, headers={"User-Agent": "PAL-PCA-Step04/1.0"})
        payload.update({"ok": response.ok, "status_code": response.status_code, "text": response.text[:200000]})
    except Exception as exc:  # network access can be intermittent; the policy remains deterministic.
        payload["error"] = repr(exc)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    time.sleep(0.2)
    return payload


def pubchem_cids(query: str) -> str:
    if not str(query).strip():
        return ""
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{requests.utils.quote(query)}/cids/TXT"
    payload = cached_get_text(url, f"pubchem_{query}")
    if not payload.get("ok"):
        return ""
    cids = [line.strip() for line in payload.get("text", "").splitlines() if line.strip().isdigit()]
    return ";".join(cids[:5])


def kegg_find(query: str) -> str:
    if not str(query).strip():
        return ""
    url = f"https://rest.kegg.jp/find/compound/{requests.utils.quote(query)}"
    payload = cached_get_text(url, f"kegg_find_{query}")
    if not payload.get("ok"):
        return ""
    ids = []
    for line in payload.get("text", "").splitlines():
        if "\t" not in line:
            continue
        ids.append(line.split("\t", 1)[0])
    return ";".join(ids[:10])


def kegg_enzymes(kegg_compound_ids: str) -> str:
    ids = [token.strip() for token in str(kegg_compound_ids).split(";") if token.strip()]
    enzymes: list[str] = []
    for cid in ids:
        url = f"https://rest.kegg.jp/link/enzyme/{cid}"
        payload = cached_get_text(url, f"kegg_link_enzyme_{cid}")
        if not payload.get("ok"):
            continue
        for line in payload.get("text", "").splitlines():
            parts = line.split("\t")
            if len(parts) == 2:
                enzymes.append(parts[1].replace("ec:", ""))
    return ";".join(sorted(set(enzymes)))


def hmdb_probe(query: str) -> str:
    if not str(query).strip():
        return "not_queried"
    url = "https://hmdb.ca/unearth/q"
    params = {
        "query": query,
        "category": "metabolites",
        "format": "json",
        "per_page": "5",
    }
    cache_key = "hmdb_" + query
    path = OUT / "cache" / f"{safe_name(cache_key)}.json"
    if path.exists():
        payload = json.loads(path.read_text(encoding="utf-8"))
    else:
        payload = {"url": url, "params": params, "ok": False, "status_code": None, "error": ""}
        try:
            response = requests.get(url, params=params, timeout=30, headers={"User-Agent": "PAL-PCA-Step04/1.0"})
            payload.update({"ok": response.ok, "status_code": response.status_code, "text": response.text[:10000]})
        except Exception as exc:
            payload["error"] = repr(exc)
        path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    if payload.get("ok"):
        return "queried_ok"
    if payload.get("status_code"):
        return f"query_failed_status_{payload.get('status_code')}"
    return "query_failed_network"


def load_significant_metabolites() -> pd.DataFrame:
    df = pd.read_csv(DIFF)
    df["padj"] = pd.to_numeric(df["padj"], errors="coerce")
    df["log2FC"] = pd.to_numeric(df["log2FC"], errors="coerce")
    keep = (
        df["padj"].le(PADJ_THRESHOLD)
        & df["log2FC"].abs().ge(ABS_LOG2FC_THRESHOLD)
        & df["direction"].ne("not_significant")
    )
    return df.loc[keep].copy()


def match_policy(significant: pd.DataFrame, policy: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for _, metabolite in significant.iterrows():
        feature = str(metabolite["feature_id"])
        matched = False
        for _, rule in policy.iterrows():
            pattern = str(rule["metabolite_name_regex"])
            if not re.search(pattern, feature, flags=re.IGNORECASE):
                continue
            matched = True
            row = {**metabolite.to_dict(), **{f"policy_{k}": v for k, v in rule.to_dict().items()}}
            rows.append(row)
        if not matched:
            rows.append({
                **metabolite.to_dict(),
                "policy_metabolite_name_regex": "",
                "policy_canonical_metabolite": feature,
                "policy_metabolite_class": "unmapped",
                "policy_pubchem_query": feature,
                "policy_kegg_compound_ids": "",
                "policy_hmdb_ids": "",
                "policy_external_ids": "",
                "policy_mapped_gene": "",
                "policy_gene_role": "",
                "policy_mapping_basis": "No policy row matched this significant metabolite.",
                "policy_mapping_confidence": "unmapped",
                "policy_enter_step04_gene_prioritization": "false",
                "policy_decision_reason": "Not eligible until a reviewed metabolite-to-gene mapping policy row is added.",
            })
    return pd.DataFrame(rows)


def add_identifier_audit(df: pd.DataFrame) -> pd.DataFrame:
    audit = df.copy()
    for query in sorted(set(audit["policy_pubchem_query"].fillna("").astype(str))):
        if query:
            pubchem_cids(query)
            kegg_find(query)
            hmdb_probe(query)
    audit["pubchem_cids_from_query"] = audit["policy_pubchem_query"].map(pubchem_cids)
    audit["kegg_find_hits_from_query"] = audit["policy_pubchem_query"].map(kegg_find)
    audit["kegg_enzymes_from_policy_compound"] = audit["policy_kegg_compound_ids"].map(kegg_enzymes)
    audit["hmdb_query_status"] = audit["policy_pubchem_query"].map(hmdb_probe)
    return audit


def build_prioritization_rows(mapping: pd.DataFrame) -> pd.DataFrame:
    eligible = mapping[
        mapping["policy_enter_step04_gene_prioritization"].astype(str).str.lower().eq("true")
        & mapping["policy_mapped_gene"].fillna("").astype(str).ne("")
    ].copy()
    if eligible.empty:
        return pd.DataFrame(columns=[
            "gene", "log2FC", "padj", "metabolite", "analysis_id", "analysis_label",
            "metabolite_direction", "canonical_metabolite", "metabolite_class",
            "gene_role", "mapping_confidence", "mapping_basis", "decision_reason",
            "source_database_ids", "pubchem_cids_from_query", "kegg_find_hits_from_query",
            "kegg_enzymes_from_policy_compound", "hmdb_query_status",
        ])
    rows = pd.DataFrame({
        "gene": eligible["policy_mapped_gene"].astype(str).str.upper(),
        "log2FC": eligible["log2FC"],
        "padj": eligible["padj"],
        "metabolite": eligible["feature_id"],
        "analysis_id": eligible["analysis_id"],
        "analysis_label": eligible["analysis_label"],
        "metabolite_direction": eligible["direction"],
        "canonical_metabolite": eligible["policy_canonical_metabolite"],
        "metabolite_class": eligible["policy_metabolite_class"],
        "gene_role": eligible["policy_gene_role"],
        "mapping_confidence": eligible["policy_mapping_confidence"],
        "mapping_basis": eligible["policy_mapping_basis"],
        "decision_reason": eligible["policy_decision_reason"],
        "source_database_ids": (
            eligible["policy_kegg_compound_ids"].fillna("").astype(str)
            + "; "
            + eligible["policy_hmdb_ids"].fillna("").astype(str)
            + "; "
            + eligible["policy_external_ids"].fillna("").astype(str)
        ).str.strip("; "),
        "pubchem_cids_from_query": eligible["pubchem_cids_from_query"],
        "kegg_find_hits_from_query": eligible["kegg_find_hits_from_query"],
        "kegg_enzymes_from_policy_compound": eligible["kegg_enzymes_from_policy_compound"],
        "hmdb_query_status": eligible["hmdb_query_status"],
    })
    return rows.drop_duplicates(["gene", "metabolite", "analysis_id"]).sort_values(["metabolite", "gene"])


def md_table(df: pd.DataFrame, max_rows: int = 30) -> str:
    if df.empty:
        return "None"
    show = df.head(max_rows).fillna("").astype(str)
    cols = list(show.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in show.iterrows():
        lines.append("| " + " | ".join(row[col].replace("|", "/").replace("\n", "<br>") for col in cols) + " |")
    return "\n".join(lines)


def write_report(significant: pd.DataFrame, mapping: pd.DataFrame, prioritization: pd.DataFrame) -> None:
    summary = pd.DataFrame([{
        "significant_metabolites": int(significant["feature_id"].nunique()),
        "mapping_rows": int(len(mapping)),
        "eligible_gene_rows": int(len(prioritization)),
        "eligible_genes": int(prioritization["gene"].nunique()) if not prioritization.empty else 0,
        "deferred_mapping_rows": int((mapping["policy_enter_step04_gene_prioritization"].astype(str).str.lower() != "true").sum()),
    }])
    summary.to_csv(OUT / "ST001637_metabolite_gene_mapping_summary.csv", index=False, encoding="utf-8-sig")
    lines = [
        "# Step04 metabolite-to-gene mapping report",
        "",
        "This report maps significant ST001637 metabolite signals to enzyme/transporter genes using a reviewed policy table.",
        "Only rows with `enter_step04_gene_prioritization=true` are exported as gene-level Step04 candidates.",
        "",
        "## Summary",
        "",
        md_table(summary),
        "",
        "## Eligible Gene-Level Rows",
        "",
        md_table(prioritization[[
            "gene", "metabolite", "canonical_metabolite", "gene_role",
            "mapping_confidence", "log2FC", "padj",
        ]] if not prioritization.empty else prioritization),
        "",
        "## Deferred or Unmapped Rows",
        "",
        md_table(mapping.loc[
            mapping["policy_enter_step04_gene_prioritization"].astype(str).str.lower() != "true",
            [
                "feature_id", "policy_canonical_metabolite", "policy_mapped_gene",
                "policy_mapping_confidence", "policy_decision_reason",
            ],
        ]),
        "",
        "## Output Files",
        "",
        "- `04_outputs/processed_omics_rebuild/metabolite_gene_mapping/ST001637_metabolite_gene_mapping_all.csv`",
        "- `04_outputs/processed_omics_rebuild/metabolite_gene_mapping/ST001637_metabolite_gene_prioritization_rows.csv`",
        "- `04_outputs/processed_omics_rebuild/metabolite_gene_mapping/ST001637_metabolite_gene_mapping_summary.csv`",
    ]
    (REPORT / "step4_metabolite_gene_mapping_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    ensure_dirs()
    significant = load_significant_metabolites()
    policy = pd.read_csv(POLICY, dtype=str).fillna("")
    mapping = match_policy(significant, policy)
    mapping = add_identifier_audit(mapping)
    prioritization = build_prioritization_rows(mapping)

    significant.to_csv(OUT / "ST001637_significant_metabolites_for_mapping.csv", index=False, encoding="utf-8-sig")
    mapping.to_csv(OUT / "ST001637_metabolite_gene_mapping_all.csv", index=False, encoding="utf-8-sig")
    prioritization.to_csv(OUT / "ST001637_metabolite_gene_prioritization_rows.csv", index=False, encoding="utf-8-sig")
    write_report(significant, mapping, prioritization)
    print(json.dumps({
        "significant_metabolites": int(significant["feature_id"].nunique()),
        "mapping_rows": int(len(mapping)),
        "eligible_gene_rows": int(len(prioritization)),
        "eligible_genes": int(prioritization["gene"].nunique()) if not prioritization.empty else 0,
        "output": str(OUT / "ST001637_metabolite_gene_prioritization_rows.csv"),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
