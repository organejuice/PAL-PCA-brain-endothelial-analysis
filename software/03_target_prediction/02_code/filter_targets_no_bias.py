#!/usr/bin/env python3
from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


STEP_INPUTS = get_step_inputs("03", project_root=PROJECT)
OUT = ROOT / "03_target_prediction" / "04_outputs"
RAW = OUT / "raw"
INPUT_RAW = ROOT / "03_target_prediction" / "01_inputs" / "raw_platform_exports"
REPORT = ROOT / "03_target_prediction" / "06_report"
for p in [OUT, RAW, INPUT_RAW, REPORT]:
    p.mkdir(parents=True, exist_ok=True)

KEEP_COLS = [
    "Compound",
    "Target symbol",
    "UniProt IDs",
    "Sources",
    "Species",
    "max_n_platforms",
    "Evidence types",
    "Evidence_strength",
    "Retention tier",
    "SEA_axis_rescue",
    "SEA_pass_full_threshold",
    "BindingDB is censored",
    "Best activity nM",
    "Rows merged",
    "no_bias_reason",
]

MANUAL_EXPORT_GUIDE = ROOT / "03_target_prediction" / "01_inputs" / "manual_prediction_exports.md"
SWISS_REQUIRED_COLUMNS = {
    "Target",
    "Common name",
    "Uniprot ID",
    "ChEMBL ID",
    "Probability*",
}
SEA_REQUIRED_COLUMNS = {
    "Target ID",
    "P-Value",
    "Max Tc",
    "Name",
    "Description",
    "Query Smiles",
}


def truthy(value) -> bool:
    return str(value).strip().lower() in {"true", "yes", "1"}


def no_bias_keep(row: pd.Series) -> tuple[bool, str]:
    if truthy(row.get("SEA_axis_rescue", "")):
        return False, "Excluded: SEA_axis_rescue is not allowed in no-bias workflow."
    if str(row.get("Evidence_strength", "")).startswith("E"):
        return False, "Excluded: SEA axis-rescue-only evidence."
    if str(row.get("Evidence_strength", "")).startswith("D"):
        return False, "Excluded: target-browser/context-only evidence is not compound-specific."
    if truthy(row.get("BindingDB is censored", "")):
        return False, "Excluded: censored BindingDB affinity cannot define retained target."
    if int(row.get("max_n_platforms", 0) or 0) >= 2:
        return True, "Kept: at least two independent compound-specific external resources."
    evidence_types = str(row.get("Evidence types", "")).lower()
    sources = str(row.get("Sources", "")).lower()
    if "bindingdb" in sources and "experimental" in evidence_types:
        return True, "Kept: compound-specific BindingDB experimental evidence."
    if "chembl" in sources and "activity" in evidence_types and "context" not in evidence_types:
        return True, "Kept: compound-specific ChEMBL activity evidence."
    if "prediction" in evidence_types and any(source in sources for source in ["swisstargetprediction", "sea"]):
        return True, "Kept: relaxed rule includes prediction support as exploratory evidence."
    return False, "Excluded: no compound-specific experimental external support."


def safe_slug(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())[:80]


def platform_raw_dir(compound: str, platform: str) -> Path:
    path = INPUT_RAW / safe_slug(compound) / safe_slug(platform)
    path.mkdir(parents=True, exist_ok=True)
    return path


def platform_raw_path(compound: str, platform: str, filename: str) -> Path:
    return platform_raw_dir(compound, platform) / filename


def get_json(url: str, params: dict[str, Any] | None, raw_path: Path, retries: int = 3) -> dict[str, Any]:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            response = requests.get(
                url,
                params=params,
                timeout=60,
                headers={"User-Agent": "PAL-PCA-no-bias-step03/1.0"},
            )
            response.raise_for_status()
            raw_path.parent.mkdir(parents=True, exist_ok=True)
            raw_path.write_text(response.text, encoding="utf-8")
            if not response.text.strip():
                return {}
            data = response.json()
            return data if isinstance(data, dict) else {}
        except Exception as exc:
            last_error = exc
            if attempt == retries:
                break
            time.sleep(1.5 * attempt)
    if raw_path.exists() and raw_path.stat().st_size > 0:
        data = json.loads(raw_path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    raise RuntimeError(f"External JSON request failed: {url} params={params} ({last_error})")


def parse_float(value: Any) -> float | None:
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    text = text.lstrip("=~ ")
    if text[:1] in {">", "<"}:
        text = text[1:].strip()
    try:
        return float(text)
    except ValueError:
        return None


def relation_is_right_censored(value: Any) -> bool:
    return str(value or "").strip().startswith(">")


def gene_symbol_from_target(target: dict[str, Any]) -> str:
    for component in target.get("target_components", []) or []:
        for synonym in component.get("target_component_synonyms", []) or []:
            if synonym.get("syn_type") == "GENE_SYMBOL":
                return str(synonym.get("component_synonym", "")).strip()
    for component in target.get("target_components", []) or []:
        for synonym in component.get("target_component_synonyms", []) or []:
            if synonym.get("syn_type") == "GENE_SYMBOL_OTHER":
                return str(synonym.get("component_synonym", "")).strip()
    return ""


def accessions_from_target(target: dict[str, Any]) -> str:
    accessions = []
    for component in target.get("target_components", []) or []:
        accession = str(component.get("accession", "")).strip()
        if accession:
            accessions.append(accession)
    return "; ".join(dict.fromkeys(accessions))


def normalize_symbol(value: Any) -> str:
    return str(value or "").strip().upper()


def resolve_path(value: Any) -> Path:
    path = Path(str(value))
    if path.is_absolute():
        return path
    return (PROJECT / path).resolve()


def target_species_from_organism(organism: str) -> str:
    text = organism.strip().lower()
    if text == "homo sapiens" or text == "human":
        return "human"
    if text == "mus musculus" or text == "mouse":
        return "mouse"
    return organism.strip()


def bool_any(values: pd.Series) -> bool:
    if values.empty:
        return False
    return values.map(truthy).any()


def csv_validation_errors(path: Path, required_columns: set[str], label: str) -> list[str]:
    if not path.exists():
        return [f"Missing {label}: {path}"]
    try:
        df = pd.read_csv(path)
    except Exception as exc:
        return [f"Cannot read {label}: {path} ({exc})"]
    errors: list[str] = []
    missing = required_columns - set(df.columns)
    if missing:
        errors.append(f"{label} missing columns {sorted(missing)}: {path}")
    if df.empty:
        errors.append(f"{label} has no data rows: {path}")
    return errors


def raise_manual_export_error(errors: list[str]) -> None:
    message = [
        "Manual SwissTargetPrediction/SEA exports are required but failed validation.",
        f"Follow the retrieval workflow in: {MANUAL_EXPORT_GUIDE}",
        "",
        "Validation failures:",
    ]
    message.extend(f"- {item}" for item in errors)
    raise RuntimeError("\n".join(message))


class ExternalTargetFetcher:
    def __init__(self, inputs: dict[str, Any]) -> None:
        self.inputs = inputs
        self.databases = inputs.get("external_databases", {})
        self.chembl_base = str(self.databases.get("ChEMBL", {}).get("base_url", "https://www.ebi.ac.uk/chembl/api/data")).rstrip("/")
        self.bindingdb_base = str(self.databases.get("BindingDB", {}).get("base_url", "https://bindingdb.org/rest")).rstrip("/")
        self.target_cache: dict[str, dict[str, Any]] = {}
        self.target_search_cache: dict[str, dict[str, Any] | None] = {}

    def chembl_enabled(self) -> bool:
        cfg = self.databases.get("ChEMBL", {})
        return isinstance(cfg, dict) and cfg.get("enabled") is True

    def bindingdb_enabled(self) -> bool:
        cfg = self.databases.get("BindingDB", {})
        return isinstance(cfg, dict) and cfg.get("enabled") is True

    def swiss_enabled(self) -> bool:
        cfg = self.databases.get("SwissTargetPrediction", {})
        return isinstance(cfg, dict) and cfg.get("enabled") is True

    def sea_enabled(self) -> bool:
        cfg = self.databases.get("SEA", {})
        return isinstance(cfg, dict) and cfg.get("enabled") is True

    def chembl_molecule(self, compound: str, inchi_key: str) -> dict[str, Any] | None:
        path = platform_raw_path(compound, "ChEMBL", "molecule_search.json")
        data = get_json(f"{self.chembl_base}/molecule/search.json", {"q": inchi_key, "limit": 10}, path)
        for molecule in data.get("molecules", []) or []:
            structures = molecule.get("molecule_structures") or {}
            if structures.get("standard_inchi_key") == inchi_key:
                return molecule
        return None

    def chembl_activities(self, compound: str, molecule_chembl_id: str) -> list[dict[str, Any]]:
        params = {"molecule_chembl_id": molecule_chembl_id, "limit": 1000}
        data = get_json(
            f"{self.chembl_base}/activity.json",
            params,
            platform_raw_path(compound, "ChEMBL", "activities_all.json"),
        )
        return list(data.get("activities", []) or [])

    def chembl_target(self, target_chembl_id: str, compound: str, platform: str = "ChEMBL") -> dict[str, Any]:
        path = platform_raw_path(compound, platform, f"target_{safe_slug(target_chembl_id)}.json")
        if target_chembl_id not in self.target_cache:
            self.target_cache[target_chembl_id] = get_json(
                f"{self.chembl_base}/target/{target_chembl_id}.json",
                None,
                path,
            )
        elif not path.exists():
            path.write_text(json.dumps(self.target_cache[target_chembl_id], ensure_ascii=False, indent=2), encoding="utf-8")
        return self.target_cache[target_chembl_id]

    def chembl_target_search(self, compound: str, target_name: str) -> dict[str, Any] | None:
        key = f"{compound}|{target_name.strip().lower()}"
        if key in self.target_search_cache:
            return self.target_search_cache[key]
        data = get_json(
            f"{self.chembl_base}/target/search.json",
            {"q": target_name, "limit": 10},
            platform_raw_path(compound, "BindingDB", f"chembl_target_search_{safe_slug(target_name)}.json"),
        )
        wanted = re.sub(r"\W+", "", target_name).lower()
        allowed_organisms = set(
            self.databases.get("ChEMBL", {})
            .get("activity_filters", {})
            .get("target_organisms", ["Homo sapiens"])
        )
        for target in data.get("targets", []) or []:
            pref = re.sub(r"\W+", "", str(target.get("pref_name", ""))).lower()
            if (
                pref == wanted
                and target.get("organism") in allowed_organisms
                and target.get("target_type") == "SINGLE PROTEIN"
            ):
                result = self.chembl_target(str(target["target_chembl_id"]), compound, "BindingDB")
                self.target_search_cache[key] = result
                return result
        self.target_search_cache[key] = None
        return None

    def fetch_chembl_rows(self, compound: str, record: pd.Series) -> list[dict[str, Any]]:
        if not self.chembl_enabled():
            return []
        inchi_key = str(record.get("InChIKey", "")).strip()
        molecule = self.chembl_molecule(compound, inchi_key)
        if not molecule:
            return []
        molecule_id = str(molecule.get("molecule_chembl_id"))
        rows: list[dict[str, Any]] = []
        for activity in self.chembl_activities(compound, molecule_id):
            target_id = str(activity.get("target_chembl_id", "")).strip()
            if not target_id:
                continue
            value = parse_float(activity.get("standard_value"))
            right_censored = relation_is_right_censored(activity.get("standard_relation"))
            rejection_reasons: list[str] = []
            if activity.get("assay_type") != "B":
                rejection_reasons.append("assay_type is not binding")
            if str(activity.get("standard_units", "")).lower() != "nm":
                rejection_reasons.append("standard_units is not nM")
            if value is None:
                rejection_reasons.append("activity lacks numeric standard_value")
            if right_censored:
                rejection_reasons.append("right-censored activity")

            target: dict[str, Any] = {}
            symbol = ""
            accession = ""
            # Target metadata calls are only needed after cheap row-level filters pass.
            if not rejection_reasons:
                target = self.chembl_target(target_id, compound)
                symbol = normalize_symbol(gene_symbol_from_target(target))
                accession = accessions_from_target(target)
                allowed_organisms = set(
                    self.databases.get("ChEMBL", {})
                    .get("activity_filters", {})
                    .get("target_organisms", ["Homo sapiens"])
                )
                if target.get("target_type") != "SINGLE PROTEIN":
                    rejection_reasons.append("target is not single protein")
                if target.get("organism") not in allowed_organisms:
                    rejection_reasons.append("target organism is not allowed")
                if not symbol or not accession:
                    rejection_reasons.append("target lacks gene/UniProt mapping")
            accepted = not rejection_reasons
            rows.append(
                {
                    "Compound": compound,
                    "database": "ChEMBL",
                    "accepted": accepted,
                    "rejection_reason": "" if accepted else "; ".join(rejection_reasons),
                    "Target symbol": symbol,
                    "UniProt IDs": accession,
                    "species": target_species_from_organism(str(target.get("organism", ""))) if target else "",
                    "evidence_class": "experimental_activity",
                    "target_name": activity.get("target_pref_name", ""),
                    "target_database_id": target_id,
                    "activity_type": activity.get("standard_type", ""),
                    "relation": activity.get("standard_relation", ""),
                    "value_nM": value,
                    "assay_chembl_id": activity.get("assay_chembl_id", ""),
                    "document_chembl_id": activity.get("document_chembl_id", ""),
                    "document_year": activity.get("document_year", ""),
                    "source_url": f"{self.chembl_base}/activity.json?molecule_chembl_id={molecule_id}",
                    "BindingDB is censored": False,
                }
            )
        return rows

    def fetch_bindingdb_rows(self, compound: str, record: pd.Series) -> list[dict[str, Any]]:
        if not self.bindingdb_enabled():
            return []
        cfg = self.databases.get("BindingDB", {})
        cutoff = str(cfg.get("smiles_similarity_cutoff", 1.0))
        species_filters = {
            str(item).strip().lower()
            for item in cfg.get("species_filters", [cfg.get("species_filter", "Human")])
        }
        smiles = str(record.get("CanonicalSMILES", "")).strip()
        data = get_json(
            f"{self.bindingdb_base}/getTargetByCompound",
            {"smiles": smiles, "cutoff": cutoff, "response": "application/json"},
            platform_raw_path(compound, "BindingDB", "targets_by_exact_smiles.json"),
        )
        affinities = data.get("getLindsByUniprotResponse", {}).get("bdb.affinities", []) or []
        rows: list[dict[str, Any]] = []
        for affinity in affinities:
            species = str(affinity.get("bdb.species", "")).strip()
            target_name = str(affinity.get("bdb.target", "")).strip()
            raw_value = str(affinity.get("bdb.affinity", "")).strip()
            right_censored = relation_is_right_censored(raw_value)
            value = parse_float(raw_value)
            species_allowed = species.lower() in species_filters
            target = self.chembl_target_search(compound, target_name) if species_allowed else None
            symbol = normalize_symbol(gene_symbol_from_target(target or {}))
            accession = accessions_from_target(target or {})
            accepted = (
                species_allowed
                and bool(target)
                and bool(symbol)
                and bool(accession)
                and value is not None
                and not right_censored
            )
            rows.append(
                {
                    "Compound": compound,
                    "database": "BindingDB",
                    "accepted": accepted,
                    "rejection_reason": "" if accepted else "not allowed-species mapped uncensored exact-SMILES affinity",
                    "Target symbol": symbol,
                    "UniProt IDs": accession,
                    "species": target_species_from_organism(species),
                    "evidence_class": "experimental_activity",
                    "target_name": target_name,
                    "target_database_id": target.get("target_chembl_id", "") if target else "",
                    "activity_type": affinity.get("bdb.affinity_type", ""),
                    "relation": ">" if right_censored else "=",
                    "value_nM": value,
                    "assay_chembl_id": "",
                    "document_chembl_id": "",
                    "document_year": "",
                    "source_url": f"{self.bindingdb_base}/getTargetByCompound?cutoff={cutoff}",
                    "BindingDB is censored": right_censored,
                }
            )
        return rows

    def fetch_swiss_rows(self, compound: str) -> list[dict[str, Any]]:
        if not self.swiss_enabled():
            return []
        cfg = self.databases.get("SwissTargetPrediction", {})
        input_dirs = cfg.get("input_dirs", {})
        species_files = cfg.get("species_files", {})
        min_probability = float(cfg.get("min_probability", 0.0))
        base_dir = resolve_path(input_dirs.get(compound, ""))
        rows: list[dict[str, Any]] = []
        for species, filename in species_files.items():
            path = base_dir / str(filename)
            if not path.exists():
                continue
            (RAW / f"{compound}_SwissTargetPrediction_{species}.csv").write_bytes(path.read_bytes())
            df = pd.read_csv(path)
            for _, row in df.iterrows():
                probability = parse_float(row.get("Probability*"))
                if probability is None or probability < min_probability:
                    continue
                rows.append(
                    {
                        "Compound": compound,
                        "database": "SwissTargetPrediction",
                        "accepted": True,
                        "rejection_reason": "",
                        "Target symbol": normalize_symbol(row.get("Common name")),
                        "UniProt IDs": str(row.get("Uniprot ID", "")).strip(),
                        "species": str(species),
                        "evidence_class": "prediction_support",
                        "target_name": row.get("Target", ""),
                        "target_database_id": row.get("ChEMBL ID", ""),
                        "activity_type": "probability",
                        "relation": "=",
                        "value_nM": "",
                        "prediction_score": probability,
                        "assay_chembl_id": "",
                        "document_chembl_id": "",
                        "document_year": "",
                        "source_url": str(path.relative_to(PROJECT)),
                        "BindingDB is censored": False,
                        "SEA_axis_rescue": False,
                        "SEA_pass_full_threshold": False,
                    }
                )
        return rows

    def fetch_sea_rows(self, compound: str) -> list[dict[str, Any]]:
        if not self.sea_enabled():
            return []
        cfg = self.databases.get("SEA", {})
        input_dirs = cfg.get("input_dirs", {})
        path = resolve_path(input_dirs.get(compound, "")) / str(cfg.get("result_file", "sea-results.xls"))
        if not path.exists():
            return []
        (RAW / f"{compound}_SEA_results.csv").write_bytes(path.read_bytes())
        df = pd.read_csv(path)
        allowed_suffixes = tuple(cfg.get("allowed_target_suffixes", ["_HUMAN", "_MOUSE"]))
        pvalue_max = float(cfg.get("pvalue_max", 1e-3))
        max_tc_min = float(cfg.get("max_tc_min", 0.5))
        rows: list[dict[str, Any]] = []
        for _, row in df.iterrows():
            target_id = str(row.get("Target ID", "")).strip()
            species = "human" if target_id.endswith("_HUMAN") else "mouse" if target_id.endswith("_MOUSE") else ""
            pvalue = parse_float(row.get("P-Value"))
            max_tc = parse_float(row.get("Max Tc"))
            accepted = (
                target_id.endswith(allowed_suffixes)
                and pvalue is not None
                and pvalue <= pvalue_max
                and max_tc is not None
                and max_tc >= max_tc_min
            )
            rows.append(
                {
                    "Compound": compound,
                    "database": "SEA",
                    "accepted": accepted,
                    "rejection_reason": "" if accepted else "SEA row fails allowed species, P-value, or MaxTc threshold",
                    "Target symbol": normalize_symbol(row.get("Name")),
                    "UniProt IDs": "",
                    "species": species,
                    "evidence_class": "prediction_support",
                    "target_name": row.get("Description", ""),
                    "target_database_id": target_id,
                    "activity_type": "SEA_PValue_MaxTc",
                    "relation": "<=",
                    "value_nM": "",
                    "prediction_score": "",
                    "SEA_PValue": pvalue,
                    "SEA_MaxTc": max_tc,
                    "assay_chembl_id": "",
                    "document_chembl_id": "",
                    "document_year": "",
                    "source_url": str(path.relative_to(PROJECT)),
                    "BindingDB is censored": False,
                    "SEA_axis_rescue": False,
                    "SEA_pass_full_threshold": accepted,
                }
            )
        return rows

    def validate_manual_prediction_exports(self, compound_records: pd.DataFrame) -> None:
        errors: list[str] = []
        if self.swiss_enabled():
            cfg = self.databases.get("SwissTargetPrediction", {})
            input_dirs = cfg.get("input_dirs", {})
            species_files = cfg.get("species_files", {})
            for _, record in compound_records.iterrows():
                compound = str(record["Compound"]).strip()
                base_dir = resolve_path(input_dirs.get(compound, ""))
                if not str(input_dirs.get(compound, "")).strip():
                    errors.append(f"SwissTargetPrediction input_dirs missing compound key `{compound}`.")
                    continue
                for species, filename in species_files.items():
                    path = base_dir / str(filename)
                    label = f"SwissTargetPrediction {compound} {species} export"
                    file_errors = csv_validation_errors(path, SWISS_REQUIRED_COLUMNS, label)
                    if not file_errors and pd.read_csv(path)["Probability*"].map(parse_float).dropna().empty:
                        file_errors.append(f"{label} has no numeric Probability* values: {path}")
                    errors.extend(file_errors)

        if self.sea_enabled():
            cfg = self.databases.get("SEA", {})
            input_dirs = cfg.get("input_dirs", {})
            result_file = str(cfg.get("result_file", "sea-results.xls"))
            for _, record in compound_records.iterrows():
                compound = str(record["Compound"]).strip()
                expected_smiles = str(record.get("CanonicalSMILES", "")).strip()
                base_dir = resolve_path(input_dirs.get(compound, ""))
                if not str(input_dirs.get(compound, "")).strip():
                    errors.append(f"SEA input_dirs missing compound key `{compound}`.")
                    continue
                path = base_dir / result_file
                label = f"SEA {compound} export"
                file_errors = csv_validation_errors(path, SEA_REQUIRED_COLUMNS, label)
                if not file_errors:
                    df = pd.read_csv(path)
                    query_smiles = {
                        str(item).strip()
                        for item in df.get("Query Smiles", pd.Series(dtype=str)).dropna()
                        if str(item).strip()
                    }
                    if expected_smiles and query_smiles and query_smiles != {expected_smiles}:
                        file_errors.append(
                            f"{label} Query Smiles do not match Step 2 CanonicalSMILES "
                            f"{expected_smiles}: observed={sorted(query_smiles)}"
                        )
                    if pd.to_numeric(df.get("P-Value"), errors="coerce").dropna().empty:
                        file_errors.append(f"{label} has no numeric P-Value values: {path}")
                    if pd.to_numeric(df.get("Max Tc"), errors="coerce").dropna().empty:
                        file_errors.append(f"{label} has no numeric Max Tc values: {path}")
                for sidecar in ["query.smi", "job_info.json", "sea-run.log"]:
                    sidecar_path = base_dir / sidecar
                    if not sidecar_path.exists():
                        file_errors.append(f"Missing SEA traceability sidecar for {compound}: {sidecar_path}")
                errors.extend(file_errors)

        if errors:
            raise_manual_export_error(errors)

    def fetch_all(self) -> pd.DataFrame:
        compound_records = pd.read_csv(self.inputs["compound_records"])
        self.validate_manual_prediction_exports(compound_records)
        all_rows: list[dict[str, Any]] = []
        for _, record in compound_records.iterrows():
            compound = str(record["Compound"]).strip()
            all_rows.extend(self.fetch_chembl_rows(compound, record))
            all_rows.extend(self.fetch_bindingdb_rows(compound, record))
            all_rows.extend(self.fetch_swiss_rows(compound))
            all_rows.extend(self.fetch_sea_rows(compound))
        return pd.DataFrame(all_rows)


def aggregate_evidence(evidence: pd.DataFrame) -> pd.DataFrame:
    accepted = evidence[evidence["accepted"] == True].copy()
    if accepted.empty:
        return pd.DataFrame(columns=KEEP_COLS[:-1])
    rows: list[dict[str, Any]] = []
    for (compound, symbol, uniprot), group in accepted.groupby(["Compound", "Target symbol", "UniProt IDs"], dropna=False):
        sources = sorted(set(group["database"].astype(str)))
        best_value = pd.to_numeric(group["value_nM"], errors="coerce").min()
        has_bindingdb_censored = group[group["database"].eq("BindingDB")]["BindingDB is censored"].astype(bool).all() if "BindingDB" in sources else False
        evidence_classes = sorted({str(item) for item in group.get("evidence_class", pd.Series(dtype=str)).dropna() if str(item)})
        species = sorted({str(item) for item in group.get("species", pd.Series(dtype=str)).dropna() if str(item)})
        has_experimental = "experimental_activity" in evidence_classes
        has_prediction = "prediction_support" in evidence_classes
        if has_experimental and len(sources) >= 2:
            strength = "A: compound-specific experimental activity"
            tier = "High"
        elif has_experimental:
            strength = "A: compound-specific experimental activity"
            tier = "Medium"
        elif len(sources) >= 2:
            strength = "B: >=2 independent prediction platforms"
            tier = "Exploratory"
        elif has_prediction:
            strength = "P: prediction support"
            tier = "Exploratory"
        else:
            strength = "Weak/unclassified"
            tier = "Low"
        rows.append(
            {
                "Compound": compound,
                "Target symbol": symbol,
                "UniProt IDs": uniprot,
                "Sources": "; ".join(sources),
                "Species": "; ".join(species),
                "max_n_platforms": len(sources),
                "Evidence types": "; ".join(evidence_classes),
                "Evidence_strength": strength,
                "Retention tier": tier,
                "SEA_axis_rescue": bool_any(group.get("SEA_axis_rescue", pd.Series(dtype=object))),
                "SEA_pass_full_threshold": bool_any(group.get("SEA_pass_full_threshold", pd.Series(dtype=object))),
                "BindingDB is censored": bool(has_bindingdb_censored),
                "Best activity nM": best_value,
                "Rows merged": int(len(group)),
            }
        )
    return pd.DataFrame(rows)


def load_legacy_workbook() -> pd.DataFrame:
    input_path = STEP_INPUTS["upstream_target_workbook"]
    input_sheet = str(STEP_INPUTS.get("upstream_target_sheet", "retained_gene"))
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    return pd.read_excel(input_path, sheet_name=input_sheet)


def build_external_dataframe() -> tuple[pd.DataFrame, pd.DataFrame]:
    fetcher = ExternalTargetFetcher(STEP_INPUTS)
    evidence = fetcher.fetch_all()
    evidence.to_csv(OUT / "external_target_evidence_rows.csv", index=False, encoding="utf-8-sig")
    aggregated = aggregate_evidence(evidence)
    aggregated.to_csv(OUT / "external_target_integrated_targets.csv", index=False, encoding="utf-8-sig")
    return aggregated, evidence


def write_outputs(df: pd.DataFrame, evidence: pd.DataFrame | None = None, source_mode: str = "legacy_workbook") -> None:
    decisions = df.apply(no_bias_keep, axis=1, result_type="expand") if not df.empty else pd.DataFrame(columns=[0, 1])
    if df.empty:
        df["no_bias_keep"] = []
        df["no_bias_reason"] = []
    else:
        df["no_bias_keep"] = decisions[0]
        df["no_bias_reason"] = decisions[1]
    kept = df[df["no_bias_keep"]].copy()
    dropped = df[~df["no_bias_keep"]].copy()

    for col in KEEP_COLS:
        if col not in kept.columns:
            kept[col] = ""
        if col not in dropped.columns:
            dropped[col] = ""
    kept[KEEP_COLS].to_csv(OUT / "no_bias_retained_targets.csv", index=False, encoding="utf-8-sig")
    dropped[KEEP_COLS + ["no_bias_keep"]].to_csv(OUT / "no_bias_excluded_targets.csv", index=False, encoding="utf-8-sig")
    with pd.ExcelWriter(OUT / "no_bias_retained_targets.xlsx", engine="openpyxl") as writer:
        kept[KEEP_COLS].to_excel(writer, index=False, sheet_name="retained_targets")
        dropped[KEEP_COLS + ["no_bias_keep"]].to_excel(writer, index=False, sheet_name="excluded_targets")
        if evidence is not None and not evidence.empty:
            evidence.to_excel(writer, index=False, sheet_name="external_evidence_rows")

    summary = {
        "source_mode": source_mode,
        "input_rows": int(len(df)),
        "retained_rows": int(len(kept)),
        "excluded_rows": int(len(dropped)),
        "external_evidence_rows": int(len(evidence)) if evidence is not None else None,
        "accepted_external_evidence_rows": int(evidence["accepted"].sum()) if evidence is not None and not evidence.empty else None,
        "retained_rows_by_compound": kept.groupby("Compound").size().to_dict() if not kept.empty else {},
        "retained_unique_genes_by_compound": kept.groupby("Compound")["Target symbol"].nunique().to_dict() if not kept.empty else {},
        "retained_by_tier": kept.groupby("Retention tier").size().to_dict() if not kept.empty else {},
        "retained_by_evidence_strength": kept.groupby("Evidence_strength").size().to_dict() if not kept.empty else {},
    }
    (OUT / "step3_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step3_target_filter_report.md").write_text(
        "# Step 3 no-bias target filter report\n\n"
        f"- Source mode: {summary['source_mode']}\n"
        f"- Integrated target rows: {summary['input_rows']}\n"
        f"- No-bias retained rows: {summary['retained_rows']}\n"
        f"- Excluded rows: {summary['excluded_rows']}\n"
        f"- External evidence rows: {summary['external_evidence_rows']}\n"
        f"- Accepted external evidence rows: {summary['accepted_external_evidence_rows']}\n"
        f"- Retained rows by compound: {summary['retained_rows_by_compound']}\n"
        f"- Retained unique genes by compound: {summary['retained_unique_genes_by_compound']}\n\n"
        f"- Retained rows by tier: {summary['retained_by_tier']}\n"
        f"- Retained rows by evidence strength: {summary['retained_by_evidence_strength']}\n\n"
        "Rules: ChEMBL activity responses are downloaded broadly for each exact molecule and then "
        "filtered locally. Relaxed retained ChEMBL rows may be human or mouse binding-assay nM "
        "activities mapped to a single-protein target. BindingDB rows may be exact-SMILES human or "
        "mouse affinities mapped to a single-protein target and must not be right-censored (`>`). "
        "SwissTargetPrediction and full-threshold SEA rows are included as exploratory prediction "
        "support. SEA axis-rescue and ChEMBL target-browser context-only evidence are still not used.\n\n"
        "Method references used for source/parameter selection:\n\n"
        "- The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. DOI: 10.1093/nar/gkad1004.\n"
        "- BindingDB in 2024: a FAIR knowledgebase of protein-small molecule binding data. DOI: 10.1093/nar/gkae1075.\n"
        "- BindingDB: a web-accessible database of experimentally determined protein-ligand binding affinities. DOI: 10.1093/nar/gkl999.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def main() -> None:
    source_mode = str(STEP_INPUTS.get("source_mode", "legacy_workbook"))
    if source_mode == "external_api":
        df, evidence = build_external_dataframe()
        write_outputs(df, evidence, source_mode)
    else:
        df = load_legacy_workbook()
        write_outputs(df, None, source_mode)


if __name__ == "__main__":
    main()
