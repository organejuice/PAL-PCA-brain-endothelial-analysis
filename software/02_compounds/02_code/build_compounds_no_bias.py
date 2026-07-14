#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPERTIES = [
    "MolecularFormula",
    "MolecularWeight",
    "ExactMass",
    "XLogP",
    "TPSA",
    "Charge",
    "HBondDonorCount",
    "HBondAcceptorCount",
    "RotatableBondCount",
    "CanonicalSMILES",
    "IsomericSMILES",
    "InChI",
    "InChIKey",
    "IUPACName",
]

STEP_INPUTS = get_step_inputs("02", project_root=PROJECT)
OUT = Path(STEP_INPUTS["output_dir"])
RAW = OUT / "raw"
STRUCTURES = OUT / "structures"
REPORT = ROOT / "02_compounds" / "06_report"
for path in [OUT, RAW, STRUCTURES, REPORT]:
    path.mkdir(parents=True, exist_ok=True)


def pubchem_url(path: str, params: dict[str, str] | None = None) -> str:
    url = f"{BASE_URL}/{path.lstrip('/')}"
    if params:
        url = f"{url}?{urlencode(params)}"
    return url


def fetch_bytes(url: str, *, retries: int = 3, timeout: int = 45) -> bytes:
    last_error: Exception | None = None
    for attempt in range(1, retries + 1):
        request = Request(url, headers={"User-Agent": "PAL-PCA-no-bias-step02/1.0"})
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.read()
        except (HTTPError, URLError, TimeoutError) as exc:
            last_error = exc
            if attempt == retries:
                break
            time.sleep(1.5 * attempt)
    raise RuntimeError(f"PubChem request failed after {retries} attempts: {url} ({last_error})")


def fetch_json(path: str, raw_path: Path) -> dict[str, Any]:
    url = pubchem_url(path)
    payload = fetch_bytes(url)
    raw_path.write_bytes(payload)
    data = json.loads(payload.decode("utf-8"))
    if not isinstance(data, dict):
        raise RuntimeError(f"Unexpected PubChem JSON payload for {url}")
    return data


def fetch_text(path: str, raw_path: Path, params: dict[str, str] | None = None) -> str:
    url = pubchem_url(path, params=params)
    payload = fetch_bytes(url)
    raw_path.write_bytes(payload)
    return payload.decode("utf-8", errors="replace")


def first_property_record(data: dict[str, Any]) -> dict[str, Any]:
    records = data.get("PropertyTable", {}).get("Properties", [])
    if not records:
        raise RuntimeError("PubChem property response did not contain any records.")
    record = records[0]
    if not isinstance(record, dict):
        raise RuntimeError("PubChem property record is not a mapping.")
    return record


def synonym_records(data: dict[str, Any]) -> list[str]:
    infos = data.get("InformationList", {}).get("Information", [])
    if not infos:
        return []
    synonyms = infos[0].get("Synonym", [])
    return [str(item) for item in synonyms if str(item).strip()]


def description_text(data: dict[str, Any]) -> str:
    infos = data.get("InformationList", {}).get("Information", [])
    descriptions: list[str] = []
    for item in infos:
        value = item.get("Description")
        if value:
            descriptions.append(str(value))
    return " | ".join(descriptions)


def build_compound(compound: str, config: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    cid = int(config["pubchem_cid"])
    common_names = "; ".join(str(name) for name in config.get("common_names", []))
    prefix = compound.strip()

    property_path = f"compound/cid/{cid}/property/{','.join(PROPERTIES)}/JSON"
    property_data = fetch_json(property_path, RAW / f"{prefix}_pubchem_properties.json")
    record = first_property_record(property_data)

    synonyms_data = fetch_json(f"compound/cid/{cid}/synonyms/JSON", RAW / f"{prefix}_pubchem_synonyms.json")
    synonyms = synonym_records(synonyms_data)

    description_data = fetch_json(f"compound/cid/{cid}/description/JSON", RAW / f"{prefix}_pubchem_description.json")
    description = description_text(description_data)

    sdf_2d = fetch_text(f"compound/cid/{cid}/SDF", STRUCTURES / f"{prefix}_2d.sdf", params={"record_type": "2d"})
    sdf_3d = fetch_text(f"compound/cid/{cid}/SDF", STRUCTURES / f"{prefix}_3d.sdf", params={"record_type": "3d"})

    if not sdf_2d.strip() or "$$$$" not in sdf_2d:
        raise RuntimeError(f"PubChem 2D SDF did not look valid for {compound} CID {cid}.")
    if not sdf_3d.strip() or "$$$$" not in sdf_3d:
        raise RuntimeError(f"PubChem 3D SDF did not look valid for {compound} CID {cid}.")

    summary = {
        "Compound": compound,
        "PubChem_CID": cid,
        "Configured_common_names": common_names,
        "Title": record.get("Title", ""),
        "MolecularFormula": record.get("MolecularFormula", ""),
        "MolecularWeight": record.get("MolecularWeight", ""),
        "ExactMass": record.get("ExactMass", ""),
        "XLogP": record.get("XLogP", ""),
        "TPSA": record.get("TPSA", ""),
        "Charge": record.get("Charge", ""),
        "HBondDonorCount": record.get("HBondDonorCount", ""),
        "HBondAcceptorCount": record.get("HBondAcceptorCount", ""),
        "RotatableBondCount": record.get("RotatableBondCount", ""),
        "CanonicalSMILES": record.get("CanonicalSMILES", record.get("SMILES", "")),
        "IsomericSMILES": record.get("IsomericSMILES", ""),
        "InChI": record.get("InChI", ""),
        "InChIKey": record.get("InChIKey", ""),
        "IUPACName": record.get("IUPACName", ""),
        "Description": description,
        "PubChem_property_url": pubchem_url(property_path),
        "PubChem_synonyms_url": pubchem_url(f"compound/cid/{cid}/synonyms/JSON"),
        "PubChem_description_url": pubchem_url(f"compound/cid/{cid}/description/JSON"),
        "SDF_2D_path": str((STRUCTURES / f"{prefix}_2d.sdf").relative_to(PROJECT)),
        "SDF_3D_path": str((STRUCTURES / f"{prefix}_3d.sdf").relative_to(PROJECT)),
    }
    synonym_rows = [
        {
            "Compound": compound,
            "PubChem_CID": cid,
            "synonym_rank": idx + 1,
            "synonym": synonym,
        }
        for idx, synonym in enumerate(synonyms)
    ]
    return summary, synonym_rows


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    if fieldnames is None:
        fieldnames = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    compounds = STEP_INPUTS.get("compounds", {})
    if not isinstance(compounds, dict) or not compounds:
        raise RuntimeError("Step02 compounds are not configured in external_inputs.yml.")

    compound_rows: list[dict[str, Any]] = []
    synonym_rows: list[dict[str, Any]] = []
    for compound, config in compounds.items():
        if not isinstance(config, dict) or "pubchem_cid" not in config:
            raise RuntimeError(f"Step02 compound `{compound}` is missing pubchem_cid.")
        summary, synonyms = build_compound(compound, config)
        compound_rows.append(summary)
        synonym_rows.extend(synonyms)

    write_csv(OUT / "pubchem_compound_records.csv", compound_rows)
    write_csv(OUT / "pubchem_synonyms.csv", synonym_rows, ["Compound", "PubChem_CID", "synonym_rank", "synonym"])

    summary = {
        "source": "PubChem PUG REST",
        "base_url": BASE_URL,
        "compound_count": len(compound_rows),
        "compounds": {row["Compound"]: int(row["PubChem_CID"]) for row in compound_rows},
        "outputs": {
            "compound_records": str((OUT / "pubchem_compound_records.csv").relative_to(PROJECT)),
            "synonyms": str((OUT / "pubchem_synonyms.csv").relative_to(PROJECT)),
            "structures": str(STRUCTURES.relative_to(PROJECT)),
            "raw": str(RAW.relative_to(PROJECT)),
        },
    }
    (OUT / "step2_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    rows = "\n".join(
        f"| {row['Compound']} | {row['PubChem_CID']} | {row['MolecularFormula']} | "
        f"{row['MolecularWeight']} | {row['InChIKey']} |"
        for row in compound_rows
    )
    REPORT.joinpath("step2_compound_fetch_report.md").write_text(
        "# Step 2 compound external data report\n\n"
        "Step 2 now fetches PAL/PCA compound records directly from PubChem PUG REST using the "
        "CIDs configured in `00_inputs/external_inputs.yml`. No mechanism or target-priority "
        "information is used.\n\n"
        "| Compound | PubChem CID | Formula | Molecular weight | InChIKey |\n"
        "|---|---:|---|---:|---|\n"
        f"{rows}\n\n"
        "Formal outputs:\n\n"
        "- `02_compounds/04_outputs/pubchem_compound_records.csv`\n"
        "- `02_compounds/04_outputs/pubchem_synonyms.csv`\n"
        "- `02_compounds/04_outputs/structures/`\n"
        "- `02_compounds/04_outputs/raw/`\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
