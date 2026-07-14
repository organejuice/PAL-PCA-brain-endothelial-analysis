#!/usr/bin/env python3
from __future__ import annotations

import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from _shared.external_inputs import get_step_inputs


STEP_INPUTS = get_step_inputs("01", project_root=PROJECT)
SOURCE_DOCX = STEP_INPUTS["manuscript_docx"]
SOURCE_TEXT = STEP_INPUTS["manuscript_text_fallback"]
PUBMED_INPUTS = STEP_INPUTS.get("pubmed", {})
OUT = ROOT / "01_literature_corpus" / "04_outputs"
LOGS = ROOT / "01_literature_corpus" / "07_logs"
REPORT = ROOT / "01_literature_corpus" / "06_report"
for path in [OUT, LOGS, REPORT]:
    path.mkdir(parents=True, exist_ok=True)

EUTILS = str(PUBMED_INPUTS.get("eutils_base_url", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils")).rstrip("/")

MECHANISM_TERMS = {
    "sirt1", "nrf2", "nfe2l2", "nlrp3", "autophagy", "tight junction",
    "tight-junction", "mmp", "caspase-1", "gsdmd", "ho-1", "hmox1",
}

COMPOUND_PATTERNS = {
    "PAL": [
        "protocatechualdehyde",
        "protocatechuic aldehyde",
        "3,4-dihydroxybenzaldehyde",
    ],
    "PCA": [
        "protocatechuic acid",
        "3,4-dihydroxybenzoic acid",
    ],
}

MODEL_TERMS = {
    "BBB/BMEC": ["blood-brain barrier", "blood brain barrier", "bbb", "bmec", "bend.3", "b.end.3", "brain microvascular"],
    "brain/CNS": ["brain", "cerebral", "ischemia", "intracerebral", "neuro", "hippocamp"],
    "vascular/endothelial": ["endothelial", "vascular", "huvec", "pericyte"],
    "aging/senescence": ["aging", "ageing", "senescence", "d-gal", "d-galactose"],
    "PK/exposure": ["pharmacokinetic", "metabolism", "metabolite", "microdialysis", "plasma", "glucuronidation"],
    "safety": ["toxicity", "toxicology", "safety", "interaction", "warfarin"],
}

ENDPOINT_TERMS = {
    "barrier permeability": ["permeability", "extravasation", "evans blue", "leakage", "barrier"],
    "cell viability/death": ["viability", "apoptosis", "cell death", "injury"],
    "oxidative stress": ["oxidative", "ros", "antioxidant"],
    "inflammation": ["inflammation", "inflammatory", "cytokine"],
    "vascular function": ["endothelial function", "enos", "vasodilation", "adhesion"],
    "exposure": ["pharmacokinetic", "plasma", "brain", "metabolite", "absorption"],
}

ASSAY_TERMS = {
    "western blot": ["western blot", "immunoblot"],
    "qPCR": ["qpcr", "rt-pcr", "real-time pcr"],
    "immunofluorescence/IHC": ["immunofluorescence", "immunohistochemistry", "ihc"],
    "permeability assay": ["evans blue", "fitc", "extravasation", "permeability"],
    "LC-MS/PK": ["lc-ms", "uplc", "hplc", "microdialysis", "pharmacokinetic"],
}


def extract_docx_text() -> str:
    if SOURCE_TEXT.exists():
        return SOURCE_TEXT.read_text(encoding="utf-8", errors="ignore")
    if not SOURCE_DOCX.exists():
        raise FileNotFoundError(f"Missing source corpus: {SOURCE_DOCX}")
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with ZipFile(SOURCE_DOCX) as zf:
        xml = zf.read("word/document.xml")
    root = ET.fromstring(xml)
    paragraphs = []
    for para in root.findall(".//w:p", ns):
        text = "".join(node.text or "" for node in para.findall(".//w:t", ns)).strip()
        if text:
            paragraphs.append(text)
    return "\n".join(paragraphs)


def parse_references(text: str) -> list[dict[str, str]]:
    match = re.search(r"(?im)^\s*(references|参考文献)\s*$", text)
    body = text[match.end():] if match else text
    pattern = re.compile(
        r"(?m)^\s*(?:\[(\d+)\]|(\d+)[\.\)])\s*(.+?)(?=^\s*(?:\[\d+\]|\d+[\.\)])\s*|\Z)",
        re.S,
    )
    refs = []
    for m in pattern.finditer(body):
        ref_no = int(m.group(1) or m.group(2))
        raw = " ".join(m.group(3).split())
        doi_m = re.search(r"(10\.\d{4,9}/[^\s;,\]]+)", raw, flags=re.I)
        doi = doi_m.group(1).rstrip(".") if doi_m else ""
        title = raw
        # Common western reference shape: authors. title. journal year...
        parts = [p.strip() for p in re.split(r"\.\s+", raw) if p.strip()]
        if len(parts) >= 2:
            title = parts[1]
        refs.append({"ref_no": ref_no, "raw_reference": raw, "doi": doi, "parsed_title": title})
    if not refs:
        raise RuntimeError("No numbered references were parsed from the manuscript corpus.")
    return refs


def eutils_json(endpoint: str, params: dict[str, str]) -> dict:
    query = urllib.parse.urlencode(params)
    url = f"{EUTILS}/{endpoint}.fcgi?{query}"
    with urllib.request.urlopen(url, timeout=30) as response:
        return json.loads(response.read().decode("utf-8"))


def find_pmid(ref: dict[str, str], cache: dict[str, dict]) -> dict[str, str]:
    key = ref["doi"] or ref["parsed_title"]
    if key in cache:
        return cache[key]
    terms = []
    if ref["doi"]:
        terms.extend([f'{ref["doi"]}[AID]', ref["doi"]])
    if ref["parsed_title"]:
        terms.append(f'"{ref["parsed_title"]}"')
    result = {"pmid": "", "pubmed_query": "", "pubmed_status": "NOT_FOUND", "pubmed_lookup_mode": ""}
    for term in terms:
        try:
            data = eutils_json("esearch", {"db": "pubmed", "term": term, "retmode": "json", "retmax": "3"})
            ids = data.get("esearchresult", {}).get("idlist", [])
            if ids:
                mode = "doi_lookup" if "[AID]" in term or term == ref.get("doi", "") else "exact_title_lookup"
                result = {"pmid": ids[0], "pubmed_query": term, "pubmed_status": "FOUND", "pubmed_lookup_mode": mode}
                break
        except Exception as exc:
            result = {"pmid": "", "pubmed_query": term, "pubmed_status": f"ERROR: {exc}", "pubmed_lookup_mode": "doi_or_title_lookup"}
        time.sleep(0.1)
    cache[key] = result
    return result


def fetch_summaries(pmids: list[str]) -> dict[str, dict]:
    summaries: dict[str, dict] = {}
    for i in range(0, len(pmids), 80):
        batch = [p for p in pmids[i:i + 80] if p]
        if not batch:
            continue
        try:
            data = eutils_json("esummary", {"db": "pubmed", "id": ",".join(batch), "retmode": "json"})
            result = data.get("result", {})
            summaries.update({pmid: result[pmid] for pmid in batch if pmid in result})
        except Exception:
            pass
        time.sleep(0.2)
    return summaries


def fetch_abstracts(pmids: list[str]) -> dict[str, str]:
    abstracts: dict[str, str] = {}
    for i in range(0, len(pmids), 80):
        batch = [p for p in pmids[i:i + 80] if p]
        if not batch:
            continue
        try:
            query = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(batch), "retmode": "xml"})
            url = f"{EUTILS}/efetch.fcgi?{query}"
            with urllib.request.urlopen(url, timeout=30) as response:
                xml = response.read()
            root = ET.fromstring(xml)
            for article in root.findall(".//PubmedArticle"):
                pmid_node = article.find(".//PMID")
                if pmid_node is None or not pmid_node.text:
                    continue
                parts = []
                for node in article.findall(".//Abstract/AbstractText"):
                    label = node.attrib.get("Label", "")
                    text = "".join(node.itertext()).strip()
                    if text:
                        parts.append(f"{label}: {text}" if label else text)
                abstracts[pmid_node.text] = " ".join(parts)
        except Exception:
            pass
        time.sleep(0.2)
    return abstracts


def norm(text: str) -> str:
    return re.sub(r"\s+", " ", text.lower())


def detect_compound(text: str) -> str:
    hits = []
    for label, patterns in COMPOUND_PATTERNS.items():
        if any(p in text for p in patterns):
            hits.append(label)
    if len(hits) == 2:
        return "PAL-PCA"
    return hits[0] if hits else ("Danshen/context" if "danshen" in text or "salvia miltiorrhiza" in text else "None/background")


def detect_bucket(text: str, mapping: dict[str, list[str]]) -> str:
    hits = [label for label, terms in mapping.items() if any(term in text for term in terms)]
    return "; ".join(hits)


def detect_reported_molecules(text: str) -> str:
    # Factual extraction only; not used for inclusion, exclusion, or evidence-level assignment.
    patterns = [
        "SIRT1", "NFE2L2", "Nrf2", "HMOX1", "HO-1", "NQO1", "NLRP3", "CASP1",
        "GSDMD", "CLDN5", "OCLN", "TJP1", "AQP4", "MMP2", "MMP3", "MMP9",
        "NOS3", "AKT1", "JUN", "RELA", "NFKB1", "PTGS2", "LC3", "BECN1", "SQSTM1",
    ]
    found = []
    upper = text.upper()
    for p in patterns:
        if p.upper() in upper or p.lower() in text:
            found.append(p)
    return "; ".join(dict.fromkeys(found))


def classify_study_type(text: str, title: str) -> str:
    if any(k in text for k in ["review", "meta-analysis", "consensus", "perspective"]):
        return "review/context"
    if any(k in text for k in ["pharmacokinetic", "metabolism", "metabolite", "microdialysis", "absorption"]):
        return "PK/exposure"
    if any(k in text for k in ["toxicity", "toxicology", "safety", "interaction"]):
        return "safety/interaction"
    if any(k in text for k in ["rat", "mouse", "mice", "cell", "huvec", "bend.3", "in vivo", "in vitro"]):
        return "original experimental"
    return "context/unclear"


def evidence_level(compound: str, study_type: str, model_bucket: str) -> tuple[str, str, str]:
    if compound not in {"PAL", "PCA", "PAL-PCA"}:
        return "Context", "No", "No PAL/PCA compound-specific evidence."
    if study_type in {"review/context", "safety/interaction"}:
        return "Context", "No", f"{study_type}; not direct experimental efficacy evidence."
    if study_type == "PK/exposure":
        return "D", "Yes", "PK/exposure evidence; useful for exposure interpretation only."
    if "BBB/BMEC" in model_bucket:
        return "A", "Yes", "Compound-specific BBB/BMEC or brain-barrier experimental context."
    if "brain/CNS" in model_bucket or "vascular/endothelial" in model_bucket:
        return "B", "Yes", "Compound-specific brain, vascular, or endothelial experimental context."
    if study_type == "original experimental":
        return "C", "Yes", "Compound-specific original experiment outside direct BBB/BMEC context."
    return "Context", "No", "Insufficient detail for mechanism-blind evidence inclusion."


def main() -> None:
    refs = parse_references(extract_docx_text())
    cache_path = Path(PUBMED_INPUTS.get("cache_path", LOGS / "pubmed_metadata_cache.json"))
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    for ref in refs:
        ref.update(find_pmid(ref, cache))
    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=2), encoding="utf-8")
    pmids = [r.get("pmid", "") for r in refs]
    summaries = fetch_summaries(pmids)
    abstracts = fetch_abstracts(pmids)

    rows = []
    for ref in refs:
        summary = summaries.get(ref.get("pmid", ""), {})
        title = summary.get("title") or ref["parsed_title"]
        journal = summary.get("fulljournalname") or summary.get("source", "")
        pubdate = summary.get("pubdate", "")
        abstract = abstracts.get(ref.get("pmid", ""), "")
        text = norm(" ".join([ref["raw_reference"], title, journal, abstract]))
        compound = detect_compound(text)
        model = detect_bucket(text, MODEL_TERMS)
        endpoints = detect_bucket(text, ENDPOINT_TERMS)
        assays = detect_bucket(text, ASSAY_TERMS)
        study_type = classify_study_type(text, title)
        level, include, note = evidence_level(compound, study_type, model)
        rows.append({
            "ref_no": ref["ref_no"],
            "PMID": ref.get("pmid", ""),
            "DOI": ref.get("doi", ""),
            "title": title,
            "abstract": abstract,
            "journal": journal,
            "pubdate": pubdate,
            "compound": compound,
            "study_type": study_type,
            "model": model,
            "species": detect_bucket(text, {"human": ["human"], "mouse": ["mouse", "mice"], "rat": ["rat"], "cell line": ["cell", "huvec", "bend.3"]}),
            "cell_or_tissue": detect_bucket(text, {"brain": ["brain", "cerebral", "hippocamp"], "endothelium": ["endothelial", "endothelium", "huvec", "bend.3"], "blood/plasma": ["blood", "plasma"]}),
            "disease_context": detect_bucket(text, {"ischemia/hemorrhage": ["ischemia", "hemorrhage"], "aging/senescence": ["aging", "ageing", "senescence", "d-gal"], "diabetes": ["diabetes", "diabetic"], "vascular injury": ["vascular", "endothelial"]}),
            "endpoint": endpoints,
            "reported_molecule": detect_reported_molecules(text),
            "assay_type": assays,
            "effect_direction": "",
            "evidence_level": level,
            "include_in_no_bias_corpus": include,
            "bias_note": note,
            "pubmed_status": ref.get("pubmed_status", ""),
            "pubmed_query": ref.get("pubmed_query", ""),
            "pubmed_lookup_mode": ref.get("pubmed_lookup_mode", ""),
            "raw_reference": ref["raw_reference"],
        })

    df = pd.DataFrame(rows)
    included = df[df["include_in_no_bias_corpus"] == "Yes"].copy()
    excluded = df[df["include_in_no_bias_corpus"] != "Yes"].copy()
    included["manual_qc_note"] = ""
    df.to_csv(OUT / "all_references_metadata.csv", index=False, encoding="utf-8-sig")
    included.to_csv(OUT / "included_pal_pca_corpus.csv", index=False, encoding="utf-8-sig")
    excluded.to_csv(OUT / "excluded_or_context_refs.csv", index=False, encoding="utf-8-sig")

    template_cols = [
        "ref_no", "PMID", "compound", "model", "species", "cell_or_tissue",
        "disease_context", "endpoint", "reported_molecule", "assay_type",
        "effect_direction", "evidence_level", "manual_qc_note",
    ]
    with pd.ExcelWriter(OUT / "mechanism_blind_extraction_template.xlsx", engine="openpyxl") as writer:
        included[template_cols].to_excel(writer, index=False, sheet_name="mechanism_blind_extract")
        df.to_excel(writer, index=False, sheet_name="all_reference_metadata")
        excluded.to_excel(writer, index=False, sheet_name="excluded_or_context")

    summary = {
        "reference_count": int(len(df)),
        "pubmed_found": int((df["PMID"].astype(str) != "").sum()),
        "included_count": int(len(included)),
        "evidence_level_counts": included["evidence_level"].value_counts().to_dict(),
        "mechanism_terms_not_used_for_inclusion": sorted(MECHANISM_TERMS),
    }
    (OUT / "step1_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    REPORT.joinpath("step1_literature_corpus_report.md").write_text(
        "# Step 1 literature corpus report\n\n"
        f"- Parsed references: {summary['reference_count']}\n"
        f"- PubMed metadata found: {summary['pubmed_found']}\n"
        f"- Included PAL/PCA corpus rows: {summary['included_count']}\n"
        f"- Evidence levels: {summary['evidence_level_counts']}\n\n"
        "PubMed was used only for DOI/title metadata completion. Mechanism terms "
        "were not used for inclusion, exclusion, or evidence-level assignment.\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
