from __future__ import annotations

import csv
import json
import math
import os
import re
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pandas as pd
from docx import Document


REPO_ROOT = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("PAL_PCA_MANUSCRIPT_DIR", REPO_ROOT))
ROOT = Path(os.environ.get("PAL_PCA_PIPELINE_ROOT", REPO_ROOT / "pipeline_outputs"))
DOCX = BASE / "PAL_PCA_brain_endothelial_journal_manuscript_current_results.docx"
XLSX = BASE / "Supplementary_Data_current_results.xlsx"
REPORT = BASE / "data_accuracy_audit_20260714.md"
MACHINE = BASE / "data_accuracy_audit_20260714.json"

NS = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL_NS = {"r": "http://schemas.openxmlformats.org/package/2006/relationships"}
DOC_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def read(rel: str, **kwargs) -> pd.DataFrame:
    return pd.read_csv(ROOT / rel, **kwargs)


def xlsx_rows(path: Path) -> dict[str, list[list[str]]]:
    """Read the artifact-tool XLSX directly because openpyxl does not parse its x: prefixes."""
    with ZipFile(path) as zf:
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        target_by_id = {r.attrib["Id"]: r.attrib["Target"].lstrip("/") for r in rels.findall("r:Relationship", REL_NS)}
        out: dict[str, list[list[str]]] = {}
        for sheet in wb.findall("x:sheets/x:sheet", NS):
            name = sheet.attrib["name"]
            rid = sheet.attrib[f"{{{DOC_REL}}}id"]
            root = ET.fromstring(zf.read(target_by_id[rid]))
            rows: list[list[str]] = []
            for row in root.findall("x:sheetData/x:row", NS):
                cells: dict[int, str] = {}
                for cell in row.findall("x:c", NS):
                    ref = cell.attrib["r"]
                    letters = re.match(r"[A-Z]+", ref).group(0)
                    col = 0
                    for ch in letters:
                        col = col * 26 + ord(ch) - 64
                    v = cell.find("x:v", NS)
                    cells[col - 1] = "" if v is None or v.text is None else v.text
                if cells:
                    width = max(cells) + 1
                    rows.append([cells.get(i, "") for i in range(width)])
            out[name] = rows
        return out


def csv_rows(path: Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        return [[v for v in row] for row in csv.reader(f)]


def trim_rows(rows: list[list[str]]) -> list[list[str]]:
    out = []
    for row in rows:
        while row and row[-1] == "":
            row = row[:-1]
        out.append(row)
    while out and not out[-1]:
        out.pop()
    return out


findings: list[dict] = []


def check(item: str, ok: bool, observed, expected, severity="critical"):
    findings.append({"item": item, "status": "PASS" if ok else "FAIL", "observed": str(observed),
                     "expected": str(expected), "severity": severity})


# Authoritative sources from the current rerun only.
targets = read("03_target_prediction/04_outputs/no_bias_retained_targets.csv")
disease_rows = read("04a_disease_context_database/04_outputs/accepted_disease_context_database_rows.csv")
disease_targets = read("04a_disease_context_database/04_outputs/accepted_disease_context_targets.csv")
disease = read("05_intersection/04_outputs/broad_disease_intersection.csv")
cell = read("05_intersection/04_outputs/refined_structure_cell_intersection.csv")
layers = read("05_intersection/04_outputs/layer_intersection_summary.csv")
ranked = read("09_prioritization/04_outputs/gene_level_multi_evidence_rank.csv")
enrich = read("07_pathway_analysis/04_outputs/formal_enrichment/layered_formal_pathway_priority_terms.csv")
enrich_summary = read("07_pathway_analysis/04_outputs/formal_enrichment_summary.csv")
axes = read("07_pathway_analysis/04_outputs/mechanism_axis/mechanism_axis_summary.csv")
axis_membership = read("07_pathway_analysis/04_outputs/mechanism_axis/mechanism_axis_term_membership.csv")
omics_registry = read("04_disease_context/04_outputs/omics_dataset_registry_runtime.csv")
wgcna = read("06_network/04_outputs/wgcna/wgcna_module_trait_correlations.csv")
ucell = read("06_network/04_outputs/cell_state_signature/ucell_celltype_disease_comparison.csv")
progeny = read("06_network/04_outputs/regulatory_pathway_activity/progeny_pathway_activity.csv")
replication = read("06_network/04_outputs/candidate_validation_gene_rows.csv")
pvar = read("04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/GSE216004_bulk_BMEC_aging_pca_variance.csv")
pca = read("04_disease_context/04_outputs/processed_omics_rebuild/pca_qc/GSE216004_bulk_BMEC_aging_pca_coordinates.csv")

# Core counts.
experimental = targets["Evidence_strength"].str.contains("experimental", case=False, na=False)
check("Retained target rows", len(targets) == 357, len(targets), 357)
check("Unique target genes", targets["Target symbol"].nunique() == 178, targets["Target symbol"].nunique(), 178)
for compound, rows, genes in [("PAL", 178, 128), ("PCA", 179, 123)]:
    sub = targets[targets.Compound.eq(compound)]
    check(f"{compound} retained rows", len(sub) == rows, len(sub), rows)
    check(f"{compound} unique genes", sub["Target symbol"].nunique() == genes, sub["Target symbol"].nunique(), genes)
check("Experimental-evidence rows", experimental.sum() == 12, int(experimental.sum()), 12)
check("Prediction-only rows", (~experimental).sum() == 345, int((~experimental).sum()), 345)
check("Accepted disease source rows", len(disease_rows) == 4385, len(disease_rows), 4385)
check("Disease-context genes", len(disease_targets) == 3505, len(disease_targets), 3505)
check("Disease intersection genes", disease["Gene symbol"].nunique() == 73, disease["Gene symbol"].nunique(), 73)
check("Brain-vascular genes", cell["Gene symbol"].nunique() == 35, cell["Gene symbol"].nunique(), 35)
check("Brain-vascular rows", len(cell) == 36, len(cell), 36)
dgenes, cgenes = set(disease["Gene symbol"]), set(cell["Gene symbol"])
partition = (len(dgenes - cgenes), len(dgenes & cgenes), len(cgenes - dgenes), 178 - len(dgenes | cgenes))
check("Exact layer partition (disease/shared/brain/neither)", partition == (52, 21, 14, 91), partition, (52, 21, 14, 91))
cell_counts = cell.cell_layer.value_counts().to_dict()
check("Cell-context row counts", cell_counts == {"brain_endothelial": 32, "brain_endothelial_capillary": 2,
                                                 "brain_endothelial_venous": 1, "brain_pericyte": 1},
      cell_counts, {"brain_endothelial": 32, "brain_endothelial_capillary": 2,
                    "brain_endothelial_venous": 1, "brain_pericyte": 1})
check("Enabled omics target sets", int(omics_registry.enabled.sum()) == 9, int(omics_registry.enabled.sum()), 9)

# STRING networks.
for prefix, nodes_expected, connected_expected, edges_expected in [
    ("disease_layer__disease_phenotype_string", 73, 62, 107),
    ("cell_layer__brain_endothelial_string", 32, 21, 19),
]:
    nodes = read(f"06_network/04_outputs/formal_string_ppi/{prefix}_nodes.csv")
    edges = pd.read_csv(ROOT / f"06_network/04_outputs/formal_string_ppi/{prefix}_edges.tsv", sep="\t")
    check(f"{prefix} nodes", len(nodes) == nodes_expected, len(nodes), nodes_expected)
    check(f"{prefix} connected nodes", int((nodes.degree > 0).sum()) == connected_expected,
          int((nodes.degree > 0).sum()), connected_expected)
    check(f"{prefix} edges", len(edges) == edges_expected, len(edges), edges_expected)

# Enrichment and axis values.
check("Formal enrichment retained terms", len(enrich) == 952, len(enrich), 952)
counts = enrich.gene_list_type.str.startswith("ppi_core").value_counts().to_dict()
check("Formal enrichment PPI/WGCNA split", (int(enrich.gene_list_type.str.startswith("ppi_core").sum()),
      int(enrich.gene_list_type.str.startswith("wgcna_").sum())) == (940, 12),
      (int(enrich.gene_list_type.str.startswith("ppi_core").sum()), int(enrich.gene_list_type.str.startswith("wgcna_").sum())), (940, 12))
check("Successful enrichment lists", int(enrich_summary.gprofiler_status.eq("ok").sum()) == 5,
      int(enrich_summary.gprofiler_status.eq("ok").sum()), 5)
check("Enrichment filters in retained data", bool((enrich.p_value <= .05).all() and (enrich.intersection_size >= 3).all()
      and enrich.term_size.between(10, 500).all()),
      f"max FDR={enrich.p_value.max():.6g}; min hits={enrich.intersection_size.min()}; term size={enrich.term_size.min()}-{enrich.term_size.max()}",
      "FDR<=0.05; hits>=3; term size 10-500")

expected_axes = {
    "cell_layer_brain_endothelial__AX001": (15, 13, 2.693929e-9, 130.5102),
    "cell_layer_brain_endothelial__AX002": (14, 12, 1.595133e-6, 83.8114),
    "cell_layer_brain_endothelial__AX003": (9, 11, 1.974225e-3, 32.2091),
    "cell_layer_brain_endothelial__AX004": (1, 4, 2.983373e-2, 3.5416),
}
for axis_id, exp in expected_axes.items():
    row = axes.loc[axes.axis_id.eq(axis_id)].iloc[0]
    obs = (int(row.term_count), int(row.hit_gene_count), float(row.min_p_value), float(row.axis_strength_score))
    ok = obs[:2] == exp[:2] and math.isclose(obs[2], exp[2], rel_tol=5e-7) and math.isclose(obs[3], exp[3], abs_tol=5e-4)
    check(axis_id, ok, obs, exp)

# Correct consolidated disease PI3K-family display metric using the pipeline's published formula.
ids = ["disease_layer_disease_phenotype__AX001", "disease_layer_disease_phenotype__AX002"]
am = axis_membership[axis_membership.axis_id.isin(ids)]
genes = set()
for value in am.hit_genes.dropna():
    genes.update(g.strip() for g in value.split(";") if g.strip())
consolidated_strength = -math.log10(am.p_value.min()) * math.log2(1 + len(am)) * math.log2(1 + len(genes))
check("Consolidated disease PI3K-family term records", len(am) == 184, len(am), 184)
check("Consolidated disease PI3K-family unique genes", len(genes) == 28, len(genes), 28)
check("Consolidated disease PI3K-family strength", math.isclose(consolidated_strength, 359.2412, abs_tol=5e-4),
      f"{consolidated_strength:.4f}", "359.2412")

# Candidate rankings and Figure 3 inputs.
brain = ranked[(ranked.analysis_unit == "cell_layer:brain_endothelial") & (ranked.rank_within_analysis_unit <= 10)].sort_values("rank_within_analysis_unit")
disease_top = ranked[(ranked.analysis_unit == "disease_layer:disease_phenotype") & (ranked.rank_within_analysis_unit <= 10)].sort_values("rank_within_analysis_unit")
check("Disease top-10 order", disease_top.gene.tolist() == ["ESR1","IGF1R","EP300","CDK2","PTGS2","PIK3CD","GSK3B","ADRB2","ADRA2C","EGFR"], disease_top.gene.tolist(), "manuscript order")
check("Brain-endothelial top-10 order", brain.gene.tolist() == ["GSK3B","EP300","PTGS2","ACHE","MMP9","IGF1R","DYRK1A","ADRB2","PIK3CD","ADRB1"], brain.gene.tolist(), "manuscript/Figure 3 order")
hardcoded = pd.DataFrame({
    "gene": ["GSK3B","EP300","PTGS2","ACHE","MMP9","IGF1R","DYRK1A","ADRB2","PIK3CD","ADRB1"],
    "multi_evidence_rank_score": [9.45,9.45,8.6125,8.6125,8.6125,8.6125,8.4125,8.1125,8.1125,8.1125],
    "best_omics_abs_log2FC": [0.4795,0.5582,1.6868,1.6739,6.2134,0.4389,0.5110,0.6892,1.3945,1.5976],
    "best_omics_padj": [4.2137e-8,8.4966e-7,5.8994e-13,2.7085e-5,5.0876e-4,0.03417,0.006775,0.0001536,0.001520,0.005579],
    "ppi_degree": [4,3,1,1,1,2,1,1,2,1],
    "best_abs_kME": [0.9462,0.9386,0.9453,0.9362,0.8547,0.8781,0.9306,0.9053,0.8476,0.8778],
    "pathway_formal_hit_count": [19,19,9,8,6,15,4,12,10,13],
})
merged = hardcoded.merge(brain, on="gene", suffixes=("_fig", "_src"))
for col, atol in [("multi_evidence_rank_score", 5e-5), ("best_omics_abs_log2FC", 5e-5),
                  ("best_omics_padj", 5e-6), ("ppi_degree", 0), ("best_abs_kME", 5e-5),
                  ("pathway_formal_hit_count", 0)]:
    delta = (merged[f"{col}_fig"] - merged[f"{col}_src"]).abs()
    check(f"Figure 3 {col}", bool((delta <= atol).all()), f"max delta={delta.max():.3g}", f"<={atol}")

# BMEC/PCA/WGCNA/directional statistics.
check("BMEC PCA samples", len(pca) == 12, len(pca), 12)
pc = dict(zip(pvar.component, pvar.variance_fraction * 100))
check("BMEC PCA explained variance", math.isclose(pc["PC1"], 19.1883, abs_tol=5e-4) and math.isclose(pc["PC2"], 14.6489, abs_tol=5e-4), (pc["PC1"], pc["PC2"]), (19.1883, 14.6489))
m1 = wgcna[(wgcna.dataset_id == "GSE216004_bulk_BMEC_aging") & (wgcna.module == "M001")].iloc[0]
check("WGCNA M001 statistics", int(m1.module_gene_count) == 476 and math.isclose(m1.module_trait_cor, .9909714102, rel_tol=1e-9)
      and math.isclose(m1.module_trait_pvalue, 4.653758e-10, rel_tol=1e-6) and math.isclose(m1.module_trait_padj, 1.908041e-8, rel_tol=1e-6),
      (m1.module_gene_count, m1.module_trait_cor, m1.module_trait_pvalue, m1.module_trait_padj), "476; .990971; 4.653758e-10; 1.908041e-8")
u = ucell[ucell.analysis_unit.eq("cell_layer:brain_endothelial")].iloc[0]
check("Directional signature statistics", (int(u.case_n_samples), int(u.control_n_samples)) == (11,12)
      and math.isclose(u.ucell_delta_disease_vs_control, -.0274572, abs_tol=1e-7)
      and math.isclose(u.ucell_p_value, .410064, abs_tol=1e-6) and math.isclose(u.ucell_fdr, .524706, abs_tol=1e-6),
      (u.case_n_samples,u.control_n_samples,u.ucell_delta_disease_vs_control,u.ucell_p_value,u.ucell_fdr), "11,12,-.0274572,.410064,.524706")
pr = progeny[(progeny.analysis_unit.eq("cell_layer:brain_endothelial")) & progeny.pathway.eq("PI3K")].iloc[0]
check("PROGENy PI3K statistics", math.isclose(pr.progeny_delta_disease_vs_control,-.643145,abs_tol=1e-6)
      and math.isclose(pr.progeny_p_value,.748033,abs_tol=1e-6) and math.isclose(pr.progeny_fdr,.805574,abs_tol=1e-6),
      (pr.progeny_delta_disease_vs_control,pr.progeny_p_value,pr.progeny_fdr), "-.643145,.748033,.805574")
check("No PROGENy pathway FDR-significant", bool((progeny.progeny_fdr > .05).all()),
      f"minimum FDR={progeny.progeny_fdr.min():.6g}; statuses={progeny.activity_status.value_counts().to_dict()}", "all FDR > 0.05")
check("No independent replication tier", set(replication.replication_tier) == {"not_independent_single_source"}, set(replication.replication_tier), {"not_independent_single_source"})

# Workbook tables must be exact cell-for-cell mirrors of the current rerun CSVs.
sheet_sources = {
    "S1_TargetEvidence": ROOT / "03_target_prediction/04_outputs/no_bias_retained_targets.csv",
    "S2_DiseaseContext": ROOT / "04a_disease_context_database/04_outputs/accepted_disease_context_targets.csv",
    "S3_OmicsRegistry": ROOT / "04_disease_context/04_outputs/omics_dataset_registry_runtime.csv",
    "S4_DiseaseIntersect": ROOT / "05_intersection/04_outputs/broad_disease_intersection.csv",
    "S5_CellIntersect": ROOT / "05_intersection/04_outputs/refined_structure_cell_intersection.csv",
    "S6_NetworkEvidence": ROOT / "06_network/04_outputs/candidate_validation_gene_rows.csv",
    "S7_Enrichment": ROOT / "07_pathway_analysis/04_outputs/formal_enrichment/layered_formal_pathway_priority_terms.csv",
    "S8_Ranking": ROOT / "09_prioritization/04_outputs/gene_level_multi_evidence_rank.csv",
}
book = xlsx_rows(XLSX)
for sheet, src in sheet_sources.items():
    actual = trim_rows(book[sheet])
    expected = trim_rows(csv_rows(src))
    ok = actual == expected
    detail = f"{len(actual)-1} data rows, {len(actual[0]) if actual else 0} columns"
    if not ok:
        mismatch = next(((i,j,actual[i][j] if i < len(actual) and j < len(actual[i]) else '<missing>',
                          expected[i][j] if i < len(expected) and j < len(expected[i]) else '<missing>')
                         for i in range(max(len(actual),len(expected)))
                         for j in range(max(len(actual[i]) if i < len(actual) else 0, len(expected[i]) if i < len(expected) else 0))
                         if (actual[i][j] if i < len(actual) and j < len(actual[i]) else '<missing>') !=
                            (expected[i][j] if i < len(expected) and j < len(expected[i]) else '<missing>')), None)
        detail += f"; first mismatch={mismatch}"
    check(f"Workbook {sheet} exact source mirror", ok, detail, f"{len(expected)-1} rows; exact cell values")

# Manuscript contains all required corrected numeric statements.
doc = Document(DOCX)
text = "\n".join(p.text for p in doc.paragraphs)
required = ["357 retained compound-target rows", "3,505 genes", "Seventy-three genes", "35 genes",
            "r = 0.991", "1.91 × 10−8", "952 priority terms", "940 were derived", "12 from contextual WGCNA",
            "11 Alzheimer disease and 12 control", "delta −0.643", "FDR = 0.806"]
for phrase in required:
    check(f"Manuscript statement present: {phrase}", phrase in text, phrase in text, True)
check("Manuscript enrichment inequality", "FDR ≤ 0.05" in text and "FDR < 0.05" not in text,
      "FDR ≤ present=" + str("FDR ≤ 0.05" in text) + "; FDR < present=" + str("FDR < 0.05" in text), "use ≤ consistently", severity="major")
check("Manuscript enrichment list-size eligibility", "input gene list containing at least 15 genes" in text,
      "input gene list containing at least 15 genes" in text, True, severity="major")

summary = {
    "source_scope": str(ROOT),
    "checks": len(findings),
    "passes": sum(f["status"] == "PASS" for f in findings),
    "failures": sum(f["status"] == "FAIL" for f in findings),
    "findings": findings,
}
MACHINE.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
lines = ["# Current-results manuscript data accuracy audit", "",
         f"- Authoritative source: `{ROOT}`", f"- Checks: {summary['checks']}",
         f"- Passed: {summary['passes']}", f"- Failed: {summary['failures']}", "",
         "| Status | Item | Observed | Expected |", "|---|---|---|---|"]
for f in findings:
    lines.append(f"| {f['status']} | {f['item']} | {f['observed'].replace('|','/')} | {f['expected'].replace('|','/')} |")
REPORT.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(json.dumps({k: summary[k] for k in ("checks","passes","failures")}, ensure_ascii=False))
if summary["failures"]:
    print("Failures:")
    for f in findings:
        if f["status"] == "FAIL":
            print(f"- {f['item']}: observed={f['observed']}; expected={f['expected']}")
