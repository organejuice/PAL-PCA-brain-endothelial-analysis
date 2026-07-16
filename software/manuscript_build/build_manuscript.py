import os
from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.section import WD_SECTION
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

REPO_ROOT = Path(__file__).resolve().parents[2]
ROOT = Path(os.environ.get("PAL_PCA_MANUSCRIPT_DIR", REPO_ROOT))
FIG = ROOT / "figures"
OUT = ROOT / "PAL_PCA_brain_endothelial_journal_manuscript_current_results.docx"

doc = Document()
sec = doc.sections[0]
sec.top_margin = Inches(0.8)
sec.bottom_margin = Inches(0.75)
sec.left_margin = Inches(0.85)
sec.right_margin = Inches(0.85)

styles = doc.styles
normal = styles["Normal"]
normal.font.name = "Times New Roman"
normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
normal.font.size = Pt(10.5)
normal.paragraph_format.line_spacing = 1.15
normal.paragraph_format.space_after = Pt(5)
normal.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

for name, size, color in [("Title", 17, "17365D"), ("Heading 1", 13.5, "17365D"), ("Heading 2", 11.5, "2F5597"), ("Heading 3", 10.5, "404040")]:
    st = styles[name]
    st.font.name = "Arial"
    st._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    st.font.size = Pt(size)
    st.font.bold = True
    st.font.color.rgb = RGBColor.from_string(color)
    st.paragraph_format.space_before = Pt(10 if name != "Title" else 0)
    st.paragraph_format.space_after = Pt(5)

def set_cell_shading(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)

def set_repeat_table_header(row):
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)

def set_row_cant_split(row):
    tr_pr = row._tr.get_or_add_trPr()
    cant_split = OxmlElement("w:cantSplit")
    tr_pr.append(cant_split)

def add_caption(text):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after = Pt(8)
    r = p.add_run(text)
    r.font.name = "Times New Roman"
    r.font.size = Pt(9)
    return p

def add_figure(path, width, caption):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(5)
    p.paragraph_format.space_after = Pt(2)
    p.add_run().add_picture(str(path), width=Inches(width))
    add_caption(caption)

def add_table(title, headers, rows, widths=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(3)
    r = p.add_run(title)
    r.bold = True
    r.font.size = Pt(9.5)
    table = doc.add_table(rows=1, cols=len(headers))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    hdr = table.rows[0]
    set_repeat_table_header(hdr)
    set_row_cant_split(hdr)
    for i, h in enumerate(headers):
        cell = hdr.cells[i]
        cell.text = h
        set_cell_shading(cell, "D9EAF7")
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        for rr in cell.paragraphs[0].runs:
            rr.bold = True
            rr.font.name = "Arial"
            rr.font.size = Pt(8.5)
    for row in rows:
        new_row = table.add_row()
        set_row_cant_split(new_row)
        cells = new_row.cells
        for i, value in enumerate(row):
            cells[i].text = str(value)
            cells[i].vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            for p0 in cells[i].paragraphs:
                p0.paragraph_format.space_after = Pt(1)
                for rr in p0.runs:
                    rr.font.size = Pt(8.2)
                    rr.font.name = "Times New Roman"
    if widths:
        for row in table.rows:
            for i, width in enumerate(widths):
                row.cells[i].width = Inches(width)
    return table

title = doc.add_paragraph(style="Title")
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
title.add_run("Layer-separated computational pharmacology prioritizes an IGF1R–PI3K–AKT–GSK3β hypothesis for protocatechuic aldehyde and protocatechuic acid in aging-associated brain endothelial dysfunction")

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("[Authors to be completed]")
r.bold = True
r.font.name = "Arial"
r.font.size = Pt(10.5)
p = doc.add_paragraph("[Affiliations to be completed]\n[Corresponding author and e-mail to be completed]")
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(12)

doc.add_heading("Abstract", level=1)
abstract = (
    "Background: Blood-brain barrier dysfunction is increasingly recognized as an early and biologically relevant component of cognitive decline and Alzheimer disease. Protocatechuic aldehyde (PAL) and protocatechuic acid (PCA) have reported vascular and neuroprotective activities, but their disease-level and brain-endothelial mechanisms have not been separated systematically. "
    "Methods: We performed a mechanism-unbiased, layer-separated computational analysis of PAL and PCA. Compound-specific targets were assembled from experimental activity databases and prediction platforms. Aging-, Alzheimer disease-, brain-, and vascular-associated genes were obtained independently from ontology, genetic-association, target-disease, and Gene Ontology resources. Public bulk and single-cell/pseudobulk transcriptomic data were analyzed as a distinct brain-vascular context layer. Drug-target/disease and drug-target/omics intersections were constructed without using prespecified mechanism terms. High-confidence protein association networks, weighted gene co-expression network analysis, functional enrichment, mechanism-axis clustering, and multi-evidence ranking were then applied. "
    "Results: The target collection contained 357 retained compound-target rows, of which 345 were prediction-supported and 12 had compound-specific experimental activity evidence. The disease-context search yielded 3,505 genes. Seventy-three genes formed the disease-layer intersection, whereas 35 genes formed the refined brain-vascular intersection; 32 of the latter mapped to the brain-endothelial layer. Disease-layer priorities included ESR1, IGF1R, EP300, CDK2, PTGS2, PIK3CD, and GSK3B. Brain-endothelial priorities were GSK3B, EP300, PTGS2, ACHE, MMP9, IGF1R, DYRK1A, ADRB2, PIK3CD, and ADRB1. Formal enrichment converged on PI3K-AKT/growth signaling in both layers, with amyloid-beta response emerging as a brain-endothelial contextual axis. In aging brain microvascular endothelial data, GSK3B, EP300, PTGS2, MMP9, IGF1R, and PIK3CD were increased, and the leading co-expression module was strongly associated with the aging contrast (r = 0.991; adjusted P = 1.91 × 10−8). However, sample-level signature and PROGENy analyses did not reach false-discovery-rate significance. "
    "Conclusions: The current evidence prioritizes an IGF1R-PI3K-AKT-GSK3β-centered experimental hypothesis, with MMP9, endothelial junction integrity, and amyloid-beta response as downstream readouts. Because most compound-target relationships are prediction-supported and no PAL/PCA-treated brain-endothelial omics or phosphoproteomics data were available, this mechanism should be regarded as a testable hypothesis rather than a confirmed mode of action."
)
doc.add_paragraph(abstract)
p = doc.add_paragraph()
r = p.add_run("Keywords: ")
r.bold = True
p.add_run("protocatechuic aldehyde; protocatechuic acid; blood-brain barrier; brain endothelial cells; Alzheimer disease; PI3K-AKT; GSK3β; multi-omics")

doc.add_heading("1. Introduction", level=1)
intro_paras = [
    "The blood-brain barrier (BBB) is formed principally by specialized brain endothelial cells supported by pericytes, astrocytic endfeet, basement membrane, and other components of the neurovascular unit. Its selective transport and junctional properties are required for neuronal homeostasis, and their disruption is increasingly linked to neurological disease [1]. Human imaging and cerebrospinal-fluid studies indicate that capillary injury and BBB leakage can occur early in cognitive dysfunction, including stages that precede overt dementia [2]. APOE4-associated pericyte injury and barrier disruption further support a vascular contribution to cognitive decline that is not reducible to amyloid and tau alone [3].",
    "Brain endothelial dysfunction is also mechanistically connected to amyloid-beta (Aβ). Experimental work has shown that Aβ can impair endothelial junctional programs and activate GSK3β-associated disruption of Wnt/β-catenin signaling; restoring this pathway can improve barrier phenotypes in Alzheimer disease models [4]. These observations make brain endothelium a biologically distinct treatment context rather than a passive extension of a general disease-gene list. Accordingly, disease-wide target associations and cell-specific molecular changes should be analyzed separately before their convergence is interpreted.",
    "Protocatechuic aldehyde (3,4-dihydroxybenzaldehyde; PAL) and protocatechuic acid (3,4-dihydroxybenzoic acid; PCA) are related phenolic compounds associated with Salvia miltiorrhiza and dietary polyphenol metabolism. PAL can be oxidized to PCA in vivo [5,6], and PCA has been detected in rat brain microdialysates after oral administration of Danshen extract [7]. Experimental studies report BBB-protective or endothelial effects of PAL and PCA in cerebral ischemia, intracerebral hemorrhage, inflammatory endothelial injury, and other vascular contexts [8-12]. In particular, physiological concentrations of PCA increased AKT and eNOS phosphorylation in an inflammatory endothelial model, providing independent biological plausibility for an AKT-centered hypothesis [10]. However, the existing literature spans different compounds, tissues, injury models, and endpoints, and does not by itself establish a unified brain-endothelial mechanism in aging or Alzheimer disease.",
    "Network pharmacology analyses can easily become circular if mechanism terms are used to select targets and the same targets are subsequently enriched for those mechanisms. To reduce this risk, we applied a layer-separated, mechanism-unbiased workflow in which compound-target evidence, disease-context databases, and brain-vascular omics were collected independently. We asked two related questions: which PAL/PCA targets intersect the broad aging-Alzheimer-brain disease context, and which targets intersect molecular changes in brain-vascular cell layers? We then tested whether the independently constructed layers converged at the network and pathway levels. The objective was not to claim a pharmacological mechanism, but to define a ranked, falsifiable pathway hypothesis for subsequent experiments."
]
for t in intro_paras:
    doc.add_paragraph(t)

doc.add_heading("2. Materials and methods", level=1)
doc.add_heading("2.1 Study design and evidence separation", level=2)
doc.add_paragraph(
    "The analysis used a prespecified evidence-separation principle. Compound-target evidence was generated without disease or mechanism terms. Disease-context genes were collected independently from aging-, Alzheimer disease-, brain-, cognition-, and vascular-related ontology and database records. Brain-vascular omics were analyzed as cell- and tissue-context evidence rather than as disease-target databases. Two intersections were therefore retained: a disease layer (compound targets intersected with database-derived disease genes) and a refined brain-vascular layer (compound targets intersected directly with retained omics genes). The disease layer was not used as a prefilter for the brain-vascular layer. Direction of differential expression was added only after target-set construction and was not used to rescue excluded targets. Molecular docking and molecular dynamics were outside the scope of this analysis. The complete layer-separated workflow is shown in Figure 1."
)
add_figure(FIG / "Figure_1_study_design.png", 6.9,
           "Figure 1. Layer-separated study design. Compound-target, disease-context, and brain-vascular omics evidence were constructed independently. The disease layer and refined brain-vascular intersection were analyzed separately before network and pathway integration.")

doc.add_heading("2.2 Compound definition and target evidence", level=2)
doc.add_paragraph(
    "PAL and PCA were standardized using PubChem compound records (CIDs 8768 and 72, respectively). Compound-specific experimental activity evidence was obtained from ChEMBL and BindingDB, while SwissTargetPrediction and the Similarity Ensemble Approach (SEA) supplied prediction-level evidence [13-16]. ChEMBL rows were restricted to human or mouse single-protein binding assays with activity values reported in nanomolar units. BindingDB records required exact-SMILES matching, human or mouse targets, and non-right-censored affinity values. Prediction-platform exports were retained as exploratory evidence and were not reclassified as experimental binding. Target identifiers were mapped to approved gene symbols, and duplicate compound-gene-source records were collapsed while preserving source provenance. The complete retained compound-target evidence is provided in Supplementary Table S1, and source-level provenance is visualized in Supplementary Figure S1."
)

doc.add_heading("2.3 Disease-context gene acquisition", level=2)
doc.add_paragraph(
    "Disease-context genes were assembled from EFO ontology expansion, the NHGRI-EBI GWAS Catalog, the Open Targets Platform, and QuickGO [17-19]. Search concepts covered aging, Alzheimer disease, cognition, brain phenotypes, and vascular/BBB-related terms. Database rows were retained according to source-specific evidence rules and were categorized as high or medium confidence before gene-level deduplication. Literature-derived mechanism terms were not used to include genes in this layer. The accepted disease-context gene set and its source provenance are listed in Supplementary Table S2."
)

doc.add_heading("2.4 Brain-vascular transcriptomic context", level=2)
doc.add_paragraph(
    "Nine enabled public omics target sets were processed, comprising bulk brain microvascular endothelial cell (BMEC) aging data and cell-type-resolved Alzheimer disease brain-vascular datasets. The GSE216004 BMEC dataset [25] contained six 2-month and six 24-month mouse samples and was analyzed from raw gene-level counts with DESeq2 size-factor normalization and a Wald test using a sex-plus-age-group design when the design matrix was full rank [27]. Cell-type-resolved Alzheimer disease analyses included the GSE163577 human brain vascular atlas [26]. Single-cell or single-nucleus counts were summarized at donor/sample or sample-region level and tested as pseudobulk profiles with edgeR quasi-likelihood generalized linear models, avoiding treatment of cells as independent biological replicates [28,29]. Across active datasets, formal retained genes required Benjamini-Hochberg-adjusted P ≤ 0.05 and |log2 fold change| ≥ 0.25. Analysis units were kept distinct (brain endothelial, capillary endothelial, venous endothelial, and pericyte), and no cross-cell-type pooling was permitted. The principal brain-endothelial set contained 32 refined genes; the smaller capillary, venous, and pericyte sets were treated as annotation-level contexts because of their limited gene counts. Dataset roles, thresholds, and analysis units are documented in Supplementary Table S3; BMEC sample-correlation and differential-expression diagnostics are shown in Supplementary Figure S3."
)

doc.add_heading("2.5 Intersection and multi-evidence ranking", level=2)
doc.add_paragraph(
    "The disease intersection was the overlap of the complete compound-target gene set with the independently derived disease-context gene set. The refined brain-vascular intersection was the direct overlap of compound targets with retained cell-layer omics genes. The complete disease-layer and refined brain-vascular intersections are reported in Supplementary Table S4 and Supplementary Table S5, respectively. Ranking integrated the number and class of compound-target sources, formal omics support, direction and magnitude of differential expression, high-confidence network connectivity, hub consistency, co-expression module membership, module eigengene connectivity (kME), functional enrichment support, and whether both PAL and PCA supported the same target. Prediction support was never counted as experimental activity, and no single data type was treated as causal evidence."
)

doc.add_heading("2.6 Protein association and co-expression analyses", level=2)
doc.add_paragraph(
    "Protein functional-association networks were obtained from STRING for each biological layer separately, using Homo sapiens, a required combined score of 700, and zero added nodes [20]. Network cores were defined from connected nodes and maximal clique centrality/degree criteria; network association was interpreted as functional context rather than compound binding. Weighted gene co-expression network analysis (WGCNA, version 1.74) was applied to datasets with adequate sample-level expression matrices [21]. A soft-thresholding power of 4 and a minimum module size of 30 were used for the BMEC aging dataset. Trait-associated modules required |r| ≥ 0.5 and Benjamini-Hochberg-adjusted P ≤ 0.10. Refined target genes were projected into modules; module membership did not expand the target intersection. Gene-level network, co-expression, and validation metrics are provided in Supplementary Table S6; hub-stability and WGCNA diagnostic plots are shown in Supplementary Figures S2 and S4."
)

doc.add_heading("2.7 Functional enrichment and mechanism-axis construction", level=2)
doc.add_paragraph(
    "Functional enrichment was performed with g:Profiler against Gene Ontology Biological Process, KEGG, Reactome, and WikiPathways [22]. The primary enrichment inputs were layer-specific STRING/PPI-core genes; trait-associated WGCNA modules were used as contextual inputs. Formal enrichment required an input gene list containing at least 15 genes. Terms were required to contain 10-500 genes, include at least three input hits, and satisfy FDR ≤ 0.05. Significant terms were clustered by weighted hit-gene Jaccard similarity (cutoff 0.20; at least two shared genes) and modularity to form interpretable mechanism axes. Differential-expression directions were overlaid after enrichment. When more than one algorithmic community carried the same biological label, the communities were treated as parts of one functional family for narrative interpretation and not as independent replication. All retained formal enrichment terms are listed in Supplementary Table S7, with representative terms shown in Supplementary Figure S6."
)

doc.add_heading("2.8 Direction and external-support analyses", level=2)
doc.add_paragraph(
    "Direction-of-effect analyses were exploratory. A sample-level directional signature was tested in the Yang et al. brain-vascular dataset [26] using log1p counts-per-million aggregation because exact UCell was unavailable in the Python runtime. Pathway activity was estimated with decoupler/PROGENy [23,24], and regulon support was examined with a pySCENIC-compatible workflow [30]. Independent-dataset replication, co-expression, and pathway-activity evidence could modify evidence weights but could not delete or add intersection genes. All multiple testing used Benjamini-Hochberg correction. Because the public data represented disease or aging contrasts rather than PAL/PCA treatment, the sign of a disease-associated change was not interpreted as the direction of compound action. The complete multi-evidence ranking and validation fields are provided in Supplementary Table S8, and the nonconfirmatory sample-level and PROGENy results are visualized in Supplementary Figure S5."
)

doc.add_heading("3. Results", level=1)
doc.add_heading("3.1 Compound-target evidence was broad but dominated by prediction support", level=2)
doc.add_paragraph(
    "The target-evidence workflow retained 357 compound-target rows, representing 178 PAL rows and 179 PCA rows. These corresponded to 128 unique PAL-associated genes and 123 unique PCA-associated genes. Twelve rows had compound-specific experimental activity evidence, whereas 345 were supported only by prediction platforms. Thus, the target space was suitable for hypothesis generation but not for asserting direct target engagement. PTGS2 was among the few leading genes supported by both experimental-activity databases and prediction sources; many other highly ranked genes, including GSK3B, EP300, IGF1R, and PIK3CD, were prediction-supported candidates."
)

doc.add_heading("3.2 Independent disease and brain-vascular intersections produced distinct target layers", level=2)
doc.add_paragraph(
    "The database search produced 3,505 disease-context genes from 4,385 accepted source rows. Intersecting these genes with the compound-target set yielded 73 disease-layer genes. Direct intersection of compound targets with retained brain-vascular omics produced 35 refined genes. Twenty-one of the 35 were also present in the disease intersection, whereas 14 were retained solely through the cell-context route; this pattern illustrates why the disease list was not used as a prerequisite for brain-endothelial inclusion. Of the refined genes, 32 mapped to the broad brain-endothelial layer, two to the capillary endothelial layer, one to the venous endothelial layer, and one to pericytes, with LDHA represented in more than one endothelial context. The principal layer-level counts and analytical roles are summarized in Table 1 and Figure 2; the corresponding gene-level records are available in Supplementary Table S4 and Supplementary Table S5."
)
add_table(
    "Table 1. Layer construction and principal outputs.",
    ["Analysis component", "Input or rule", "Current result", "Interpretive role"],
    [
        ["Compound-target evidence", "ChEMBL, BindingDB, SwissTargetPrediction, SEA", "357 rows; 178 target genes", "Candidate target universe"],
        ["Disease-context databases", "EFO, GWAS Catalog, Open Targets, QuickGO", "3,505 genes", "Independent disease background"],
        ["Disease intersection", "Drug targets ∩ disease genes", "73 genes", "Disease-level prioritization"],
        ["Refined brain-vascular intersection", "Drug targets ∩ retained cell-layer omics", "35 genes", "Cell-context prioritization"],
        ["Brain-endothelial analysis unit", "Broad endothelial layer retained separately", "32 genes", "Primary cell-specific layer"],
        ["Formal enrichment", "Input ≥15 genes; FDR ≤ 0.05; ≥3 hits; term size 10-500", "5 successful gene lists", "Mechanism-axis inference"]
    ],
    [1.45, 2.15, 1.25, 1.75]
)
add_figure(FIG / "Figure_2_target_layers.png", 6.9,
           "Figure 2. Target evidence and exact layer partition. (A) Retained compound-target rows separated into compound-specific experimental activity and prediction support. (B) Exact partition of the 178 unique target genes into disease-only, shared disease/brain-vascular, brain-vascular-only, and neither-layer categories. (C) Refined cell-context rows. The 36 rows represent 35 unique genes because LDHA occurs in two endothelial contexts.")

doc.add_heading("3.3 Disease and brain-endothelial layers prioritized different genes but converged functionally", level=2)
doc.add_paragraph(
    "In the disease layer, the ten highest-ranked genes were ESR1, IGF1R, EP300, CDK2, PTGS2, PIK3CD, GSK3B, ADRB2, ADRA2C, and EGFR. ESR1 ranked first because it combined dual-compound prediction, disease association, network connectivity, pathway support, and cell-context evidence from the pericyte layer. EGFR had the greatest network connectivity among the top disease genes (degree 16; MCC 75) but lacked retained formal omics support and therefore ranked tenth rather than first. This illustrates that network centrality alone did not determine rank.",
)
doc.add_paragraph(
    "The brain-endothelial ranking was led by GSK3B and EP300, followed by PTGS2, ACHE, MMP9, IGF1R, DYRK1A, ADRB2, PIK3CD, and ADRB1. GSK3B and EP300 each received a multi-evidence score of 9.45 and were supported across differential expression, PPI cores, network hub metrics, WGCNA module membership, and pathway terms. PTGS2, ACHE, MMP9, and IGF1R each received a score of 8.61. PTGS2, ACHE, MMP9, and IGF1R were dual-compound candidates, while GSK3B and EP300 were PAL-supported predictions. The differing rank order across layers reflects cell-context evidence rather than inconsistency between analyses. Selected leading candidates are summarized in Table 2, their evidence profiles are visualized in Figure 3, the layer-separated association networks are shown in Figure 4, and the complete ranking is reported in Supplementary Table S8."
)
add_table(
    "Table 2. Leading disease-layer and brain-endothelial candidates.",
    ["Layer", "Rank", "Gene", "Compound support", "Key current evidence", "Score"],
    [
        ["Disease", 1, "ESR1", "PAL + PCA", "PPI; pathway; disease association; pericyte omics", "6.00"],
        ["Disease", 2, "IGF1R", "PAL + PCA", "PPI; pathway; disease association; endothelial omics", "5.80"],
        ["Disease", 3, "EP300", "PAL", "PPI; pathway; disease association; endothelial omics", "5.50"],
        ["Disease", 5, "PTGS2", "PAL + PCA", "Experimental/prediction sources; PPI; omics; pathway", "5.20"],
        ["Disease", 7, "GSK3B", "PAL", "PPI; pathway; disease association; endothelial omics", "4.70"],
        ["Brain endothelial", 1, "GSK3B", "PAL", "DE; PPI hub; WGCNA hub; 19 pathway hits", "9.45"],
        ["Brain endothelial", 2, "EP300", "PAL", "DE; PPI hub; WGCNA hub; 19 pathway hits", "9.45"],
        ["Brain endothelial", 3, "PTGS2", "PAL + PCA", "Experimental/prediction sources; DE; WGCNA; pathway", "8.61"],
        ["Brain endothelial", 5, "MMP9", "PAL + PCA", "DE; PPI; WGCNA; Aβ-response pathway", "8.61"],
        ["Brain endothelial", 6, "IGF1R", "PAL + PCA", "DE; PPI; WGCNA; 15 pathway hits", "8.61"],
        ["Brain endothelial", 9, "PIK3CD", "PAL", "DE; PPI; WGCNA; 10 pathway hits", "8.11"]
    ],
    [1.0, 0.45, 0.7, 1.0, 3.05, 0.55]
)
add_figure(FIG / "Figure_3_core_evidence_heatmap.png", 6.9,
           "Figure 3. Evidence profiles of the ten leading brain-endothelial candidates. Each evidence column was scaled independently from 0 to 1 for visualization. Color intensity therefore supports within-column comparison only and is not an effect size or posterior probability.")
add_figure(FIG / "Figure_4_layered_ppi.png", 6.9,
           "Figure 4. Layer-separated high-confidence STRING functional-association networks. (A) Disease layer: 73 input genes, 62 genes with at least one retained association, and 107 edges. (B) Brain-endothelial layer: 32 input genes, 21 connected genes, and 19 edges. STRING combined score was required to be at least 700 and no additional nodes were introduced. Node size denotes degree; orange identifies top-ranked candidates. Association edges do not constitute evidence of PAL/PCA binding, and layout geometry has no biological interpretation.")

doc.add_heading("3.4 PI3K-AKT/growth signaling was the principal shared mechanism family", level=2)
doc.add_paragraph(
    "Formal enrichment was successful for five eligible gene lists and yielded 952 priority terms after the prespecified FDR, hit-count, and term-size filters. Of these, 940 were derived from PPI-core inputs and 12 from contextual WGCNA modules. Mechanism-axis clustering identified PI3K-AKT/growth signaling as the leading brain-endothelial axis (15 terms, 13 hit genes, minimum P = 2.69 × 10−9, axis strength 130.51). Its leading genes included EP300, GSK3B, IGF1R, MMP9, PTGS2, DYRK1A, and PIK3CD. The next brain-endothelial axis was Aβ response (14 terms, 12 genes, minimum P = 1.60 × 10−6, strength 83.81), followed by circadian/metabolic regulation (nine terms, 11 genes, strength 32.21) and a small nuclear receptor/steroid-biosynthesis axis (one term, four genes, strength 3.54). The relative strengths and hit-gene counts of the principal mechanism axes are shown in Figure 5, with complete term-level results in Supplementary Table S7."
)
doc.add_paragraph(
    "The disease layer also contained PI3K-AKT/growth-signaling communities and a nuclear receptor/estrogen-related community. The two PI3K-labeled disease communities were generated by the same term-clustering procedure and shared many genes, including IGF1R, EP300, CDK2, PTGS2, PIK3CD, GSK3B, ADRB2, and EGFR. They were therefore consolidated as one functional family for biological interpretation rather than counted as independent confirmations. For Figure 5, the family-level display was recalculated from the combined community memberships using the original axis-strength formula (184 community-term records, 28 unique hit genes, strength 359.24). The disease-layer and brain-endothelial results nevertheless converged at a higher level because they were constructed from different biological inputs before network enrichment."
)
add_figure(FIG / "Figure_5_mechanism_axes.png", 6.9,
           "Figure 5. Principal mechanism axes in the disease and brain-endothelial layers. The plot shows axis strength and hit-gene counts. The two algorithm-derived disease PI3K-AKT communities were consolidated as one functional family; the displayed family metrics were recalculated from their combined memberships using the original axis-strength formula (184 community-term records and 28 unique hit genes) and were not treated as independent replication.")

doc.add_heading("3.5 Aging BMEC expression and co-expression context supported the leading endothelial candidates", level=2)
doc.add_paragraph(
    "Within the aging BMEC dataset, several leading candidates were increased in the disease/aging model, including GSK3B (log2 fold change 0.479; adjusted P = 4.21 × 10−8), EP300 (0.558; 8.50 × 10−7), PTGS2 (1.687; 5.90 × 10−13), MMP9 (6.213; 5.09 × 10−4), IGF1R (0.439; 0.034), DYRK1A (0.511; 0.0068), ADRB2 (0.689; 1.54 × 10−4), PIK3CD (1.394; 0.0015), and ADRB1 (1.598; 0.0056). In contrast, FYN was decreased (log2 fold change −0.689; adjusted P = 4.48 × 10−14). These values describe the untreated aging contrast and do not specify whether PAL or PCA would increase or decrease the corresponding genes."
)
doc.add_paragraph(
    "WGCNA identified a 476-gene module (M001) that was strongly correlated with the aging BMEC contrast (r = 0.991; nominal P = 4.65 × 10−10; adjusted P = 1.91 × 10−8). GSK3B, EP300, PTGS2, ACHE, MMP9, IGF1R, DYRK1A, ADRB2, PIK3CD, and ADRB1 all showed high absolute module membership (|kME| 0.848-0.946). The PCA, differential-expression landscape, module-trait associations, and candidate-level support are summarized in Figure 6. This finding supports a coordinated disease-state expression context for the ranked targets, but it does not demonstrate direct regulation by PAL/PCA or causal ordering within the module."
)
add_figure(FIG / "Figure_6_bmec_wgcna.png", 6.9,
           "Figure 6. Aging BMEC transcriptomic and co-expression context. (A) PCA of six young and six aged samples using supplied coordinates; percentages denote explained variance. (B) Differential-expression landscape using adjusted P ≤ 0.05 and |log2 fold change| ≥ 0.25; leading brain-endothelial candidates are labeled. (C) Twelve modules with the largest absolute trait correlations; M001 contained 476 genes and was associated with the aged-versus-young contrast (r = 0.991; adjusted P = 1.91 × 10−8). (D) Exact aged-versus-young log2 fold changes, adjusted-P evidence, and absolute module membership for the leading candidates. These data represent aging rather than PAL/PCA treatment.")

doc.add_heading("3.6 Directional and external-support analyses remained nonconfirmatory", level=2)
doc.add_paragraph(
    "In the Yang et al. sample-level brain-endothelial analysis (11 Alzheimer disease and 12 control samples), the directional target signature was slightly lower in disease (delta −0.0275), but the difference was not significant (P = 0.410; FDR = 0.525). PROGENy estimated lower PI3K activity in the broad brain-endothelial layer (delta −0.643), but this result was also nonsignificant (P = 0.748; FDR = 0.806). No candidate achieved strong, moderate, or single-dataset replication under the prespecified independent-replication rules. Therefore, the directional data provide, at most, a low-confidence hypothesis that effective PI3K-AKT output may be reduced despite increased expression of several pathway components. No formal evidence established that PAL/PCA reverses this state."
)

doc.add_heading("4. Discussion", level=1)
discussion_paras = [
    "This layer-separated analysis identifies a coherent but explicitly provisional mechanism hypothesis for PAL and PCA in brain-endothelial dysfunction. The main result is not a single target. Rather, disease-context genes, brain-endothelial transcriptomics, high-confidence protein associations, co-expression, and functional enrichment collectively prioritize an IGF1R-PI3K-AKT-GSK3β-centered axis. GSK3B was the top brain-endothelial candidate, IGF1R appeared in the top six of both disease and endothelial layers, and PIK3CD contributed to the leading pathway family. MMP9 and PTGS2 added an injury-associated endothelial component, while the Aβ-response axis connected the pathway hypothesis to Alzheimer-relevant barrier biology.",
    "The convergence is biologically plausible but should be interpreted carefully. IGF1R can signal through PI3K and AKT, while AKT-mediated inhibitory phosphorylation of GSK3β provides a potential link between trophic signaling, endothelial survival, and junctional regulation. The current transcriptomic data show increased IGF1R, PIK3CD, and GSK3B expression in aging BMECs, yet gene expression is not equivalent to pathway activity. The nonsignificant negative PROGENy PI3K estimate illustrates this distinction. One possible model is compensatory transcriptional upregulation in the presence of reduced effective signaling or altered phosphorylation, but this cannot be resolved without phosphoproteomics or targeted protein assays. Consequently, experiments should measure p-IGF1R, p-AKT, inhibitory p-GSK3β, total proteins, and functional barrier readouts in parallel rather than infer pathway state from mRNA alone.",
    "The Aβ-response axis strengthens the relevance of the endothelial hypothesis. In Alzheimer models, Aβ-associated GSK3β activation has been linked to impaired Wnt/β-catenin signaling and reduced endothelial barrier proteins, while targeted restoration of endothelial Wnt signaling improves barrier dysfunction [4]. Our analysis does not show that PAL/PCA acts through Wnt signaling, and Wnt was not selected as the leading current mechanism. Instead, the result suggests that GSK3β lies at a point where growth signaling and Aβ-responsive barrier injury may intersect. This makes CLDN5, OCLN, TJP1/ZO-1, transendothelial electrical resistance, and tracer permeability more informative downstream readouts than measuring Aβ-associated markers alone.",
    "MMP9 is a particularly useful bridge between target prioritization and barrier phenotype. It ranked fifth in the brain-endothelial layer, was increased strongly in the aging BMEC contrast, and participated in both the PI3K-AKT/growth and Aβ-response axes. However, the PAL/PCA-MMP9 relationships were prediction-supported rather than demonstrated binding interactions. MMP9 should therefore be treated primarily as an injury/readout node. A convincing experiment would determine whether PAL or PCA normalizes barrier function and MMP9 activity, and whether pharmacological or genetic perturbation of AKT/GSK3β attenuates that normalization.",
    "The disease layer contained a prominent ESR1/nuclear-receptor signal that was much stronger than the small steroid-biosynthesis axis in the endothelial layer. This pattern suggests that hormone-receptor biology may form part of the broader aging/Alzheimer disease context, but it does not have the same cell-specific support as the IGF1R-PI3K-AKT-GSK3β axis. ESR1 is therefore better positioned as a secondary or stratification hypothesis, particularly for sex-dependent analyses, rather than as the first experimental pathway. Similarly, CDK2 ranked highly in the disease layer but was not among the strongest endothelial-context candidates and should not displace the pathway-level evidence.",
    "The proposed first-line validation is a brain endothelial perturbation experiment using PAL and PCA separately, followed by a factorial mechanistic challenge. Cells should be exposed to an aging- or Aβ-relevant insult and assessed for TEER or electrical impedance, paracellular tracer permeability, CLDN5/OCLN/TJP1 localization, MMP9 abundance or gelatinase activity, and phosphorylation of IGF1R, AKT, and GSK3β. An AKT inhibitor or GSK3β activity-modifying intervention should be included to test pathway dependence. A result would support the hypothesis only if compound-associated barrier rescue is accompanied by the predicted phosphorylation changes and is weakened by pathway perturbation. This design directly tests causal dependence rather than merely confirming that selected proteins change after treatment.",
    "Several limitations constrain the conclusions. First, most compound-target rows were prediction-supported; enrichment and network centrality cannot substitute for target-engagement evidence. Second, public transcriptomic datasets represented heterogeneous aging or Alzheimer disease contexts and were not paired multi-omics samples. Third, the strongest BMEC co-expression signal arose from a single dataset, and the independent signature and PROGENy analyses were not FDR significant. Fourth, no PAL/PCA-treated brain-endothelial transcriptome, proteome, phosphoproteome, or metabolome was available. Fifth, pathway direction was inferred from disease-state data, so the direction of compound action remains unknown. Finally, mechanism axes are compressed summaries of overlapping enrichment terms and should not be interpreted as independent biological replications. These limitations are why the present study identifies a prioritized hypothesis rather than a validated mechanism."
]
for t in discussion_paras:
    doc.add_paragraph(t)

doc.add_heading("5. Conclusions", level=1)
doc.add_paragraph(
    "A mechanism-unbiased, layer-separated analysis of the current PAL/PCA target and public omics data prioritizes IGF1R-PI3K-AKT-GSK3β signaling as the leading pathway for experimental validation in brain endothelial dysfunction. MMP9, tight-junction integrity, and Aβ-responsive barrier phenotypes are the most informative downstream readouts. The disease-layer ESR1/nuclear-receptor signal and endothelial circadian/metabolic axis remain secondary hypotheses. Because compound-target support is mainly predictive and the available omics data do not represent PAL/PCA treatment, the next step should be a causal endothelial experiment rather than additional in silico ranking."
)

doc.add_heading("Data and code availability", level=1)
doc.add_paragraph(
    "All processed data supporting the findings are supplied with the article. Supplementary_Data_current_results.xlsx contains Supplementary Tables S1-S8 and the complete retained target-, intersection-, network-, enrichment-, and ranking-level records used in the manuscript; Supplementary_Figures_current_results.docx contains Supplementary Figures S1-S6. Analysis scripts, machine-readable configuration and registry files, the recorded software manifest, figure and document builders, and numerical audit code are provided in Supplementary Software S1 (Supplementary_Software_S1_current_results.zip). Large public raw datasets and third-party database snapshots are not redistributed; their accession identifiers, source fields, and acquisition records are provided in Supplementary Tables S2-S3 and the included manifests."
)

doc.add_heading("Declarations", level=1)
doc.add_heading("Ethics approval", level=2)
doc.add_paragraph("This study analyzed public and database-derived data and did not involve new human recruitment or animal experimentation. Dataset-specific ethics statements remain those of the original studies.")
doc.add_heading("Funding", level=2)
doc.add_paragraph("[To be completed by the authors.]")
doc.add_heading("Competing interests", level=2)
doc.add_paragraph("The authors declare that they have no competing interests.")
doc.add_heading("Author contributions", level=2)
doc.add_paragraph("[To be completed using the CRediT taxonomy.]")
doc.add_heading("Declaration of generative AI and AI-assisted technologies", level=2)
doc.add_paragraph("During manuscript preparation, the authors used OpenAI Codex to assist with language drafting, document structuring, and formatting. The authors reviewed and edited the output, verified the reported numerical results against the project outputs, and take full responsibility for the content of the manuscript. This statement should be adapted to the target journal's policy before submission.")

doc.add_heading("References", level=1)
refs = [
"1. Zhao Z, Nelson AR, Betsholtz C, Zlokovic BV. Establishment and dysfunction of the blood-brain barrier. Cell. 2015;163:1064-1078. doi:10.1016/j.cell.2015.10.067.",
"2. Nation DA, Sweeney MD, Montagne A, et al. Blood-brain barrier breakdown is an early biomarker of human cognitive dysfunction. Nat Med. 2019;25:270-276. doi:10.1038/s41591-018-0297-y.",
"3. Montagne A, Nation DA, Sagare AP, et al. APOE4 leads to blood-brain barrier dysfunction predicting cognitive decline. Nature. 2020;581:71-76. doi:10.1038/s41586-020-2247-3.",
"4. Wang Q, Huang X, Su Y, et al. Activation of Wnt/β-catenin pathway mitigates blood-brain barrier dysfunction in Alzheimer's disease. Brain. 2022;145:4474-4488. doi:10.1093/brain/awac236.",
"5. Xu M, Zhang Z, Fu G, et al. Liquid chromatography-tandem mass spectrometry analysis of protocatechuic aldehyde and its phase I and II metabolites in rat. J Chromatogr B Analyt Technol Biomed Life Sci. 2007;856:100-107. doi:10.1016/j.jchromb.2007.05.042.",
"6. Wang X, Yan K, Ma X, et al. Simultaneous determination and pharmacokinetic study of protocatechuic aldehyde and its major active metabolite protocatechuic acid in rat plasma by liquid chromatography-tandem mass spectrometry. J Chromatogr Sci. 2016;54:697-705. doi:10.1093/chromsci/bmv240.",
"7. Zhang YJ, Wu L, Zhang QL, et al. Pharmacokinetics of phenolic compounds of Danshen extract in rat blood and brain by microdialysis sampling. J Ethnopharmacol. 2011;136:129-136. doi:10.1016/j.jep.2011.04.023.",
"8. Guo Y, Yang J, He Y, et al. Protocatechuic aldehyde prevents ischemic injury by attenuating brain microvascular endothelial cell pyroptosis via lncRNA Xist. Phytomedicine. 2022;94:153849. doi:10.1016/j.phymed.2021.153849.",
"9. He F, Feng J, Sun H, et al. Protective effect of protocatechuic aldehyde on cerebral ischemia/reperfusion injury in rats through blood-brain barrier protection. Bull Exp Biol Med. 2024;177:763-769. doi:10.1007/s10517-024-06264-z.",
"10. Chook CYB, Cheung YM, Ma KY, et al. Physiological concentration of protocatechuic acid directly protects vascular endothelial function against inflammation in diabetes through Akt/eNOS pathway. Front Nutr. 2023;10:1060226. doi:10.3389/fnut.2023.1060226.",
"11. Xi Z, Chen X, Xu C, et al. Protocatechuic acid attenuates brain edema and blood-brain barrier disruption after intracerebral hemorrhage in mice by promoting Nrf2/HO-1 pathway. Neuroreport. 2020;31:1274-1282. doi:10.1097/WNR.0000000000001542.",
"12. Wang H, Zhang M, Fang J, et al. Simultaneous determination of seven lipophilic and hydrophilic components in Salvia miltiorrhiza Bunge by LC-MS/MS method and its application to a transport study in a blood-brain-barrier cell model. Molecules. 2022;27:657. doi:10.3390/molecules27030657.",
"13. Daina A, Michielin O, Zoete V. SwissTargetPrediction: updated data and new features for efficient prediction of protein targets of small molecules. Nucleic Acids Res. 2019;47:W357-W364. doi:10.1093/nar/gkz382.",
"14. Keiser MJ, Roth BL, Armbruster BN, Ernsberger P, Irwin JJ, Shoichet BK. Relating protein pharmacology by ligand chemistry. Nat Biotechnol. 2007;25:197-206. doi:10.1038/nbt1284.",
"15. Zdrazil B, Felix E, Hunter F, et al. The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types and time periods. Nucleic Acids Res. 2024;52:D1180-D1192. doi:10.1093/nar/gkad1004.",
"16. Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2024: a FAIR knowledgebase of protein-small molecule binding data. Nucleic Acids Res. 2025. doi:10.1093/nar/gkae1075.",
"17. Ochoa D, Hercules A, Carmona M, et al. Open Targets Platform: supporting systematic drug-target identification and prioritisation. Nucleic Acids Res. 2021;49:D1302-D1310. doi:10.1093/nar/gkaa1027.",
"18. Buniello A, MacArthur JAL, Cerezo M, et al. The NHGRI-EBI GWAS Catalog of published genome-wide association studies, targeted arrays and summary statistics 2019. Nucleic Acids Res. 2019;47:D1005-D1012. doi:10.1093/nar/gky1120.",
"19. Binns D, Dimmer E, Huntley R, Barrell D, O'Donovan C, Apweiler R. QuickGO: a web-based tool for Gene Ontology searching. Bioinformatics. 2009;25:3045-3046. doi:10.1093/bioinformatics/btp536.",
"20. Szklarczyk D, Gable AL, Nastou KC, et al. The STRING database in 2021: customizable protein-protein networks, and functional characterization of user-uploaded gene/measurement sets. Nucleic Acids Res. 2021;49:D605-D612. doi:10.1093/nar/gkaa1074.",
"21. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008;9:559. doi:10.1186/1471-2105-9-559.",
"22. Raudvere U, Kolberg L, Kuzmin I, et al. g:Profiler: a web server for functional enrichment analysis and conversions of gene lists (2019 update). Nucleic Acids Res. 2019;47:W191-W198. doi:10.1093/nar/gkz369.",
"23. Schubert M, Klinger B, Klünemann M, et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. Nat Commun. 2018;9:20. doi:10.1038/s41467-017-02391-6.",
"24. Badia-I-Mompel P, Vélez Santiago J, Braunger J, et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. Bioinform Adv. 2022;2:vbac016. doi:10.1093/bioadv/vbac016.",
"25. Mohan K, Gasparoni G, Salhab A, et al. Age-associated changes in endothelial transcriptome and epigenetic landscapes correlate with elevated risk of cerebral microbleeds. J Am Heart Assoc. 2023;12:e031044. doi:10.1161/JAHA.123.031044.",
"26. Yang AC, Vest RT, Kern F, et al. A human brain vascular atlas reveals diverse mediators of Alzheimer's risk. Nature. 2022;603:885-892. doi:10.1038/s41586-021-04369-3.",
"27. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550. doi:10.1186/s13059-014-0550-8.",
"28. Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139-140. doi:10.1093/bioinformatics/btp616.",
"29. Crowell HL, Soneson C, Germain PL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun. 2020;11:6077. doi:10.1038/s41467-020-19894-4.",
"30. Aibar S, González-Blas CB, Moerman T, et al. SCENIC: single-cell regulatory network inference and clustering. Nat Methods. 2017;14:1083-1086. doi:10.1038/nmeth.4463."
]
for ref in refs:
    p = doc.add_paragraph(ref)
    p.paragraph_format.left_indent = Inches(0.2)
    p.paragraph_format.first_line_indent = Inches(-0.2)
    p.paragraph_format.space_after = Pt(3)
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    for rr in p.runs:
        rr.font.size = Pt(9)

# Footer with page number field.
for section in doc.sections:
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run("Page ")
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    run._r.addnext(fld)
    for rr in p.runs:
        rr.font.name = "Arial"
        rr.font.size = Pt(8)
        rr.font.color.rgb = RGBColor(100, 100, 100)

doc.core_properties.title = title.text
doc.core_properties.subject = "Journal manuscript based exclusively on the current no-bias PAL/PCA computational results"
doc.core_properties.keywords = "PAL; PCA; blood-brain barrier; brain endothelial; PI3K-AKT; GSK3B"
doc.core_properties.comments = "Current-results-only manuscript; no old-versus-new comparison included."

doc.save(OUT)
print(OUT)
