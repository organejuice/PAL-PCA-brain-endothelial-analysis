import os
from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.section import WD_SECTION_START
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

REPO_ROOT = Path(__file__).resolve().parents[2]
ROOT = Path(os.environ.get("PAL_PCA_MANUSCRIPT_DIR", REPO_ROOT))
FIG = ROOT / "figures"
OUT = ROOT / "Supplementary_Figures_current_results.docx"

doc = Document()
sec = doc.sections[0]
sec.top_margin = Inches(0.65); sec.bottom_margin = Inches(0.65)
sec.left_margin = Inches(0.7); sec.right_margin = Inches(0.7)

normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
normal.font.size = Pt(10)
normal.paragraph_format.line_spacing = 1.1
normal.paragraph_format.space_after = Pt(5)

for name, size in [("Title", 16), ("Heading 1", 12.5)]:
    st = doc.styles[name]
    st.font.name = "Arial"
    st._element.rPr.rFonts.set(qn("w:eastAsia"), "Arial")
    st.font.size = Pt(size); st.font.bold = True
    st.font.color.rgb = RGBColor(31, 78, 121)

title = doc.add_paragraph(style="Title")
title.alignment = WD_ALIGN_PARAGRAPH.CENTER
title.add_run("Supplementary Figures")
p = doc.add_paragraph("Layer-separated computational prioritization of PAL and PCA in brain-endothelial dysfunction")
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.add_run().bold = False

doc.add_heading("Contents", level=1)
contents = [
    "Supplementary Figure S1. Compound-target evidence provenance.",
    "Supplementary Figure S2. STRING hub stability.",
    "Supplementary Figure S3. BMEC transcriptomic quality-control diagnostics.",
    "Supplementary Figure S4. WGCNA diagnostics.",
    "Supplementary Figure S5. Directional and pathway-activity support.",
    "Supplementary Figure S6. Representative formal enrichment terms.",
]
for item in contents:
    doc.add_paragraph(item, style="List Bullet")

items = [
    ("Supplementary Figure S1", "Supplementary_Figure_S1_target_provenance.png",
     "Compound-target evidence provenance. Retained source-specific records are shown separately for PAL and PCA and are colored by evidence class. Experimental activity records were not pooled with prediction support; counts are records rather than unique genes."),
    ("Supplementary Figure S2", "Supplementary_Figure_S2_hub_stability.png",
     "STRING hub stability. The 15 leading nodes in each retained disease and brain-endothelial network were ordered by hub-consensus fraction and degree. STRING associations are functional associations, not evidence of compound binding."),
    ("Supplementary Figure S3", "Supplementary_Figure_S3_bmec_qc.png",
     "BMEC transcriptomic quality-control diagnostics. (A) Pairwise Pearson correlations for the 12 GSE216004 samples. (B) Differential-expression diagnostic showing aged-versus-young log2 fold change against adjusted-P evidence; dashed lines mark adjusted P = 0.05 and |log2 fold change| = 0.25."),
    ("Supplementary Figure S4", "Supplementary_Figure_S4_wgcna_diagnostics.png",
     "WGCNA diagnostics for GSE216004. (A) Scale-free topology fit across candidate powers; the selected power of 4 is marked. (B) Trait correlations for all detected modules, with M001 highlighted. Module association is contextual and does not establish PAL/PCA regulation."),
    ("Supplementary Figure S5", "Supplementary_Figure_S5_directional_support.png",
     "Nonconfirmatory directional-support analyses. (A) Sample-level directional target-signature scores in 11 Alzheimer disease and 12 control brain-endothelial samples; the comparison did not pass FDR correction. (B) PROGENy disease-versus-control activity-score differences; no pathway was FDR significant, including PI3K (difference −0.643; FDR = 0.806)."),
    ("Supplementary Figure S6", "Supplementary_Figure_S6_enrichment_terms.png",
     "Representative formal enrichment terms. Up to 12 unique terms per analysis unit were selected by nominal enrichment P value after the prespecified formal filters. Point size denotes hit-gene count. Overlapping terms are not independent biological replications."),
]

for i, (heading, filename, caption) in enumerate(items):
    if i > 0:
        doc.add_section(WD_SECTION_START.NEW_PAGE)
    doc.add_heading(heading, level=1)
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(FIG / filename), width=Inches(7.0))
    cp = doc.add_paragraph(caption)
    cp.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    cp.runs[0].font.size = Pt(9.5)

for section in doc.sections:
    section.footer.is_linked_to_previous = False
    p = section.footer.paragraphs[0]
    p.clear()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run("Page ")
    fld = OxmlElement("w:fldSimple"); fld.set(qn("w:instr"), "PAGE")
    p._p.append(fld)

doc.core_properties.title = "Supplementary Figures for PAL/PCA brain-endothelial manuscript"
doc.core_properties.comments = "Figures derived exclusively from the current rerun outputs."
doc.save(OUT)
print(OUT)
