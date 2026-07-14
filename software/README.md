# Supplementary Software S1

This archive contains the analysis and manuscript-generation code supporting
the PAL/PCA brain-endothelial study. It corresponds to the current-results
snapshot used for the manuscript dated 2026-07-14.

## Scope

- Included: compound curation, target evidence processing, disease-context
  acquisition, public-omics processing, layer intersections, STRING/WGCNA and
  directional analyses, enrichment/mechanism-axis construction, prioritization,
  manuscript figures, supplementary tables, and numerical audit code.
- Excluded by study design: molecular docking and molecular dynamics.
- Not bundled: large public raw data and third-party database snapshots. Their
  accessions, source fields, checksums, and acquisition rules are retained in
  the manuscript, Supplementary Tables, and included registries/configuration
  files. Third-party use remains subject to the source providers' terms.

## Directory guide

- `01_literature_corpus` through `09_prioritization`: stage-specific analysis
  scripts for the included workflow stages.
- `04a_disease_context_database/01_inputs` and
  `04_disease_context/01_inputs`: query, dataset, differential-expression, and
  retention policies used by the workflow.
- `06_network/01_inputs`: single-cell analysis manifest.
- `99_audit`: mechanism-independence and rule-boundary checks.
- `environment/software_manifest.csv`: recorded software inventory.
- `manuscript_build`: R/Python/JavaScript builders for figures, DOCX files,
  supplementary data, and the 70-item numerical consistency audit.

## Data files supplied with the article

- `Supplementary_Data_current_results.xlsx`: Supplementary Tables S1-S8 and
  the complete retained gene- and term-level records used in the manuscript.
- `Supplementary_Figures_current_results.docx`: Supplementary Figures S1-S6.

The code uses stage-relative paths inherited from the project layout. Users
reproducing the workflow should place the public input datasets under the
paths declared by the included registries or update those paths explicitly.
The archive is intended to make the implemented algorithms, thresholds, and
transformations inspectable and reproducible; it does not redistribute public
raw datasets or licensed third-party content.
