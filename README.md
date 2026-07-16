# PAL/PCA brain-endothelial analysis

This repository provides the code, processed supplementary data, supplementary figures, and numerical validation records for:

> *Layer-separated computational pharmacology prioritizes an IGF1R–PI3K–AKT–GSK3β hypothesis for protocatechuic aldehyde and protocatechuic acid in aging-associated brain endothelial dysfunction*

## Scope

The repository represents the **current, independently rerun results** of the mechanism-unbiased (`no_bias_pipeline`) analysis. Earlier project outputs are not used to select or rank the reported targets or pathways.

Included workflow components cover compound and target curation, independent disease-context acquisition, public multi-omics processing, disease- and cell-layer intersections, protein-association and co-expression analysis, functional enrichment, mechanism-axis construction, and multi-evidence prioritization. Molecular docking and molecular dynamics were excluded by study design.

## Repository contents

- `software/`: Supplementary Software S1, including stage-specific Python/R code, configuration files, source registries, manuscript builders, and audit scripts.
- `data/Supplementary_Data_current_results.xlsx`: Supplementary Data S1-S8, containing the complete retained target, disease, omics, intersection, network, enrichment, and ranking records used in the manuscript.
- `figures/Supplementary_Figures_current_results.docx`: Supplementary Figures S1-S6.
- `validation/`: machine-readable and human-readable results of the 70-item numerical consistency audit.
- `SHA256SUMS.txt`: checksums for the principal release files.

## Public source datasets

The analysis uses public data, including GEO accessions GSE216004, GSE163577, and GSE252921. Large raw files and licensed third-party database snapshots are not redistributed. Dataset roles, acquisition provenance, analysis units, and statistical thresholds are recorded in Supplementary Data and the registries under `software/04_disease_context/01_inputs/`.

## Reuse and reproduction

Most pipeline scripts use stage-relative paths. The manuscript and supplementary builders accept the following optional environment variables:

- `PAL_PCA_PIPELINE_ROOT`: path to a populated `no_bias_pipeline` output tree.
- `PAL_PCA_MANUSCRIPT_DIR`: directory containing manuscript inputs and receiving built documents.
- `PAL_PCA_FIGURE_DIR`: output directory for R-generated figures.
- `PAL_PCA_PYTHON`: Python executable used by validation orchestration.
- `RSCRIPT_EXE`: Rscript executable when it is not available on `PATH`.

The public-data input files must be acquired from their original repositories and placed according to the included registries. The release supplies the processed, manuscript-authoritative result tables so that every reported count, target, pathway, and ranking field can be inspected without redistributing third-party raw content.

## Validation

The current manuscript package passed all 70 programmed cross-checks linking manuscript statements, tables, figures, and Supplementary Data S1-S8. See `validation/data_accuracy_audit_20260714.md` and the corresponding JSON record.

## Citation and versioning

Please cite the accompanying manuscript. For exact reproducibility, cite the tagged GitHub release used by the article rather than the moving default branch.

No software license has yet been assigned. Source code is publicly inspectable, but reuse permissions remain reserved unless a license is added later.
