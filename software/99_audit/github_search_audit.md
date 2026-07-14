# GitHub/tool audit for no-bias pipeline

Date: 2026-05-19

Purpose: satisfy the project rule to check whether mature open-source projects
can be connected before implementing new functionality.

## Literature metadata

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `metapub/metapub` | https://github.com/metapub/metapub | Optional dependency | Mature PubMed/eutils metadata toolkit. Added to the environment as optional, but the pipeline keeps a lightweight local E-utilities implementation to avoid changing current input behavior. |
| `biocommons/eutils` | https://github.com/biocommons/eutils | Not directly integrated | Mature NCBI E-utilities wrapper. Local code already needs only DOI/title lookup and caching; direct integration can be added later if metadata volume grows. |
| `litstudy` | GitHub/web search | Not integrated | Useful for systematic literature workflows, but the current Step A corpus is already curated from the manuscript and does not require citation-network expansion. |

## Enrichment and pathway analysis

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `zqfang/GSEApy` | https://github.com/zqfang/GSEApy | Optional dependency | Appropriate for Python GSEA/enrichment workflows; added to environment. |
| `gprofiler-official` | PyPI/GitHub ecosystem | Optional dependency | Appropriate for g:Profiler API workflows; added to environment. |
| Bioconductor `clusterProfiler`, `ReactomePA`, `fgsea`, `msigdbr` | R ecosystem | Recommended R stack | Best fit for formal pathway analysis and ranked full-gene GSEA. |

## Disease/context target construction

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `disease target gene set construction PubMed curated database` | GitHub repository search | Not integrated | No mature directly reusable repository was found in the connected GitHub search. Step 4 remains a local auditable CSV-driven workflow. |
| `Open Targets disease target gene set pipeline` | GitHub repository search | Not integrated | No directly reusable repository was found in the connected GitHub search. Open Targets can be added later as a curated evidence source, but no code was vendored for this fix. |
| `disease target database API Open Targets DisGeNET GeneCards CTD network pharmacology` | GitHub repository search | Not integrated | No mature directly reusable repository was found by the connected GitHub search. Step 4 uses local adapters for public APIs instead. |
| `network pharmacology disease targets database genecards disgenet opentargets python` | GitHub repository search | Not integrated | No directly reusable project was found. Local implementation avoids web scraping and records raw database snapshots. |

## Compound external records

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `mcs07/PubChemPy` | GitHub connector search, 2026-05-23 | Not directly integrated | Mature Python wrapper for PubChem PUG REST. Step 2 only needs two CID-based property/synonym/SDF downloads, so the implementation calls PubChem PUG REST directly and avoids adding a new dependency for a small auditable API surface. |
| `PubChem PUG REST` | PubChem public API | Directly integrated | Official source for CID-based compound properties and SDF records. Step 2 now records raw JSON and downloaded SDF files under `02_compounds/04_outputs/`. |

## Compound-target external evidence

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `chembl/chembl_webresource_client` | GitHub connector search, 2026-05-23 | Not directly integrated | Mature ChEMBL Python client. Step 3 uses a narrow, auditable REST subset and records raw API snapshots, so a new dependency was not required. |
| `ChEMBL API` | ChEMBL public REST API | Directly integrated | Used for compound-specific activity rows, exact molecule matching by InChIKey, target component mapping, and single-protein human target filters. |
| `BindingDB REST API` | BindingDB public REST API | Directly integrated | Used for exact-SMILES compound-target affinity lookup with right-censored values excluded from retained targets. |
| `SwissTargetPrediction Python API SEA similarity ensemble approach target prediction` | GitHub connector search, 2026-05-23 | No direct integration found | The connected GitHub search returned no mature reusable API client. Step 3 therefore ingests the audited SwissTargetPrediction and SEA exports already present under `C/01_inputs/external/` and keeps them as exploratory prediction support. |
| `SwissTargetPrediction API client automation` / `SEA similarity ensemble approach webserver client API` | GitHub connector search, 2026-05-23 | No direct integration found | Follow-up GitHub searches returned no mature reusable client for stable automated SwissTargetPrediction/SEA export retrieval. Step03 now treats these two platforms as manual-export inputs and validates required files at runtime. |

## Network and visualization

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `cytoscape/py4cytoscape` | https://github.com/cytoscape/py4cytoscape | Deferred | Mature Cytoscape Automation interface. Deferred because this implementation phase builds the auditable pipeline and rule checks; Cytoscape rendering can be connected after discovery intersections are stable. |
| `cytoscape/py4cytoscape` | GitHub connector search, 2026-05-24 | Reference project, not vendored | Confirmed as the mature Cytoscape Automation Python client. The no-bias formal Step06 adds STRING API edge/hub exports first; Cytoscape session rendering remains optional because it requires a running local Cytoscape/CyREST process. |
| `layered multiomics network pathway analysis drug disease target intersection` | GitHub connector search, 2026-05-22 | Not integrated | The connected GitHub search returned no directly reusable repository for the exact layered 04a/04/05a/05b workflow. The implementation therefore uses local auditable scripts and exports layer gene lists that can later feed STRING/Cytoscape or ORA/GSEA tools. |

## Formal enrichment

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `zqfang/GSEApy` | GitHub connector search, 2026-05-24 | Reference project, optional dependency | Mature Python enrichment/GSEA toolkit. The current local environment did not expose the package at runtime, so formal Step07 uses direct g:Profiler REST calls and records raw JSON snapshots. |
| `gprofiler-official` | GitHub connector search, 2026-05-24 | API pattern adopted, package not required | The connected search did not return a repository hit, but the pipeline already listed g:Profiler as an optional dependency. The implementation uses the public g:Profiler `gost/profile` API directly to avoid relying on unavailable local packages. |
| `STRING Cytoscape network analysis python gene list enrichment gprofiler` | GitHub connector search, 2026-05-24 | No complete layered workflow found | No mature directly reusable repository was found for the exact no-bias per-layer Step05-to-Step09 workflow. |

## Structural validation and mechanism-axis planning

| Candidate | Source | Decision | Rationale |
|---|---|---|---|
| `mechanism axis pathway enrichment docking priority pipeline` | GitHub connector search, 2026-05-26 | No complete workflow found | No mature repository was found that directly implements the exact no-bias layered mechanism-axis plus structural-validation-priority workflow. The pipeline therefore adds local auditable adapters after Step07/Step09. |
| `ccsb-scripps/AutoDock-Vina` | https://github.com/ccsb-scripps/AutoDock-Vina | Reuse executable, do not vendor | Mature docking engine. A local Vina executable already exists, so Step08 will call the local binary after receptor/control audit rather than vendoring source code. |
| `gnina/gnina` | https://github.com/gnina/gnina | Deferred optional rescoring | Mature deep-learning docking/rescoring project, but it is not required for the first-phase priority panel and should not be a main-pipeline hard dependency. |
| `pharmai/plip` | https://github.com/pharmai/plip | Recommended later integration | Mature protein-ligand interaction profiler. First-phase Step08 records contact-analysis requirements; PLIP can be installed before enabling real docking evidence summaries. |
| `cytoscape/py4cytoscape` | https://github.com/cytoscape/py4cytoscape | Recommended later integration | Mature Cytoscape Automation client. First-phase mechanism-axis output writes tables/figures; Cytoscape session automation can be added after the axis and docking-priority outputs stabilize. |

Follow-up implementation status on 2026-06-26:

- `gnina/gnina` is connected through `run_structural_followup.py` as the
  Step08b GNINA rescoring adapter. The repository does not vendor GNINA; Linux
  servers should install the upstream release binary or container and expose
  `GNINA_EXE` or `gnina` on `PATH`.
- `maabuu/posebusters`, `pharmai/plip`, and optional `prolif` are connected as
  Step08c pose-validity and interaction-fingerprint adapters. They are strict
  follow-up gates before production MD, not target-rescue evidence.
- `wolberlab/OpenMMDL` is connected as the Step08e protein-ligand MD job
  backend through an OpenMMDL job manifest and shell template.
- `MDAnalysis/mdanalysis` and `Valdes-Tresanco-MS/gmx_MMPBSA` are connected as
  Step08f trajectory-analysis and optional MM/GBSA backends. MM/GBSA remains
  auxiliary ranking evidence and requires validated GROMACS-compatible
  topology/trajectory files before use.
- The local code remains a small adapter/reporting layer. It generates queues,
  manifests, QC tables, and completion assessments under
  `08_structural_validation/04_outputs/structural_followup/`; it does not
  reimplement docking, interaction profiling, MD, or free-energy engines.

Implementation status on 2026-05-26:

- `py4cytoscape` was installed and `export_mechanism_axis_cytoscape.py` was
  added. Because Cytoscape/CyREST was not running during validation, the script
  wrote Cytoscape-ready node/edge tables and recorded a non-fatal
  `cytoscape_not_running_or_py4cytoscape_failed` status rather than failing the
  pipeline.
- `plip` installation was attempted with `pip install plip`, but failed because
  the Python `openbabel` binding could not be built on the current Windows
  environment. Step08 therefore keeps contact QC as an explicit requirement and
  retains local distance/contact audit compatibility until a working PLIP
  installation is available.

## Zotero check

| Query | Source | Result | Decision |
|---|---|---|---|
| `glymphatic blood brain barrier Alzheimer` | Local Zotero API, 2026-05-22 | 0 matching local items | No local Zotero records were added or cited for the glymphatic slot. The slot remains disabled until a source-matched public omics table and references are added. |
| local Zotero API status | Zotero helper, 2026-05-24 | Local API preference enabled, but Zotero API/connector were not running on `127.0.0.1:23119` | No Zotero records were read or written for the formal Step06/Step07 implementation. |
| local Zotero API status | Zotero helper, 2026-05-28 | Local API preference enabled, but Zotero API/connector were not responding on `127.0.0.1:23119` | Method references for the supportive multi-omics layer were recorded by DOI/PMID in pipeline outputs; no Zotero records were read or written. |

## Supportive multi-omics side-layer search

| Query | Source | Result | Decision |
|---|---|---|---|
| `multi omics integration pathway enrichment GSEA CAMERA WGCNA Python R workflow` | GitHub connector search, 2026-05-28 | No complete directly reusable repository found | Added a local audit-only side-layer script rather than vendoring a broad workflow. |
| `GSEApy enrichment analysis` | GitHub connector search, 2026-05-28 | `zqfang/GSEApy` found as mature ranked-enrichment toolkit | Recorded as a relevant optional reference. Current side layer only classifies datasets and boundaries; formal g:Profiler enrichment remains unchanged. |

## Implementation boundary

No third-party project is vendored into this repository. Optional dependencies
are declared in `00_env/environment_no_bias.yml`; scripts remain local and small
because the first runnable scope is corpus reconstruction, target filtering,
intersection, and rule enforcement.

## Unified external input module

The external input refactor keeps the same boundary. The following projects are
recognized as relevant references but are not vendored: `metapub/metapub`,
`biocommons/eutils`, `opentargets/platform-api`, and `EBISPOT/ols4`.
The pipeline instead uses `00_inputs/external_inputs.yml` plus
`_shared/external_inputs.py` so Step 01-04a input paths, registries, and optional
Zotero read-only policy can be edited in one auditable location.
