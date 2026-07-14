import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const repoRoot = path.resolve(import.meta.dirname, "..", "..");
const root = process.env.PAL_PCA_MANUSCRIPT_DIR || repoRoot;
const pipeline = process.env.PAL_PCA_PIPELINE_ROOT || path.join(repoRoot, "pipeline_outputs");
const outPath = path.join(root, "Supplementary_Data_current_results.xlsx");
const previewDir = path.join(root, "supplementary_qa");

const sources = [
  ["S1_TargetEvidence", path.join(pipeline, "03_target_prediction", "04_outputs", "no_bias_retained_targets.csv")],
  ["S2_DiseaseContext", path.join(pipeline, "04a_disease_context_database", "04_outputs", "accepted_disease_context_targets.csv")],
  ["S3_OmicsRegistry", path.join(pipeline, "04_disease_context", "04_outputs", "omics_dataset_registry_runtime.csv")],
  ["S4_DiseaseIntersect", path.join(pipeline, "05_intersection", "04_outputs", "broad_disease_intersection.csv")],
  ["S5_CellIntersect", path.join(pipeline, "05_intersection", "04_outputs", "refined_structure_cell_intersection.csv")],
  ["S6_NetworkEvidence", path.join(pipeline, "06_network", "04_outputs", "candidate_validation_gene_rows.csv")],
  ["S7_Enrichment", path.join(pipeline, "07_pathway_analysis", "04_outputs", "formal_enrichment", "layered_formal_pathway_priority_terms.csv")],
  ["S8_Ranking", path.join(pipeline, "09_prioritization", "04_outputs", "gene_level_multi_evidence_rank.csv")],
];

const descriptions = [
  ["Supplementary Table S1", "Retained PAL/PCA compound-target evidence with source provenance and evidence class."],
  ["Supplementary Table S2", "Accepted disease-context genes with database provenance and confidence fields."],
  ["Supplementary Table S3", "Enabled omics datasets, analysis layers, thresholds, and roles."],
  ["Supplementary Table S4", "Complete compound-target/disease-context intersection."],
  ["Supplementary Table S5", "Complete refined compound-target/brain-vascular omics intersection."],
  ["Supplementary Table S6", "Gene-level network, co-expression, direction, and validation evidence."],
  ["Supplementary Table S7", "All retained formal pathway-enrichment terms after prespecified filters."],
  ["Supplementary Table S8", "Complete multi-evidence gene ranking and validation fields."],
];

function parseCsv(text) {
  const rows = [];
  let row = [];
  let field = "";
  let quoted = false;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (quoted) {
      if (ch === '"' && text[i + 1] === '"') {
        field += '"';
        i++;
      } else if (ch === '"') {
        quoted = false;
      } else {
        field += ch;
      }
    } else if (ch === '"') {
      quoted = true;
    } else if (ch === ',') {
      row.push(field);
      field = "";
    } else if (ch === '\n') {
      row.push(field.replace(/\r$/, ""));
      rows.push(row);
      row = [];
      field = "";
    } else {
      field += ch;
    }
  }
  if (field.length || row.length) {
    row.push(field.replace(/\r$/, ""));
    rows.push(row);
  }
  const width = Math.max(...rows.map(r => r.length));
  return rows.map(r => r.concat(Array(width - r.length).fill("")));
}

const workbook = Workbook.create();
const readme = workbook.worksheets.add("README");
readme.showGridLines = false;
readme.getRange("A1:D1").merge();
readme.getRange("A1").values = [["Supplementary data for the PAL/PCA brain-endothelial manuscript"]];
readme.getRange("A3:D3").values = [["Label", "Worksheet", "Contents", "Source scope"]];
const readmeRows = descriptions.map((d, i) => [d[0], sources[i][0], d[1], "Manuscript analysis"]);
readme.getRange(`A4:D${3 + readmeRows.length}`).values = readmeRows;
readme.getRange("A13:D13").merge();
readme.getRange("A13").values = [["These tables are compiled directly from the analysis outputs used in the manuscript."]];
readme.getRange("A1:D1").format = { fill: "#17365D", font: { bold: true, color: "#FFFFFF", size: 16 }, rowHeight: 30 };
readme.getRange("A3:D3").format = { fill: "#D9EAF7", font: { bold: true, color: "#17365D" }, borders: { preset: "outside", style: "thin", color: "#9FBAD0" } };
readme.getRange("A4:D11").format = { font: { name: "Arial", size: 10 }, wrapText: true, verticalAlignment: "center" };
readme.getRange("A13:D13").format = { fill: "#FFF2CC", font: { italic: true, color: "#595959" }, wrapText: true };
readme.getRange("A1:D13").format.font = { name: "Arial" };
readme.getRange("A1:D13").format.rowHeight = 24;
readme.getRange("A1:D1").format.rowHeight = 34;
readme.getRange("A13:D13").format.rowHeight = 36;
readme.getRange("A:A").format.columnWidth = 24;
readme.getRange("B:B").format.columnWidth = 23;
readme.getRange("C:C").format.columnWidth = 58;
readme.getRange("D:D").format.columnWidth = 22;
readme.freezePanes.freezeRows(3);

for (let i = 0; i < sources.length; i++) {
  const [sheetName, csvPath] = sources[i];
  const csvText = await fs.readFile(csvPath, "utf8");
  const values = parseCsv(csvText);
  values[0][0] = values[0][0].replace(/^\uFEFF/, "");
  const sheet = workbook.worksheets.add(sheetName);
  sheet.getRangeByIndexes(0, 0, values.length, values[0].length).values = values;
  sheet.showGridLines = false;
  sheet.freezePanes.freezeRows(1);
  const used = sheet.getUsedRange();
  used.format = { font: { name: "Arial", size: 9 }, verticalAlignment: "center" };
  used.format.columnWidth = 18;
  used.format.rowHeight = 18;
  const header = used.getRow(0);
  header.format = {
    fill: "#17365D",
    font: { name: "Arial", size: 9, bold: true, color: "#FFFFFF" },
    wrapText: true,
    rowHeight: 36,
    borders: { preset: "outside", style: "thin", color: "#9FBAD0" },
  };
  sheet.tables.add(used.address, true, `TableS${i + 1}`);
}

await fs.mkdir(previewDir, { recursive: true });
for (const sheetName of ["README", ...sources.map(x => x[0])]) {
  const sheet = workbook.worksheets.getItem(sheetName);
  const used = sheet.getUsedRange();
  const top = used.getRangeByIndexes(0, 0, Math.min(20, used.rowCount), Math.min(10, used.columnCount));
  const preview = await workbook.render({ sheetName, range: top.address, scale: 1.25, format: "png" });
  await fs.writeFile(path.join(previewDir, `${sheetName}.png`), new Uint8Array(await preview.arrayBuffer()));
}

const output = await SpreadsheetFile.exportXlsx(workbook);
await output.save(outPath);

const overview = await workbook.inspect({ kind: "sheet", include: "id,name", maxChars: 5000 });
console.log(overview.ndjson);
console.log(outPath);
