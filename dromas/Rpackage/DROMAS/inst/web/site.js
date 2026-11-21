const metricLabels = {
  auc: "Dose-response AUC",
  log10_ic50: "log10(IC50)"
};

const featureLabels = {
  mRNA: "mRNA expression",
  cnv: "Copy number",
  meth: "DNA methylation",
  proteinrppa: "Proteomics (RPPA)",
  proteinms: "Proteomics (MS)",
  mutation_gene: "Gene mutations",
  mutation_site: "Site mutations",
  fusion: "Gene fusions"
};

const datasetLabels = {
  CellLine: "Cell lines",
  PDO: "Patient-derived organoids",
  PDC: "Patient-derived cultures",
  PDX: "Patient-derived xenografts",
  Clinical: "Clinical cohorts",
  Mixed: "Mixed model types"
};

const modelLabels = {
  CellLine: "Cell line",
  PDO: "Patient-derived organoid",
  PDC: "Patient-derived culture",
  PDX: "Patient-derived xenograft",
  Clinical: "Clinical cohort",
  Tumor: "Tumor sample"
};

const numberFormat = new Intl.NumberFormat("en-US");
const suggestionLimit = 50;
let projects = [];
let compatiblePairs = [];
let pairsLoaded = false;
let clinicalOptionsRequest;

function el(id) { return document.getElementById(id); }
function metricLabel(value) { return metricLabels[value] ?? value; }
function featureLabel(value) { return featureLabels[value] ?? value; }
function datasetLabel(value) { return datasetLabels[value] ?? value; }
function tumorLabel(value) {
  return value === "all" ? "All tumor types" : value.charAt(0).toUpperCase() + value.slice(1);
}
function modelLabel(value) {
  return value === "all" ? "All model types" : (modelLabels[value] ?? value);
}

// A typeahead cannot list tens of thousands of drugs, so an empty query gets
// a plain instruction instead of the alphabetically first handful of names.
function drugSearchHint(projectName) {
  const project = projects.find(item => item.project_name === projectName);
  if (!project?.drug_count) return "Type a drug name to search.";
  return `Type a drug name to search ${fmt(project.drug_count)} drugs in ${project.project_name}.`;
}
const featureSearchHint = "Type a feature name, such as TP53.";

function esc(value) {
  return String(value).replace(/[&<>"']/g, character => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  })[character]);
}

function setStatus(id, message, isError = false) {
  const node = el(id);
  node.textContent = message;
  node.classList.toggle("error", isError);
}

async function api(path, options) {
  const res = await fetch(path, options);
  const body = await res.json().catch(() => ({}));
  if (!res.ok || body.status === "error") {
    throw new Error(body.message || `The server returned HTTP ${res.status}.`);
  }
  return body;
}

function post(path, payload, signal) {
  return api(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
    signal
  });
}

function fmt(value, digits = 3) {
  if (value == null) return "–";
  if (typeof value !== "number") return String(value);
  if (!Number.isFinite(value)) return "–";
  if (Number.isInteger(value) && Math.abs(value) < 1e6) return numberFormat.format(value);
  return value.toPrecision(digits);
}

function table(rows, columns, label, emptyMessage) {
  if (!rows || !rows.length) return `<p class="note">${esc(emptyMessage)}</p>`;
  const fields = columns.map(column => ({
    ...column,
    align: rows.some(row => typeof row[column.key] === "number") ? ' class="num"' : ""
  }));
  const head = fields.map(c => `<th scope="col"${c.align}>${esc(c.label)}</th>`).join("");
  const body = rows.map(row => {
    const cells = fields.map(c => `<td${c.align}>${esc(fmt(row[c.key], c.digits))}</td>`).join("");
    return `<tr>${cells}</tr>`;
  }).join("");
  return `<div class="table-frame" tabindex="0" role="region" aria-label="${esc(label)}">
    <table><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>
  </div>`;
}

function figures(plots, captions) {
  const entries = Object.entries(plots || {}).filter(([, value]) => value);
  if (!entries.length) return "";
  return '<div class="figures">' + entries.map(([name, b64]) => {
    const caption = esc(captions[name] || name);
    return `<figure><img alt="${caption}" src="data:image/png;base64,${esc(b64)}">
      <figcaption>${caption}</figcaption></figure>`;
  }).join("") + "</div>";
}

function fillSelect(node, values, selected, label = value => value) {
  node.replaceChildren(...values.map(value => new Option(label(value), value, false, value === selected)));
}

async function searchFeatures(project, type, metric, query, signal, limit = suggestionLimit) {
  if (!project) return [];
  const params = new URLSearchParams({ project, type, metric, q: query, limit });
  const data = await api(`/api/features?${params}`, { signal });
  return data.features || [];
}

function loadClinicalOptions() {
  clinicalOptionsRequest ??= api("/api/clinical_options").then(data => {
    const tumorTypes = (data.tumor_types || []).map(t => t.value);
    const selected = tumorTypes.includes("breast cancer") ? "breast cancer" : "all";
    fillSelect(el("clin-tumor"), ["all", ...tumorTypes], selected, tumorLabel);
    return (data.drugs || []).map(d => d.value);
  }).catch(error => {
    clinicalOptionsRequest = null;
    throw error;
  });
  return clinicalOptionsRequest;
}

function renderCoverage(coverage) {
  el("count-samples").textContent = fmt(coverage.n_samples);
  el("count-drugs").textContent = fmt(coverage.n_drugs);
  el("count-datasets").textContent = fmt(coverage.n_datasets);
  el("count-omics-types").textContent = fmt(coverage.n_omics_types);
  el("coverage-status").hidden = true;
  el("coverage-stats").hidden = false;
}

function renderDatasets() {
  const rows = projects.map(p => ({
    project: p.project_name,
    type: datasetLabel(p.dataset_type),
    samples: p.sample_count,
    drugs: p.drug_count,
    metrics: (p.metrics || []).map(metricLabel).join(", ") || null,
    omics: (p.feature_types || []).map(featureLabel).join(", ") || null,
    sparse: (p.sparse_feature_types || []).map(t => `${featureLabel(t)} (sparse)`).join(", ") || null,
    subsets: (p.subsets || []).map(subset =>
      `${subset.subset} (${datasetLabel(subset.dataset_type)}, ${fmt(subset.n_samples)})`
    ).join(" · ") || null
  }));
  el("browse-result").innerHTML = table(rows, [
    { key: "project", label: "Dataset" },
    { key: "type", label: "Model type" },
    { key: "samples", label: "Samples" },
    { key: "drugs", label: "Drugs" },
    { key: "metrics", label: "Sensitivity metrics" },
    { key: "omics", label: "Screenable omics" },
    { key: "sparse", label: "Sparse omics" },
    { key: "subsets", label: "Subsets" }
  ], "Dataset inventory", "No datasets are available.");
  setStatus("browse-status", "");
}

// Batch screens can borrow an omics matrix from another project (GDSC1 uses
// GDSC_mRNA, NCI60 can use CCLE_cnv). The pair inventory already records
// exactly those resolvable combinations, so reuse it instead of listing only
// the project's own tables.
function batchFeatureTypes() {
  const project = el("batch-project").value;
  const metric = el("batch-metric").value;
  const types = pairChoices(compatiblePairs.filter(pair =>
    pair.drug_project === project && pair.metric === metric), "feature_type").sort();
  if (types.length || pairsLoaded) return types;
  const info = projects.find(item => item.project_name === project);
  return info?.feature_types?.length ? info.feature_types : ["mRNA"];
}

function syncBatchFeatureTypes() {
  const select = el("batch-ftype");
  const types = batchFeatureTypes();
  if (!types.length) {
    select.replaceChildren(new Option("No screenable features", ""));
    select.disabled = true;
    return;
  }
  const chosen = types.includes(select.value) ? select.value
    : (types.includes("mRNA") ? "mRNA" : types[0]);
  fillSelect(select, types, chosen, featureLabel);
  select.disabled = false;
}

function syncBatchFields() {
  const project = projects.find(p => p.project_name === el("batch-project").value);
  if (!project) return;
  const metric = el("batch-metric");
  fillSelect(metric, project.metrics, metric.value, metricLabel);
  syncBatchFeatureTypes();
}

function batchProjectNames() {
  const names = projects.filter(p => p.analyzable).map(p => p.project_name);
  if (!pairsLoaded) return names;
  const paired = new Set(compatiblePairs.map(pair => pair.drug_project));
  return names.filter(name => paired.has(name));
}

function syncBatchProjects() {
  if (!projects.length) return;
  const names = batchProjectNames();
  const select = el("batch-project");
  if (!names.length) {
    select.replaceChildren(new Option("No datasets available", ""));
    batchAnalysis.reset();
    setStatus("batch-status", "No response datasets can be screened.");
    return;
  }
  const chosen = names.includes(select.value) ? select.value
    : (names.includes("CCLE") ? "CCLE" : names[0]);
  fillSelect(select, names, chosen);
  syncBatchFields();
  refreshBatchDrug();
}

async function loadProjects() {
  const data = await api("/api/projects");
  projects = data.projects || [];
  renderDatasets();
  syncModelOptions();
  syncBatchProjects();
}

function syncModelOptions() {
  const types = new Set();
  for (const pair of compatiblePairs) {
    const type = datasetTypeOf(pair.drug_project);
    if (type && datasetTypeOf(pair.omic_project) === type) types.add(type);
  }
  const options = ["all", ...Array.from(types).sort()];
  for (const select of [modelSelect, crossModel]) {
    fillSelect(select, options, select.value, modelLabel);
  }
}

let activePair;
let pairSelection;
let pairCheck;
let pairCheckTimer;

const pairDrug = el("pair-drug");
const pairFeature = el("pair-feature");
const projectSelect = el("pair-project");
const omicSelect = el("pair-omic-project");
const metricSelect = el("pair-metric");
const typeSelect = el("pair-ftype");
const tumorSelect = el("pair-tumor");
const modelSelect = el("pair-model");

const closePairDrug = wireSuggestions(pairDrug, (query, signal) =>
  searchFeatures(activePair?.drug_project, "drug", activePair?.metric, query, signal), {
  limit: suggestionLimit,
  empty: () => drugSearchHint(activePair?.drug_project),
  blocked: () => activePair ? "" : "Choose compatible datasets first."
});
const closePairFeature = wireSuggestions(pairFeature, (query, signal) =>
  searchFeatures(activePair?.omic_project, activePair?.feature_type, activePair?.metric, query, signal), {
  limit: suggestionLimit,
  empty: featureSearchHint,
  blocked: () => activePair ? "" : "Choose compatible datasets first."
});

function pairChoices(rows, key) {
  return Array.from(new Set(rows.map(row => row[key])));
}

function datasetTypeOf(name) {
  return projects.find(project => project.project_name === name)?.dataset_type;
}

function pairsForModel(type) {
  if (!type || type === "all") return compatiblePairs;
  return compatiblePairs.filter(pair =>
    datasetTypeOf(pair.drug_project) === type &&
    datasetTypeOf(pair.omic_project) === type);
}

function syncPairFields(featureTypeChanged = false) {
  const previousType = activePair?.feature_type;
  const pinnedOmic = omicSelect.value;
  const matchesPin = pair => !pinnedOmic || pair.omic_project === pinnedOmic;
  const pairs = pairsForModel(modelSelect.value);
  const drugChoices = pairChoices(pairs.filter(matchesPin), "drug_project");
  fillSelect(projectSelect, drugChoices, projectSelect.value || "CCLE");

  const matchesDrug = pairs.filter(pair => pair.drug_project === projectSelect.value);
  fillSelect(metricSelect, pairChoices(matchesDrug.filter(matchesPin), "metric"),
    metricSelect.value, metricLabel);
  const matchesMetric = matchesDrug.filter(pair => pair.metric === metricSelect.value);
  fillSelect(typeSelect, pairChoices(matchesMetric.filter(matchesPin), "feature_type"),
    typeSelect.value || "mRNA", featureLabel);

  const omicChoices = matchesMetric.filter(pair => pair.feature_type === typeSelect.value);
  omicChoices.sort((a, b) => (b.omic_project === projectSelect.value) - (a.omic_project === projectSelect.value) ||
    b.n_matched - a.n_matched || a.omic_project.localeCompare(b.omic_project));
  const automatic = omicChoices[0];
  if (!automatic) {
    activePair = undefined;
    omicSelect.replaceChildren(new Option("No compatible dataset", ""));
    fillSelect(tumorSelect, ["all"], "all", tumorLabel);
    closePairDrug();
    closePairFeature();
    checkPairSelection();
    setStatus("pair-status", "No drug and omics datasets match this selection.");
    return;
  }
  fillSelect(omicSelect, ["", ...pairChoices(omicChoices, "omic_project")], pinnedOmic,
    value => value || `Auto (${automatic.omic_project})`);
  activePair = omicChoices.find(pair => pair.omic_project === omicSelect.value) ?? automatic;
  fillSelect(tumorSelect, ["all", ...activePair.tumor_types], tumorSelect.value, tumorLabel);

  if (featureTypeChanged || (previousType && previousType !== activePair.feature_type)) {
    pairFeature.value = "";
  }
  closePairDrug();
  closePairFeature();
  checkPairSelection({ clearUnavailable: true });
}

function checkPairSelection({ clearUnavailable = false, delay = 0 } = {}) {
  clearTimeout(pairCheckTimer);
  pairCheck?.abort();
  pairSelection = null;
  pairAnalysis.reset();
  if (!activePair) return;
  const { drug_project, omic_project, metric, feature_type } = activePair;
  const drug = pairDrug.value.trim();
  const feature = pairFeature.value.trim();
  if (!drug && !feature) {
    setStatus("pair-status", "Choose a drug and a feature.");
    return;
  }

  const controller = new AbortController();
  pairCheck = controller;
  const params = new URLSearchParams({
    project: drug_project, omic_project, metric, feature_type, drug, feature,
    tumor_type: tumorSelect.value
  });
  pairCheckTimer = setTimeout(async () => {
    try {
      const selection = await api(`/api/pair_selection?${params}`, { signal: controller.signal });
      if (controller.signal.aborted) return;
      pairSelection = selection;
      if (selection.drug || clearUnavailable) pairDrug.value = selection.drug ?? "";
      if (selection.feature || clearUnavailable) pairFeature.value = selection.feature ?? "";
      setStatus("pair-status", pairSelectionMessage(selection));
      pairAnalysis.refresh();
    } catch (error) {
      if (!controller.signal.aborted) setStatus("pair-status", `Could not check selections. ${error.message}`, true);
    }
  }, delay);
}

function pairSelectionMessage(selection) {
  if (!selection.drug) return pairDrug.value.trim()
    ? `This drug is not available in ${activePair.drug_project}. Choose a suggested drug.`
    : `Choose a drug from ${activePair.drug_project}.`;
  if (!selection.feature) return pairFeature.value.trim()
    ? `This feature is not available in ${activePair.omic_project}. Choose a suggested feature.`
    : `Choose a feature from ${activePair.omic_project}.`;
  if (selection.ready) return `${fmt(selection.n_samples)} samples with both measurements.`;
  if (selection.n_samples < 3) {
    return `Only ${fmt(selection.n_samples)} samples have both measurements. Choose another drug, feature, or tumor type.`;
  }
  return "One measurement is constant across samples. Choose another drug or feature.";
}

projectSelect.addEventListener("change", () => syncPairFields());
omicSelect.addEventListener("change", () => syncPairFields());
metricSelect.addEventListener("change", () => syncPairFields());
typeSelect.addEventListener("change", () => syncPairFields(true));
tumorSelect.addEventListener("change", () => checkPairSelection());
modelSelect.addEventListener("change", () => {
  omicSelect.value = "";
  syncPairFields();
});
for (const [key, input] of [["drug", pairDrug], ["feature", pairFeature]]) {
  input.addEventListener("input", () => checkPairSelection({ delay: 180 }));
  input.addEventListener("change", () => {
    if (input.value.trim() !== pairSelection?.[key]) checkPairSelection();
  });
}

async function loadPairFields() {
  const data = await api("/api/pair_sides");
  compatiblePairs = data.compatible_pairs;
  pairsLoaded = true;
  syncModelOptions();
  syncBatchProjects();
  if (compatiblePairs.length) {
    if (!el("pair-form").closest("[hidden]")) syncPairFields();
    syncCrossFields();
  } else {
    projectSelect.replaceChildren(new Option("No compatible datasets", ""));
    const message = "No drug and omics datasets share enough samples.";
    setStatus("pair-status", message);
    setStatus("cross-status", message);
    el("cross-dataset-count").textContent = "Unavailable";
  }
}

const crossDrug = el("cross-drug");
const crossFeature = el("cross-feature");
const crossMetric = el("cross-metric");
const crossType = el("cross-ftype");
const crossTumor = el("cross-tumor");
const crossModel = el("cross-model");
const crossSides = ["drug", "omic"];
const crossState = {
  drug: new Set(),
  omic: new Set(),
  available: []
};

async function searchCrossFeatures(side, query, signal) {
  const type = side === "drug" ? "drug" : crossType.value;
  const values = await Promise.all(Array.from(crossState[side], project =>
    searchFeatures(project, type, crossMetric.value, query, signal)));
  const term = query.toLowerCase();
  const rank = value => {
    if (value === query) return 0;
    const lower = value.toLowerCase();
    if (lower === term) return 1;
    return lower.startsWith(term) ? 2 : 3;
  };
  return [...new Set(values.flat())]
    .sort((a, b) => rank(a) - rank(b) || a.localeCompare(b))
    .slice(0, suggestionLimit);
}

const closeCrossDrug = wireSuggestions(crossDrug, (query, signal) =>
  searchCrossFeatures("drug", query, signal), {
  limit: suggestionLimit,
  empty: "Type a drug name to search the selected datasets.",
  blocked: () => crossState.drug.size ? "" : "Select at least one drug response dataset."
});
const closeCrossFeature = wireSuggestions(crossFeature, (query, signal) =>
  searchCrossFeatures("omic", query, signal), {
  limit: suggestionLimit,
  empty: featureSearchHint,
  blocked: () => crossState.omic.size ? "" : "Select at least one omics dataset."
});

function countCompatibleCrossPairs() {
  return crossState.available.filter(pair =>
    crossState.drug.has(pair.drug_project) && crossState.omic.has(pair.omic_project)).length;
}

function refreshCrossSelection() {
  crossAnalysis.reset();
  const total = crossState.drug.size * crossState.omic.size;
  const matched = countCompatibleCrossPairs();
  let message = "Select at least one dataset on each side.";
  if (total) {
    message = matched
      ? `${fmt(matched)} of ${fmt(total)} selected combinations share enough samples.`
      : "The selected datasets do not share enough samples.";
  }
  setStatus("cross-status", message);
}

function refreshCrossDatasets() {
  closeCrossDrug();
  closeCrossFeature();
  for (const side of crossSides) {
    const toggle = el(`cross-${side}-toggle`);
    const count = pairChoices(crossState.available, `${side}_project`).length;
    toggle.disabled = !count;
    toggle.textContent = crossState[side].size === count ? "Clear all" : "Select all";
  }
  el("cross-dataset-count").textContent = `${fmt(crossState.drug.size)} drug · ${fmt(crossState.omic.size)} omics`;
  refreshCrossSelection();
}

function renderCrossChips(side) {
  const values = pairChoices(crossState.available, `${side}_project`);
  const state = crossState[side];
  el(`cross-${side}-chips`).replaceChildren(...values.map(name => {
    const chip = document.createElement("button");
    chip.type = "button";
    chip.className = "chip";
    chip.setAttribute("aria-label", name);
    chip.setAttribute("aria-pressed", String(state.has(name)));
    chip.textContent = name;
    chip.addEventListener("click", () => {
      if (state.has(name)) state.delete(name);
      else state.add(name);
      chip.setAttribute("aria-pressed", String(state.has(name)));
      refreshCrossDatasets();
    });
    return chip;
  }));
}

function syncCrossChips(pairs) {
  const previousPairs = crossState.available;
  crossState.available = pairs.filter(pair => crossTumor.value === "all" ||
    pair.tumor_types.includes(crossTumor.value));
  for (const side of crossSides) {
    const key = `${side}_project`;
    const names = pairChoices(crossState.available, key);
    const previous = crossState[side];
    const allSelected = pairChoices(previousPairs, key).every(name => previous.has(name));
    const stillSelected = names.filter(name => previous.has(name));
    crossState[side] = new Set(allSelected || (previous.size && !stillSelected.length) ? names : stillSelected);
    renderCrossChips(side);
  }
  refreshCrossDatasets();
}

function syncCrossFields() {
  const previousType = crossType.value;
  const pairs = pairsForModel(crossModel.value);
  fillSelect(crossMetric, pairChoices(pairs, "metric"), crossMetric.value || "auc", metricLabel);
  const withMetric = pairs.filter(pair => pair.metric === crossMetric.value);
  fillSelect(crossType, pairChoices(withMetric, "feature_type"), previousType || "mRNA", featureLabel);
  if (previousType && previousType !== crossType.value) crossFeature.value = "";
  const eligible = withMetric.filter(pair => pair.feature_type === crossType.value);
  const tumors = new Set(eligible.flatMap(pair => pair.tumor_types));
  fillSelect(crossTumor, ["all", ...Array.from(tumors).sort()], crossTumor.value, tumorLabel);
  syncCrossChips(eligible);
}

crossMetric.addEventListener("change", syncCrossFields);
crossModel.addEventListener("change", syncCrossFields);
crossType.addEventListener("change", () => {
  crossFeature.value = "";
  syncCrossFields();
});
crossTumor.addEventListener("change", syncCrossFields);
for (const input of [crossDrug, crossFeature]) {
  input.addEventListener("input", refreshCrossSelection);
  input.addEventListener("change", refreshCrossSelection);
}
for (const side of crossSides) {
  el(`cross-${side}-toggle`).addEventListener("click", () => {
    const names = pairChoices(crossState.available, `${side}_project`);
    crossState[side] = new Set(crossState[side].size === names.length ? [] : names);
    renderCrossChips(side);
    refreshCrossDatasets();
  });
}

function pagedDetails(rows, columns, label) {
  const pageSize = 8;
  const details = document.createElement("details");
  details.className = "disclosure result-details";
  details.innerHTML = `<summary><span>${esc(label)}</span><span class="disclosure-count">${fmt(rows.length)}</span></summary>
    <div class="result-details-body">
      <div class="result-table"></div>
      <div class="table-pagination"${rows.length <= pageSize ? " hidden" : ""}>
        <p class="status" role="status"></p>
        <div class="page-buttons">
          <button class="button secondary" type="button">Previous</button>
          <button class="button secondary" type="button">Next</button>
        </div>
      </div>
    </div>`;
  const [previous, next] = details.querySelectorAll("button");
  const pageCount = details.querySelector(".status");
  const tableView = details.querySelector(".result-table");
  let offset = 0;
  function showPage() {
    const end = Math.min(offset + pageSize, rows.length);
    tableView.innerHTML = table(rows.slice(offset, end), columns, label, "");
    pageCount.textContent = `${fmt(offset + 1)}–${fmt(end)} of ${fmt(rows.length)}`;
    previous.disabled = offset === 0;
    next.disabled = end === rows.length;
  }
  for (const [button, step, other] of [[previous, -1, next], [next, 1, previous]]) {
    button.addEventListener("click", () => {
      offset += step * pageSize;
      showPage();
      if (button.disabled) other.focus({ preventScroll: true });
    });
  }
  showPage();
  return details;
}

function showCrossPlots(result, plots) {
  const charts = [
    ["forest", "Effect sizes", "Combination effects and pooled estimate"],
    ["grid", "Scatterplots", "Drug response and omics measurements by dataset combination"]
  ].filter(([key]) => plots?.[key]);
  if (!charts.length) return;

  const viewer = document.createElement("div");
  viewer.className = "cross-plots";
  const controls = charts.length > 1 ? `<div class="plot-switch" role="group" aria-label="Result plots">
    ${charts.map(([key, label], index) => `<button type="button" aria-controls="cross-plot-${key}" aria-pressed="${index === 0}">${label}</button>`).join("")}
  </div>` : "";
  viewer.innerHTML = controls + charts.map(([key, , caption], index) => `
    <div id="cross-plot-${key}" class="cross-chart"${index ? " hidden" : ""}>
      ${figures({ [key]: plots[key] }, { [key]: caption })}
    </div>`).join("");
  const buttons = viewer.querySelectorAll("button");
  const panels = viewer.querySelectorAll(".cross-chart");
  viewer.querySelectorAll("figure").forEach(figure => { figure.tabIndex = 0; });
  buttons.forEach((button, index) => {
    button.addEventListener("click", () => {
      buttons.forEach((control, i) => control.setAttribute("aria-pressed", String(i === index)));
      panels.forEach((panel, i) => { panel.hidden = i !== index; });
    });
  });
  result.append(viewer);
}

const crossAnalysis = wireAnalysis("cross", "Comparing datasets…", async signal => {
  const drugQuery = crossDrug.value.trim();
  const featureQuery = crossFeature.value.trim();
  const [drugs, features] = await Promise.all([
    searchCrossFeatures("drug", drugQuery, signal),
    searchCrossFeatures("omic", featureQuery, signal)
  ]);
  const drug = drugs.find(value => value.toLowerCase() === drugQuery.toLowerCase());
  const feature = features.find(value => value.toLowerCase() === featureQuery.toLowerCase());
  if (!drug) throw new Error("Choose a drug available in the selected drug response datasets.");
  if (!feature) throw new Error("Choose a feature available in the selected omics datasets.");
  signal.throwIfAborted();
  crossDrug.value = drug;
  crossFeature.value = feature;
  const data = await post("/api/cross", {
    drug_projects: [...crossState.drug],
    omic_projects: [...crossState.omic],
    drug,
    feature,
    feature_type: crossType.value,
    metric: crossMetric.value,
    tumor_type: crossTumor.value
  }, signal);
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const pooled = meta?.n_datasets > 1
    ? ` <span>Pooled ρ ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))})</span>`
    : "";
  const rows = data.data.map(row => ({ ...row, dataset_type: datasetLabel(row.dataset_type) }));
  const skipped = data.skipped || [];
  return {
    status: "",
    content: `<p class="result-query">${esc(drug)} × ${esc(feature)} <span>${esc(metricLabel(data.metric))}</span></p>
      <p class="result-counts"><span>${fmt(rows.length)} analyzed · ${fmt(skipped.length)} skipped</span>${pooled}</p>` +
      (rows.length ? "" : `<p class="note">No selected combination had enough usable data. See skip reasons below.</p>`),
    mount(result) {
      showCrossPlots(result, data.plots);
      if (rows.length) result.append(pagedDetails(rows, [
        { key: "study", label: "Drug × omics" },
        { key: "dataset_type", label: "Model type" },
        { key: "effect", label: "Spearman rho", digits: 4 },
        { key: "p", label: "p-value" },
        { key: "n", label: "Samples" }
      ], "Combination results"));
      if (skipped.length) result.append(pagedDetails(skipped, [
        { key: "drug_project", label: "Drug dataset" },
        { key: "omic_project", label: "Omics dataset" },
        { key: "n_matched", label: "Matched samples" },
        { key: "reason", label: "Reason" }
      ], "Skipped combinations"));
    }
  };
}, () => Boolean(crossDrug.value.trim() && crossFeature.value.trim() && countCompatibleCrossPairs()), true);

wireSuggestions(el("clin-drug"), async query => {
  const drugs = await loadClinicalOptions();
  const search = query.toLowerCase();
  return drugs.filter(drug => drug.toLowerCase().includes(search)).slice(0, suggestionLimit);
}, { limit: suggestionLimit, empty: "Type a drug name to search the clinical cohorts." });
const closeClinicalGene = wireSuggestions(el("clin-feature"), async (query, signal) => {
  await loadClinicalOptions().catch(() => { /* Use the current tumor filter. */ });
  const drug = el("clin-drug").value.trim();
  if (!drug || signal.aborted) return [];
  const params = new URLSearchParams({
    drug, tumor_type: el("clin-tumor").value, q: query, limit: suggestionLimit
  });
  const data = await api(`/api/clinical_features?${params}`, { signal });
  return data.features || [];
}, {
  limit: suggestionLimit,
  empty: "Type a gene name, such as TP53.",
  blocked: () => el("clin-drug").value.trim() ? "" : "Choose a drug first."
});
el("clin-drug").addEventListener("input", closeClinicalGene);
el("clin-drug").addEventListener("change", closeClinicalGene);
el("clin-tumor").addEventListener("change", closeClinicalGene);

function wireAnalysis(id, progress, analyze, ready = () => true, revealResults = false) {
  const button = el(`${id}-run`);
  const result = el(`${id}-result`);
  let request;
  const refresh = () => { button.disabled = Boolean(request) || !ready(); };
  el(`${id}-form`).addEventListener("submit", async event => {
    event.preventDefault();
    if (button.disabled) return;
    const controller = new AbortController();
    request = controller;
    refresh();
    result.replaceChildren();
    setStatus(`${id}-status`, progress);
    try {
      const { status, content, mount } = await analyze(controller.signal);
      if (controller.signal.aborted) return;
      result.innerHTML = `<h3 tabindex="-1">Results</h3>${content}`;
      mount?.(result);
      setStatus(`${id}-status`, status);
      if (revealResults) {
        const plot = result.querySelector("img");
        if (plot) await plot.decode().catch(() => {});
        if (!controller.signal.aborted && !result.closest("[hidden]")) {
          result.querySelector("h3").focus({ preventScroll: true });
          result.scrollIntoView({ block: "start" });
        }
      }
    } catch (error) {
      if (!controller.signal.aborted) setStatus(`${id}-status`, error.message, true);
    } finally {
      if (request === controller) {
        request = null;
        refresh();
      }
    }
  });
  return {
    refresh,
    reset() {
      request?.abort();
      request = null;
      result.replaceChildren();
      setStatus(`${id}-status`, "");
      refresh();
    }
  };
}

const pairAnalysis = wireAnalysis("pair", "Analyzing…", async signal => {
  const data = await post("/api/pair", {
    project: activePair.drug_project,
    omic_project: activePair.omic_project,
    drug: pairSelection.drug,
    feature: pairSelection.feature,
    feature_type: activePair.feature_type,
    metric: activePair.metric,
    tumor_type: tumorSelect.value
  }, signal);
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const pooled = meta?.n_datasets > 1
    ? `<p class="note"><strong>Pooled effect</strong> ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))}, ${esc(fmt(meta.n_datasets))} datasets).</p>`
    : "";
  return {
    status: data.metric_info?.description || metricLabel(data.metric),
    content: figures(data.plots, { scatter: "Feature values and drug response", forest: "Dataset effects and pooled estimate" }) +
    table(data.data.map(row => ({ ...row, dataset_type: datasetLabel(row.dataset_type) })), [
      { key: "study", label: "Drug dataset" },
      { key: "omics_project", label: "Omics dataset" },
      { key: "dataset_type", label: "Model type" },
      { key: "effect", label: "Spearman rho", digits: 4 },
      { key: "p", label: "p-value" },
      { key: "n", label: "Samples" }
    ], "Pair analysis results", "No matched samples were found.") + pooled
  };
}, () => pairSelection?.ready === true, true);

const batchDrug = el("batch-drug");
const searchBatchDrugs = (query, signal, limit) => searchFeatures(
  el("batch-project").value, "drug", el("batch-metric").value, query, signal, limit);
const closeBatchDrug = wireSuggestions(batchDrug, searchBatchDrugs, {
  limit: suggestionLimit,
  empty: () => drugSearchHint(el("batch-project").value)
});
let batchCheck;

async function availableBatchDrug(drug, signal) {
  if (!drug) return null;
  const [found] = await searchBatchDrugs(drug, signal, 1);
  return found?.toLowerCase() === drug.toLowerCase() ? found : null;
}

async function refreshBatchDrug() {
  closeBatchDrug();
  batchCheck?.abort();
  const controller = new AbortController();
  batchCheck = controller;
  batchAnalysis.reset();
  if (!el("batch-ftype").value) {
    batchCheck = null;
    setStatus("batch-status", "No molecular feature type is available for this dataset.");
    batchAnalysis.refresh();
    return;
  }
  const drug = batchDrug.value.trim();
  try {
    const available = await availableBatchDrug(drug, controller.signal);
    if (!controller.signal.aborted && batchDrug.value.trim() === drug) {
      batchDrug.value = available ?? "";
      if (!available) setStatus("batch-status", "Choose a drug from the selected dataset.");
    }
  } catch (error) {
    if (!controller.signal.aborted) setStatus("batch-status", `Could not check the drug. ${error.message}`, true);
  } finally {
    if (batchCheck === controller) {
      batchCheck = null;
      batchAnalysis.refresh();
    }
  }
}

el("batch-project").addEventListener("change", () => {
  syncBatchFields();
  refreshBatchDrug();
});
el("batch-metric").addEventListener("change", () => {
  syncBatchFeatureTypes();
  refreshBatchDrug();
});
el("batch-ftype").addEventListener("change", () => batchAnalysis.reset());
batchDrug.addEventListener("input", () => batchAnalysis.reset());
batchDrug.addEventListener("change", () => batchAnalysis.refresh());

const batchAnalysis = wireAnalysis("batch", "Screening features…", async signal => {
  const drug = await availableBatchDrug(batchDrug.value.trim(), signal);
  if (!drug) throw new Error("Choose a drug available in the selected dataset.");
  const maxRaw = el("batch-max").value.trim();
  const payload = {
    project: el("batch-project").value,
    drug,
    feature_type: el("batch-ftype").value,
    metric: el("batch-metric").value,
    p_threshold: Number(el("batch-p").value),
    effect_threshold: Number(el("batch-effect").value),
    top_n: 25
  };
  if (maxRaw) payload.max_features = Number(maxRaw);
  const data = await post("/api/batch", payload, signal);
  const displayNote = data.data.length < data.n_features
    ? ` Showing the ${fmt(data.data.length)} lowest p-values.` : "";
  const source = data.omics_project && data.omics_project !== data.project
    ? `<p class="note">Feature matrix from ${esc(data.omics_project)} (${esc(featureLabel(data.feature_type))}).</p>`
    : "";
  return {
    status: `${fmt(data.n_significant)} of ${fmt(data.n_features)} features met both thresholds.${displayNote}`,
    content: source + table(data.data, [
      { key: "feature_id", label: "Feature" },
      { key: "effect_size", label: "Spearman rho", digits: 4 },
      { key: "p_value", label: "p-value" },
      { key: "q_value", label: "q-value" },
      { key: "n_samples", label: "Samples" },
      { key: "direction", label: "Direction" }
    ], "Batch screen results", "No features could be tested.") +
    figures(data.plots, { volcano: "Volcano plot of effect size and −log10(p)" })
  };
}, () => Boolean(!batchCheck && el("batch-project").value && el("batch-ftype").value &&
  batchDrug.value.trim()));

wireAnalysis("clin", "Validating in clinical cohorts…", async () => {
  const data = await post("/api/clinical", {
    drug: el("clin-drug").value.trim(),
    feature: el("clin-feature").value.trim(),
    tumor_type: el("clin-tumor").value || "all",
    normalization: el("clin-norm").value
  });
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const count = meta.n_datasets;
  return {
    status: `ROC AUC ${fmt(data.roc_auc)} across ${fmt(count)} ${count === 1 ? "cohort" : "cohorts"}.`,
    content: table(data.data, [
      { key: "cohort", label: "Cohort" },
      { key: "tumor_type", label: "Tumor type" },
      { key: "effect_size", label: "Cliff's delta", digits: 4 },
      { key: "p_value", label: "p-value" },
      { key: "n_response", label: "Responders" },
      { key: "n_non_response", label: "Non-responders" }
    ], "Clinical validation results", "No matching cohorts were found.") +
    `<p class="note"><strong>Pooled Cliff's delta</strong> ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))}).</p>` +
    figures(data.plots, { roc: "ROC curve across cohorts", box: "Gene expression by response group" })
  };
});

function renderNavigation(focus = false) {
  const route = location.hash.slice(1);
  const tools = ["pair", "batch", "clinical"];
  const tool = tools.includes(route) ? route : "pair";
  const pairMode = route === "cross" ? "cross" : "single";
  let page = "overview";
  if (route === "datasets") page = "datasets";
  if (route === "analysis" || route === "cross" || tools.includes(route)) page = "analysis";

  for (const panel of document.querySelectorAll("[data-page]")) {
    panel.hidden = panel.dataset.page !== page;
  }
  for (const panel of document.querySelectorAll("[data-tool-panel]")) {
    panel.hidden = panel.dataset.toolPanel !== tool;
  }
  for (const panel of document.querySelectorAll("[data-pair-mode-panel]")) {
    panel.hidden = panel.dataset.pairModePanel !== pairMode;
  }
  for (const link of document.querySelectorAll("[data-page-link], [data-tool-link], [data-pair-mode-link]")) {
    const active = link.dataset.pageLink === page || link.dataset.toolLink === tool ||
      link.dataset.pairModeLink === pairMode;
    if (active) link.setAttribute("aria-current", "page");
    else link.removeAttribute("aria-current");
  }

  if (page === "analysis" && tool === "pair" && pairMode === "single" && compatiblePairs.length && !activePair) {
    syncPairFields();
  }
  if (focus) {
    const title = page === "analysis" && route !== "analysis" ? route : page;
    el(`${title}-title`).focus({ preventScroll: true });
    window.scrollTo(0, 0);
  }
}

document.querySelector(".skip-link").addEventListener("click", event => {
  event.preventDefault();
  el("main").focus();
  el("main").scrollIntoView();
});
window.addEventListener("hashchange", () => renderNavigation(true));
renderNavigation();

loadProjects().catch(error => {
  el("batch-project").replaceChildren(new Option("Datasets unavailable", ""));
  setStatus("browse-status", `Could not load datasets. ${error.message}`, true);
  setStatus("batch-status", "Could not load datasets. Reload the page to try again.", true);
});
loadPairFields().catch(error => {
  projectSelect.replaceChildren(new Option("Datasets unavailable", ""));
  const message = `Could not load compatible datasets. ${error.message}`;
  setStatus("pair-status", message, true);
  setStatus("cross-status", message, true);
  el("cross-dataset-count").textContent = "Unavailable";
});
api("/api/coverage").then(renderCoverage).catch(error => {
  setStatus("coverage-status", `Coverage counts are currently unavailable. ${error.message}`, true);
});
loadClinicalOptions().catch(() => { /* Typed drug and gene values can still be used. */ });
