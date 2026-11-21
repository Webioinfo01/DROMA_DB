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
const suggestionLimit = 24;
let projects = [];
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

function syncBatchFields() {
  const project = projects.find(p => p.project_name === el("batch-project").value);
  const metric = el("batch-metric");
  const type = el("batch-ftype");
  fillSelect(metric, project.metrics, metric.value, metricLabel);
  fillSelect(type, project.feature_types.length ? project.feature_types : ["mRNA"],
    type.value, featureLabel);
}

async function loadProjects() {
  const data = await api("/api/projects");
  projects = data.projects || [];
  renderDatasets();
  syncModelOptions();
  const names = projects.filter(p => p.analyzable).map(p => p.project_name);
  if (!names.length) {
    el("batch-project").replaceChildren(new Option("No datasets available", ""));
    setStatus("batch-status", "No response datasets are available.");
    return;
  }
  fillSelect(el("batch-project"), names, "CCLE");
  syncBatchFields();
  refreshBatchDrug();
}

// Model-type facet: the kinds of model that actually carry drug response.
function syncModelOptions() {
  const types = Array.from(new Set(
    projects.filter(project => project.analyzable).map(project => project.dataset_type)
  )).sort();
  fillSelect(el("pair-model"), ["all", ...types], el("pair-model").value, modelLabel);
}

let compatiblePairs = [];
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
  searchFeatures(activePair?.drug_project, "drug", activePair?.metric, query, signal));
const closePairFeature = wireSuggestions(pairFeature, (query, signal) =>
  searchFeatures(activePair?.omic_project, activePair?.feature_type, activePair?.metric, query, signal));

function pairChoices(rows, key) {
  return Array.from(new Set(rows.map(row => row[key])));
}

function datasetTypeOf(name) {
  return projects.find(project => project.project_name === name)?.dataset_type;
}

// The model-type facet narrows both dataset pickers to one kind of model
// (cell line, organoid, xenograft, patient-derived culture).
function visiblePairs() {
  const type = modelSelect.value;
  if (!type || type === "all") return compatiblePairs;
  return compatiblePairs.filter(pair =>
    datasetTypeOf(pair.drug_project) === type &&
    datasetTypeOf(pair.omic_project) === type);
}

function syncPairFields(featureTypeChanged = false) {
  const previousType = activePair?.feature_type;
  const pinnedOmic = omicSelect.value;
  const matchesPin = pair => !pinnedOmic || pair.omic_project === pinnedOmic;
  const pairs = visiblePairs();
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
    syncCrossChips();
    setStatus("pair-status", "No drug and omics datasets match this selection.");
    checkPairSelection({ clearUnavailable: true });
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
  syncCrossChips();
  checkPairSelection({ clearUnavailable: true });
}

function checkPairSelection({ clearUnavailable = false, delay = 0 } = {}) {
  clearTimeout(pairCheckTimer);
  pairCheck?.abort();
  pairSelection = null;
  pairAnalysis.reset();
  crossAnalysis.reset();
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
      crossAnalysis.refresh();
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
tumorSelect.addEventListener("change", () => {
  syncCrossChips();
  checkPairSelection();
});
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
  if (compatiblePairs.length) syncPairFields();
  else {
    projectSelect.replaceChildren(new Option("No compatible datasets", ""));
    setStatus("pair-status", "No drug and omics datasets share enough samples.");
  }
}

const crossState = {
  drug: null,
  omic: null,
  available: []
};

function selectedCrossPairs() {
  return crossState.available.filter(pair =>
    crossState.drug.has(pair.drug_project) && crossState.omic.has(pair.omic_project));
}

function renderChips(container, values, state) {
  container.replaceChildren(...values.map(name => {
    const chip = document.createElement("button");
    chip.type = "button";
    chip.className = "chip";
    chip.setAttribute("aria-pressed", String(state.has(name)));
    chip.dataset.value = name;
    chip.textContent = name;
    chip.addEventListener("click", () => {
      if (state.has(name)) state.delete(name);
      else state.add(name);
      chip.setAttribute("aria-pressed", String(state.has(name)));
      crossAnalysis.reset();
      const n = selectedCrossPairs().length;
      setStatus("cross-status", `${fmt(n)} compatible ${n === 1 ? "combination" : "combinations"} selected.`);
    });
    return chip;
  }));
}

function syncCrossChips() {
  const available = visiblePairs().filter(pair => pair.metric === metricSelect.value &&
    pair.feature_type === typeSelect.value && (tumorSelect.value === "all" ||
      pair.tumor_types.includes(tumorSelect.value)));
  for (const side of ["drug", "omic"]) {
    const key = `${side}_project`;
    const names = pairChoices(available, key);
    const previous = crossState[side];
    const allSelected = !previous || pairChoices(crossState.available, key).every(name => previous.has(name));
    const stillSelected = names.filter(name => previous?.has(name));
    crossState[side] = new Set(allSelected || (previous?.size && !stillSelected.length) ? names : stillSelected);
    renderChips(el(`cross-${side}-chips`), names, crossState[side]);
  }
  crossState.available = available;
  el("cross-form").hidden = !available.length;
}

const crossAnalysis = wireAnalysis("cross", "Pairing dataset combinations…", async signal => {
  const selected = selectedCrossPairs();
  const data = await post("/api/cross", {
    drug_projects: pairChoices(selected, "drug_project"),
    omic_projects: pairChoices(selected, "omic_project"),
    drug: pairSelection.drug,
    feature: pairSelection.feature,
    feature_type: typeSelect.value,
    metric: metricSelect.value,
    tumor_type: tumorSelect.value
  }, signal);
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const pooled = meta?.n_datasets > 1
    ? `<p class="note"><strong>Pooled effect</strong> ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))}, ${esc(fmt(meta.n_datasets))} combinations).</p>`
    : "";
  const skipped = data.skipped?.length
    ? `<p class="note"><strong>Skipped combinations</strong></p>` + table(data.skipped, [
      { key: "drug_project", label: "Drug dataset" },
      { key: "omic_project", label: "Omics dataset" },
      { key: "n_matched", label: "Matched samples" },
      { key: "reason", label: "Reason" }
    ], "Skipped combinations", "")
    : "";
  return {
    status: data.n_combinations
      ? `${fmt(data.n_combinations)} ${data.n_combinations === 1 ? "combination" : "combinations"} analyzed.`
      : "No selected combination had enough usable data.",
    content: table(data.data.map(row => ({ ...row, dataset_type: datasetLabel(row.dataset_type) })), [
      { key: "study", label: "Drug × omics" },
      { key: "dataset_type", label: "Model type" },
      { key: "effect", label: "Spearman rho", digits: 4 },
      { key: "p", label: "p-value" },
      { key: "n", label: "Samples" }
    ], "Cross-dataset results", "No combination had enough matched samples.") + pooled + skipped +
    figures(data.plots, {
      grid: "Drug × omics dataset combinations (shared axes)",
      forest: "Combination effects and pooled estimate"
    })
  };
}, () => Boolean(pairSelection?.drug && pairSelection.feature && selectedCrossPairs().length));

wireSuggestions(el("clin-drug"), async query => {
  const drugs = await loadClinicalOptions();
  const search = query.toLowerCase();
  return drugs.filter(drug => drug.toLowerCase().includes(search)).slice(0, suggestionLimit);
});
const closeClinicalGene = wireSuggestions(el("clin-feature"), async (query, signal) => {
  await loadClinicalOptions().catch(() => { /* Use the current tumor filter. */ });
  const drug = el("clin-drug").value.trim();
  if (!drug || signal.aborted) return [];
  const params = new URLSearchParams({
    drug, tumor_type: el("clin-tumor").value, q: query, limit: suggestionLimit
  });
  const data = await api(`/api/clinical_features?${params}`, { signal });
  return data.features || [];
});
el("clin-drug").addEventListener("input", closeClinicalGene);
el("clin-drug").addEventListener("change", closeClinicalGene);
el("clin-tumor").addEventListener("change", closeClinicalGene);

function wireAnalysis(id, progress, analyze, ready = () => true) {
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
      const { status, content } = await analyze(controller.signal);
      if (controller.signal.aborted) return;
      result.innerHTML = `<h3>Results</h3>${content}`;
      setStatus(`${id}-status`, status);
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
    content: table(data.data.map(row => ({ ...row, dataset_type: datasetLabel(row.dataset_type) })), [
      { key: "study", label: "Drug dataset" },
      { key: "omics_project", label: "Omics dataset" },
      { key: "dataset_type", label: "Model type" },
      { key: "effect", label: "Spearman rho", digits: 4 },
      { key: "p", label: "p-value" },
      { key: "n", label: "Samples" }
    ], "Pair analysis results", "No matched samples were found.") + pooled +
    figures(data.plots, { scatter: "Feature values and drug response", forest: "Dataset effects and pooled estimate" })
  };
}, () => pairSelection?.ready === true);

const batchDrug = el("batch-drug");
const searchBatchDrugs = (query, signal, limit) => searchFeatures(
  el("batch-project").value, "drug", el("batch-metric").value, query, signal, limit);
const closeBatchDrug = wireSuggestions(batchDrug, searchBatchDrugs);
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
el("batch-metric").addEventListener("change", refreshBatchDrug);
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
  return {
    status: `${fmt(data.n_significant)} of ${fmt(data.n_features)} features met both thresholds.${displayNote}`,
    content: table(data.data, [
      { key: "feature_id", label: "Feature" },
      { key: "effect_size", label: "Spearman rho", digits: 4 },
      { key: "p_value", label: "p-value" },
      { key: "q_value", label: "q-value" },
      { key: "n_samples", label: "Samples" },
      { key: "direction", label: "Direction" }
    ], "Batch screen results", "No features could be tested.") +
    figures(data.plots, { volcano: "Volcano plot of effect size and −log10(p)" })
  };
}, () => Boolean(!batchCheck && el("batch-project").value && batchDrug.value.trim()));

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
  let page = "overview";
  if (route === "datasets") page = "datasets";
  if (route === "analysis" || tools.includes(route)) page = "analysis";

  for (const panel of document.querySelectorAll("[data-page]")) {
    panel.hidden = panel.dataset.page !== page;
  }
  for (const panel of document.querySelectorAll("[data-tool-panel]")) {
    panel.hidden = panel.dataset.toolPanel !== tool;
  }
  for (const link of document.querySelectorAll("[data-page-link], [data-tool-link]")) {
    const active = link.dataset.pageLink === page || link.dataset.toolLink === tool;
    if (active) link.setAttribute("aria-current", "page");
    else link.removeAttribute("aria-current");
  }

  if (focus) {
    const title = page === "analysis" && tool !== "pair" ? tool : page;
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
  setStatus("pair-status", `Could not load compatible datasets. ${error.message}`, true);
});
api("/api/coverage").then(renderCoverage).catch(error => {
  setStatus("coverage-status", `Coverage counts are currently unavailable. ${error.message}`, true);
});
loadClinicalOptions().catch(() => { /* Typed drug and gene values can still be used. */ });
