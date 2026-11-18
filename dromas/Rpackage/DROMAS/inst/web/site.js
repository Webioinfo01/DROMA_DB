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

const projectTools = ["pair", "batch"];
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

function post(path, payload) {
  return api(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload)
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

function syncProjectFields(tool) {
  const project = projects.find(p => p.project_name === el(`${tool}-project`).value);
  const metrics = project?.metrics?.length ? project.metrics : ["auc"];
  const features = project?.feature_types?.length ? project.feature_types : ["mRNA"];
  fillSelect(el(`${tool}-metric`), metrics, undefined, metricLabel);
  fillSelect(el(`${tool}-ftype`), features, undefined, featureLabel);
}

async function searchProjectFeatures(tool, type, query, signal) {
  const project = el(`${tool}-project`).value;
  if (!project) return [];
  const params = new URLSearchParams({
    project, type, metric: el(`${tool}-metric`).value,
    q: query, limit: suggestionLimit, match_response: type !== "drug"
  });
  const data = await api(`/api/features?${params}`, { signal });
  return data.features || [];
}

async function loadTumorSelect(project) {
  const node = el("pair-tumor");
  fillSelect(node, ["all"], "all", tumorLabel);
  try {
    const data = await api(`/api/tumor_types?${new URLSearchParams({ project })}`);
    if (project === el("pair-project").value) {
      fillSelect(node, ["all", ...(data.tumor_types || []).map(t => t.tumor_type)], "all", tumorLabel);
    }
  } catch (e) { /* Keep the all-tumors option. */ }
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
  el("count-response-samples").textContent = fmt(coverage.n_response_samples);
  el("count-datasets").textContent = fmt(coverage.n_datasets);
  el("coverage-detail").textContent =
    `${fmt(coverage.n_response_datasets)} preclinical response datasets · ` +
    `${fmt(coverage.n_omics_types)} omics feature types · ` +
    `${fmt(coverage.n_metrics)} drug sensitivity metrics`;
  el("coverage-status").hidden = true;
  el("coverage-stats").hidden = false;
  el("coverage-detail").hidden = false;
}

function renderDatasets() {
  const rows = projects.map(p => ({
    project: p.project_name,
    type: datasetLabel(p.dataset_type),
    samples: p.sample_count,
    drugs: p.drug_count,
    metrics: (p.metrics || []).map(metricLabel).join(", ") || null,
    omics: (p.feature_types || []).map(featureLabel).join(", ") || null,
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
    { key: "omics", label: "Omics feature types" },
    { key: "subsets", label: "Subsets" }
  ], "Dataset inventory", "No datasets are available.");
  setStatus("browse-status", "");
}

function setProjectOptions(names) {
  for (const tool of projectTools) {
    const select = el(`${tool}-project`);
    const button = el(`${tool}-run`);
    if (!names.length) {
      select.replaceChildren(new Option("No datasets available", ""));
      el(`${tool}-metric`).replaceChildren(new Option("Unavailable", ""));
      el(`${tool}-ftype`).replaceChildren(new Option("Unavailable", ""));
      button.disabled = true;
      continue;
    }
    fillSelect(select, names, "CCLE");
    syncProjectFields(tool);
    button.disabled = false;
  }
}

async function loadProjects() {
  const data = await api("/api/projects");
  projects = data.projects || [];
  renderDatasets();

  // Only datasets with a sensitivity metric support pair and batch analyses.
  const names = projects.filter(p => p.analyzable).map(p => p.project_name);
  setProjectOptions(names);
  if (names.length) loadTumorSelect(el("pair-project").value);
}

for (const tool of projectTools) {
  const closeDrug = wireSuggestions(el(`${tool}-drug`), (query, signal) =>
    searchProjectFeatures(tool, "drug", query, signal));
  const closeFeature = tool === "pair"
    ? wireSuggestions(el("pair-feature"), (query, signal) =>
      searchProjectFeatures("pair", el("pair-ftype").value, query, signal))
    : null;
  const closeSuggestions = () => {
    closeDrug();
    closeFeature?.();
  };
  el(`${tool}-project`).addEventListener("change", () => {
    syncProjectFields(tool);
    closeSuggestions();
    if (tool === "pair") loadTumorSelect(el("pair-project").value);
  });
  el(`${tool}-metric`).addEventListener("change", closeSuggestions);
  if (closeFeature) el("pair-ftype").addEventListener("change", closeFeature);
}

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

function wireAnalysis(id, progress, analyze) {
  const button = el(`${id}-run`);
  const result = el(`${id}-result`);
  el(`${id}-form`).addEventListener("submit", async event => {
    event.preventDefault();
    if (button.disabled) return;
    button.disabled = true;
    result.replaceChildren();
    setStatus(`${id}-status`, progress);
    try {
      const { status, content } = await analyze();
      result.innerHTML = `<h3>Results</h3>${content}`;
      setStatus(`${id}-status`, status);
    } catch (error) {
      setStatus(`${id}-status`, error.message, true);
    } finally {
      button.disabled = false;
    }
  });
}

wireAnalysis("pair", "Analyzing…", async () => {
  const data = await post("/api/pair", {
    project: el("pair-project").value,
    drug: el("pair-drug").value.trim(),
    feature: el("pair-feature").value.trim(),
    feature_type: el("pair-ftype").value,
    metric: el("pair-metric").value,
    tumor_type: el("pair-tumor").value || "all"
  });
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const pooled = meta?.n_datasets > 1
    ? `<p class="note"><strong>Pooled effect</strong> ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))}, ${esc(fmt(meta.n_datasets))} datasets).</p>`
    : "";
  return {
    status: data.metric_info?.description || metricLabel(data.metric),
    content: table(data.data.map(row => ({ ...row, dataset_type: datasetLabel(row.dataset_type) })), [
      { key: "study", label: "Dataset" },
      { key: "dataset_type", label: "Model type" },
      { key: "effect", label: "Spearman rho", digits: 4 },
      { key: "p", label: "p-value" },
      { key: "n", label: "Samples" }
    ], "Pair analysis results", "No matched samples were found.") + pooled +
    figures(data.plots, { scatter: "Feature values and drug response", forest: "Dataset effects and pooled estimate" })
  };
});

wireAnalysis("batch", "Screening features…", async () => {
  const maxRaw = el("batch-max").value.trim();
  const payload = {
    project: el("batch-project").value,
    drug: el("batch-drug").value.trim(),
    feature_type: el("batch-ftype").value,
    metric: el("batch-metric").value,
    p_threshold: Number(el("batch-p").value),
    effect_threshold: Number(el("batch-effect").value),
    top_n: 25
  };
  if (maxRaw) payload.max_features = Number(maxRaw);
  const data = await post("/api/batch", payload);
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
});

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
  setProjectOptions([]);
  setStatus("browse-status", `Could not load datasets. ${error.message}`, true);
  for (const tool of projectTools) {
    setStatus(`${tool}-status`, "Could not load datasets. Reload the page to try again.", true);
  }
});
api("/api/coverage").then(renderCoverage).catch(error => {
  setStatus("coverage-status", `Coverage counts are currently unavailable. ${error.message}`, true);
});
loadClinicalOptions().catch(() => { /* Typed drug and gene values can still be used. */ });
