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
  fusion: "Gene fusions",
  pathway: "Pathway score (GSVA)"
};

const datasetLabels = {
  CellLine: "Cell lines",
  PDO: "Patient-derived organoids",
  PDC: "Patient-derived cultures",
  PDX: "Patient-derived xenografts",
  Clinical: "Clinical cohorts",
  Mixed: "Mixed model types"
};

// The three CMP projects share one merged RNA-seq release; the suffix is the
// sequencing centre (Broad = DepMap batch, Sanger = in-house RSEM batch, PDO =
// HCMI organoids), not a CCLE/GDSC alias. The label comes from the API, which
// is the one place it is written down (the droma R package); project ids stay
// the raw names everywhere else. Filled in by loadProjects().
let projectLabels = {};

function projectLabel(value) { return projectLabels[value] ?? value; }

// A dataset cell: the table shows the label, the id is what a request
// carries.
function projectCell(value) {
  return value == null || value === "" ? "–" : projectLabel(value);
}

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
let screenPairs = [];
let pairsLoaded = false;
// A panel initialises its form once, the first time it is actually shown.
// Priming keeps the selects in sync with the loaded inventory without
// re-running the form sync (and its anchor queries) on every hash change.
let pairPanelPrimed = false;
let crossPanelPrimed = false;
let batchPanelPrimed = false;
let batchAdvPanelPrimed = false;
let clinicalOptionsRequest;
let clinicalDrugOptions = [];

function el(id) { return document.getElementById(id); }
function metricLabel(value) { return metricLabels[value] ?? value; }
function featureLabel(value) { return featureLabels[value] ?? value; }
function datasetLabel(value) { return datasetLabels[value] ?? value; }

// One canonical order for every feature-type select. Sorting the same list
// alphabetically in one panel put "Copy number" first there and "mRNA
// expression" first everywhere else.
const featureTypeOrder = Object.keys(featureLabels);
function sortFeatureTypes(types) {
  const rank = value => {
    const index = featureTypeOrder.indexOf(value);
    return index < 0 ? featureTypeOrder.length : index;
  };
  return [...types].sort((a, b) => rank(a) - rank(b) || a.localeCompare(b));
}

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
  delete node.dataset.busy;
  delete node.dataset.task;
  node.textContent = message;
  node.classList.toggle("error", isError);
}

// A spinner beside the words, for work that is too short for a stage bar.
// Polling repeats the same state, so a repeat of the same message changes
// nothing: re-creating the node would restart the animation.
function setBusyStatus(id, message) {
  const node = el(id);
  if (node.dataset.busy === message) return;
  node.dataset.busy = message;
  delete node.dataset.task;
  node.classList.remove("error");
  node.replaceChildren();
  const spinner = document.createElement("span");
  spinner.className = "spinner";
  spinner.setAttribute("aria-hidden", "true");
  const text = document.createElement("span");
  text.textContent = message;
  node.append(spinner, text);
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

function delay(ms) {
  return new Promise(resolve => setTimeout(resolve, ms));
}

// Submit a task. The server runs one screen at a time and queues the rest
// in the order they arrived, so a submit answers at once with the task's
// id; whether it is running or waiting is in the status the page polls.
// A screen of the same request returns the existing task's id instead, so
// a reload joins the work. A full queue is refused outright (429) rather
// than made to wait for a turn it may never reach.
async function submitTask(body, signal) {
  if (signal?.aborted) throw new DOMException("Aborted", "AbortError");
  const res = await fetch("/api/tasks", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body)
  });
  const reply = await res.json().catch(() => ({}));
  if (res.ok) return reply.task_id;
  throw new Error(reply.message || `The server returned HTTP ${res.status}.`);
}

// A screen run as a task: submit, poll, then hand back the response the
// synchronous endpoint would have returned. A stop on this side stops the
// work on the server at its next slice, so the process is free for everyone
// else at once instead of after the whole screen.
async function runTask(kind, payload, signal, onProgress) {
  let taskId = null;
  let stopped = false;
  const stopOnServer = () => {
    stopped = true;
    if (taskId) {
      fetch(`/api/tasks/${encodeURIComponent(taskId)}/cancel`, { method: "POST", keepalive: true })
        .catch(() => {});
    }
  };
  // The stop can arrive before the task has an id; the cancel goes out as
  // soon as the id is known, so the work does not run on after the reader
  // asked for it to stop.
  signal.addEventListener("abort", stopOnServer, { once: true });
  try {
    taskId = await submitTask({ kind, params: payload }, signal);
    const path = `/api/tasks/${encodeURIComponent(taskId)}`;
    if (stopped || signal.aborted) {
      await fetch(`${path}/cancel`, { method: "POST", keepalive: true }).catch(() => {});
      throw new DOMException("Aborted", "AbortError");
    }
    for (;;) {
      // The poll is not tied to the signal: after a stop it goes on until
      // the server hands back what was computed.
      const state = await api(path);
      if (onProgress) onProgress(state);
      if (state.status === "done" || state.status === "cancelled") {
        let body;
        try {
          body = await api(`${path}/result`);
        } catch (error) {
          // "cancelled" is reported once the pooling has run, so a missing
          // result means the screen was stopped before it computed anything
          if (state.status !== "cancelled") throw error;
          return { task_id: taskId, stopped: true, empty: true, stop_reason: state.message };
        }
        body.task_id = taskId;
        body.stopped = state.status === "cancelled";
        body.stop_reason = state.message;
        return body;
      }
      if (state.status === "error") throw new Error(state.message || "The screen failed.");
      if (state.status === "missing") throw new Error("The screen is no longer on the server.");
      // 400 ms while it runs; a waiting screen polls gently, as it may wait
      // minutes; a stopped screen is pooled in a slice or two
      await delay(state.status === "queued" ? 1000 : state.status === "cancelling" ? 150 : 400);
    }
  } finally {
    signal.removeEventListener("abort", stopOnServer);
  }
}

// What a task is doing, in words, with a bar: three stages that mean
// different things, so the text says which one it is.
function setTaskStatus(id, state) {
  const node = el(id);
  delete node.dataset.busy;
  // the bar is the better indicator: the delayed spinner must not replace it
  node.dataset.task = "1";
  const pct = Math.round((state.progress || 0) * 100);
  const stopping = state.status === "cancelling" || state.status === "cancelled";
  const ahead = Number(state.queue_position || 0);
  const label = state.status === "queued"
    ? ahead
      ? `Queued: ${fmt(ahead)} screen${ahead === 1 ? "" : "s"} ahead of this one…`
      : "Queued: starting as soon as the server hands over…"
    : state.stage === "loading"
      ? `Reading data: ${fmt(state.done)} of ${fmt(state.total)} tables`
      : stopping
        ? "Stopped: pooling the combinations already computed…"
        : state.stage === "finishing"
          ? "Pooling results…"
          : `Screening datasets… ${pct}%`;
  node.classList.remove("error");
  node.innerHTML = `<progress max="100" value="${pct}" aria-hidden="true"></progress><span>${esc(label)}</span>`;
}

function fmt(value, digits = 3) {
  if (value == null) return "–";
  if (typeof value !== "number") return String(value);
  if (!Number.isFinite(value)) return "–";
  if (Number.isInteger(value) && Math.abs(value) < 1e6) return numberFormat.format(value);
  return value.toPrecision(digits);
}

// Table markup lives in tables.js: one component for sorting, search,
// filters, paging and the CSV behind every result table. The page-specific
// code below only declares what a table shows.

const FIGURE_MIME = {
  png: "image/png",
  svg: "image/svg+xml",
  pdf: "application/pdf"
};

// Each rendered figure set keeps the callback that can fetch it again in
// another format. Downloads are one request per click, so the page payload
// stays one PNG per figure instead of carrying PNG+SVG+PDF at once.
const figureSets = new Map();
let figureSetCount = 0;

function rowsCsv(rows, keys = null, labels = null) {
  if (!rows || !rows.length) return "";
  const fields = keys || Object.keys(rows[0]);
  const header = (labels || fields).map(label => `"${String(label).replace(/"/g, '""')}"`).join(",");
  const lines = [header];
  for (const row of rows) {
    lines.push(fields.map(key => {
      const value = row[key] ?? "";
      return `"${String(value).replace(/"/g, '""')}"`;
    }).join(","));
  }
  return lines.join("\n");
}

function downloadBase64(filename, b64, mime) {
  const binary = atob(b64);
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i += 1) bytes[i] = binary.charCodeAt(i);
  const url = URL.createObjectURL(new Blob([bytes], { type: mime }));
  const link = document.createElement("a");
  link.href = url;
  link.download = filename;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 0);
}

function figureRows(data, name) {
  if (!data) return null;
  if (Array.isArray(data)) return data;
  return Array.isArray(data[name]) ? data[name] : null;
}

function figureActions(name, options) {
  if (!options || !options.file) return "";
  const formats = ["png", "svg", "pdf"].map(format =>
    `<button class="button secondary figure-download" type="button" data-figure-name="${esc(name)}" data-figure-format="${format}">${format.toUpperCase()}</button>`).join("");
  const rows = figureRows(options.data, name);
  const canData = rows?.length || typeof options.dataRequest === "function";
  const data = canData
    ? `<button class="button secondary figure-download" type="button" data-figure-name="${esc(name)}" data-figure-data="1">Data (CSV)</button>`
    : "";
  return `<div class="figure-actions" role="group" aria-label="Download figure">
    ${formats}${data}<span class="figure-status" role="status"></span>
  </div>`;
}

function figures(plots, captions, options = {}) {
  const entries = Object.entries(plots || {}).filter(([, value]) => value);
  if (!entries.length) return "";
  let setId = "";
  if (options.file) {
    setId = `figure-set-${++figureSetCount}`;
    figureSets.set(setId, options);
  }
  const holder = setId ? ` data-figure-set="${setId}"` : "";
  return `<div class="figures"${holder}>` + entries.map(([name, b64]) => {
    const caption = esc(captions[name] || name);
    const image = `<img alt="${caption}" src="data:image/png;base64,${esc(b64)}">`;
    const media = options.scrollLabel
      ? `<div class="figure-image-scroll" role="region" tabindex="0" aria-label="${esc(options.scrollLabel)}">${image}</div>`
      : image;
    return `<figure data-figure-name="${esc(name)}">${media}
      <figcaption>${caption}</figcaption>${figureActions(name, options)}</figure>`;
  }).join("") + "</div>";
}

async function downloadFigure(button) {
  const host = button.closest("[data-figure-set]");
  const options = host && figureSets.get(host.dataset.figureSet);
  if (!options) return;
  const name = button.dataset.figureName || "plot";
  const actions = button.parentElement;
  const status = actions.querySelector(".figure-status");
  const buttons = [...actions.querySelectorAll("button")];
  const label = button.textContent;
  buttons.forEach(control => { control.disabled = true; });
  // the server recomputes the analysis to produce the table
  button.textContent = button.dataset.figureData ? "Fetching table…" : "Preparing…";
  try {
    if (button.dataset.figureData) {
      let rows = figureRows(options.data, name);
      if (!rows?.length && options.dataRequest) {
        // The server recomputes the whole analysis to answer this, so keep
        // the table on the panel: a second click on the same figure reuses it.
        rows = figureRows(await options.dataRequest(), name);
        if (rows?.length) {
          options.data = options.data
            ? { ...options.data, [name]: rows } : { [name]: rows };
        }
      }
      if (!rows?.length) throw new Error("This figure has no table to download.");
      downloadText(`${options.name || "droma"}_${name}.csv`, rowsCsv(rows));
      if (status) status.textContent = `Saved ${fmt(rows.length)} rows.`;
    } else {
      const format = button.dataset.figureFormat;
      let b64 = await options.file(format, name);
      if (b64 && typeof b64 === "object") b64 = b64[name];
      if (!b64) throw new Error("The server did not return this figure.");
      downloadBase64(`${options.name || "droma"}_${name}.${format}`, b64,
        FIGURE_MIME[format] || "application/octet-stream");
      if (status) status.textContent = `Saved ${format.toUpperCase()}.`;
    }
  } catch (error) {
    if (status) status.textContent = `Download failed. ${error.message}`;
  } finally {
    buttons.forEach(control => { control.disabled = false; });
    button.textContent = label;
  }
}

document.addEventListener("click", event => {
  const button = event.target.closest("[data-figure-format], [data-figure-data]");
  if (button) downloadFigure(button);
});

// Standalone tables build their download from the rows they already hold,
// so a table on screen is exactly the table a reader saves. `dataTable`
// (tables.js) owns the toolbar, sorting, paging and the CSV itself.
function autoTableFilename(label) {
  return `DROMA_${String(label).replace(/[^A-Za-z0-9]+/g, "_").replace(/^_|_$/g, "")}`;
}

function tableBlock(rows, columns, label, emptyMessage, filename, options = {}) {
  if (!rows || !rows.length) return `<p class="note">${esc(emptyMessage)}</p>`;
  return dataTable({
    rows,
    columns,
    label,
    emptyMessage,
    filename: filename || autoTableFilename(label),
    pageSize: null,
    ...options
  });
}

function fillSelect(node, values, selected, label = value => value) {
  node.replaceChildren(...values.map(value => new Option(label(value), value, false, value === selected)));
}

async function searchFeatures(project, type, metric, query, signal, limit = suggestionLimit,
                               sort = null, collection = null) {
  if (!project) return [];
  const params = new URLSearchParams({ project, type, metric, q: query, limit });
  if (sort) params.set("sort", sort);
  if (type === "pathway" && collection) params.set("geneset_collection", collection);
  const data = await api(`/api/features?${params}`, { signal });
  return data.features || [];
}

// An empty typeahead lists a few real values, like the Drug feature field,
// instead of only an instruction. Scoped forms ask the API for the scope they
// will actually consume, so a suggested value can be submitted as-is.
const suggestionDefaultLimit = 8;

async function defaultDrugs(projects, metric, signal) {
  const names = [...new Set(projects.filter(Boolean))];
  if (!names.length || !metric) return { values: [], note: "" };
  const params = new URLSearchParams({
    metric, limit: suggestionDefaultLimit
  });
  if (names.length === 1) {
    params.set("project", names[0]);
    params.set("sort", "prevalence");
  } else {
    params.set("projects", names.join(","));
  }
  const data = await api(`/api/drugs?${params}`, { signal });
  const values = (data.drugs || []).map(item => item.drug);
  const note = names.length === 1
    ? `Showing ${values.length} of ${fmt(data.total || values.length)} drugs measured in ${projectLabel(names[0])} — keep typing to narrow the list.`
    : `Top drugs across ${fmt(names.length)} selected datasets — keep typing to narrow the list.`;
  return { values, note };
}

async function defaultFeatures(projects, type, metric, signal, collection = null) {
  const names = [...new Set(projects.filter(Boolean))];
  if (!names.length || !type) return { values: [], note: "" };
  const sort = isEventType(type) ? "prevalence" : null;
  const pages = await Promise.all(names.map(project =>
    searchFeatures(project, type, metric, "", signal, suggestionDefaultLimit, sort,
                   collection)));
  const values = [...new Set(pages.flat())].slice(0, suggestionDefaultLimit);
  const note = isEventType(type)
    ? `Most frequent ${featureLabel(type).toLowerCase()} — keep typing to narrow the list.`
    : (names.length === 1
      ? `First ${values.length} ${featureLabel(type)} features in ${projectLabel(names[0])} — keep typing to narrow the list.`
      : `First ${values.length} ${featureLabel(type)} features across ${fmt(names.length)} selected datasets — keep typing to narrow the list.`);
  return { values, note };
}

// ---- Gene sets ----------------------------------------------------------
//
// One registry shared by the four analysis forms and the enrichment block.
// A collection is a GMT file; users add one by pasting genes, uploading a
// GMT file, or pasting GMT text. Saving selects the new collection only in
// the entry that opened the dialog — the other forms keep their choice — and
// replays that form's change handling so dependent fields revalidate. Every
// save and delete refreshes every collection select, enrichment included.

const collectionContexts = ["pair", "cross", "batch", "batch-adv", "enrich"];
const collectionContextLabels = {
  pair: "Pair analysis",
  cross: "Cross comparisons",
  batch: "Batch screen",
  "batch-adv": "Advanced batch",
  enrich: "this screen's enrichment"
};
const genesetTabs = ["paste", "upload", "gmt"];
let genesetActiveTab = "paste";
let genesetContext = "pair";
let geneSetRegistry = null;
let genesetUploadText = "";
let genesetSaving = false;

async function loadGeneSets(force = false) {
  if (!geneSetRegistry || force) geneSetRegistry = await api("/api/genesets");
  return geneSetRegistry;
}

function collectionSelect(context) {
  return document.querySelector(`.gene-collection[data-collection-context="${context}"]`);
}

function currentCollection(context) {
  const select = collectionSelect(context);
  return select ? select.value : "";
}

function collectionOptions(collections) {
  return collections.map(c =>
    new Option(`${c.label} · ${fmt(c.n_sets)} sets${c.source === "custom" ? " (custom)" : ""}`, c.id));
}

// Human-readable collection name for scope lines ("CCLE · Pathway score (GSVA) · GO BP").
// Falls back to the id when the registry has not loaded yet.
function collectionLabel(id) {
  const hit = (geneSetRegistry?.collections || []).find(c => c.id === id);
  return hit ? hit.label : id;
}

async function syncCollectionOptions(registry = null) {
  const data = registry || await loadGeneSets();
  const collections = data.collections || [];
  for (const select of document.querySelectorAll(".gene-collection")) {
    const previous = select.value;
    select.replaceChildren(...collectionOptions(collections));
    const keep = collections.some(c => c.id === previous) ? previous
      : (collections.some(c => c.id === data.default) ? data.default : collections[0]?.id);
    if (keep) select.value = keep;
    select.disabled = !collections.length;
    // A fallback after a delete invalidates whatever the form had selected;
    // replay its own change handling so dependent fields revalidate.
    if (previous && keep !== previous) select.dispatchEvent(new Event("change"));
  }
  renderCustomCollections(data);
}

async function syncCollectionVisibility(prefix, isPathway) {
  const wrap = el(`${prefix}-collection-wrap`);
  if (!wrap) return;
  wrap.hidden = !isPathway;
  // A pathway picker searches gene sets, not genes. Say so in the field.
  const feature = el(`${prefix}-feature`);
  if (feature) feature.placeholder = isPathway ? "Search gene sets" : "Search features";
  if (!isPathway) return;
  try {
    await syncCollectionOptions();
  } catch (error) {
    setStatus(`${prefix}-status`, `Could not load gene sets. ${error.message}`, true);
  }
}

function renderCustomCollections(registry) {
  const body = el("geneset-custom-body");
  if (!body) return;
  const custom = (registry.collections || []).filter(c => c.source === "custom");
  for (const button of document.querySelectorAll(".collection-manage")) {
    button.hidden = !custom.length;
    button.textContent = custom.length ? `Manage (${fmt(custom.length)})` : "Manage";
  }
  if (!custom.length) {
    body.innerHTML = `<p class="note">No custom collections yet.</p>`;
    return;
  }
  body.innerHTML = custom.map(c => `
    <div class="collection-item">
      <span>${esc(c.label)} <span class="collection-meta">${fmt(c.n_sets)} sets · ${fmt(c.n_genes)} genes</span></span>
      <button class="text-button" type="button" data-collection-delete="${esc(c.id)}">Delete</button>
    </div>`).join("");
  body.querySelectorAll("[data-collection-delete]").forEach(button => {
    button.addEventListener("click", async () => {
      const id = button.dataset.collectionDelete;
      if (button.dataset.confirmed !== "1") {
        button.dataset.confirmed = "1";
        button.textContent = "Confirm delete";
        setTimeout(() => {
          if (button.isConnected) { button.dataset.confirmed = ""; button.textContent = "Delete"; }
        }, 4000);
        return;
      }
      try {
        await api(`/api/genesets?collection=${encodeURIComponent(id)}`, { method: "DELETE" });
        geneSetRegistry = null;
        await syncCollectionOptions();
        genesetStatus("manage", `Deleted ${id}.`);
      } catch (error) {
        genesetStatus("manage", error.message, true);
      }
    });
  });
}

// Dialog views and feedback ----------------------------------------------

function genesetStatus(panel, message, isError = false) {
  const node = document.querySelector(`[data-geneset-status="${panel}"]`);
  if (!node) return;
  node.textContent = message;
  node.classList.toggle("error", Boolean(isError));
}

function genesetPreview(panel, message, isError = false) {
  const node = document.querySelector(`[data-geneset-preview="${panel}"]`);
  if (!node) return;
  node.textContent = message;
  node.classList.toggle("error", Boolean(isError));
}

function clearGeneSetFeedback() {
  document.querySelectorAll("[data-geneset-status], [data-geneset-preview]").forEach(node => {
    node.textContent = "";
    node.classList.remove("error");
  });
}

function setGeneSetView(view) {
  const manage = view === "manage";
  el("geneset-view-add").hidden = manage;
  el("geneset-view-manage").hidden = !manage;
  const title = el("geneset-dialog-title");
  title.textContent = manage ? "Gene set collections" : "Add gene sets";
  (manage ? title : el(`geneset-tab-${genesetActiveTab}`)).focus();
}

function openGeneSetDialog(context = "pair", view = "add") {
  genesetContext = collectionSelect(context) ? context : "pair";
  clearGeneSetFeedback();
  if (!el("geneset-dialog").open) el("geneset-dialog").showModal();
  setGeneSetView(view);
  syncCollectionOptions().catch(() => {});
}

function genesetTab(which) {
  genesetActiveTab = which;
  for (const name of genesetTabs) {
    const active = name === which;
    const tab = el(`geneset-tab-${name}`);
    tab.setAttribute("aria-selected", String(active));
    tab.tabIndex = active ? 0 : -1;
    el(`geneset-panel-${name}`).hidden = !active;
  }
}

// Local preview of the parser in R/genesets.R: same rules, same line
// numbers, so "line 7: empty gene set" is visible before the round trip.
function parseGmtPreview(text) {
  const seen = new Set();
  let nSets = 0;
  let nGenes = 0;
  const lines = text.split("\n");
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i].replace(/\r$/, "");
    if (!line.trim()) continue;
    const fields = line.split("\t");
    if (fields.length < 3) {
      return { ok: false, message: `Line ${i + 1}: expected SET<TAB>description<TAB>genes, got ${fields.length} field(s).` };
    }
    const name = fields[0].trim();
    if (!/^[A-Za-z0-9_.:-]+$/.test(name)) {
      return { ok: false, message: `Line ${i + 1}: invalid set name '${name}'.` };
    }
    const genes = new Set(fields.slice(2).map(gene => gene.trim().toUpperCase()).filter(Boolean));
    if (!genes.size) {
      return { ok: false, message: `Line ${i + 1}: empty gene set '${name}'.` };
    }
    if (seen.has(name)) {
      return { ok: false, message: `Line ${i + 1}: duplicate set name '${name}'.` };
    }
    seen.add(name);
    nSets += 1;
    nGenes += genes.size;
  }
  return nSets
    ? { ok: true, nSets, nGenes }
    : { ok: false, message: "No gene sets found." };
}

function geneCount(text) {
  return new Set(text.split(/[,;\n\r\t ]+/)
    .map(gene => gene.trim().toUpperCase()).filter(Boolean)).size;
}

let genesetPreviewTimer;

function refreshGeneSetPreview(panel) {
  clearTimeout(genesetPreviewTimer);
  genesetPreviewTimer = setTimeout(() => {
    if (panel === "paste") {
      const text = el("geneset-genes").value;
      genesetPreview("paste", text.trim() ? `${fmt(geneCount(text))} genes` : "");
    } else if (panel === "gmt") {
      const text = el("geneset-gmt").value;
      if (!text.trim()) { genesetPreview("gmt", ""); return; }
      const parsed = parseGmtPreview(text);
      genesetPreview("gmt",
        parsed.ok ? `${fmt(parsed.nSets)} sets · ${fmt(parsed.nGenes)} genes` : parsed.message,
        !parsed.ok);
    }
  }, 200);
}

function collectionNameProblem(value, label) {
  if (!value) return `${label} is required.`;
  return /^[A-Za-z0-9_.:-]+$/.test(value) ? ""
    : "Use letters, numbers, and _ . : - only.";
}

// Saved inputs clear for the next addition; a failed save keeps them so the
// error can be fixed in place.
function resetGeneSetPanel(panel) {
  if (panel === "paste") {
    el("geneset-name").value = "";
    el("geneset-genes").value = "";
    genesetPreview("paste", "");
  } else if (panel === "upload") {
    el("geneset-file").value = "";
    el("geneset-file-name").textContent = "No file chosen";
    el("geneset-upload-collection").value = "";
    genesetUploadText = "";
    genesetPreview("upload", "");
  } else {
    el("geneset-collection").value = "";
    el("geneset-gmt").value = "";
    genesetPreview("gmt", "");
  }
}

async function saveGeneSets() {
  if (genesetSaving) return;
  const panel = genesetActiveTab;
  let payload;
  if (panel === "upload") {
    const file = el("geneset-file").files?.[0];
    if (!file) { genesetStatus("upload", "Choose a .gmt file first.", true); return; }
    const collection = el("geneset-upload-collection").value.trim();
    const problem = collectionNameProblem(collection, "Collection name");
    if (problem) { genesetStatus("upload", problem, true); return; }
    payload = { mode: "multi", collection, gmt: genesetUploadText || await file.text() };
  } else if (panel === "gmt") {
    const collection = el("geneset-collection").value.trim();
    const problem = collectionNameProblem(collection, "Collection name");
    if (problem) { genesetStatus("gmt", problem, true); return; }
    payload = { mode: "multi", collection, gmt: el("geneset-gmt").value };
  } else {
    const name = el("geneset-name").value.trim();
    const problem = collectionNameProblem(name, "Set name");
    if (problem) { genesetStatus("paste", problem, true); return; }
    payload = { mode: "single", name, genes: el("geneset-genes").value };
  }
  const button = el("geneset-save");
  genesetSaving = true;
  button.disabled = true;
  genesetStatus(panel, "Saving…");
  try {
    const created = await post("/api/genesets", payload);
    geneSetRegistry = null;
    await syncCollectionOptions();
    const select = collectionSelect(genesetContext);
    if (select) {
      select.value = created.id;
      select.dispatchEvent(new Event("change"));
    }
    resetGeneSetPanel(panel);
    genesetStatus(panel,
      `Saved ${created.id}: ${fmt(created.n_sets)} sets · ${fmt(created.n_genes)} genes · ` +
      `selected for ${collectionContextLabels[genesetContext]}.`);
  } catch (error) {
    genesetStatus(panel, error.message, true);
  } finally {
    genesetSaving = false;
    button.disabled = false;
  }
}

function wireGeneSetDialog() {
  el("geneset-close").addEventListener("click", () => el("geneset-dialog").close());
  for (const which of genesetTabs) {
    el(`geneset-tab-${which}`).addEventListener("click", () => genesetTab(which));
  }
  el("geneset-tablist").addEventListener("keydown", event => {
    const index = genesetTabs.indexOf(genesetActiveTab);
    let next = null;
    if (event.key === "ArrowRight") next = (index + 1) % genesetTabs.length;
    else if (event.key === "ArrowLeft") next = (index - 1 + genesetTabs.length) % genesetTabs.length;
    else if (event.key === "Home") next = 0;
    else if (event.key === "End") next = genesetTabs.length - 1;
    if (next === null) return;
    event.preventDefault();
    genesetTab(genesetTabs[next]);
    el(`geneset-tab-${genesetTabs[next]}`).focus();
  });
  el("geneset-file").addEventListener("change", async event => {
    const file = event.target.files?.[0];
    el("geneset-file-name").textContent = file ? file.name : "No file chosen";
    genesetStatus("upload", "");
    if (!file) {
      genesetUploadText = "";
      genesetPreview("upload", "");
      return;
    }
    genesetUploadText = await file.text();
    const parsed = parseGmtPreview(genesetUploadText);
    genesetPreview("upload",
      parsed.ok ? `${fmt(parsed.nSets)} sets · ${fmt(parsed.nGenes)} genes` : parsed.message,
      !parsed.ok);
    // The file name is the natural collection id; prefill its legal form so
    // a name with spaces is still one click from saving, and stay editable.
    el("geneset-upload-collection").value = file.name
      .replace(/\.gmt$/i, "")
      .replace(/[^A-Za-z0-9_.:-]+/g, "_")
      .replace(/^_+|_+$/g, "");
  });
  for (const [panel, inputs] of [
    ["paste", ["geneset-name", "geneset-genes"]],
    ["gmt", ["geneset-collection", "geneset-gmt"]]
  ]) {
    for (const id of inputs) {
      el(id).addEventListener("input", () => {
        genesetStatus(panel, "");
        refreshGeneSetPreview(panel);
      });
    }
  }
  el("geneset-save").addEventListener("click", saveGeneSets);
  el("geneset-add-open").addEventListener("click", () => setGeneSetView("add"));
  for (const context of collectionContexts) {
    // The enrichment entry lives in a result block and is wired when that
    // block is built; the four form entries are static.
    const button = el(`${context}-collection-add`);
    if (button) button.addEventListener("click", () => openGeneSetDialog(context));
  }
  // Manage buttons also appear inside freshly built enrichment blocks.
  document.addEventListener("click", event => {
    const button = event.target.closest?.(".collection-manage");
    if (button) openGeneSetDialog(button.dataset.collectionContext, "manage");
  });
  // Populate selects and Manage buttons once so an existing custom
  // collection is discoverable without touching a pathway form first.
  syncCollectionOptions().catch(() => {});
}

// Enrichment block on a batch result --------------------------------------
//
// Only screens whose ranked unit is a gene offer this. Drug screens rank
// drugs and pathway screens rank gene sets; neither can be enriched.

function enrichSource(payload) {
  return {
    kind: payload.mode === "advanced" ? "advanced" : "screen",
    direction: payload.direction,
    drug_project: payload.drug_project,
    // The engine reads the omics dataset as "omics_project"; a screen payload
    // calls it "omic_project" (one dataset) or "omic_projects" (many). Without
    // it the engine falls back to the drug dataset and enriches a ranking the
    // screen never produced.
    omics_project: payload.omics_project ?? payload.omic_project,
    drug_projects: payload.drug_projects,
    omic_projects: payload.omic_projects,
    drug: payload.drug,
    feature: payload.feature,
    feature_type: payload.feature_type,
    metric: payload.metric,
    p_threshold: payload.p_threshold,
    use_q: payload.use_q,
    effect_threshold: payload.effect_threshold,
    min_samples: payload.min_samples,
    dedup: payload.dedup,
    max_features: payload.max_features,
    features: payload.features
  };
}

// The cuts stay with the figure; only the label choice follows the panel
// across screens (a gene list is often the point of the comparison).
function syncLabelSettings(settings, view) {
  view.labelTop = settings.label_top;
  view.labels = settings.labels || [];
}

function significanceFilter({ p = "p_value", q = "q_value", useQ = false } = {}) {
  return {
    key: "significance", label: "Significance", type: "number",
    min: 0, max: 1, step: "0.01", placeholder: "Any",
    columns: [{ key: p, label: "p-value" }, { key: q, label: "q-value" }],
    defaultColumn: useQ ? q : p
  };
}

// An API that predates the p/q switch ignores `use_q` and answers with p.
// Showing that answer under a q heading would make the caption describe a
// figure the server never drew, so refuse the reply and say what to do.
function significanceReply(reply, settings) {
  if (Boolean(reply.use_q) !== Boolean(settings.use_q)) {
    throw new Error("The API answered without the p/q choice, so the figure would not match it. Restart the API to run the current code.");
  }
  return reply;
}

// ---- The rows a result table can show -------------------------------------
//
// A screen produces one table of tested rows, and several questions about
// it: what was tested, and what passed the figure's thresholds (the points
// the volcano colours). The selector names those row sets, so the figures
// and the table cannot drift apart.
//
// The enrichment tests read the same rows: GSEA ranks everything the screen
// tested, ORA reads the hits (one side of them when the reader picks Up or
// Down). Each card says that in words instead of opening a second copy of
// the table, because the selector below already holds exactly those rows.
const SCREEN_VIEWS = [
  { key: "all", label: "All tested" },
  { key: "hits", label: "Hits" },
  { key: "up", label: "Up hits" },
  { key: "down", label: "Down hits" }
];

// The rows the figure's thresholds flag: the same rule the volcano colours
// with, and the same one the enrichment block counts.
function screenHits(rows, settings) {
  const column = settings.use_q ? "q_value" : "p_value";
  const limit = Number(settings.p_threshold);
  const effect = Number(settings.effect_threshold);
  return rows.filter(row => {
    const value = Number(row[column]);
    const size = Number(row.effect_size);
    return Number.isFinite(value) && value <= limit &&
      Number.isFinite(size) && Math.abs(size) >= effect;
  });
}

// The rows a view holds: "all" is everything tested; the rest are the hits,
// narrowed to one side when a view names one.
function screenViewRows(key, rows, settings) {
  if (key === "all") return rows;
  const hits = screenHits(rows, settings);
  if (key === "hits") return hits;
  if (key === "up") return hits.filter(row => Number(row.effect_size) > 0);
  if (key === "down") return hits.filter(row => Number(row.effect_size) < 0);
  return rows;
}

function screenViewCount(key, rows, settings) {
  if (key === "all") return rows.length;
  return screenViewRows(key, rows, settings).length;
}

// The default order of a view. Significance is the natural order of "all
// tested" and "hits"; a view that is already one side of the screen is read
// by the strength of the effect, which is what puts a row in it.
function screenViewSort(key) {
  if (key === "up") return { key: "effect_size", dir: "desc" };
  if (key === "down") return { key: "effect_size", dir: "asc" };
  return "significance";
}

// The result table of a screen: a view selector above it and the table
// itself. The selector sits outside the table because a view is not a
// filter -- it replaces the rows the table holds.
function screenResultTable(options) {
  const { rows, settings, view, columns, label, filename, rowAction,
          searchKeys, onView } = options;
  const host = document.createElement("div");
  host.className = "screen-results";
  const id = `screen-view-${++plotViewerCount}`;
  const bar = document.createElement("div");
  bar.className = "table-views";
  const counts = key => {
    const count = screenViewCount(key, rows, settings);
    return count ? ` (${fmt(count)})` : "";
  };
  // The Show choice belongs to the table: it sits first among the table's own
  // controls (search, direction, significance) once the table has them, and
  // stands alone above the note only when the view has no rows.
  const picker = document.createElement("label");
  picker.className = "table-filter table-view";
  picker.htmlFor = id;
  picker.innerHTML = `Show<select id="${id}">${
    SCREEN_VIEWS.map(entry =>
      `<option value="${esc(entry.key)}"${entry.key === view ? " selected" : ""}>${esc(entry.label + counts(entry.key))}</option>`
    ).join("")}</select>`;
  picker.querySelector("select").addEventListener("change", event =>
    onView(event.target.value));
  const shown = screenViewRows(view, rows, settings);
  if (!shown.length) {
    const note = document.createElement("p");
    note.className = "note";
    note.textContent = "No rows in this view.";
    bar.append(picker);
    host.append(bar, note);
    return host;
  }
  // The table is the point of the panel: it starts open, so a Show switch
  // is immediately visible instead of folding rows into a closed drawer.
  const sort = screenViewSort(view);
  const table = pagedDetails(shown, columns, label, 10, filename, rowAction, {
    sort: sort === "significance"
      ? { key: settings.use_q ? "q_value" : "p_value", dir: "asc" } : sort,
    search: {
      keys: searchKeys,
      placeholder: `Search the ${fmt(shown.length)} rows shown`
    },
    filters: [
      {
        key: "direction", label: "Direction",
        derive: row => Number(row.effect_size) < 0 ? "negative" : "positive",
        options: [{ value: "positive", label: "Up" },
                  { value: "negative", label: "Down" }]
      },
      significanceFilter({ useQ: settings.use_q })
    ]
  });
  table.open = true;
  const controls = table.querySelector(".table-toolbar-controls");
  if (controls) controls.prepend(picker);
  else { bar.append(picker); host.append(bar); }
  host.append(table);
  return host;
}

// The volcano's own settings: the two cuts that flag hits and the labels it
// draws. The screen tests every feature; these sit beside the figure because
// that is where the reader asks "what does this look like at a tighter cut?",
// and neither changes a correlation -- a threshold decides which tested rows
// are flagged, a label decides which points are named -- so applying them is
// a redraw of the answer, never a new experiment.
const VOLCANO_LABEL_CAP = 20;
// The cuts the figure's first draw starts from. The screen form does not set
// them, so a screen always tests the same items whatever the reader chooses
// later beside the figure.
const SCREEN_PLOT_DEFAULTS = Object.freeze({
  use_q: false, p_threshold: 0.05, effect_threshold: 0.2
});

function volcanoLabelList(text) {
  return [...new Set(String(text).split(/[\s,;]+/)
    .map(name => name.trim()).filter(Boolean))];
}

function volcanoSettings(settings, apply, event = false) {
  const strip = document.createElement("div");
  strip.className = "plot-settings";
  const effect = event ? "delta" : "rho";
  const id = `plot-significance-${++plotViewerCount}`;
  strip.innerHTML = `
    <p class="plot-settings-title">Plot settings</p>
    <div class="plot-threshold">
      <label for="${id}">Significance cutoff</label>
      <div class="threshold-controls">
        <select id="${id}" data-setting="statistic">
          <option value="p">p-value</option>
          <option value="q"${settings.use_q ? " selected" : ""}>q-value</option>
        </select>
        <span aria-hidden="true">≤</span>
        <input type="number" data-setting="p" aria-label="Maximum p- or q-value" step="0.01" min="0" max="1" value="${esc(settings.p_threshold)}">
      </div>
    </div>
    <label>Minimum |${effect}|
      <input type="number" data-setting="effect" step="0.05" min="0" max="1" value="${esc(settings.effect_threshold)}"></label>
    <label>Labels per side
      <input type="number" data-setting="labelTop" step="1" min="0" max="10" value="${esc(settings.label_top)}"></label>
    <label>Label items
      <input type="text" data-setting="labels" placeholder="Automatic if blank" value="${esc((settings.labels || []).join(", "))}"></label>
    <span class="plot-settings-status" role="status"></span>`;
  const field = name => strip.querySelector(`[data-setting="${name}"]`);
  const message = strip.querySelector(".plot-settings-status");
  const show = (text, isError = false) => {
    message.textContent = text;
    message.classList.toggle("error", isError);
  };
  // A named list replaces the automatic tails, so the count stops meaning
  // anything once the field has a name in it; say that by disabling it.
  const labelsField = field("labels");
  const countField = field("labelTop");
  const syncCount = () => {
    countField.disabled = volcanoLabelList(labelsField.value).length > 0;
  };
  labelsField.addEventListener("input", syncCount);
  syncCount();
  const read = () => {
    const p = field("p").valueAsNumber;
    const effect = field("effect").valueAsNumber;
    const labelTop = field("labelTop").valueAsNumber;
    const labels = volcanoLabelList(labelsField.value);
    if (!Number.isFinite(p) || p < 0 || p > 1) {
      throw new Error("Significance cutoff must be between 0 and 1.");
    }
    if (!Number.isFinite(effect) || effect < 0 || effect > 1) {
      throw new Error("Minimum absolute effect must be between 0 and 1.");
    }
    if (!Number.isInteger(labelTop) || labelTop < 0 || labelTop > 10) {
      throw new Error("Labels per side must be a whole number from 0 to 10.");
    }
    if (labels.length > VOLCANO_LABEL_CAP) {
      throw new Error(`At most ${VOLCANO_LABEL_CAP} items can be labelled.`);
    }
    return { use_q: field("statistic").value === "q", p_threshold: p,
             effect_threshold: effect, label_top: labelTop,
             labels: labels.length ? labels : undefined };
  };
  let pending;
  strip.addEventListener("change", async () => {
    pending?.abort();
    let values;
    try {
      values = read();
    } catch (error) {
      show(error.message, true);
      return;
    }
    const request = new AbortController();
    pending = request;
    show("Updating…");
    try {
      await apply(values, request.signal);
      if (!request.signal.aborted) show("");
    } catch (error) {
      if (!request.signal.aborted) show(error.message, true);
    } finally {
      if (pending === request) pending = null;
    }
  });
  return strip;
}

function volcanoUnmatchedNote(names) {
  if (!names?.length) return null;
  const note = document.createElement("p");
  note.className = "note";
  note.textContent = `Not screened here, so not labelled: ${names.join(", ")}.`;
  return note;
}

// The enrichment block on a screen result. The cuts beside the figure flag
// the hits, and the ORA test reads those hits, so the block is built once per
// screen and refreshed when the cuts move: `refresh(settings, data)` keeps
// the collection the reader chose, the Both / Up / Down choice and a result
// that already ran, and only moves the counts and the disabled buttons.
// Neither test has an input of its own to show: each card names the rows it
// reads, and the table below already holds those rows.
function enrichBlock(initialSettings, initialData) {
  if (initialSettings.direction !== "features" ||
      ["pathway", "mutation_site", "fusion"].includes(initialData.feature_type)) return null;
  if (!initialData.n_features) return null;
  const event = isEventType(initialData.feature_type);
  const effect = event ? "delta" : "ρ";
  // One result panel per kind of run. ORA on Both, Up and Down are three
  // separate runs, so a reader can put the two sides next to each other
  // without one overwriting the other; GSEA has its own panel.
  const RUNS = [
    { key: "gsea", method: "gsea", caption: "GSEA enrichment" },
    { key: "ora:both", method: "ora", direction: "both", caption: "Over-representation" },
    { key: "ora:positive", method: "ora", direction: "positive", caption: "Over-representation (up)" },
    { key: "ora:negative", method: "ora", direction: "negative", caption: "Over-representation (down)" }
  ];
  const block = document.createElement("section");
  block.className = "enrich-block";
  block.innerHTML = `
    <h3>Gene set enrichment</h3>
    <p class="note">Both tests use this screen's own ranking and thresholds — nothing to re-enter.
    The rows they read are the table's All tested (GSEA) and Hits (ORA, or Up/Down hits for one side).</p>
    <div class="collection-row">
      <label for="enrich-collection">Gene set collection</label>
      <select id="enrich-collection" class="gene-collection" data-collection-context="enrich"></select>
      <button class="text-button collection-manage" data-collection-context="enrich" type="button" hidden>Manage</button>
      <button class="button secondary collection-add" id="enrich-add" type="button">+ Add gene sets</button>
    </div>
    <div class="enrich-cards">
      <div class="enrich-card">
        <h4>GSEA</h4>
        <p data-enrich-count="gsea"></p>
        <p class="enrich-why" data-enrich-why="gsea" hidden></p>
        <div class="enrich-actions">
          <button class="button secondary" type="button" data-enrich-method="gsea">Run GSEA</button>
        </div>
      </div>
      <div class="enrich-card">
        <h4>ORA</h4>
        <p data-enrich-count="ora"></p>
        <fieldset class="enrich-direction" data-enrich-direction hidden>
          <legend>ORA genes</legend>
          <label><input type="radio" name="ora-direction" value="both" checked> Both</label>
          <label data-enrich-side="positive"><input type="radio" name="ora-direction" value="positive"> Resistance (up)</label>
          <label data-enrich-side="negative"><input type="radio" name="ora-direction" value="negative"> Sensitivity (down)</label>
        </fieldset>
        <p class="enrich-side-note" data-enrich-note hidden></p>
        <p class="enrich-why" data-enrich-why="ora" hidden></p>
        <div class="enrich-actions">
          <button class="button secondary" type="button" data-enrich-method="ora">Run ORA</button>
        </div>
      </div>
    </div>
    <div class="enrich-all">
      <button class="button" type="button" data-enrich-all>Run both</button>
      <span class="note">GSEA and ORA together, on the settings above.</span>
    </div>
    <div class="enrich-results">
      <div class="enrich-tabs" role="tablist" aria-label="Enrichment results">${RUNS.map(run => `
        <button class="enrich-tab" type="button" role="tab" id="enrich-tab-${run.key.replace(":", "-")}"
          data-enrich-tab="${run.key}" aria-selected="false" tabindex="-1" hidden>
          <span class="enrich-tab-title"></span><span class="enrich-tab-meta"></span>
        </button>`).join("")}
      </div>${RUNS.map(run => `
      <section class="enrich-panel" role="tabpanel" data-enrich-panel="${run.key}"
        aria-labelledby="enrich-tab-${run.key.replace(":", "-")}" hidden>
        <p class="status enrich-status" role="status">
          <span data-enrich-text></span>
          <button class="text-button" type="button" data-enrich-rerun hidden>Re-run with the current setup</button>
        </p>
        <div class="enrich-result"></div>
      </section>`).join("")}
    </div>`;
  const select = block.querySelector("#enrich-collection");
  loadGeneSets().then(registry => {
    select.replaceChildren(...collectionOptions(registry.collections || []));
    if (registry.default) select.value = registry.default;
    // The block is attached by now, so this also settles its Manage button.
    renderCustomCollections(registry);
    paintAll();
  }).catch(() => {});
  block.querySelector("#enrich-add").addEventListener("click", () => openGeneSetDialog("enrich"));
  const directionInputs = [...block.querySelectorAll('input[name="ora-direction"]')];
  const chosenDirection = () =>
    directionInputs.find(input => input.checked)?.value || "both";

  // What the tests took in. A result stays on screen when the setup moves,
  // so the reader can compare it with the figure; its status line then says
  // which cuts or collection it was run with, and offers to run it again.
  // A run that produced no table is not a result: its message stands alone.
  let settings = initialSettings;
  let latest = initialData;
  const state = Object.fromEntries(RUNS.map(run => [run.key, {
    run: null, summary: "", count: "", idle: "", busy: false, started: false
  }]));
  const parts = Object.fromEntries(RUNS.map(run => {
    const panel = block.querySelector(`[data-enrich-panel="${run.key}"]`);
    const tab = block.querySelector(`[data-enrich-tab="${run.key}"]`);
    return [run.key, {
      panel,
      tab,
      title: tab.querySelector(".enrich-tab-title"),
      meta: tab.querySelector(".enrich-tab-meta"),
      status: panel.querySelector(".enrich-status"),
      text: panel.querySelector("[data-enrich-text]"),
      rerun: panel.querySelector("[data-enrich-rerun]"),
      result: panel.querySelector(".enrich-result")
    }];
  }));
  const sameCuts = (a, b) => a.use_q === b.use_q &&
    a.p_threshold === b.p_threshold && a.effect_threshold === b.effect_threshold;
  const cutsText = cuts =>
    `${cuts.use_q ? "q" : "p"} ≤ ${cuts.p_threshold}, |effect| ≥ ${cuts.effect_threshold}`;
  const collectionName = () => select.selectedOptions[0]?.textContent || select.value;

  // Results sit in tabs, not one under another: every result opens at the same
  // place, so the reader switches between GSEA and ORA without scrolling. A
  // tab appears when its run starts, and the run that just started is shown.
  let active = null;
  const activate = (key, focus = false) => {
    active = key;
    for (const run of RUNS) {
      const p = parts[run.key];
      const shown = state[run.key].started;
      const selected = shown && run.key === key;
      p.tab.hidden = !shown;
      p.tab.setAttribute("aria-selected", String(selected));
      p.tab.tabIndex = selected ? 0 : -1;
      p.panel.hidden = !selected;
    }
    if (focus) parts[key].tab.focus();
  };
  const tabKeys = () => RUNS.filter(run => state[run.key].started).map(run => run.key);
  for (const run of RUNS) {
    parts[run.key].tab.addEventListener("click", () => activate(run.key));
    parts[run.key].tab.addEventListener("keydown", event => {
      const keys = tabKeys();
      const at = keys.indexOf(run.key);
      const next = { ArrowRight: keys[(at + 1) % keys.length],
                     ArrowLeft: keys[(at - 1 + keys.length) % keys.length],
                     Home: keys[0], End: keys[keys.length - 1] }[event.key];
      if (next) { event.preventDefault(); activate(next, true); }
    });
  }

  const counts = () => {
    const hasSplit = typeof latest.n_significant_positive === "number" &&
      typeof latest.n_significant_negative === "number";
    return {
      hasSplit,
      up: hasSplit ? latest.n_significant_positive : 0,
      down: hasSplit ? latest.n_significant_negative : 0,
      hits: latest.n_significant
    };
  };
  // The ORA side the card would run now: a screen with no up/down split has
  // only the one set of hits.
  const oraSide = () => counts().hasSplit ? chosenDirection() : "both";
  const runFor = method => RUNS.find(run => run.method === method &&
    (method === "gsea" || run.direction === oraSide()));
  const panelTitle = run => {
    if (run.method === "gsea") return "GSEA";
    if (run.direction === "positive") return "ORA · Up hits (resistance)";
    if (run.direction === "negative") return "ORA · Down hits (sensitivity)";
    return counts().hasSplit ? "ORA · Up + Down hits" : "ORA";
  };
  // A test that cannot run says why: the reader sees the number it needs and
  // the number this screen has, not just a grey button.
  const blocker = (method, direction = oraSide()) => {
    const { hasSplit, up, down, hits } = counts();
    if (method === "gsea") {
      return latest.n_features >= 10 ? ""
        : `GSEA needs at least 10 screened features; this screen has ${fmt(latest.n_features)}.`;
    }
    const side = hasSplit ? direction : "both";
    if (!hasSplit) {
      return hits >= 3 ? "" : `ORA needs at least 3 hits; ${fmt(hits)} passed the cuts.`;
    }
    if (side === "positive") {
      return up >= 3 ? "" : `ORA needs at least 3 up hits; ${fmt(up)} passed the cuts.`;
    }
    if (side === "negative") {
      return down >= 3 ? "" : `ORA needs at least 3 down hits; ${fmt(down)} passed the cuts.`;
    }
    return up >= 3 || down >= 3 ? ""
      : `ORA needs at least 3 hits on one side; ${fmt(up)} up · ${fmt(down)} down passed the cuts.`;
  };
  const busy = method => RUNS.some(run => run.method === method && state[run.key].busy);

  const syncButtons = () => {
    const why = {};
    for (const method of ["gsea", "ora"]) {
      why[method] = blocker(method);
      const line = block.querySelector(`[data-enrich-why="${method}"]`);
      line.hidden = !why[method];
      line.textContent = why[method];
      block.querySelector(`[data-enrich-method="${method}"]`).disabled =
        busy(method) || Boolean(why[method]);
    }
    const all = block.querySelector("[data-enrich-all]");
    all.disabled = busy("gsea") || busy("ora") || Boolean(why.gsea && why.ora);
    all.title = [why.gsea, why.ora].filter(Boolean).join(" ");
  };

  // A result is out of date against the figure when the cuts moved, and
  // against the collection when another one is picked.
  const staleReasons = s => {
    const reasons = [];
    if (!sameCuts(s.run.settings, settings)) {
      reasons.push(`${cutsText(s.run.settings)} (the figure now uses ${cutsText(settings)})`);
    }
    if (s.run.collection !== select.value) reasons.push(`the ${s.run.collectionName} collection`);
    return reasons;
  };
  const paint = run => {
    const s = state[run.key];
    const p = parts[run.key];
    p.title.textContent = panelTitle(run);
    if (s.busy) return;
    if (!s.run) {
      p.text.textContent = s.idle;
      p.meta.textContent = "";
      p.rerun.hidden = true;
      delete p.status.dataset.stale;
      delete p.tab.dataset.stale;
      return;
    }
    const reasons = staleReasons(s);
    p.meta.textContent = s.count;
    if (reasons.length) p.tab.dataset.stale = "1"; else delete p.tab.dataset.stale;
    p.tab.title = reasons.length ? "Run with another setup than the current one" : "";
    p.rerun.hidden = !reasons.length;
    if (reasons.length) {
      p.status.dataset.stale = "1";
      p.text.textContent = `${s.summary} Run with ${reasons.join(" and ")}.`;
    } else {
      delete p.status.dataset.stale;
      p.text.textContent = s.summary;
    }
  };
  const paintAll = () => RUNS.forEach(paint);

  const refresh = (nextSettings, data) => {
    settings = nextSettings;
    latest = data;
    const { hasSplit, up, down, hits } = counts();
    const nFeatures = data.n_features;
    block.querySelector('[data-enrich-count="gsea"]').textContent =
      `Ranks all ${fmt(nFeatures)} screened ${nFeatures === 1 ? "feature" : "features"} by sign(${effect}) × −log10(p).`;
    block.querySelector('[data-enrich-count="ora"]').textContent =
      `Uses the ${fmt(hits)} ${hits === 1 ? "feature" : "features"} that passed the figure's thresholds` +
      `${hasSplit ? ` (${fmt(up)} up · ${fmt(down)} down)` : ""}.`;
    block.querySelector('[data-enrich-count="ora"]').title = cutsText(settings);
    block.querySelector("[data-enrich-direction]").hidden = !hasSplit;
    // A side too thin to test keeps its radio, disabled, so the choice the
    // reader made is not silently moved to another one.
    const upRadio = block.querySelector('[data-enrich-side="positive"] input');
    const downRadio = block.querySelector('[data-enrich-side="negative"] input');
    upRadio.disabled = hasSplit && up < 3;
    downRadio.disabled = hasSplit && down < 3;
    upRadio.title = upRadio.disabled ? `Only ${fmt(up)} up hits; ORA needs at least 3.` : "";
    downRadio.title = downRadio.disabled ? `Only ${fmt(down)} down hits; ORA needs at least 3.` : "";
    const note = block.querySelector("[data-enrich-note]");
    note.hidden = !hasSplit;
    note.textContent = hasSplit
      ? (event
        ? "Up = the event group has higher response (resistance); down = lower response (sensitivity)."
        : "Up = higher feature values go with higher response (resistance); down = sensitivity.")
      : "";
    syncButtons();
    paintAll();
  };
  directionInputs.forEach(input => input.addEventListener("change", syncButtons));
  select.addEventListener("change", paintAll);

  const runOne = async run => {
    const s = state[run.key];
    const p = parts[run.key];
    const { method } = run;
    const submitted = { settings: { ...settings }, collection: select.value, collectionName: collectionName() };
    const fileKey = run.key.replace(":", "_");
    s.busy = true;
    s.run = null;
    s.summary = "";
    s.count = "";
    s.idle = "";
    p.title.textContent = panelTitle(run);
    s.started = true;
    p.meta.textContent = "running…";
    delete p.tab.dataset.stale;
    activate(run.key);
    p.rerun.hidden = true;
    p.text.textContent = `Running ${panelTitle(run)}…`;
    delete p.status.dataset.stale;
    p.result.replaceChildren();
    syncButtons();
    try {
      const body = {
        collection: submitted.collection,
        method,
        source: enrichSource(submitted.settings)
      };
      if (method === "ora") body.ora_direction = run.direction;
      const res = await post("/api/enrich", body);
      const table = method === "gsea" ? res.data.gsea : res.data.ora;
      const ups = (table || []).filter(row => row.direction === "positive").length;
      const downs = (table || []).filter(row => row.direction === "negative").length;
      const split = ups || downs ? ` (${fmt(ups)} up · ${fmt(downs)} down)` : "";
      s.busy = false;
      if (table?.length) {
        // Only a rendered table is a result that can go stale.
        s.run = submitted;
        s.summary = `${fmt(table.length)} gene sets tested${split}.`;
        s.count = `${fmt(table.length)} gene sets`;
      } else {
        s.idle = "No gene set passed the size filter.";
      }
      paint(run);
      if (res.plots?.[method]) {
        p.result.insertAdjacentHTML("beforeend", figures(
          { [method]: res.plots[method] },
          { [method]: run.caption },
          {
            name: `DROMA_${fileKey}`,
            file: format => post("/api/enrich", { ...body, format })
              .then(response => response.plots),
            data: res.plot_data
          }
        ));
      }
      if (table?.length) {
        const columns = method === "gsea"
          ? [{ key: "set", label: "Gene set" }, { key: "nes", label: "NES", digits: 3 },
             { key: "p_value", label: "p-value" }, { key: "p_adjust", label: "FDR" },
             { key: "set_size", label: "Size" }, { key: "leading_edge", label: "Leading edge", wide: true }]
          : [{ key: "set", label: "Gene set" }, { key: "n_overlap", label: "Hits" },
             { key: "set_size", label: "Size" }, { key: "p_value", label: "p-value" },
             { key: "p_adjust", label: "FDR" }, { key: "genes", label: "Genes", wide: true }];
        const hasDirection = method === "ora" && table.some(row => row.direction);
        if (hasDirection) {
          columns.unshift({
            key: "direction", label: "Direction",
            format: value => value === "positive" ? "Resistance (up)" : "Sensitivity (down)"
          });
        }
        // ORA's default order keeps the up and the down block apart; a
        // column the reader clicks sorts the whole table. Both blocks are
        // FDR-ascending inside.
        const tableOptions = {
          sort: {
            key: "p_adjust",
            dir: "asc",
            ...(hasDirection
              ? { groups: { key: "direction", order: ["positive", "negative"] } }
              : {})
          },
          search: {
            keys: method === "gsea" ? ["set", "leading_edge"] : ["set", "genes"],
            placeholder: "Search gene set or genes"
          },
          filters: [
            ...(hasDirection ? [{
              key: "direction", label: "Direction",
              options: [{ value: "positive", label: "Up" },
                        { value: "negative", label: "Down" }]
            }] : []),
            { key: "p_adjust", label: "FDR ≤", type: "number",
              min: 0, max: 1, step: "0.01", placeholder: "e.g. 0.05" }
          ]
        };
        // The row belongs to the collection and the cuts this result came
        // from, not to whatever the controls hold when the row is clicked.
        p.result.append(pagedDetails(table, columns, run.caption, 10, `DROMA_${fileKey}`,
          { header: "Pair", label: "Inspect →",
            onClick: row => openPathwayInPair(submitted.collection, row.set, submitted.settings) },
          tableOptions));
      }
    } catch (error) {
      s.busy = false;
      s.idle = error.message;
      p.text.textContent = error.message;
      p.meta.textContent = "failed";
    } finally {
      s.busy = false;
      syncButtons();
    }
  };
  // The page jumps to the first result it starts, so the reader does not
  // have to hunt for it below the cards.
  const reveal = () => block.querySelector(".enrich-results").scrollIntoView({
    behavior: window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth",
    block: "start"
  });
  const start = runs => {
    const ready = runs.filter(run => !blocker(run.method, run.direction) && !state[run.key].busy);
    if (!ready.length) return;
    const jobs = ready.map(runOne);
    reveal();
    return Promise.all(jobs);
  };
  block.querySelectorAll("[data-enrich-method]").forEach(button => {
    button.addEventListener("click", () => start([runFor(button.dataset.enrichMethod)]));
  });
  block.querySelector("[data-enrich-all]").addEventListener("click", () =>
    start([runFor("gsea"), runFor("ora")]));
  for (const run of RUNS) {
    parts[run.key].rerun.addEventListener("click", () => start([run]));
  }
  refresh(initialSettings, initialData);
  return { node: block, refresh };
}

// Fill the Pair form with a pathway score and jump there.
async function openPathwayInPair(collection, set, payload) {
  // The pair inventory may not be in hand yet: a batch result can be the
  // first thing the pair form ever receives.
  if (!pairsLoaded) {
    await ensurePairFields().catch(() => {});
    if (!pairsLoaded) return;
  }
  if (!pairPanelPrimed) {
    pairPanelPrimed = true;
    syncPairFields();
  }
  modelSelect.value = "all";
  syncPairFields();
  projectSelect.value = payload.drug_project;
  syncPairFields();
  metricSelect.value = payload.metric;
  syncPairFields();
  typeSelect.value = "pathway";
  syncPairFields(true);
  // Wait for the collection options: assigning a value to a <select> without
  // a matching option is silently dropped, which would fall back to the
  // default collection and lose the clicked pathway's set.
  await syncCollectionVisibility("pair", true);
  el("pair-collection").value = collection;
  // The screen names its omics dataset "omic_project"; the pair payload calls
  // it "omics_project". Either way the select is filled by now, so the
  // assignment lands; a dataset this metric and feature type cannot use falls
  // back to Auto, which is always offered.
  const omics = payload.omics_project ?? payload.omic_project;
  omicSelect.value = [...omicSelect.options].some(option => option.value === omics)
    ? omics : AUTO_OMIC;
  syncPairFields();
  pairDrug.value = payload.drug;
  pairFeature.value = set;
  checkPairSelection();
  location.hash = "pair";
  renderNavigation(true);
  // A pathway handover names the omics dataset the screen used. When that
  // dataset is not offered for this metric and feature type, say so, with the
  // dataset's display name.
  const landed = omics && omicSelect.value !== omics
    ? ` ${projectLabel(omics)} is not an option for this metric and feature type; the form uses ${omicSelect.value === AUTO_OMIC ? "Auto" : projectLabel(omicSelect.value)}.`
    : "";
  setStatus("pair-status", `Pathway scores for ${set} — press Run analysis.${landed}`, false);
}

async function loadClinicalOptions() {
  clinicalOptionsRequest ??= api("/api/clinical_options").then(data => {
    const tumorTypes = (data.tumor_types || []).map(t => t.value);
    const selected = tumorTypes.includes("breast cancer") ? "breast cancer" : "all";
    fillSelect(el("clin-tumor"), ["all", ...tumorTypes], selected, tumorLabel);
    clinicalDrugOptions = data.drugs || [];
    return clinicalDrugOptions.map(d => d.value);
  }).catch(error => {
    clinicalOptionsRequest = null;
    throw error;
  });
  return clinicalOptionsRequest;
}

function renderCoverage(coverage) {
  el("count-samples").textContent = fmt(coverage.n_samples);
  el("count-response").textContent = fmt(coverage.n_response_samples);
  el("count-drugs").textContent = fmt(coverage.n_drugs);
  el("count-datasets").textContent = fmt(coverage.n_datasets);
  el("count-omics-types").textContent = fmt(coverage.n_omics_types);
  // CTRDB is validated separately in Clinical validation, not in the dataset
  // inventory; its labelled samples still count towards database coverage.
  el("count-clinical").textContent = coverage.n_clinical_samples != null
    ? fmt(coverage.n_clinical_samples)
    : "—";
  el("coverage-status").hidden = true;
  el("coverage-stats").hidden = false;
}

// Response-carrying model counts come from /api/projects (per project),
// keeping the table's "w/ response" column aligned with the Table 1
// "# Models" vs "models with a measurement" distinction.

// Table 1's "Collected Omics Data" column writes the scale in brackets after
// each omics, e.g. "Methylation (0-1 fraction)", and the inventory says the
// same thing so the two cannot disagree. A type is listed once with its
// scale; "categorical" (event lists) is left out because it is not a number.
function omicsWithScale(project, sparse = false) {
  const types = sparse ? (project.sparse_feature_types || []) : (project.feature_types || []);
  const scales = project.feature_scales || {};
  return types
    .filter(t => t !== "pathway")
    .map(t => {
      const scale = scales[t];
      return scale && scale !== "categorical"
        ? `${featureLabel(t)} (${scale})`
        : featureLabel(t);
    });
}

// The Dataset inventory lists every dataset of the library on one set of
// columns, in two parallel sections: the model datasets (drug-response
// screens) and the CTRDB clinical cohorts, one row per cohort. Both come
// from the same API response; the cohort rows are droma_ctrdb_cohort_info()
// passed through, so the web, the MCP tools and Table 2 cannot disagree.
const DATASET_COLUMNS = [
  { key: "project", label: "Dataset" },
  { key: "type", label: "Model type" },
  { key: "samples", label: "Models" },
  { key: "withResponse", label: "w/ response" },
  { key: "drugs", label: "Drugs" },
  { key: "metrics", label: "Sensitivity metrics" },
  { key: "omicsCell", label: "Omics data" }
];

// A clinical cohort is named by its accession and grouped by tumour type,
// not by model type; every other column is the same question as above.
const COHORT_COLUMNS = DATASET_COLUMNS.map(column =>
  column.key === "project" ? { ...column, label: "Cohort" }
    : column.key === "type" ? { ...column, label: "Tumor type" }
    : column);

function renderDatasets() {
  const modelRows = projects
    .filter(p => p.project_name !== "CTRDB")
    .map(p => ({
      project: projectLabel(p.project_name),
      type: datasetLabel(p.dataset_type),
      samples: p.sample_count,
      withResponse: p.n_response_samples ?? "—",
      drugs: p.drug_count,
      metrics: (p.metrics || []).map(metricLabel).join(", ") || null,
      // One compact column mirroring the coverage matrix's three states:
      // screenable matrices plain, sparse event tables marked. The CSV
      // export carries the same cell, so the file stays complete.
      omicsCell: [
        omicsWithScale(p).join(", "),
        (p.sparse_feature_types || []).map(t => `${featureLabel(t)} (sparse)`).join(", ")
      ].filter(Boolean).join("; ") || null
    }));

  const ctrdb = projects.find(p => p.project_name === "CTRDB");
  const allCohorts = ctrdb?.cohorts || [];
  // A degenerate cohort stays in the database and in Table 2 for the record,
  // but has no signal to list here.
  const cohorts = allCohorts.filter(c => c.usable);
  const cohortRows = cohorts.map(c => ({
    project: c.cohort,
    type: c.tumor_type,
    samples: c.samples,
    // Response records, not models: a cohort's batches are sometimes only
    // partly imported, so this can exceed the models (see the note below).
    withResponse: c.labelled,
    drugs: c.drugs,
    metrics: "Response (R/NR)",
    omicsCell: `mRNA expression (${c.scale})`
  }));

  const modelDetails = pagedDetails(modelRows, DATASET_COLUMNS,
    "Model datasets", 10, "DROMA_model_datasets", null, {
      search: {
        keys: ["project", "type", "metrics", "omicsCell"],
        placeholder: "Search dataset or model type"
      },
      filters: [{ key: "type", label: "Model type" }]
    });
  const cohortDetails = pagedDetails(cohortRows, COHORT_COLUMNS,
    "Clinical cohorts (CTRDB)", 10, "DROMA_ctrdb_cohorts", null, {
      search: {
        keys: ["project", "type", "metrics", "omicsCell"],
        placeholder: "Search cohort or tumor type"
      },
      filters: [{ key: "type", label: "Tumor type" }]
    });
  modelDetails.open = true;
  cohortDetails.open = true;

  // The section footnote carries the totals and the one caveat the columns
  // cannot express.
  const hidden = allCohorts.length - cohorts.length;
  const nDrugs = new Set(cohorts.flatMap(
    c => (c.drugs || "").split(", ").filter(Boolean))).size;
  const sum = key => cohorts.reduce((total, c) => total + (c[key] || 0), 0);
  const note = document.createElement("p");
  note.className = "note";
  note.textContent = [
    hidden
      ? `${fmt(cohorts.length)} of ${fmt(allCohorts.length)} cohorts are listed; the `
        + `${fmt(hidden)} remaining ${hidden === 1 ? "cohort holds" : "cohorts hold"} `
        + "no usable signal (a degenerate constant table) and "
        + (hidden === 1 ? "is" : "are") + " kept only for the record."
      : `${fmt(cohorts.length)} cohorts.`,
    `${fmt(nDrugs)} drugs · ${fmt(sum("samples"))} models with expression · `
      + `${fmt(sum("labelled"))} response records (${fmt(sum("responders"))} R / `
      + `${fmt(sum("non_responders"))} NR).`,
    "w/ response counts response records and can exceed Models: a cohort's "
      + "batches are sometimes only partly imported (see Table 2)."
  ].join(" ");
  cohortDetails.querySelector(".result-details-body").append(note);

  el("browse-result").replaceChildren(modelDetails, cohortDetails);
  setStatus("browse-status", "");
}

// Batch screens can borrow an omics matrix from another project (GDSC1 uses
// GDSC_mRNA, NCI60 can use CCLE_cnv). The pair inventory already records
// exactly those resolvable combinations, so reuse it.
function batchFeatureTypes(rows) {
  const types = sortFeatureTypes(pairChoices(rows, "feature_type"));
  if (types.length || pairsLoaded) return types;
  return ["mRNA"];
}

function syncSelect(select, values, chosen, fallback, label = value => value) {
  const next = values.includes(chosen) ? chosen
    : (values.includes(fallback) ? fallback : values[0]);
  fillSelect(select, values, next, label);
  select.disabled = !values.length;
  return next;
}

// Single dataset screen: narrow metric -> omics dataset -> feature type from
// the pair inventory, so every choice has at least three matched samples.
function syncBatchFields() {
  const dp = el("batch-project").value;
  if (!dp) return;
  const pairs = screenPairs.filter(pair => pair.drug_project === dp);
  const metric = syncSelect(el("batch-metric"), pairChoices(pairs, "metric"),
    el("batch-metric").value, "auc", metricLabel);
  const withMetric = pairs.filter(pair => pair.metric === metric);
  // The dataset with the most matched samples comes first: it is the matrix
  // the old resolver picked by overlap, so the default stays familiar.
  const ranked = [...new Set(withMetric.map(pair => pair.omic_project))].sort(
    (a, b) => batchMatchedCount(withMetric, b) - batchMatchedCount(withMetric, a));
  syncSelect(el("batch-omic-project"), ranked,
    el("batch-omic-project").value, ranked[0], projectLabel);
  const withOmic = withMetric.filter(pair =>
    pair.omic_project === el("batch-omic-project").value);
  syncSelect(el("batch-ftype"), batchFeatureTypes(withOmic),
    el("batch-ftype").value, "mRNA", featureLabel);
  syncCollectionVisibility("batch", el("batch-ftype").value === "pathway");
  syncSampleUnit("batch", el("batch-ftype").value, "");
}

function batchMatchedCount(pairs, omicProject) {
  return Math.max(0, ...pairs
    .filter(pair => pair.omic_project === omicProject)
    .map(pair => pair.n_matched || 0));
}

function batchProjectNames() {
  const names = projects.filter(p => p.analyzable).map(p => p.project_name);
  if (!pairsLoaded) return names;
  const paired = new Set(screenPairs.map(pair => pair.drug_project));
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
  fillSelect(select, names, chosen, projectLabel);
  syncBatchFields();
  refreshBatchAnchor(true);
}

async function loadProjects() {
  const data = await api("/api/projects");
  // Every registered project loads, CTRDB included: its cohorts are listed
  // in the inventory's clinical section, and its samples and drugs are
  // browsable. It cannot be analysed like the others -- its expression
  // tables live in ctrdb.sqlite -- which `analyzable: false` encodes, and
  // every analysis picker filters on.
  projects = data.projects || [];
  // The dataset label is the API's word for it: the ids are what a request
  // carries, the labels are what a reader reads.
  projectLabels = Object.fromEntries(projects.map(p =>
    [p.project_name, p.project_label ?? p.project_name]));
  renderDatasets();
  syncModelOptions();
  syncDrugFeatureOptions();
  syncBrowseProjectOptions();
  // The browse filter starts on "all datasets"; its tumour list is the union
  // over every dataset, not the clinical-options subset filled at boot.
  if (el("sa-tumor")) syncBrowseTumorOptions();
  primeVisiblePanel();
}

function syncModelOptions() {
  for (const [select, pairs] of [[modelSelect, compatiblePairs], [crossModel, screenPairs]]) {
    const types = new Set();
    for (const pair of pairs) {
      const type = datasetTypeOf(pair.drug_project);
      if (type && datasetTypeOf(pair.omic_project) === type) types.add(type);
    }
    const options = ["all", ...Array.from(types).sort()];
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
  defaultSearch: (_query, signal) =>
    defaultDrugs([activePair?.drug_project], activePair?.metric, signal),
  empty: () => drugSearchHint(activePair?.drug_project),
  blocked: () => activePair ? "" : "Choose compatible datasets first.",
  browse: { label: "Browse all drugs", run: query => browsePairDrugs(query) }
});
const closePairFeature = wireSuggestions(pairFeature, (query, signal) =>
  searchFeatures(activePair?.omic_project, activePair?.feature_type, activePair?.metric,
    query, signal, suggestionLimit, null, currentCollection("pair")), {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) => defaultFeatures(
    [activePair?.omic_project], activePair?.feature_type, activePair?.metric, signal,
    currentCollection("pair")),
  empty: featureSearchHint,
  blocked: () => activePair ? "" : "Choose compatible datasets first.",
  browse: { label: "Browse all features", run: query => browsePairFeatures(query) }
});

// ---- Browse all: one picker entry point per drug/feature search box ----
//
// Every panel that asks for a drug or a feature by name carries the same
// "Browse all …" link. The picker is scoped to what the form will accept, so
// a picked value can be submitted without a second validation step.

// The cross and batch forms choose datasets as chips, not one dropdown.
// Drugs are scoped to the metric (all selected datasets); features come from
// the first selected omics dataset, because the catalogue endpoint answers
// per dataset and the mRNA matrices share their feature ids.
function drugPickerScope(projects, metric) {
  const selected = [...projects];
  return selected.length === 1
    ? { project: selected[0],
        scope: `${projectLabel(selected[0])} · ${metricLabel(metric)}` }
    : { project: null, scope: `${metricLabel(metric)} · all selected datasets` };
}

function featurePickerScope(projects, type, collection = null) {
  const selected = [...projects];
  const suffix = selected.length > 1 ? " · first selected dataset" : "";
  const sets = type === "pathway" && collection
    ? ` · ${collectionLabel(collection)}` : "";
  return { project: selected[0],
           scope: `${projectLabel(selected[0])} · ${featureLabel(type)}${sets}${suffix}` };
}

// Picking a value fires both events: input resets stale results, change
// re-checks the selection and the anchor coverage note.
function applyPickedValue(input, close, value) {
  input.value = value;
  close();
  input.dispatchEvent(new Event("input", { bubbles: true }));
  input.dispatchEvent(new Event("change", { bubbles: true }));
}

function browsePairDrugs(initialQuery = "") {
  if (!activePair) {
    setStatus("pair-status", "Choose compatible datasets before browsing drugs.", true);
    return;
  }
  chooseDrug("Choose a drug",
    `${projectLabel(activePair.drug_project)} · ${metricLabel(activePair.metric)}`,
    activePair.drug_project, activePair.metric, value =>
      applyPickedValue(pairDrug, closePairDrug, value), initialQuery);
}
function browsePairFeatures(initialQuery = "") {
  if (!activePair) {
    setStatus("pair-status", "Choose compatible datasets before browsing features.", true);
    return;
  }
  const collection = activePair.feature_type === "pathway"
    ? currentCollection("pair") : null;
  const sets = collection ? ` · ${collectionLabel(collection)}` : "";
  chooseFeature("Choose a feature",
    `${projectLabel(activePair.omic_project)} · ${featureLabel(activePair.feature_type)}${sets}`,
    activePair.omic_project, activePair.feature_type, value =>
      applyPickedValue(pairFeature, closePairFeature, value), initialQuery, collection);
}
el("pair-browse-drugs").addEventListener("click", () => browsePairDrugs());
el("pair-browse-features").addEventListener("click", () => browsePairFeatures());

function browseCrossDrugs(initialQuery = "") {
  if (!crossState.drug.size) {
    setStatus("cross-status", "Select a drug response dataset first.", true);
    return;
  }
  const scope = drugPickerScope(crossState.drug, crossMetric.value);
  chooseDrug("Choose a drug", scope.scope, scope.project, crossMetric.value, value =>
    applyPickedValue(crossDrug, closeCrossDrug, value), initialQuery);
}
function browseCrossFeatures(initialQuery = "") {
  if (!crossState.omic.size || !crossType.value) {
    setStatus("cross-status", "Select an omics dataset and feature type first.", true);
    return;
  }
  const collection = crossType.value === "pathway" ? currentCollection("cross") : null;
  const scope = featurePickerScope(crossState.omic, crossType.value, collection);
  chooseFeature("Choose a feature", scope.scope, scope.project, crossType.value, value =>
    applyPickedValue(crossFeature, closeCrossFeature, value), initialQuery, collection);
}
el("cross-browse-drugs").addEventListener("click", () => browseCrossDrugs());
el("cross-browse-features").addEventListener("click", () => browseCrossFeatures());

function browseBatchDrugs(initialQuery = "") {
  const project = el("batch-project").value;
  const metric = el("batch-metric").value;
  if (!project || !metric) {
    setStatus("batch-status", "Choose a drug response dataset first.", true);
    return;
  }
  chooseDrug("Choose a drug", `${projectLabel(project)} · ${metricLabel(metric)}`,
    project, metric, value => applyPickedValue(batchDrug, closeBatchDrug, value),
    initialQuery);
}
function browseBatchFeatures(initialQuery = "") {
  const project = el("batch-omic-project").value;
  const type = el("batch-ftype").value;
  if (!project || !type) {
    setStatus("batch-status", "Choose an omics dataset and feature type first.", true);
    return;
  }
  const collection = type === "pathway" ? currentCollection("batch") : null;
  const sets = collection ? ` · ${collectionLabel(collection)}` : "";
  chooseFeature("Choose a feature", `${projectLabel(project)} · ${featureLabel(type)}${sets}`,
    project, type, value => applyPickedValue(batchFeature, closeBatchFeature, value),
    initialQuery, collection);
}
el("batch-browse-drugs").addEventListener("click", () => browseBatchDrugs());
el("batch-browse-features").addEventListener("click", () => browseBatchFeatures());

function browseBatchAdvDrugs(initialQuery = "") {
  if (!batchAdv.drugSet.size) {
    setStatus("batch-adv-status", "Select a drug response dataset first.", true);
    return;
  }
  const scope = drugPickerScope(batchAdv.drugSet, batchAdv.metric.value);
  chooseDrug("Choose a drug", scope.scope, scope.project, batchAdv.metric.value, value =>
    applyPickedValue(batchAdv.drug, closeAdvDrug, value), initialQuery);
}
function browseBatchAdvFeatures(initialQuery = "") {
  if (!batchAdv.omicSet.size || !batchAdv.ftype.value) {
    setStatus("batch-adv-status", "Select an omics dataset and feature type first.", true);
    return;
  }
  const collection = batchAdv.ftype.value === "pathway"
    ? currentCollection("batch-adv") : null;
  const scope = featurePickerScope(batchAdv.omicSet, batchAdv.ftype.value, collection);
  chooseFeature("Choose a feature", scope.scope, scope.project, batchAdv.ftype.value,
    value => applyPickedValue(batchAdv.feature, closeAdvFeature, value),
    initialQuery, collection);
}
el("batch-adv-browse-drugs").addEventListener("click", () => browseBatchAdvDrugs());
el("batch-adv-browse-features").addEventListener("click", () => browseBatchAdvFeatures());

const eventFeatureTypes = ["mutation_gene", "mutation_site", "fusion"];
function isEventType(type) { return eventFeatureTypes.includes(type); }
function syncSampleUnit(prefix, type, continuous = "per dataset") {
  el(`${prefix}-min-unit`).textContent = isEventType(type) ? "per group" : continuous;
}

// Event features are 0/1 groups, not continuous values: the hint tells the
// reader which test the result will use before they run it.
function syncPairHint() {
  const hint = el("pair-hint");
  if (!hint) return;
  hint.textContent = isEventType(typeSelect.value)
    ? "Compare drug response between samples with and without a recorded event (mutations or fusions are stored as event lists)."
    : "Measure the Spearman correlation between drug response and a molecular feature.";
}

function pairChoices(rows, key) {
  return Array.from(new Set(rows.map(row => row[key])));
}

function dedupEnabled(id) {
  return el(id).checked;
}

function dedupNote(id) {
  const on = dedupEnabled(id);
  el(`${id}-note`).textContent = on
    ? "For overlapping combinations of the same response dataset, keep those with the most matched samples for pooling."
    : "Pool all combinations that meet Minimum samples and can be analysed. Shared response values count more than once; pooled CI and p-values are nominal.";
}

function datasetTypeOf(name) {
  return projects.find(project => project.project_name === name)?.dataset_type;
}

function pairsForModel(type, pairs = compatiblePairs) {
  if (!type || type === "all") return pairs;
  return pairs.filter(pair =>
    datasetTypeOf(pair.drug_project) === type &&
    datasetTypeOf(pair.omic_project) === type);
}

// Sentinel for the Auto entry of the omics picker: the dataset with the most
// matched samples for the resolved response dataset, metric and feature type.
// Auto is a choice the reader makes, never one the form makes for them, so it
// is an ordinary option value rather than the empty string -- the empty string
// is the "nothing chosen yet" placeholder.
const AUTO_OMIC = "auto";

// The drug response side is the primary axis of this form: its datasets,
// metrics and feature types are what the database offers for the chosen model,
// never what the omics pin happens to pair with. Pinning an omics dataset is a
// preference over that axis, so a pin the resolved combination cannot use is
// released at the end instead of emptying the lists above it. Without this,
// pinning a dataset that shares samples with nothing else -- a PDO cohort,
// whose sample ids exist nowhere else -- locks the response side to itself.
function syncPairFields(featureTypeChanged = false) {
  const previousType = activePair?.feature_type;
  const pinnedOmic = omicSelect.value;
  const pairs = pairsForModel(modelSelect.value);
  fillSelect(projectSelect, pairChoices(pairs, "drug_project"),
    projectSelect.value || "CCLE", projectLabel);

  const matchesDrug = pairs.filter(pair => pair.drug_project === projectSelect.value);
  const metric = syncSelect(metricSelect, pairChoices(matchesDrug, "metric"),
    metricSelect.value, "auc", metricLabel);
  const matchesMetric = matchesDrug.filter(pair => pair.metric === metric);
  syncSelect(typeSelect, sortFeatureTypes(pairChoices(matchesMetric, "feature_type")),
    typeSelect.value || "mRNA", "mRNA", featureLabel);
  syncPairHint();
  syncCollectionVisibility("pair", typeSelect.value === "pathway");

  const omicChoices = matchesMetric.filter(pair => pair.feature_type === typeSelect.value);
  omicChoices.sort((a, b) => (b.omic_project === projectSelect.value) - (a.omic_project === projectSelect.value) ||
    b.n_matched - a.n_matched || a.omic_project.localeCompare(b.omic_project));
  const automatic = omicChoices[0];
  if (!automatic) {
    activePair = undefined;
    omicSelect.replaceChildren(new Option("No compatible dataset", AUTO_OMIC));
    fillSelect(tumorSelect, ["all"], "all", tumorLabel);
    closePairDrug();
    closePairFeature();
    checkPairSelection();
    setStatus("pair-status", "No drug and omics datasets match this selection.");
    return;
  }
  // The pin survives only while the combination resolved above can use it.
  // When it stops matching, the picker is emptied rather than filled with a
  // dataset the reader never asked for.
  const pin = pinnedOmic === AUTO_OMIC ||
    omicChoices.some(pair => pair.omic_project === pinnedOmic) ? pinnedOmic : "";
  fillSelect(omicSelect, ["", AUTO_OMIC, ...pairChoices(omicChoices, "omic_project")], pin,
    value => value === AUTO_OMIC ? `Auto (${projectLabel(automatic.omic_project)})`
      : value ? projectLabel(value) : "Choose an omics dataset");
  activePair = pin === AUTO_OMIC ? automatic
    : pin ? omicChoices.find(pair => pair.omic_project === pin) : undefined;
  syncSelect(tumorSelect, ["all", ...(activePair?.tumor_types ?? [])],
    tumorSelect.value, "all", tumorLabel);

  if (featureTypeChanged || (previousType && previousType !== activePair?.feature_type)) {
    pairFeature.value = "";
  }
  closePairDrug();
  closePairFeature();
  checkPairSelection({ clearUnavailable: true });
  if (!activePair) {
    // Nothing chosen on the omics side, so the drug and feature searches have
    // nothing to be scoped to and the form waits for a choice. A pin that
    // stopped matching names the dataset and the reason.
    setStatus("pair-status", pinnedOmic
      ? `${projectLabel(pinnedOmic)} shares too few samples with ` +
        `${projectLabel(projectSelect.value)}; choose an omics dataset.`
      : "Choose an omics dataset.");
  }
}

function checkPairSelection({ clearUnavailable = false, delay = 0 } = {}) {
  clearTimeout(pairCheckTimer);
  pairCheck?.abort();
  pairSelection = null;
  // The previous result is not wiped: it is still the answer to the pair
  // that ran. The Analysis layer dims it once this check settles.
  pairAnalysis.invalidate();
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
  if (feature_type === "pathway") {
    params.set("geneset_collection", currentCollection("pair"));
  }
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
  if (isEventType(activePair?.feature_type)) {
    if (selection.ready) return `${fmt(selection.n_samples)} samples compared (${fmt(selection.n_event)} recorded, ${fmt(selection.n_no_event)} not; ${fmt(selection.n_excluded)} not profiled, excluded).`;
    return `Need at least 3 samples in each group; got ${fmt(selection.n_event)} recorded and ${fmt(selection.n_no_event)} not.`;
  }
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
el("pair-collection").addEventListener("change", () => {
  closePairFeature();
  checkPairSelection({ clearUnavailable: true });
});
tumorSelect.addEventListener("change", () => checkPairSelection());
modelSelect.addEventListener("change", () => {
  // The pin is re-validated against the new model inside the sync, so a pin the
  // model still supports survives the switch instead of being dropped blind.
  syncPairFields();
});
for (const [key, input] of [["drug", pairDrug], ["feature", pairFeature]]) {
  input.addEventListener("input", () => checkPairSelection({ delay: 180 }));
  input.addEventListener("change", () => {
    if (input.value.trim() !== pairSelection?.[key]) checkPairSelection();
  });
}

// Panels prime themselves the first time they are shown, once their inventory
// is in hand. The landing page only needs the coverage counts, so dataset
// inventory, compatible pairs and clinical options are requested by the views
// that use them (see ensureViewData) and shared by every later visit.
function primeVisiblePanel() {
  const view = routes[location.hash.slice(1)] || routes.overview;
  if (view.page !== "analysis") return;
  if (view.tool === "pair") {
    if (!pairsLoaded) return;
    if (view.pairMode === "cross") {
      if (crossPanelPrimed || !screenPairs.length) return;
      crossPanelPrimed = true;
      syncCrossFields();
    } else {
      if (pairPanelPrimed || !compatiblePairs.length) return;
      pairPanelPrimed = true;
      syncPairFields();
    }
    return;
  }
  if (view.tool === "batch") {
    if (!pairsLoaded || !screenPairs.length) return;
    if (view.batchMode === "advanced") {
      if (batchAdvPanelPrimed) return;
      batchAdvPanelPrimed = true;
      syncBatchAdvFields();
    } else {
      if (batchPanelPrimed || !projects.length) return;
      batchPanelPrimed = true;
      syncBatchProjects();
    }
  }
}

async function loadPairFields() {
  const data = await api("/api/pair_sides");
  compatiblePairs = data.compatible_pairs;
  screenPairs = [...compatiblePairs.filter(pair => !isEventType(pair.feature_type)),
    ...(data.event_screen_pairs || [])];
  pairsLoaded = true;
  syncModelOptions();
  const message = "No drug and omics datasets share enough samples.";
  if (!compatiblePairs.length) {
    projectSelect.replaceChildren(new Option("No compatible datasets", ""));
    setStatus("pair-status", message);
  }
  if (!screenPairs.length) {
    setStatus("cross-status", message);
    el("cross-dataset-count").textContent = "Unavailable";
  }
  primeVisiblePanel();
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
  const collection = type === "pathway" ? currentCollection("cross") : null;
  const values = await Promise.all(Array.from(crossState[side], project =>
    searchFeatures(project, type, crossMetric.value, query, signal,
      suggestionLimit, null, collection)));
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
  defaultSearch: (_query, signal) =>
    defaultDrugs([...crossState.drug], crossMetric.value, signal),
  empty: "Type a drug name to search the selected datasets.",
  blocked: () => crossState.drug.size ? "" : "Select at least one drug response dataset.",
  browse: { label: "Browse all drugs", run: query => browseCrossDrugs(query) }
});
const closeCrossFeature = wireSuggestions(crossFeature, (query, signal) =>
  searchCrossFeatures("omic", query, signal), {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) =>
    defaultFeatures([...crossState.omic], crossType.value, crossMetric.value, signal,
      crossType.value === "pathway" ? currentCollection("cross") : null),
  empty: featureSearchHint,
  blocked: () => crossState.omic.size ? "" : "Select at least one omics dataset.",
  browse: { label: "Browse all features", run: query => browseCrossFeatures(query) }
});

// The matched samples of a pair depend on the tumor filter: a filter that
// leaves fewer samples than the threshold makes the combination unusable, so
// the count has to use the filtered number and not the whole-dataset one.
function matchedSamples(pair) {
  const tumor = crossTumor.value;
  if (!tumor || tumor === "all") return pair.n_matched ?? 0;
  const counts = pair.tumor_counts || {};
  return counts[tumor] ?? 0;
}

function countCompatibleCrossPairs(threshold) {
  return crossState.available.filter(pair =>
    crossState.drug.has(pair.drug_project) && crossState.omic.has(pair.omic_project) &&
    matchedSamples(pair) >= threshold).length;
}

function refreshCrossSelection() {
  // Chips change the datasets outside any form event; tell the Analysis
  // layer directly so the old grid is marked rather than wiped.
  crossAnalysis.invalidate();
  const total = crossState.drug.size * crossState.omic.size;
  const event = isEventType(crossType.value);
  const threshold = minSamples(el("cross-min-samples")) * (event ? 2 : 1);
  const matched = countCompatibleCrossPairs(threshold);
  const drug = crossDrug.value.trim();
  const feature = crossFeature.value.trim();
  // The line beside the button carries a reason, not a count: when the
  // selection is ready there is nothing to report, and a statistic about the
  // dataset selection only repeats what the result reports after the run.
  let message = "";
  if (!total) {
    message = "Select at least one dataset on each side.";
  } else if (!drug || !feature) {
    // Changing the feature type clears the field, so without this line the
    // note reads as "ready" while the button stays disabled for a missing
    // anchor.
    message = !drug && !feature
      ? "Choose a drug and a feature to run the comparison."
      : !drug
        ? "Choose a drug to run the comparison."
        : "Choose a feature to run the comparison.";
  } else if (!matched) {
    message = `No selected combination reaches the minimum of ${fmt(threshold)} ` +
      "matched samples. The run will report them as skipped.";
  }
  setStatus("cross-status", message);
}

function refreshCrossDatasets(refill = true) {
  closeCrossDrug();
  closeCrossFeature();
  for (const side of crossSides) {
    const toggle = el(`cross-${side}-toggle`);
    const count = pairChoices(crossState.available, `${side}_project`).length;
    toggle.disabled = !count;
    toggle.textContent = crossState[side].size === count ? "Clear all" : "Select all";
  }
  el("cross-dataset-count").textContent =
    `${fmt(crossState.drug.size)} drug · ${fmt(crossState.omic.size)} omics` +
    ` · ${metricLabel(crossMetric.value)}`;
  refreshCrossAnchor(refill);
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
    chip.textContent = projectLabel(name);
    chip.addEventListener("click", () => {
      if (state.has(name)) state.delete(name);
      else state.add(name);
      chip.setAttribute("aria-pressed", String(state.has(name)));
      refreshCrossDatasets();
    });
    return chip;
  }));
}

function syncCrossChips(pairs, refill = true) {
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
  refreshCrossDatasets(refill);
}

function syncCrossFields(refill = true) {
  const previousType = crossType.value;
  const pairs = pairsForModel(crossModel.value, screenPairs);
  const metric = crossMetric.value || "auc";
  const withMetric = pairs.filter(pair => pair.metric === metric);
  const types = sortFeatureTypes(pairChoices(withMetric, "feature_type"));
  const type = types.includes(previousType) ? previousType : (types[0] ?? "mRNA");
  fillSelect(crossType, types, type, featureLabel);
  fillSelect(crossMetric, pairChoices(pairs, "metric"), metric, metricLabel);
  if (previousType && previousType !== crossType.value) crossFeature.value = "";
  const eligible = withMetric.filter(pair => pair.feature_type === crossType.value);
  const tumors = new Set(eligible.flatMap(pair => pair.tumor_types));
  syncSelect(crossTumor, ["all", ...Array.from(tumors).sort()],
    crossTumor.value, "all", tumorLabel);
  syncCrossChips(eligible, refill);
  syncCollectionVisibility("cross", crossType.value === "pathway");
  syncSampleUnit("cross", crossType.value);
}

crossMetric.addEventListener("change", syncCrossFields);
crossModel.addEventListener("change", syncCrossFields);
crossType.addEventListener("change", () => {
  crossFeature.value = "";
  // A feature type is a vocabulary (a gene, a site, a fusion pair). Keep the
  // field empty so the reader picks from what the new type measures instead of
  // having an unrelated name substituted.
  syncCrossFields(false);
});
el("cross-collection").addEventListener("change", () => {
  // Collection names do not carry over: clear the anchor and re-scope both
  // the coverage note and the run status to the newly chosen collection.
  crossFeature.value = "";
  closeCrossFeature();
  refreshCrossAnchor();
  refreshCrossSelection();
});
crossTumor.addEventListener("change", syncCrossFields);
for (const input of [crossDrug, crossFeature]) {
  input.addEventListener("input", refreshCrossSelection);
  input.addEventListener("change", refreshCrossSelection);
}
let crossAnchorTimer;
for (const input of [crossDrug, crossFeature]) {
  input.addEventListener("input", () => {
    clearTimeout(crossAnchorTimer);
    crossAnchorTimer = setTimeout(() => refreshCrossAnchor(), 250);
  });
}
for (const side of crossSides) {
  el(`cross-${side}-toggle`).addEventListener("click", () => {
    const names = pairChoices(crossState.available, `${side}_project`);
    crossState[side] = new Set(crossState[side].size === names.length ? [] : names);
    renderCrossChips(side);
    refreshCrossDatasets();
  });
}

// Ten rows per page: the batch screen's default feature limit is ten, so a
// default-sized screen fits on one page instead of splitting 8 + 2.
//
// `rowAction`, when given, adds one button per row in a last column:
//   { header: "Pair analysis", label: "Inspect →", onClick(row, button) }
// The button is rebuilt with every page, so the click always sees the row
// that is on screen.
// Every table on the site uses the same component (tables.js): 10 rows by
// default, with the reader choosing 10, 20 or 50, and the toolbar above the
// rows carrying the search, the filters and the matched count. The pagination
// bar (and its selector) shows whenever a table has more rows than the
// smallest page, so it never disappears while in use.
const PAGE_SIZES = [10, 20, 50];

// The paged table body can be used on its own or inside pagedDetails().
function pagedTable(rows, columns, label, pageSize = 10, filename = null,
                    rowAction = null, options = {}) {
  const body = document.createElement("div");
  body.className = "result-details-body";
  body.innerHTML = dataTable({
    rows,
    columns,
    label,
    emptyMessage: "No rows to show.",
    filename: filename === false ? false :
      (filename || autoTableFilename(label)),
    pageSize,
    rowAction,
    ...options
  });
  return body;
}

function pagedDetails(rows, columns, label, pageSize = 10, filename = null,
                      rowAction = null, options = {}) {
  const details = document.createElement("details");
  details.className = "disclosure result-details";
  details.innerHTML = `<summary><span>${esc(label)}</span><span class="disclosure-count">${fmt(rows.length)}</span></summary>`;
  details.append(pagedTable(rows, columns, label, pageSize, filename, rowAction, options));
  return details;
}

const CROSS_CHARTS = [
  ["forest", "Effect sizes", "Combination effects and pooled estimate"],
  ["grid", "Scatterplots", "Drug response and omics measurements by dataset combination"]
];
const EVENT_CROSS_CHARTS = [
  CROSS_CHARTS[0],
  ["grid", "Box plots", "Drug response by recorded event status and dataset combination"]
];
let plotViewerCount = 0;

function showCrossPlots(result, plots, charts = CROSS_CHARTS, options = {}) {
  const available = charts.filter(([key]) => plots?.[key]);
  if (!available.length) return;

  const viewer = document.createElement("div");
  viewer.className = "cross-plots";
  const prefix = `plot-viewer-${++plotViewerCount}`;
  const controls = available.length > 1 ? `<div class="plot-switch" role="group" aria-label="Result plots">
    ${available.map(([key, label], index) => `<button type="button" aria-controls="${prefix}-${key}" aria-pressed="${index === 0}">${label}</button>`).join("")}
  </div>` : "";
  viewer.innerHTML = controls + available.map(([key, , caption], index) => `
    <div id="${prefix}-${key}" class="cross-chart"${index ? " hidden" : ""}>
      ${figures({ [key]: plots[key] }, { [key]: caption }, options.figure || {})}
    </div>`).join("");
  // Only the switch buttons change the panel. The figure actions live in the
  // same viewer, and a click on a download must not switch the panel away.
  const switchButtons = [...viewer.querySelectorAll(".plot-switch button")];
  const panels = viewer.querySelectorAll(".cross-chart");
  viewer.querySelectorAll("figure").forEach(figure => { figure.tabIndex = 0; });
  switchButtons.forEach((button, index) => {
    button.addEventListener("click", () => {
      switchButtons.forEach((control, i) => control.setAttribute("aria-pressed", String(i === index)));
      panels.forEach((panel, i) => { panel.hidden = i !== index; });
    });
  });
  if (options.before instanceof Node) options.before.after(viewer);
  else result.append(viewer);
}

// The cross response carries the per-dataset scatter points in `pairs`; the
// grid's CSV is rebuilt from that one copy instead of asking the server to
// flatten the same numbers into a second array.
function crossGridRows(pairs, event) {
  return Object.entries(pairs || {}).flatMap(([dataset, pair]) => {
    if (event) return [
      ["No record", pair.no_samples, pair.no_values],
      ["Event", pair.event_samples, pair.event_values]
    ].flatMap(([group, samples, values]) => samples.map((sample, index) => ({
      dataset, sample, group, drug: values[index]
    })));
    const samples = pair?.samples || [];
    return samples.map((sample, index) => ({
      dataset,
      sample,
      feature: pair.expression?.[index],
      drug: pair.drug?.[index]
    }));
  });
}

const crossAnalysis = wireAnalysis("cross", "Comparing datasets…", async (signal, report) => {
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
  const payload = {
    drug_projects: [...crossState.drug],
    omic_projects: [...crossState.omic],
    drug,
    feature,
    feature_type: crossType.value,
    metric: crossMetric.value,
    tumor_type: crossTumor.value,
    min_samples: minSamples(el("cross-min-samples")),
    dedup: dedupEnabled("cross-dedup"),
    geneset_collection: crossType.value === "pathway"
      ? currentCollection("cross") : undefined
  };
  const data = await runTask("cross", payload, signal,
    state => report(state.status === "queued"
      ? (Number(state.queue_position || 0) > 0
          ? `Queued behind ${Number(state.queue_position)} other screen(s)…`
          : "Starting the comparison…")
      : "Comparing datasets…"));
  // A cross screen is one slice, so a stopped one has nothing computed to
  // keep; its "Stop comparing" only frees the page for the next request.
  if (data.stopped) {
    return { status: "Comparison stopped before it ran.", content: "" };
  }
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const event = isEventType(data.feature_type);
  const pooled = meta?.n_datasets > 1
    ? ` <span>Pooled ${event ? "Cliff's delta" : "ρ"} ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))})</span>`
    : "";
  const rows = data.data.map(row => ({ ...row,
    study: projectLabel(row.study),
    omics_project: projectLabel(row.omics_project),
    dataset_type: datasetLabel(row.dataset_type) }));
  const skipped = data.skipped || [];
  const overlap = data.overlap || [];
  const pooledAll = data.dedup === false;
  return {
    status: "",
    content: `<p class="result-query">${esc(drug)} × ${esc(feature)} <span>${esc(metricLabel(data.metric))}</span></p>
      <p class="result-counts"><span>${fmt(data.n_combinations)} analyzed · ${fmt(rows.length)} pooled · ${fmt(skipped.length)} skipped</span>${pooled}</p>` +
      (overlap.length
        ? `<p class="note">${fmt(overlap.length)} dataset pair(s) shared response samples; ${pooledAll
            ? "every combination was pooled, so the pooled CI and p-value are nominal."
            : "only one study per shared sample set entered the pooled estimate."} The grid still shows every combination.</p>`
        : "") +
      (data.n_combinations ? "" : `<p class="note">No selected combination had enough usable data. See skip reasons below.</p>`) +
      (event && data.n_combinations && !rows.length
        ? `<p class="note">The group comparisons show complete separation. The pooled estimate requires nonzero study variance.</p>` : ""),
    mount(result) {
      showCrossPlots(result, data.plots, event ? EVENT_CROSS_CHARTS : CROSS_CHARTS, {
        figure: {
          name: "DROMA_cross",
          data: { grid: crossGridRows(data.pairs, event), forest: data.plot_data?.forest },
          file: format => post("/api/cross", { ...payload, format }).then(body => body.plots)
        }
      });
      if (rows.length) result.append(pagedDetails(rows, [
        { key: "study", label: "Drug × omics", format: projectCell },
        { key: "dataset_type", label: "Model type" },
        { key: "effect", label: event ? "Cliff's delta" : "Spearman rho", digits: 4 },
        { key: "p", label: "p-value" },
        { key: "q", label: "q-value" },
        ...(event ? [
          { key: "n_event", label: "Recorded" },
          { key: "n_no_event", label: "No record" },
          { key: "n_excluded", label: "Excluded" }
        ] : [{ key: "n", label: "Samples" }])
      ], "Pooled studies", 10, "DROMA_cross_results", null, {
        sort: { key: "p", dir: "asc" },
        search: { keys: ["study"], placeholder: "Search drug × omics" },
        filters: [
          { key: "dataset_type", label: "Model type" },
          {
            key: "direction", label: "Direction",
            derive: row => Number(row.effect) < 0 ? "negative" : "positive",
            options: [{ value: "positive", label: "Up" },
                      { value: "negative", label: "Down" }]
          },
          significanceFilter({ p: "p", q: "q" })
        ]
      }));
      if (skipped.length) result.append(pagedDetails(skipped, [
        { key: "drug_project", label: "Drug dataset", format: projectCell },
        { key: "omic_project", label: "Omics dataset", format: projectCell },
        { key: "n_matched", label: "Matched samples" },
        { key: "reason", label: "Reason" }
      ], "Skipped combinations", 10, "DROMA_cross_skipped", null, {
        search: {
          keys: ["drug_project", "omics_project", "reason"],
          placeholder: "Search dataset or reason"
        }
      }));
    }
  };
}, () => Boolean(crossDrug.value.trim() && crossFeature.value.trim() &&
  crossState.drug.size && crossState.omic.size),
  true, {
    stopLabel: "Stop comparing",
    // The dataset chips are buttons, so the form's own events cannot see
    // them; `refreshCrossSelection` calls `invalidate` explicitly.
    settings: () => {
      const rows = [
        ["Drug response datasets", [...crossState.drug].sort().map(projectLabel).join(", ")],
        ["Omic datasets", [...crossState.omic].sort().map(projectLabel).join(", ")],
        ["Drug", crossDrug.value.trim()],
        ["Feature", crossFeature.value.trim()],
        ["Feature type", featureLabel(crossType.value)],
        ["Drug sensitivity metric", metricLabel(crossMetric.value)],
        ["Tumor type", tumorLabel(crossTumor.value)],
        ["Minimum samples", minSamples(el("cross-min-samples"))],
        ["Pool each response dataset once", dedupEnabled("cross-dedup") ? "Yes" : "No"]
      ];
      if (crossType.value === "pathway") {
        rows.push(["Pathway collection", collectionLabel(currentCollection("cross"))]);
      }
      return rows;
    }
  });

// The minimum-sample threshold changes which combinations are analysed, so
// the "x of y combinations" note counts against it; the Analysis layer marks
// the old grid out of date on the same event.
watchMinSamples(el("cross-min-samples"), refreshCrossSelection);
el("cross-dedup").addEventListener("change", () => {
  dedupNote("cross-dedup");
  refreshCrossSelection();
});

const clinDrug = el("clin-drug");
const clinFeature = el("clin-feature");

async function defaultClinicalDrugs() {
  const drugs = await loadClinicalOptions();
  const values = drugs.slice(0, suggestionDefaultLimit);
  return {
    values,
    note: `Showing ${values.length} of ${fmt(drugs.length)} clinical drugs — keep typing to narrow the list.`
  };
}

async function searchClinicalFeatures(query, signal) {
  await loadClinicalOptions().catch(() => { /* Use the current tumor filter. */ });
  const drug = clinDrug.value.trim();
  if (!drug || signal.aborted) return [];
  const params = new URLSearchParams({
    drug, tumor_type: el("clin-tumor").value, q: query, limit: suggestionLimit
  });
  const data = await api(`/api/clinical_features?${params}`, { signal });
  return data.features || [];
}

async function defaultClinicalFeatures(_query, signal) {
  const drug = clinDrug.value.trim();
  if (!drug) return { values: [], note: "" };
  const params = new URLSearchParams({
    drug, tumor_type: el("clin-tumor").value, q: "",
    limit: suggestionDefaultLimit
  });
  const data = await api(`/api/clinical_features?${params}`, { signal });
  const values = data.features || [];
  return {
    values,
    note: `Showing ${values.length} of ${fmt(data.total || values.length)} genes measured in these cohorts — keep typing to narrow the list.`
  };
}

const closeClinicalDrug = wireSuggestions(clinDrug, async query => {
  const drugs = await loadClinicalOptions();
  const search = query.toLowerCase();
  return drugs.filter(drug => drug.toLowerCase().includes(search)).slice(0, suggestionLimit);
}, {
  limit: suggestionLimit,
  defaultSearch: defaultClinicalDrugs,
  empty: "Type a drug name to search the clinical cohorts.",
  browse: { label: "Browse all drugs", run: query => browseClinicalDrugs(query) }
});
const closeClinicalGene = wireSuggestions(clinFeature, searchClinicalFeatures, {
  limit: suggestionLimit,
  defaultSearch: defaultClinicalFeatures,
  empty: "Type a gene name, such as TP53.",
  blocked: () => clinDrug.value.trim() ? "" : "Choose a drug first.",
  browse: { label: "Browse all genes", run: query => browseClinicalFeatures(query) }
});

function browseClinicalDrugs(initialQuery = "") {
  openPicker("Choose a drug", "CTRDB clinical cohorts", {
    fetch: async (query, offset, limit) => {
      if (!clinicalDrugOptions.length) await loadClinicalOptions();
      const term = query.toLowerCase();
      const matched = clinicalDrugOptions.filter(
        item => item.value.toLowerCase().includes(term));
      return {
        total: matched.length,
        rows: matched.slice(offset, offset + limit).map(item => ({
          drug: item.value, n: item.n
        }))
      };
    },
    nameOf: item => item.drug,
    detailOf: item => `${fmt(item.n)} labelled samples`
  }, value => applyPickedValue(clinDrug, closeClinicalDrug, value), initialQuery);
}

function browseClinicalFeatures(initialQuery = "") {
  const drug = clinDrug.value.trim();
  if (!drug) {
    setStatus("clin-status", "Choose a drug first.", true);
    return;
  }
  const tumor = el("clin-tumor").value;
  const scope = `${drug}${tumor === "all" ? "" : ` · ${tumorLabel(tumor)}`} · CTRDB`;
  openPicker("Choose a gene", scope, {
    fetch: (query, offset, limit, signal) => {
      const params = new URLSearchParams({
        drug, tumor_type: tumor, q: query, limit, offset
      });
      return api(`/api/clinical_features?${params}`, { signal });
    },
    nameOf: item => typeof item === "string" ? item : item.feature_id,
    detailOf: () => "CTRDB gene"
  }, value => applyPickedValue(clinFeature, closeClinicalGene, value), initialQuery);
}
el("clin-browse-drugs").addEventListener("click", () => browseClinicalDrugs());
el("clin-browse-features").addEventListener("click", () => browseClinicalFeatures());

el("clin-drug").addEventListener("input", closeClinicalGene);
el("clin-drug").addEventListener("change", closeClinicalGene);
el("clin-tumor").addEventListener("change", closeClinicalGene);

// The settings a run was made under, and the settings in the form now.
// Their difference is what makes a result out of date. The button leads to
// the fix, so it is named once and used in both the note and the label.
const UPDATE_TEXT = "Update results";
const UPDATE_LABEL = `${UPDATE_TEXT} <span aria-hidden="true">&rarr;</span>`;

// The settings that changed between two runs, as "label: before → after".
// Labels are the panel's own words ("Minimum samples"), so the note names
// the input the reader moved rather than a field name.
function settingsDiff(before, after) {
  const was = new Map(before.map(([label, value]) => [label, value]));
  const changes = [];
  for (const [label, value] of after) {
    const previous = was.get(label);
    if (previous === undefined || previous === value) continue;
    changes.push({ label, before: previous, after: value });
  }
  return changes;
}

function wireAnalysis(id, progress, analyze, ready = () => true,
                      revealResults = false, options = {}) {
  const form = el(`${id}-form`);
  const button = el(`${id}-run`);
  const result = el(`${id}-result`);
  const stopLabel = options.stopLabel || "";
  const runLabel = button.innerHTML;
  // A result is not thrown away when the form moves. The Analysis layer
  // remembers the settings it was computed under and, when they differ from
  // the form, keeps the result on screen, dims it and names what changed.
  // Each screen declares its settings; it does not handle staleness itself.
  const settings = options.settings || null;
  let request;
  let stopping = false;   // the stop was asked for; the partial result is on its way
  const statusId = `${id}-status`;
  let busyTimer = null;
  let busyMessage = "";
  let snapshot = null;    // settings sent with the request in flight
  let rendered = null;    // settings the visible result was computed under
  let touched = false;    // the reader edited the form since the last run
  let settled = false;    // the work returned; the answer is in
  let superseded = false; // the form moved; this run's answer is not wanted
  let staleTimer = null;
  let staleNote = null;
  const clearBusy = () => {
    clearTimeout(busyTimer);
    busyTimer = null;
  };
  // Words at once, spinner only if the work outlives a blink. A task panel
  // paints its own bar; the pending timer must not overwrite it.
  const setBusy = message => {
    busyMessage = message;
    clearBusy();
    setStatus(statusId, message);
    busyTimer = setTimeout(() => {
      if (request && !el(statusId).dataset.task) {
        setBusyStatus(statusId, busyMessage);
      }
    }, 180);
  };
  // A stage change from inside the work (Cross: waiting, then comparing).
  const report = message => {
    busyMessage = message;
    if (superseded) return;
    if (request) setBusyStatus(statusId, message);
    else setStatus(statusId, message);
  };
  const refresh = () => {
    // The button points at the next action: while the result is out of date
    // it says so, and the emphasis keeps the eye on it rather than on the
    // dimmed result. A run in flight still owns the button.
    const update = Boolean(staleNote) && !request;
    button.classList.toggle("is-update", update);
    if (stopLabel) {
      // one button: it starts the screen, and stops it while it runs. Once
      // the stop is asked for it waits for the partial result.
      button.disabled = Boolean(request) ? stopping : !ready();
      button.innerHTML = request ? (stopping ? "Stopping…" : stopLabel)
        : (update ? UPDATE_LABEL : runLabel);
    } else {
      button.disabled = Boolean(request) || !ready();
      button.innerHTML = update ? UPDATE_LABEL : runLabel;
    }
  };
  // A long setting (a feature list) is compared in full but shown as its
  // beginning: the note is a pointer to what moved, not a data dump.
  const showSetting = value => {
    const text = String(value ?? "");
    return text.length > 60 ? `${text.slice(0, 59)}…` : text;
  };
  const showStale = changes => {
    if (!changes.length) {
      staleNote?.remove();
      staleNote = null;
      result.classList.remove("is-stale");
      refresh();
      return;
    }
    if (!staleNote) {
      staleNote = document.createElement("p");
      staleNote.className = "stale-note";
      staleNote.setAttribute("role", "status");
      // Below the heading when the heading leads the result (the run scrolls
      // to it, so the note lands in view); above everything when figures come
      // first (the clinical panel).
      const heading = result.querySelector("h3");
      if (heading && result.firstElementChild === heading) heading.after(staleNote);
      else result.prepend(staleNote);
    }
    const list = changes.map(({ label, before, after }) =>
      `<strong>${esc(label)}</strong> ${esc(showSetting(before))} &rarr; ${esc(showSetting(after))}`);
    staleNote.innerHTML = `Computed before the change: ${list.join(" · ")}. ` +
      `Press <strong>${UPDATE_TEXT}</strong> to refresh it.`;
    result.classList.add("is-stale");
    refresh();
  };
  const evaluate = () => {
    if (!settings) return;
    const current = settings();
    // A run whose form has moved would only produce another stale result,
    // so it is stopped. What is already on screen is left alone.
    if (request && snapshot && !settled && settingsDiff(snapshot, current).length) {
      // The run is no longer wanted. It drains on its own server-side, but
      // its progress must not repaint the status: the reader has moved on.
      superseded = true;
      request.abort();
      setStatus(statusId, "");
    }
    showStale(rendered ? settingsDiff(rendered, current) : []);
  };
  // Input arrives per keystroke; the form is read once it settles.
  const invalidate = () => {
    if (!settings) return;
    touched = true;
    clearTimeout(staleTimer);
    staleTimer = setTimeout(evaluate, 400);
  };
  if (settings) {
    for (const type of ["input", "change"]) form.addEventListener(type, invalidate);
  }
  if (options.validate) form.noValidate = true;
  form.addEventListener("submit", async event => {
    event.preventDefault();
    if (request) {
      if (stopping || !stopLabel) return;
      // The work on the server stops at its next slice; the combinations
      // computed so far still come back and are shown.
      stopping = true;
      setStatus(`${id}-status`, "Stopping…");
      request.abort();
      refresh();
      return;
    }
    if (button.disabled || options.validate?.(form) === false) return;
    const controller = new AbortController();
    request = controller;
    stopping = false;
    touched = false;
    settled = false;
    superseded = false;
    snapshot = settings ? settings() : null;
    refresh();
    setBusy(progress);
    try {
      const { status, content, mount } = await analyze(controller.signal, report);
      settled = true;
      // A stop is not an abandonment: the screen handed back what it
      // computed, and that is rendered like any result.
      if (controller.signal.aborted && !stopping) return;
      // A panel writes its canonical picks back into the form (a drug typed
      // in lower case comes back capitalised). Those are the same run, so
      // they are adopted; an edit the reader made is not.
      rendered = content
        ? (touched ? snapshot : (settings ? settings() : null))
        : null;
      staleNote?.remove();
      staleNote = null;
      result.classList.remove("is-stale");
      result.innerHTML = `<h3 tabindex="-1">Results</h3>${content}`;
      mount?.(result);
      clearBusy();
      setStatus(statusId, status);
      // A change made during the run is normally aborted above; this also
      // catches one whose debounce has not fired yet.
      if (settings) evaluate();
      if (revealResults) {
        const plot = result.querySelector("img");
        if (plot) await plot.decode().catch(() => {});
        if (!result.closest("[hidden]")) {
          result.querySelector("h3").focus({ preventScroll: true });
          result.scrollIntoView({ block: "start" });
        }
      }
    } catch (error) {
      settled = true;
      clearBusy();
      if (error.name === "AbortError") {
        if (stopping) setStatus(statusId, "Stopped.");
      } else if (!superseded && (!controller.signal.aborted || stopping)) {
        setStatus(statusId, error.message, true);
      }
    } finally {
      if (request === controller) {
        request = null;
        stopping = false;
        settled = false;
        superseded = false;
        snapshot = null;
        clearBusy();
        // The run is over either way; the form decides whether what is on
        // screen still describes it.
        if (settings) evaluate();
        refresh();
      }
    }
  });
  return {
    refresh,
    // The form moved away from the result: keep it, mark it, and stop a run
    // whose answer would already be out of date.
    invalidate,
    reset() {
      clearTimeout(staleTimer);
      request?.abort();
      request = null;
      stopping = false;
      settled = false;
      superseded = false;
      snapshot = null;
      rendered = null;
      touched = false;
      clearBusy();
      staleNote?.remove();
      staleNote = null;
      result.classList.remove("is-stale");
      result.replaceChildren();
      setStatus(statusId, "");
      refresh();
    }
  };
}

document.addEventListener("click", event => {
  const button = event.target.closest("[data-pair-statistics]");
  if (button) downloadText("DROMA_pair_statistics.csv", button.dataset.pairStatistics);
});

function pairInterval(row) {
  if (!Number.isFinite(row.ci_lower) || !Number.isFinite(row.ci_upper)) return "Not available";
  return `${fmt(row.ci_lower, 3)} to ${fmt(row.ci_upper, 3)}`;
}

function pairInterpretation(row, data, event) {
  if (!Number.isFinite(row.effect)) return "The effect could not be estimated.";
  if (row.effect === 0) return "The estimated effect is zero.";
  const lower = row.effect < 0;
  const response = data.metric === "auc" ? "AUC" : "log10(IC50)";
  const direction = lower ? "lower" : "higher";
  const sensitivity = lower ? "greater" : "less";
  if (event) {
    return `In pairwise comparisons, samples with the event recorded tended to have ${direction} ${response} values. Lower values indicate greater sensitivity.`;
  }
  return `In these samples, higher feature values tended to accompany ${direction} ${response} values, a direction consistent with ${sensitivity} sensitivity. The estimate does not establish causation.`;
}

function pairResult(data, payload) {
  const row = data.data?.[0];
  if (!row) return '<p class="note">No matched samples were found.</p>';
  const pair = data.pairs?.[row.study] || Object.values(data.pairs || {})[0] || {};
  const event = isEventType(data.feature_type);
  const response = data.metric === "auc" ? "AUC (0–1)" : "log10 IC50 (µM)";
  const samples = pair.sample_data || [];
  const omics = event ? row.event_project : row.omics_project;
  const effect = Number.isFinite(row.effect) && row.effect !== 0
    ? `${!event && Math.abs(row.effect) < 0.2 ? "Small " : ""}${row.effect < 0 ? "negative" : "positive"} ${event ? "effect" : "association"}`.replace(/^./, c => c.toUpperCase())
    : "Estimated effect";
  const stats = [
    [event ? "Cliff's delta" : "Spearman rho", fmt(row.effect, 4)],
    [event ? "95% CI" : "95% CI (approx.)", pairInterval(row)],
    ["p-value", fmt(row.p)],
    [event ? "Compared samples" : "Matched samples", fmt(row.n)]
  ];
  const details = [
    ["Statistical method", event ? "Two-sided Wilcoxon rank-sum test" : "Two-sided Spearman rank correlation"],
    ["p-value", "Unadjusted"],
    ["Confidence interval", event ? "Cliff's delta, effsize confidence interval" : "Approximate Fisher z interval for Spearman rho; unavailable for n ≤ 3 or perfect correlation"],
    ...(!event ? [["Effect description", "Small means |rho| < 0.2; this is descriptive, not a significance threshold"]] : []),
    ["Drug response", `${response} · lower = more sensitive`],
    ...(!event ? [["Feature values", data.feature_transform === "z-score" ? "z-score within the complete pairs" : "Stored feature scale"]] : []),
    ["Drug response dataset", projectLabel(row.study)],
    ["Omics dataset", projectLabel(omics)],
    ["Tumor scope", tumorLabel(payload.tumor_type)],
    ...(!event ? [["Matched after tumor filter", fmt(pair.n_matched)],
      ["Incomplete matched pairs excluded", fmt(pair.n_incomplete)]] :
      [["Not profiled, excluded", fmt(row.n_excluded)]])
  ];
  const group = event ? `<div class="pair-groups">
    ${[["Recorded", row.n_event, row.median_event, row.q1_event, row.q3_event],
       ["Not recorded", row.n_no_event, row.median_no_event, row.q1_no_event, row.q3_no_event]]
      .map(([label, n, median, q1, q3]) => `<div><strong>${esc(label)}</strong>
        <span>${esc(fmt(n))} samples · median ${esc(fmt(median, 3))} (IQR ${esc(fmt(q1, 3))}–${esc(fmt(q3, 3))})</span></div>`).join("")}
    </div><p class="pair-caveat">Not recorded means the selected event is absent from the sample's event list; it does not establish a negative result. ${esc(fmt(row.n_excluded))} samples not profiled were excluded.</p>` : "";

  const statisticsCsv = rowsCsv([{
    drug: data.drug, feature: data.feature, feature_type: data.feature_type,
    metric: data.metric, tumor_type: payload.tumor_type,
    feature_transform: data.feature_transform ?? "categorical",
    test_method: event ? "Wilcoxon rank-sum" : "Spearman rank correlation",
    ci_method: event ? "effsize Cliff's delta" : "Fisher z approximation",
    p_adjustment: "none",
    ...row, ...(event ? {} : { n_matched: pair.n_matched, n_incomplete: pair.n_incomplete })
  }]);
  const columns = [
    { key: "sample", label: "Sample ID" },
    ...(samples.some(sample => sample.drug_sample && sample.drug_sample !== sample.sample)
      ? [{ key: "drug_sample", label: "Drug sample ID" }] : []),
    { key: "tumor_type", label: "Tumor type" },
    ...(event ? [{ key: "event_status", label: "Event status" }] :
      [{ key: "feature", label: data.feature_transform === "z-score" ? "Feature (z-score)" : "Feature value", digits: 5 }]),
    { key: "drug", label: response, digits: 5 },
    ...(data.metric === "log10_ic50" ? [{ key: "censor", label: "IC50 flag" }] : [])
  ];
  return `<section class="pair-summary" aria-labelledby="pair-summary-title">
    <div class="pair-section-head"><h4 id="pair-summary-title">Association summary</h4>
      <button class="button secondary" type="button" data-pair-statistics="${esc(statisticsCsv)}">Download statistics</button></div>
    <div class="pair-summary-body">
      <p class="pair-comparison">${esc(data.drug)} <span aria-hidden="true">×</span> ${esc(data.feature)}</p>
      <p class="pair-context">${esc(projectLabel(row.study))} drug response · ${esc(projectLabel(omics))} omics · ${esc(datasetLabel(row.dataset_type))} · ${esc(tumorLabel(payload.tumor_type))}<br>${esc(metricLabel(data.metric))} · ${esc(featureLabel(data.feature_type))}</p>
      <dl class="pair-stats">${stats.map(([label, value]) => `<div><dt>${esc(label)}</dt><dd>${esc(value)}</dd></div>`).join("")}</dl>
      <p class="pair-effect">${esc(effect)}</p><p class="pair-interpretation">${esc(pairInterpretation(row, data, event))}</p>
      ${group}
    </div></section>
    <section class="pair-samples" aria-labelledby="pair-samples-title">
      <div class="pair-section-head"><div><h4 id="pair-samples-title">Sample data</h4><p>Paired values used in this analysis.</p></div></div>
      ${tableBlock(samples, columns, "Pair sample data", "No sample data available.", "DROMA_pair_samples", {
        pageSize: 10, search: { keys: ["sample", "drug_sample", "tumor_type", "event_status"], placeholder: "Search samples or tumor types" }
      })}
      ${data.metric === "log10_ic50" ? '<p class="pair-caveat">IC50 flags are shown as stored. All finite values are included in this test.</p>' : ""}
    </section>
    <details class="disclosure pair-details"><summary><span>Analysis details</span></summary>
      <dl>${details.map(([label, value]) => `<div><dt>${esc(label)}</dt><dd>${esc(value)}</dd></div>`).join("")}</dl>
    </details>`;
}

const pairAnalysis = wireAnalysis("pair", "Analyzing…", async signal => {
  const payload = {
    project: activePair.drug_project,
    omic_project: activePair.omic_project,
    drug: pairSelection.drug,
    feature: pairSelection.feature,
    feature_type: activePair.feature_type,
    metric: activePair.metric,
    tumor_type: tumorSelect.value,
    geneset_collection: activePair.feature_type === "pathway"
      ? currentCollection("pair") : undefined
  };
  const data = await post("/api/pair", payload, signal);
  const eventResult = isEventType(data.feature_type);
  const plotCaptions = eventResult
    ? { scatter: "Drug response by event status", forest: "Dataset effects and pooled estimate" }
    : { scatter: "Feature values and drug response", forest: "Dataset effects and pooled estimate" };
  return {
    status: data.metric_info?.description || metricLabel(data.metric),
    content: figures(data.plots, plotCaptions, {
      name: "DROMA_pair",
      data: data.plot_data,
      file: format => post("/api/pair", { ...payload, format }).then(result => result.plots)
    }) + pairResult(data, payload)
  };
}, () => pairSelection?.ready === true, true, {
  // What a run consumes, in the panel's words. The values come from the
  // state the request is built from (`activePair`, `pairSelection`), so the
  // note compares what was sent rather than what is half-typed in a field.
  settings: () => {
    if (!activePair) return [];
    const rows = [
      ["Drug response dataset", projectLabel(activePair.drug_project)],
      ["Drug sensitivity metric", metricLabel(activePair.metric)],
      ["Omic dataset", projectLabel(activePair.omic_project)],
      ["Feature type", featureLabel(activePair.feature_type)],
      ["Drug", pairSelection?.drug ?? pairDrug.value.trim()],
      ["Feature", pairSelection?.feature ?? pairFeature.value.trim()],
      ["Tumor type", tumorLabel(tumorSelect.value)]
    ];
    if (activePair.feature_type === "pathway") {
      rows.push(["Pathway collection", collectionLabel(currentCollection("pair"))]);
    }
    return rows;
  }
});

// Surprise me ---------------------------------------------------------------
// The hero shows one worked example. Rolling replaces it with a random real
// pair analysis: a compatible (drug dataset, metric, omics dataset, feature
// type) combination, a drug and a feature that are actually measured there,
// run through the same /api/pair the Pair panel uses. Nothing is
// pre-generated, so every roll is a live query against the loaded database.

const SURPRISE_MIN_MATCHED = 30; // below this the panel is mostly empty
const SURPRISE_CANDIDATES = 50;  // catalog page drawn from per roll
const SURPRISE_ATTEMPTS = 3;     // re-rolls when a random draw cannot run
const surpriseCatalogs = new Map();
let surprisePair = null;   // last drawn combination, never repeated
let surpriseDrug = "";
let surpriseFeature = "";
let surpriseRolling = false;

function surprisePool() {
  // NCI60 is a compound library rather than a curated panel: a random draw
  // from it produces names like "NSC 12345", which reads as a bug, not as
  // variety. Same reason the coverage counts footnote calls it out.
  const rich = compatiblePairs.filter(pair =>
    pair.drug_project !== "NCI60" && (pair.n_matched ?? 0) >= SURPRISE_MIN_MATCHED);
  return rich.length ? rich : compatiblePairs.filter(pair => (pair.n_matched ?? 0) >= 3);
}

function surpriseKey(pair) {
  return [pair.drug_project, pair.metric, pair.omic_project, pair.feature_type].join("|");
}

function pickSurprisePair() {
  const pool = surprisePool().filter(pair => surpriseKey(pair) !== (surprisePair && surpriseKey(surprisePair)));
  return pool.length ? pool[Math.floor(Math.random() * pool.length)] : null;
}

async function surpriseCatalog(path, params) {
  // Rolls repeat datasets often; the catalogs are the same pages every time.
  const key = `${path}?${params}`;
  if (!surpriseCatalogs.has(key)) {
    surpriseCatalogs.set(key, api(`${path}?${params}`));
  }
  return surpriseCatalogs.get(key);
}

// The two catalog round trips were the slow half of a roll. Pick the pair
// as soon as the button is hovered or focused and fetch its catalogs then,
// so the click itself only has to run the analysis. The pre-picked pair is
// consumed by the click, and re-picked after every roll, so a hover never
// costs a draw.
let surpriseNext = null;

function warmSurprise(prefetch = false) {
  if (surpriseRolling) return;
  if (!compatiblePairs.length) {
    // Pointing at or focusing the button is a signal that a roll is likely;
    // the idle path must not quietly load the analysis inventory on the
    // landing page, so it only warms once the pairs are already here.
    if (prefetch) ensurePairFields().then(() => warmSurprise()).catch(() => {});
    return;
  }
  if (!surpriseNext) surpriseNext = pickSurprisePair();
  if (!surpriseNext) return;
  const { drug_project, omic_project, metric, feature_type } = surpriseNext;
  // Fire and forget: the click awaits the same cached promises.
  surpriseCatalog("/api/drugs", new URLSearchParams({
    project: drug_project, metric, sort: "prevalence", limit: SURPRISE_CANDIDATES
  })).catch(() => {});
  surpriseCatalog("/api/features", new URLSearchParams({
    project: omic_project, type: feature_type, metric, limit: SURPRISE_CANDIDATES,
    ...(isEventType(feature_type) ? { sort: "prevalence" } : {})
  })).catch(() => {});
}

function pickOne(values) {
  return values.length ? values[Math.floor(Math.random() * values.length)] : null;
}

// A roll takes a few hundred milliseconds in R; dim the old card and mark
// the figure busy so the click reads as work, not as a frozen page.
function setHeroBusy(busy) {
  surpriseRolling = busy;
  el("hero-surprise").disabled = busy;
  const figure = el("hero-figure");
  if (figure) {
    figure.classList.toggle("is-rolling", busy);
    figure.setAttribute("aria-busy", busy ? "true" : "false");
  }
}

async function rollSurprise() {
  if (surpriseRolling) return;
  setHeroBusy(true);
  setStatus("hero-status", "Rolling…");

  // The pair inventory loads with the analysis views; a roll that lands
  // first asks for it here rather than failing.
  if (!compatiblePairs.length) {
    try {
      await ensurePairFields();
    } catch (error) {
      setStatus("hero-status", `Could not load compatible datasets. ${error.message}`, true);
      setHeroBusy(false);
      return;
    }
  }

  let fallback = null;
  for (let attempt = 1; attempt <= SURPRISE_ATTEMPTS; attempt += 1) {
    const pair = attempt === 1 && surpriseNext ? surpriseNext : pickSurprisePair();
    surpriseNext = null;
    if (!pair) {
      setStatus("hero-status", "No compatible datasets are loaded yet.", true);
      break;
    }
    const { drug_project, omic_project, metric, feature_type } = pair;
    try {
      // Prevalence-sorted catalogs: the most-measured drugs and the most
      // frequent events, so a random draw almost always has enough samples.
      const [drugs, features] = await Promise.all([
        surpriseCatalog("/api/drugs", new URLSearchParams({
          project: drug_project, metric, sort: "prevalence", limit: SURPRISE_CANDIDATES
        })),
        surpriseCatalog("/api/features", new URLSearchParams({
          project: omic_project, type: feature_type, metric, limit: SURPRISE_CANDIDATES,
          ...(isEventType(feature_type) ? { sort: "prevalence" } : {})
        }))
      ]);
      const drug = pickOne((drugs.drugs || []).map(item => item.drug));
      const feature = pickOne(features.features || []);
      if (!drug || !feature) throw new Error("the drawn datasets list no candidates");
      const data = await post("/api/pair", {
        project: drug_project, omic_project, drug, feature,
        feature_type, metric, tumor_type: "all",
        // The hero card is a white plate, so the figure is rendered for that
        // surface: transparent background, dark marks, the card's own layout
        // (no panel border, no ticks, no in-figure title). A plain analysis
        // figure would carry a title and a border the card does not have.
        surface: "card"
      });
      // A card needs a readable shape: six dots in one group or an AUC
      // pinned at 1.0 draws as an empty panel. Keep the last draw so the
      // user always gets something if every attempt is flat.
      if (!surpriseDrawReadable(pair, data)) {
        if (!fallback) fallback = { pair, drug, feature, data };
        continue;
      }
      showSurprise(pair, drug, feature, data);
      setStatus("hero-status", "");
      return;
    } catch (error) {
      if (attempt === SURPRISE_ATTEMPTS) {
        setStatus("hero-status", `Could not draw a random pair. ${error.message}`, true);
      }
    }
  }
  if (fallback) {
    showSurprise(fallback.pair, fallback.drug, fallback.feature, fallback.data);
    setStatus("hero-status", "");
    return;
  }
  surpriseRolling = false;
  setHeroBusy(false);
}

// Does this draw carry enough variation to read as a card? The two hero
// templates both rely on shape: an event group needs more than a handful
// of dots, and a continuous pair needs spread on the response axis.
function surpriseDrawReadable(pair, data) {
  const key = Object.keys(data.pairs || {})[0];
  const block = key ? data.pairs[key] : null;
  const row = (data.data || [])[0] || {};
  if (isEventType(pair.feature_type)) {
    return (row.n_event ?? 0) >= 10;
  }
  const values = (block && block.drug || [])
    .filter(value => typeof value === "number" && Number.isFinite(value))
    .sort((a, b) => a - b);
  if (values.length < 20) return false;
  const at = fraction => values[Math.round(fraction * (values.length - 1))];
  const distinct = new Set(values.map(value => value.toFixed(2))).size;
  return distinct >= 6 && at(0.75) - at(0.25) >= 0.03;
}

function showSurprise(pair, drug, feature, data) {
  const row = (data.data || [])[0] || {};
  const event = isEventType(pair.feature_type);
  const stat = event
    ? `${fmt(row.n_event)} recorded vs ${fmt(row.n_no_event)} not · Wilcoxon p = ${fmt(row.p)}`
    : `${fmt(row.n)} matched samples · Spearman rho = ${fmt(row.effect, 4)} (p = ${fmt(row.p)})`;
  el("hero-kicker").textContent =
    `${projectLabel(pair.drug_project)} · ${metricLabel(pair.metric)} × ${projectLabel(pair.omic_project)} · ${featureLabel(pair.feature_type)}`;
  el("hero-title").textContent = `${drug} and ${feature}`;
  el("hero-note").textContent = stat;
  const image = el("hero-image");
  image.src = `data:image/png;base64,${data.plots.scatter}`;
  image.alt = `${drug} versus ${feature} in ${projectLabel(pair.drug_project)}: ${stat}`;
  el("hero-open").hidden = false;
  surprisePair = pair;
  surpriseDrug = drug;
  surpriseFeature = feature;
  setHeroBusy(false);
  // Warm the next draw while the user is looking at this card, so a second
  // click does not pay the catalog round trips either.
  surpriseNext = null;
  if (typeof requestIdleCallback === "function") {
    requestIdleCallback(warmSurprise, { timeout: 1200 });
  } else {
    setTimeout(warmSurprise, 200);
  }
}

// Minimum matched samples per dataset, as the user set it (3 by default).
// Spearman needs three points; a smaller value is not accepted by the inputs.
function minSamples(input) {
  const value = Number(input.value);
  return Number.isFinite(value) && value >= 3 ? Math.floor(value) : 3;
}

// The card's worked example, before any roll: the CCLE pair the figure was
// drawn from. The link opens it in Pair analysis, so the example is usable
// without rolling a new one first.
const HERO_EXAMPLE = {
  drug_project: "CCLE", metric: "auc", omic_project: "CCLE",
  feature_type: "mRNA", drug: "Paclitaxel", feature: "CACNA1H"
};

// Prefill the Single dataset form with the drawn combination and run the
// check, so the user lands on a ready-to-run form, not an empty one. The
// selects cascade (project → metric → type → omics), so each is set after
// the sync that fills its options.
async function openSurpriseInPair() {
  const pair = surprisePair || HERO_EXAMPLE;
  const drug = surprisePair ? surpriseDrug : HERO_EXAMPLE.drug;
  const feature = surprisePair ? surpriseFeature : HERO_EXAMPLE.feature;
  // A roll from the landing page arrives before the pair form has ever been
  // shown: its selects have no options yet, and assigning a value to a select
  // without a matching option is silently dropped. Fill the lists first.
  if (!pairsLoaded) await ensurePairFields().catch(() => {});
  if (!pairPanelPrimed) {
    pairPanelPrimed = true;
    syncPairFields();
  }
  const { drug_project, omic_project, metric, feature_type } = pair;
  modelSelect.value = "all";
  projectSelect.value = drug_project;
  omicSelect.value = AUTO_OMIC;
  typeSelect.value = "";
  metricSelect.value = "";
  syncPairFields();
  metricSelect.value = metric;
  syncPairFields();
  typeSelect.value = feature_type;
  syncPairFields();
  // The hero draws pathway candidates from the default collection; point the
  // form at that same collection instead of keeping a stale custom one, or
  // the drawn set would be validated against the wrong vocabulary.
  if (feature_type === "pathway") {
    await syncCollectionVisibility("pair", true);
    const registry = await loadGeneSets().catch(() => null);
    const select = el("pair-collection");
    if (select && registry?.default) select.value = registry.default;
  }
  omicSelect.value = omic_project;
  syncPairFields();
  pairDrug.value = drug;
  pairFeature.value = feature;
  checkPairSelection();
  location.hash = "pair";
  renderNavigation(true);
}

el("hero-surprise").addEventListener("click", rollSurprise);
// Hovering or tabbing to the button is the moment the user is likely to
// click, so draw the pair and fetch its catalogs then.
el("hero-surprise").addEventListener("pointerenter", () => warmSurprise(true));
el("hero-surprise").addEventListener("focus", () => warmSurprise(true));
el("hero-open").addEventListener("click", openSurpriseInPair);
// The card's own example is openable from the start; a roll replaces it.
el("hero-open").hidden = false;

// Single dataset screen ---------------------------------------------------
const batchDrug = el("batch-drug");
const batchFeature = el("batch-feature");
const batchDirection = el("batch-direction");

function batchDirectionValue() { return batchDirection.value; }

const searchBatchDrugs = (query, signal, limit) => searchFeatures(
  el("batch-project").value, "drug", el("batch-metric").value, query, signal, limit);
const searchBatchFeatures = (query, signal, limit) => searchFeatures(
  el("batch-omic-project").value, el("batch-ftype").value,
  el("batch-metric").value, query, signal, limit ?? suggestionLimit, null,
  el("batch-ftype").value === "pathway" ? currentCollection("batch") : null);
const closeBatchDrug = wireSuggestions(batchDrug, searchBatchDrugs, {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) => defaultDrugs(
    [el("batch-project").value], el("batch-metric").value, signal),
  empty: () => drugSearchHint(el("batch-project").value),
  browse: { label: "Browse all drugs", run: query => browseBatchDrugs(query) }
});
const closeBatchFeature = wireSuggestions(batchFeature, searchBatchFeatures, {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) => defaultFeatures(
    [el("batch-omic-project").value], el("batch-ftype").value,
    el("batch-metric").value, signal,
    el("batch-ftype").value === "pathway" ? currentCollection("batch") : null),
  empty: featureSearchHint,
  browse: { label: "Browse all features", run: query => browseBatchFeatures(query) }
});

function syncBatchAnchor() {
  const features = batchDirectionValue() === "features";
  for (const node of document.querySelectorAll("[data-batch-anchor]")) {
    node.hidden = (node.dataset.batchAnchor === "drug") !== features;
  }
  renderFeatureLimit("batch");
  refreshBatchAnchor(true);
}

let batchCheck;
// null = not checked yet (typing may still fix it), true/false = last verdict.
// Only a known miss disables the run button; a pending check does not, so a
// click is never swallowed between blur and validation.
let batchAnchorState = { value: null, ok: null, canonical: null };

// A dataset switch carries the anchor into a scope where it may not exist.
// Remember the last value that worked in each scope so returning to a dataset
// restores what the user had there, and pick a measured value on a first
// visit instead of dead-ending on a red warning. Typing by hand still gets
// the miss-and-suggest treatment: only cascades auto-pick.
const batchAnchorMemory = new Map();

function batchAnchorKey(features) {
  return features
    ? ["drug", el("batch-project").value, el("batch-metric").value].join("|")
    : ["feature", el("batch-omic-project").value, el("batch-ftype").value,
       currentCollection("batch")].join("|");
}

async function firstBatchAnchor(features, signal) {
  if (!features) {
    const list = await searchBatchFeatures("", signal, 1);
    return list[0] ?? null;
  }
  // The empty drug picker suggests the most-measured drugs; take its first
  // entry so an automatic pick matches what the picker would offer.
  const { values } = await defaultDrugs([el("batch-project").value],
    el("batch-metric").value, signal);
  return values[0] ?? null;
}

function batchFrame(features) {
  return features
    ? { dataset: projectLabel(el("batch-project").value),
        qualifier: metricLabel(el("batch-metric").value) }
    : { dataset: projectLabel(el("batch-omic-project").value),
        qualifier: featureLabel(el("batch-ftype").value) };
}

function batchAnchorNodes(features) {
  const side = features ? "drug" : "feature";
  return {
    input: features ? batchDrug : batchFeature,
    scope: el(`batch-${side}-scope`),
    warning: el(`batch-${side}-warning`),
    text: el(`batch-${side}-warning-text`),
    choices: el(`batch-${side}-choices`)
  };
}

function clearAnchorWarning(nodes) {
  nodes.warning.hidden = true;
  nodes.text.textContent = "";
  nodes.choices.replaceChildren();
}

// A miss is reported next to the field, with a few values the dataset does
// measure. A value the user typed is kept as typed — silently replacing it
// would make the result provenance a guess. Scope changes (dataset, metric,
// omics, feature type, collection) are allowed to pick a measured value
// instead; see refreshBatchAnchor(autoPick).
function showAnchorProblem(nodes, message, choices) {
  nodes.text.textContent = message;
  nodes.choices.replaceChildren(...choices.map(choice => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "anchor-choice";
    button.textContent = choice;
    button.setAttribute("aria-label", `Use ${choice}`);
    button.addEventListener("click", () => {
      nodes.input.value = choice;
      nodes.input.dispatchEvent(new Event("change", { bubbles: true }));
      nodes.input.focus();
    });
    return button;
  }));
  nodes.warning.hidden = false;
}

const listBatchAnchors = (features, signal) => features
  ? searchBatchDrugs("", signal, 6)
  : searchBatchFeatures("", signal, 6);

async function availableBatchAnchor(signal) {
  const features = batchDirectionValue() === "features";
  const value = (features ? batchDrug : batchFeature).value.trim();
  if (!value) return null;
  const results = await (features ? searchBatchDrugs(value, signal, 1)
    : searchBatchFeatures(value, signal, 1));
  return results[0]?.toLowerCase() === value.toLowerCase() ? results[0] : null;
}

async function checkBatchAnchor(features, signal, autoPick = false) {
  const nodes = batchAnchorNodes(features);
  const frame = batchFrame(features);
  const value = nodes.input.value.trim();
  if (batchAnchorState.ok === true && batchAnchorState.value === value) {
    return batchAnchorState.canonical;
  }
  const pick = async () => {
    const key = batchAnchorKey(features);
    const next = batchAnchorMemory.get(key) ?? await firstBatchAnchor(features, signal);
    if (!next) return null;
    nodes.input.value = next;
    batchAnchorState = { value: next, ok: true, canonical: next };
    batchAnchorMemory.set(key, next);
    clearAnchorWarning(nodes);
    return next;
  };
  if (!value) {
    if (autoPick) {
      const picked = await pick();
      if (picked) return picked;
    }
    batchAnchorState = { value: "", ok: false, canonical: null };
    showAnchorProblem(nodes,
      `Search for a ${features ? "drug" : "feature"} measured in ${frame.dataset}.`,
      await listBatchAnchors(features, signal));
    return null;
  }
  const available = await availableBatchAnchor(signal);
  if (available) {
    batchAnchorState = { value, ok: true, canonical: available };
    batchAnchorMemory.set(batchAnchorKey(features), available);
    clearAnchorWarning(nodes);
    return available;
  }
  if (autoPick) {
    const picked = await pick();
    if (picked) return picked;
  }
  batchAnchorState = { value, ok: false, canonical: null };
  showAnchorProblem(nodes,
    `${value} is not measured in ${frame.dataset} for ${frame.qualifier}. Try one of these:`,
    await listBatchAnchors(features, signal));
  return null;
}

async function refreshBatchAnchor(autoPick = false) {
  closeBatchDrug();
  closeBatchFeature();
  batchCheck?.abort();
  const controller = new AbortController();
  batchCheck = controller;
  batchAnalysis.invalidate();
  const features = batchDirectionValue() === "features";
  const nodes = batchAnchorNodes(features);
  const frame = batchFrame(features);
  const before = nodes.input.value.trim();
  nodes.scope.textContent = `${frame.dataset} · ${frame.qualifier}`;
  clearAnchorWarning(nodes);
  batchAnchorState = { value: null, ok: null, canonical: null };
  if (!el("batch-project").value || !el("batch-omic-project").value) {
    batchCheck = null;
    batchAnalysis.refresh();
    return;
  }
  if (!el("batch-ftype").value) {
    batchCheck = null;
    setStatus("batch-status", "No molecular feature type is available for this dataset.");
    batchAnalysis.refresh();
    return;
  }
  try {
    const anchor = await checkBatchAnchor(features, controller.signal, autoPick);
    if (!controller.signal.aborted && anchor) {
      const pair = screenPairs.find(entry =>
        entry.drug_project === el("batch-project").value &&
        entry.omic_project === el("batch-omic-project").value &&
        entry.metric === el("batch-metric").value &&
        entry.feature_type === el("batch-ftype").value);
      const switched = autoPick && anchor !== before
        ? ` Switched to ${anchor}, which ${frame.dataset} measures.` : "";
      setStatus("batch-status",
        `${fmt(pair?.n_matched ?? 0)} matched samples.${switched}`);
    }
  } catch (error) {
    if (!controller.signal.aborted) {
      setStatus("batch-status", `Could not check the anchor. ${error.message}`, true);
    }
  } finally {
    if (batchCheck === controller) {
      batchCheck = null;
      batchAnalysis.refresh();
    }
  }
}

batchDirection.addEventListener("change", syncBatchAnchor);
el("batch-project").addEventListener("change", () => {
  syncBatchFields();
  refreshBatchAnchor(true);
});
el("batch-omic-project").addEventListener("change", () => {
  syncBatchFields();
  featureScopeChanged("batch");
  refreshBatchAnchor(true);
});
el("batch-metric").addEventListener("change", () => {
  syncBatchFields();
  refreshBatchAnchor(true);
});
// Switching to pathway scores changes what the Feature field can hold: a
// pathway set is not a gene. Start the anchor empty, reveal the collection
// picker, and validate against that collection instead of carrying the old
// value over. The Pair and Cross panels behave the same way. A feature type
// is a vocabulary (a gene, a site, a fusion pair), so a drug screen never
// keeps the old name; it also never jumps to an unrelated one, which is what
// an automatic pick would do. The drug anchor is unaffected.
el("batch-ftype").addEventListener("change", async () => {
  batchFeature.value = "";
  syncSampleUnit("batch", el("batch-ftype").value, "");
  await syncCollectionVisibility("batch", el("batch-ftype").value === "pathway");
  featureScopeChanged("batch");
  refreshBatchAnchor(batchDirectionValue() === "features");
});
el("batch-collection").addEventListener("change", () => {
  batchFeature.value = "";
  featureScopeChanged("batch");
  refreshBatchAnchor(true);
});
for (const input of [batchDrug, batchFeature]) {
  input.addEventListener("input", () => {
    const value = input.value.trim();
    batchAnchorState = { value, ok: null, canonical: null };
    clearAnchorWarning(batchAnchorNodes(input === batchDrug));
  });
  // An arrow, not the function itself: the change event would arrive as the
  // autoPick argument and turn a typed value into an automatic pick.
  input.addEventListener("change", () => refreshBatchAnchor());
}

// What the reader asked the figure to annotate. It follows the panel across
// screens (a gene list is often the point of the comparison) and is sent with
// every request, so the figure, its CSV and the enrichment block always
// describe one screen.
const batchView = { labelTop: 5, labels: [] };

const batchAnalysis = wireAnalysis("batch", "Screening…", async (signal, report) => {
  const features = batchDirectionValue() === "features";
  report(features ? "Screening features…" : "Screening drugs…");
  const anchor = await checkBatchAnchor(features, signal);
  if (!anchor) throw new Error(features
    ? "Choose a drug this dataset measured — the field lists what it offers."
    : "Choose a feature this omics dataset measured — the field lists what it offers.");
  const maxRaw = el("batch-max").value.trim();
  const payload = {
    mode: "single",
    direction: features ? "features" : "drugs",
    drug_project: el("batch-project").value,
    omic_project: el("batch-omic-project").value,
    feature_type: el("batch-ftype").value,
    metric: el("batch-metric").value,
    // The screen tests every item; these cuts only shape the figure and the
    // hit counts, and the reader retunes them beside it.
    ...SCREEN_PLOT_DEFAULTS,
    label_top: batchView.labelTop,
    min_samples: minSamples(el("batch-min-samples")),
    // Every tested row travels with the answer: the table's search and its
    // CSV then cover the whole screen, not a preview of it.
    top_n: 0,
    // The figure's own table would repeat the rows `data` already carries
    // with the coordinates the volcano plots, so it is fetched when a
    // download needs it.
    plot_data: false,
    geneset_collection: el("batch-ftype").value === "pathway"
      ? currentCollection("batch") : undefined
  };
  if (batchView.labels.length) payload.labels = batchView.labels;
  if (features) payload.drug = anchor; else payload.feature = anchor;
  if (features && featureSetActive("batch")) {
    Object.assign(payload, featureScreenPayload("batch"));
  } else if (maxRaw) {
    payload.max_features = Number(maxRaw);
  }
  const data = significanceReply(await runTask("batch", payload, signal,
    state => setTaskStatus("batch-status", state)), payload);
  if (data.empty || data.stopped) {
    return { status: data.stop_reason || "Screen stopped before it finished.", content: "" };
  }
  const resultParams = (settings, extra = {}) => new URLSearchParams({
    use_q: settings.use_q, p_threshold: settings.p_threshold,
    effect_threshold: settings.effect_threshold, label_top: settings.label_top,
    labels: (settings.labels || []).join(","), ...extra
  });
  const event = isEventType(data.feature_type);
  // Echo the exact combination that ran: the anchor is the one value a reader
  // cannot recover from the table alone.
  const provenance =
    `<p class="note">Fixed ${features ? "drug" : "feature"} <strong>${esc(anchor)}</strong>` +
    ` · response ${esc(projectLabel(data.project))}, ${esc(metricLabel(data.metric))}` +
    ` · omics ${esc(projectLabel(data.omics_project))}, ${esc(featureLabel(data.feature_type))}</p>`;
  const unit = features ? "features" : "drugs";
  // An empty screen rarely means "nothing is significant": it means the anchor
  // or the table could not produce a test. Say which, with the counts the
  // engine already computed.
  const emptyReason = data.reason || `No ${unit} could be tested.`;
  const statusLine = state => {
    if (!state.n_features) return emptyReason;
    return `${fmt(state.n_significant)} of ${fmt(state.n_features)} ${unit} met both thresholds.`;
  };
  return {
    status: statusLine(data),
    content: provenance +
      (data.data.length ? "" : `<p class="note">${esc(emptyReason)}</p>`),
    // The figure, then the enrichment block, then the table: the enrichment
    // takes its input from this screen, and the table is where the reader
    // checks which rows that was.
    mount(result) {
      // The cuts beside the figure only move the hits, so a retune redraws
      // the figure and the table. The enrichment block is built once and
      // refreshed instead, so it keeps the collection, the ORA side and a
      // result that already ran.
      let state = data;
      let view = payload;
      let tableView = "all";
      const body = document.createElement("div");
      const tableHost = document.createElement("div");
      let enrich = null;
      const drawTable = () => {
        tableHost.replaceChildren();
        if (!state.data.length) return;
        tableHost.append(screenResultTable({
          rows: state.data,
          settings: view,
          view: tableView,
          columns: [
            { key: "feature_id", label: features ? "Feature" : "Drug" },
            { key: "effect_size", label: event ? "Cliff's delta" : "Spearman rho", digits: 4 },
            { key: "p_value", label: "p-value" },
            { key: "q_value", label: "q-value" },
            ...(event ? [
              { key: "n_event", label: "Recorded" },
              { key: "n_no_event", label: "No record" },
              { key: "n_excluded", label: "Excluded" }
            ] : [{ key: "n_samples", label: "Samples" }]),
            { key: "direction", label: "Direction" }
          ],
          label: "Batch screen results",
          filename: "DROMA_batch_results",
          searchKeys: ["feature_id"],
          onView: key => {
            tableView = key;
            drawTable();
          }
        }));
      };
      const draw = () => {
        body.replaceChildren();
        const unmatched = volcanoUnmatchedNote(state.labels_unmatched);
        if (unmatched) body.append(unmatched);
        showCrossPlots(body, state.plots,
          [["volcano", "Volcano", `Volcano plot of effect size and −log₁₀(${view.use_q ? "q" : "p"})`]],
          { figure: {
            name: "DROMA_batch",
            data: state.plot_data,
            dataRequest: () => api(`/api/tasks/${encodeURIComponent(data.task_id)}/result?${resultParams(view, { plot_data: 1 })}`)
              .then(reply => reply.plot_data),
            file: format => api(`/api/tasks/${encodeURIComponent(data.task_id)}/result?${resultParams(view, { format })}`)
              .then(reply => reply.plots)
          } });
        if (!enrich) {
          enrich = enrichBlock(view, state);
        } else {
          enrich.refresh(view, state);
        }
        if (enrich) body.append(enrich.node);
        body.append(tableHost);
        drawTable();
      };
      if (data.n_features) result.append(volcanoSettings(payload, async (values, signal) => {
        const settings = { ...payload, ...values };
        const next = significanceReply(await api(`/api/tasks/${encodeURIComponent(data.task_id)}/result?${resultParams(settings)}`, { signal }), settings);
        signal.throwIfAborted();
        if (!body.isConnected) return;
        view = settings;
        state = { ...state, ...next };
        syncLabelSettings(settings, batchView);
        draw();
        setStatus("batch-status", statusLine(state));
      }, event));
      result.append(body);
      draw();
    }
  };
}, () => Boolean(el("batch-project").value &&
  el("batch-omic-project").value && el("batch-ftype").value &&
  batchAnchorState.ok !== false &&
  (batchDirectionValue() === "features" ? batchDrug : batchFeature).value.trim()),
  false, {
    stopLabel: "Stop screening",
    settings: () => {
      const features = batchDirectionValue() === "features";
      const rows = [
        ["Screen", features ? "Features of one drug" : "Drugs of one feature"],
        ["Drug response dataset", projectLabel(el("batch-project").value)],
        ["Omic dataset", projectLabel(el("batch-omic-project").value)],
        ["Drug sensitivity metric", metricLabel(el("batch-metric").value)],
        ["Feature type", featureLabel(el("batch-ftype").value)],
        [features ? "Fixed drug" : "Fixed feature",
          (features ? batchDrug : batchFeature).value.trim()],
        ["Minimum samples", minSamples(el("batch-min-samples"))],
        screenLimitSetting("batch")
      ];
      if (el("batch-ftype").value === "pathway") {
        rows.push(["Pathway collection", collectionLabel(currentCollection("batch"))]);
      }
      return rows;
    }
  });

// A result computed under another minimum-sample threshold is not silently
// trusted: the panel that sends the threshold marks the old result instead.
function watchMinSamples(input, onChange) {
  for (const type of ["input", "change"]) input.addEventListener(type, onChange);
}
watchMinSamples(el("batch-min-samples"), () => batchAnalysis.invalidate());

// Advanced multi-dataset screen -------------------------------------------
const batchAdv = {
  direction: el("batch-adv-direction"),
  drug: el("batch-adv-drug"),
  feature: el("batch-adv-feature"),
  metric: el("batch-adv-metric"),
  ftype: el("batch-adv-ftype"),
  sides: ["drug", "omic"],
  drugSet: new Set(),
  omicSet: new Set(),
  available: []
};

function batchAdvFeatures() { return batchAdv.direction.value === "features"; }

function syncBatchAdvAnchor() {
  const features = batchAdvFeatures();
  for (const node of document.querySelectorAll("[data-batch-adv-anchor]")) {
    node.hidden = (node.dataset.batchAdvAnchor === "drug") !== features;
  }
  renderFeatureLimit("batch-adv");
  batchAdvAnalysis.invalidate();
  refreshBatchAdvAnchor(true);
  refreshBatchAdvStatus();
}

async function searchBatchAdvAnchor(query, signal) {
  const features = batchAdvFeatures();
  const type = features ? "drug" : batchAdv.ftype.value;
  const collection = type === "pathway" ? currentCollection("batch-adv") : null;
  const selected = features ? batchAdv.drugSet : batchAdv.omicSet;
  const projects = [...selected];
  if (!projects.length) return [];
  const values = await Promise.all(projects.map(project =>
    searchFeatures(project, type, batchAdv.metric.value, query, signal,
      suggestionLimit, null, collection)));
  const term = query.toLowerCase();
  const rank = value => value === query ? 0 : value.toLowerCase() === term ? 1
    : value.toLowerCase().startsWith(term) ? 2 : 3;
  return [...new Set(values.flat())]
    .sort((a, b) => rank(a) - rank(b) || a.localeCompare(b))
    .slice(0, suggestionLimit);
}

const closeAdvDrug = wireSuggestions(batchAdv.drug, (q, s) => searchBatchAdvAnchor(q, s), {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) =>
    defaultDrugs([...batchAdv.drugSet], batchAdv.metric.value, signal),
  empty: "Type a drug name to search the selected datasets.",
  blocked: () => batchAdv.drugSet.size ? "" : "Select at least one drug response dataset.",
  browse: { label: "Browse all drugs", run: query => browseBatchAdvDrugs(query) }
});
const closeAdvFeature = wireSuggestions(batchAdv.feature, (q, s) => searchBatchAdvAnchor(q, s), {
  limit: suggestionLimit,
  defaultSearch: (_query, signal) => defaultFeatures(
    [...batchAdv.omicSet], batchAdv.ftype.value, batchAdv.metric.value, signal,
    batchAdv.ftype.value === "pathway" ? currentCollection("batch-adv") : null),
  empty: featureSearchHint,
  blocked: () => batchAdv.omicSet.size ? "" : "Select at least one omics dataset.",
  browse: { label: "Browse all features", run: query => browseBatchAdvFeatures(query) }
});

function countBatchAdvPairs() {
  return batchAdv.available.filter(pair =>
    batchAdv.drugSet.has(pair.drug_project) && batchAdv.omicSet.has(pair.omic_project)).length;
}

function refreshBatchAdvStatus() {
  // Dataset chips are buttons, not inputs, so the form events never see a
  // toggle; the Analysis layer is told here instead.
  batchAdvAnalysis.invalidate();
  const total = batchAdv.drugSet.size * batchAdv.omicSet.size;
  const matched = countBatchAdvPairs();
  // The run button also needs an anchor; changing the feature type clears the
  // feature field, and an empty status left the reader with a disabled button
  // and no reason for it.
  const features = batchAdvFeatures();
  const anchor = (features ? batchAdv.drug : batchAdv.feature).value.trim();
  let message = "Select at least one dataset on each side.";
  if (total && !matched) {
    message = "The selected datasets share no screenable combination for the current metric and feature type.";
  } else if (total && !anchor) {
    message = features
      ? "Choose a drug to screen the features against."
      : "Choose a feature to screen the drugs against.";
  } else if (total) {
    message = "";
  }
  setStatus("batch-adv-status", message);
}

function renderBatchAdvChips(side) {
  const set = side === "drug" ? batchAdv.drugSet : batchAdv.omicSet;
  const values = pairChoices(batchAdv.available, `${side}_project`);
  el(`batch-adv-${side}-chips`).replaceChildren(...values.map(name => {
    const chip = document.createElement("button");
    chip.type = "button";
    chip.className = "chip";
    chip.setAttribute("aria-label", name);
    chip.setAttribute("aria-pressed", String(set.has(name)));
    chip.textContent = projectLabel(name);
    chip.addEventListener("click", () => {
      if (set.has(name)) set.delete(name); else set.add(name);
      chip.setAttribute("aria-pressed", String(set.has(name)));
      refreshBatchAdvDatasets();
    });
    return chip;
  }));
}

function refreshBatchAdvDatasets(refill = true) {
  closeAdvDrug();
  closeAdvFeature();
  for (const side of batchAdv.sides) {
    const toggle = el(`batch-adv-${side}-toggle`);
    const count = pairChoices(batchAdv.available, `${side}_project`).length;
    toggle.disabled = !count;
    const set = side === "drug" ? batchAdv.drugSet : batchAdv.omicSet;
    toggle.textContent = set.size === count ? "Clear all" : "Select all";
  }
  el("batch-adv-dataset-count").textContent =
    `${fmt(batchAdv.drugSet.size)} drug · ${fmt(batchAdv.omicSet.size)} omics` +
    ` · ${metricLabel(batchAdv.metric.value)}`;
  refreshBatchAdvAnchor(refill);
  refreshBatchAdvStatus();
  syncCollectionVisibility("batch-adv", batchAdv.ftype.value === "pathway");
  featureScopeChanged("batch-adv");
}

// The anchor is a single value applied to every selected dataset, but the
// datasets do not share their drug panel or feature set: Paclitaxel is in 13
// of the 16 response datasets, while the eight CMP organoid inhibitors only
// exist in CMP (PDO). A dataset without the anchor makes that combination
// fail, so report the coverage up front and fall back to a value that exists.
async function anchorCoverage(value, type, projects, metric) {
  const collection = type === "pathway" ? currentCollection("batch-adv") : null;
  const hits = await Promise.all(projects.map(project =>
    searchFeatures(project, type, metric, value, undefined, 1, null, collection)));
  return hits.filter(list =>
    list.some(item => item.toLowerCase() === value.toLowerCase())).length;
}

async function firstAvailableAnchor(type, projects, metric) {
  const collection = type === "pathway" ? currentCollection("batch-adv") : null;
  const hits = await Promise.all(projects.map(project =>
    searchFeatures(project, type, metric, "", undefined, 1, null, collection)));
  return hits.flat().sort((a, b) => a.localeCompare(b))[0] ?? null;
}

// A note is written by whichever call finishes last, so the calls are
// numbered per note: a slow one must not overwrite the text of a newer one,
// and the note is replaced in one go so two calls cannot both leave a
// button in it.
const anchorNoteSeq = new WeakMap();

async function refreshAnchorNote(input, note, type, projects, metric, refill = false) {
  if (!note) return;
  const seq = (anchorNoteSeq.get(note) ?? 0) + 1;
  anchorNoteSeq.set(note, seq);
  const stale = () => anchorNoteSeq.get(note) !== seq;
  const value = input.value.trim();
  if (!projects.length) { note.replaceChildren(); return; }
  if (!value) {
    note.replaceChildren();
    if (!refill) return;
    // An empty field may take a value the selection measures: this is a
    // default, not a replacement of something the reader wrote.
    const fallback = await firstAvailableAnchor(type, projects, metric);
    if (stale()) return;
    if (fallback) {
      input.value = fallback;
      input.dispatchEvent(new Event("input", { bubbles: true }));
      input.dispatchEvent(new Event("change", { bubbles: true }));
    }
    return;
  }
  try {
    const found = await anchorCoverage(value, type, projects, metric);
    if (stale()) return;
    // the user may have typed while the queries were in flight
    if (input.value.trim() !== value) return;
    if (found === projects.length) {
      note.textContent = `In all ${fmt(projects.length)} selected datasets.`;
      return;
    }
    if (found > 0) {
      note.textContent = `In ${fmt(found)} of ${fmt(projects.length)} selected datasets.`;
      return;
    }
    // Not measured in the selection. Keep what the reader wrote and offer a
    // value the selection does measure: replacing it silently would make the
    // result's provenance a guess.
    const nodes = [document.createTextNode("Not measured in the selected datasets. ")];
    const fallback = await firstAvailableAnchor(type, projects, metric);
    if (stale()) return;
    if (fallback) {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "text-button";
      button.textContent = `Use ${fallback} instead`;
      button.addEventListener("click", () => {
        input.value = fallback;
        input.dispatchEvent(new Event("input", { bubbles: true }));
        input.dispatchEvent(new Event("change", { bubbles: true }));
        input.focus();
      });
      nodes.push(button);
    }
    note.replaceChildren(...nodes);
  } catch (error) {
    if (!stale()) note.replaceChildren();
  }
}

function refreshBatchAdvAnchor(refill = false) {
  const features = batchAdvFeatures();
  return refreshAnchorNote(
    features ? batchAdv.drug : batchAdv.feature,
    el(features ? "batch-adv-drug-note" : "batch-adv-feature-note"),
    features ? "drug" : batchAdv.ftype.value,
    features ? [...batchAdv.drugSet] : [...batchAdv.omicSet],
    batchAdv.metric.value, refill);
}

function refreshCrossAnchor(refill = false) {
  const metric = crossMetric.value;
  return Promise.all([
    refreshAnchorNote(crossDrug, el("cross-drug-note"), "drug",
      [...crossState.drug], metric, refill),
    refreshAnchorNote(crossFeature, el("cross-feature-note"), crossType.value,
      [...crossState.omic], metric, refill)
  ]);
}

// Changing the metric or feature type changes which datasets can take part.
// Carry the user's selection over instead of resetting it: keep the names that
// survive, fall back to all when none survive, and keep an explicit empty
// selection empty. The Cross panel already behaves this way.
function syncBatchAdvChips(pairs, refill = true) {
  const previousPairs = batchAdv.available;
  batchAdv.available = pairs;
  for (const side of batchAdv.sides) {
    const key = `${side}_project`;
    const names = pairChoices(pairs, key);
    const set = side === "drug" ? batchAdv.drugSet : batchAdv.omicSet;
    const allSelected = pairChoices(previousPairs, key).every(name => set.has(name));
    const stillSelected = names.filter(name => set.has(name));
    const next = allSelected || (set.size && !stillSelected.length) ? names : stillSelected;
    set.clear();
    for (const name of next) set.add(name);
    renderBatchAdvChips(side);
  }
  refreshBatchAdvDatasets(refill);
}

function syncBatchAdvFields(refill = true) {
  const previousType = batchAdv.ftype.value;
  const pairs = screenPairs;
  const metric = batchAdv.metric.value || "auc";
  const withMetric = pairs.filter(pair => pair.metric === metric);
  const types = sortFeatureTypes(pairChoices(withMetric, "feature_type"));
  const type = types.includes(previousType) ? previousType : (types[0] ?? "mRNA");
  fillSelect(batchAdv.ftype, types, type, featureLabel);
  fillSelect(batchAdv.metric, pairChoices(pairs, "metric"), metric, metricLabel);
  if (previousType && previousType !== batchAdv.ftype.value) batchAdv.feature.value = "";
  const eligible = withMetric.filter(pair => pair.feature_type === batchAdv.ftype.value);
  syncBatchAdvChips(eligible, refill);
  syncSampleUnit("batch-adv", batchAdv.ftype.value);
}

batchAdv.direction.addEventListener("change", syncBatchAdvAnchor);
batchAdv.metric.addEventListener("change", syncBatchAdvFields);
batchAdv.ftype.addEventListener("change", () => {
  batchAdv.feature.value = "";
  // Do not refill the anchor: the new type is a different vocabulary, and an
  // automatic pick would silently substitute a name the reader never chose.
  syncBatchAdvFields(false);
  featureScopeChanged("batch-adv");
});
el("batch-adv-collection").addEventListener("change", () => {
  batchAdv.feature.value = "";
  featureScopeChanged("batch-adv");
  refreshBatchAdvAnchor(true);
});
for (const input of [batchAdv.drug, batchAdv.feature]) {
  input.addEventListener("change", () => batchAdvAnalysis.refresh());
}
let batchAdvAnchorTimer;
for (const input of [batchAdv.drug, batchAdv.feature]) {
  input.addEventListener("input", () => {
    clearTimeout(batchAdvAnchorTimer);
    batchAdvAnchorTimer = setTimeout(() => refreshBatchAdvAnchor(), 250);
  });
}
for (const side of batchAdv.sides) {
  el(`batch-adv-${side}-toggle`).addEventListener("click", () => {
    const names = pairChoices(batchAdv.available, `${side}_project`);
    const set = side === "drug" ? batchAdv.drugSet : batchAdv.omicSet;
    const all = set.size === names.length;
    set.clear();
    if (!all) for (const name of names) set.add(name);
    renderBatchAdvChips(side);
    refreshBatchAdvDatasets();
  });
}

// What the reader asked the pooled figure to annotate; see batchView.
const batchAdvView = { labelTop: 5, labels: [] };

const batchAdvAnalysis = wireAnalysis("batch-adv", "Starting the screen…", async signal => {
  const features = batchAdvFeatures();
  const anchor = (features ? batchAdv.drug : batchAdv.feature).value.trim();
  const maxRaw = el("batch-adv-max").value.trim();
  const payload = {
    mode: "advanced",
    direction: features ? "features" : "drugs",
    drug_projects: [...batchAdv.drugSet],
    omic_projects: [...batchAdv.omicSet],
    feature_type: batchAdv.ftype.value,
    metric: batchAdv.metric.value,
    // The screen tests every item; these cuts only shape the pooled figure
    // and the hit counts, and the reader retunes them beside it.
    ...SCREEN_PLOT_DEFAULTS,
    label_top: batchAdvView.labelTop,
    min_samples: minSamples(el("batch-adv-min-samples")),
    dedup: dedupEnabled("batch-adv-dedup"),
    // Every pooled row travels with the answer: the table's search and its
    // CSV then cover the whole screen, not a preview of it.
    top_n: 0,
    plot_data: false,
    geneset_collection: batchAdv.ftype.value === "pathway"
      ? currentCollection("batch-adv") : undefined
  };
  if (features) payload.drug = anchor; else payload.feature = anchor;
  if (batchAdvView.labels.length) payload.labels = batchAdvView.labels;
  if (features && featureSetActive("batch-adv")) {
    Object.assign(payload, featureScreenPayload("batch-adv"));
  } else if (maxRaw) {
    payload.max_features = Number(maxRaw);
  }
  const data = significanceReply(await runTask("advanced", payload, signal,
    state => setTaskStatus("batch-adv-status", state)), payload);
  if (data.empty) {
    return { status: data.stop_reason || "Stopped before any dataset combination was computed.", content: "" };
  }
  const event = isEventType(data.feature_type);
  const unit = features ? "features" : "drugs";
  const statusLine = state => {
    // An item that only one combination could test is not ranked against the
    // pooled estimates; it is counted here, so nothing is silently dropped.
    const singles = state.n_single
      ? ` ${fmt(state.n_single)} ${state.n_single === 1 ? unit.replace(/s$/, "") : unit} could only be tested in one dataset combination and ${state.n_single === 1 ? "is" : "are"} not pooled.`
      : "";
    if (!state.n_features) {
      return state.n_single
        ? `No ${unit} were measured in two datasets.${singles}`
        : `No ${unit} could be pooled. See the skipped combinations below.`;
    }
    return `${fmt(state.n_significant)} of ${fmt(state.n_features)} ${unit} met both thresholds across ${fmt(state.n_combinations)} dataset combinations.` +
      singles +
      (state.stopped
         ? ` ${state.stop_reason || "Stopped"} after ${fmt(state.n_combinations)} of ${fmt(state.n_combinations + state.n_pending)} dataset combinations; these pooled numbers are not a whole screen.`
        : "") +
      (state.overlap?.length
        ? ` ${fmt(state.overlap.length)} dataset pair(s) shared response samples; ${state.dedup === false
            ? "every combination was pooled, so the pooled CI and p-value are nominal."
            : "one study per shared sample set was pooled."}`
        : "");
  };

  const paramsFor = (settings, extra) => {
    const params = new URLSearchParams({
      use_q: settings.use_q,
      p_threshold: settings.p_threshold,
      effect_threshold: settings.effect_threshold,
      label_top: settings.label_top,
      ...extra
    });
    if (settings.labels?.length) params.set("labels", settings.labels.join(","));
    return params;
  };
  const getResult = async (settings, extra, signal) => {
    const reply = data.task_id
      ? await api(`/api/tasks/${encodeURIComponent(data.task_id)}/result?${paramsFor(settings, extra)}`, { signal })
      : await post("/api/batch_advanced", { ...settings, ...extra }, signal);
    return significanceReply(reply, settings);
  };

  return {
    status: statusLine(data),
    content: (data.data.length
      ? `<p class="result-counts"><span>${fmt(data.n_features)} ${unit} pooled · one row per ${features ? "feature" : "drug"}</span></p>`
      : (data.n_single
        ? `<p class="note">No ${unit} were measured in two datasets. The table below holds the ones only a single dataset could test.</p>`
        : `<p class="note">No ${unit} could be pooled. See skip reasons below.</p>`)),
    // The figure, then the enrichment block, then the table: the enrichment
    // takes its input from this screen, and the table is where the reader
    // checks which rows that was.
    mount(result) {
      // The cuts beside the figure only move the hits, so a retune redraws
      // the figure and the table. The enrichment block is built once and
      // refreshed instead, so it keeps the collection, the ORA side and a
      // result that already ran.
      let state = data;
      let view = payload;
      let tableView = "all";
      const body = document.createElement("div");
      const tableHost = document.createElement("div");
      let enrich = null;
      const percent = value => Number.isFinite(value) ? `${Math.round(value * 100)}%` : "–";
      // The pooled estimates are the result. An item that only one dataset
      // could test is not ranked against them, so it is not in the same
      // table; a screen that pooled nothing at all shows those rows instead,
      // or the result would look empty.
      const drawTable = () => {
        tableHost.replaceChildren();
        const pooled = state.data || [];
        const single = state.single || [];
        const rows = pooled.length ? pooled : single;
        if (!rows.length) return;
        const columns = pooled.length ? [
          { key: "feature_id", label: features ? "Feature" : "Drug" },
          { key: "effect_size", label: event ? "Pooled Cliff's delta" : "Pooled rho", digits: 4 },
          { key: "ci_lower", label: "95% CI", format: (value, row) =>
            `${fmt(value, 3)} to ${fmt(row.ci_upper, 3)}` },
          { key: "p_value", label: "p-value" },
          { key: "q_value", label: "q-value" },
          { key: "n_datasets", label: "Combinations" },
          { key: "i2", label: "I²", format: percent }
        ] : [
          { key: "feature_id", label: features ? "Feature" : "Drug" },
          { key: "study", label: "Dataset combination" },
          { key: "effect_size", label: event ? "Cliff's delta" : "Spearman rho", digits: 4 },
          { key: "p_value", label: "p-value" },
          { key: "q_value", label: "q-value" },
          ...(event ? [
            { key: "n_event", label: "Recorded" },
            { key: "n_no_event", label: "No record" },
            { key: "n_excluded", label: "Excluded" }
          ] : [{ key: "n_samples", label: "Samples" }])
        ];
        tableHost.append(screenResultTable({
          rows,
          settings: view,
          view: tableView,
          columns,
          label: pooled.length ? "Pooled results" : "One-combination results",
          filename: pooled.length
            ? "DROMA_batch_advanced_results"
            : "DROMA_batch_advanced_single",
          searchKeys: pooled.length ? ["feature_id"] : ["feature_id", "study"],
          rowAction: {
            header: "Pair analysis",
            label: "Inspect →",
            onClick: hit => openAdvancedHitInCross(payload, hit, features)
          },
          onView: key => {
            tableView = key;
            drawTable();
          }
        }));
      };
      const draw = () => {
        body.replaceChildren();
        const unmatched = volcanoUnmatchedNote(state.labels_unmatched);
        if (unmatched) body.append(unmatched);
        showCrossPlots(body, state.plots,
          [["volcano", "Volcano", `Volcano plot of pooled effect size and −log₁₀(${view.use_q ? "q" : "p"})`]],
          { figure: {
            name: "DROMA_batch_advanced",
            data: state.plot_data,
            dataRequest: () => getResult(view, { plot_data: true }).then(reply => reply.plot_data),
            file: format => getResult(view, { format }).then(reply => reply.plots)
          } });
        if (!enrich) {
          enrich = enrichBlock(view, state);
        } else {
          enrich.refresh(view, state);
        }
        if (enrich) body.append(enrich.node);
        body.append(tableHost);
        drawTable();
        if (state.summary?.length) body.append(pagedDetails(state.summary, [
          { key: "drug_project", label: "Drug dataset", format: projectCell },
          { key: "omics_project", label: "Omics dataset", format: projectCell },
          { key: "n_features", label: `Screened ${unit}` },
          { key: "n_significant", label: "Raw p ≤ 0.05" }
        ], "Datasets screened", 10, "DROMA_batch_advanced_datasets", null, {
          search: {
            keys: ["drug_project", "omics_project"],
            placeholder: "Search dataset"
          }
        }));
        if (state.skipped?.length) body.append(pagedDetails(state.skipped, [
          { key: "drug_project", label: "Drug dataset", format: projectCell },
          { key: "omics_project", label: "Omics dataset", format: projectCell },
          { key: "reason", label: "Reason" }
        ], "Skipped combinations", 10, "DROMA_batch_advanced_skipped", null, {
          search: {
            keys: ["drug_project", "omics_project", "reason"],
            placeholder: "Search dataset or reason"
          }
        }));
      };
      if (data.n_features) result.append(volcanoSettings(payload, async (values, signal) => {
        const settings = { ...payload, ...values };
        const next = await getResult(settings, { format: "png" }, signal);
        signal.throwIfAborted();
        if (!body.isConnected) return;
        view = settings;
        state = { ...data, ...next };
        syncLabelSettings(settings, batchAdvView);
        draw();
        setStatus("batch-adv-status", statusLine(state));
      }, event));
      result.append(body);
      draw();
    }
  };
}, () => Boolean(batchAdv.drugSet.size && batchAdv.omicSet.size &&
  (batchAdvFeatures() ? batchAdv.drug : batchAdv.feature).value.trim()),
  false, {
    stopLabel: "Stop screening",
    // The chips are buttons, so their toggles call `invalidate` explicitly;
    // everything else here is a form control and arrives on its own.
    settings: () => {
      const features = batchAdvFeatures();
      const rows = [
        ["Screen", features ? "Features of one drug" : "Drugs of one feature"],
        ["Drug response datasets", [...batchAdv.drugSet].sort().map(projectLabel).join(", ")],
        ["Omic datasets", [...batchAdv.omicSet].sort().map(projectLabel).join(", ")],
        ["Feature type", featureLabel(batchAdv.ftype.value)],
        ["Drug sensitivity metric", metricLabel(batchAdv.metric.value)],
        [features ? "Fixed drug" : "Fixed feature",
          (features ? batchAdv.drug : batchAdv.feature).value.trim()],
        ["Minimum samples", minSamples(el("batch-adv-min-samples"))],
        ["Pool each response dataset once", dedupEnabled("batch-adv-dedup") ? "Yes" : "No"],
        screenLimitSetting("batch-adv")
      ];
      if (batchAdv.ftype.value === "pathway") {
        rows.push(["Pathway collection", collectionLabel(currentCollection("batch-adv"))]);
      }
      return rows;
    }
  });

watchMinSamples(el("batch-adv-min-samples"), () => batchAdvAnalysis.invalidate());
el("batch-adv-dedup").addEventListener("change", () => {
  dedupNote("batch-adv-dedup");
  batchAdvAnalysis.invalidate();
});

// ---- Feature lists for the batch screens ---------------------------------
//
// "Feature limit" has two modes: the number caps a screen to its first N
// rows, while an explicit list screens exactly the names the user picked.
// The list is checked against the datasets the screen will read before it is
// used, so a misspelt or lower-case symbol is resolved (or reported) instead
// of silently missing from the result.

const featureLimitInputs = { batch: "batch-max", "batch-adv": "batch-adv-max" };
const featureChooseButtons = {
  batch: "batch-choose-features",
  "batch-adv": "batch-adv-choose-features"
};
const featureClearButtons = {
  batch: "batch-clear-features",
  "batch-adv": "batch-adv-clear-features"
};
const featureLimitNotes = {
  batch: "batch-limit-note",
  "batch-adv": "batch-adv-limit-note"
};
const featureLimitLabels = {
  batch: "batch-max-label",
  "batch-adv": "batch-adv-max-label"
};
const featureSetStates = new Map();
const FEATURE_SEARCH_HINT =
  "Type a name to search, or paste a list below. Click a result to add it.";

function featureSet(context) {
  if (!featureSetStates.has(context)) {
    featureSetStates.set(context, {
      names: [], match: null, dirty: false, controller: null, timer: null
    });
  }
  return featureSetStates.get(context);
}

function featureSetActive(context) {
  return featureSet(context).names.length > 0;
}

function featureDirection(context) {
  return context === "batch"
    ? batchDirectionValue() === "features"
    : batchAdvFeatures();
}

function featureScope(context) {
  if (context === "batch") {
    return {
      projects: [el("batch-omic-project").value].filter(Boolean),
      featureType: el("batch-ftype").value,
      collection: el("batch-ftype").value === "pathway" ? currentCollection("batch") : ""
    };
  }
  return {
    projects: [...batchAdv.omicSet],
    featureType: batchAdv.ftype.value,
    collection: batchAdv.ftype.value === "pathway" ? currentCollection("batch-adv") : ""
  };
}

// The applied list contains only the names that matched, so the verdict kept
// next to it must not still report the skipped names as "not measured".
function appliedFeatureMatch(match) {
  return {
    ...match,
    requested: match.matched.slice(),
    unmatched: [],
    names: (match.names || []).filter(item => item.matched)
  };
}

function featureScopeText(context, scope = featureScope(context)) {
  if (!scope.projects.length) return "Choose an omics dataset first.";
  const first = projectLabel(scope.projects[0]);
  return scope.projects.length > 1
    ? `Suggestions from ${first} · ${featureLabel(scope.featureType)} · checked against ${fmt(scope.projects.length)} datasets`
    : `${first} · ${featureLabel(scope.featureType)}`;
}

function parseFeatureNames(text) {
  return text.split(/[,;\s]+/).map(name => name.trim()).filter(Boolean);
}

// The payload carries the canonical ids from the last check; typed names are
// not sent, so a name the check could not resolve never reaches the screen.
function featureScreenPayload(context) {
  const state = featureSet(context);
  if (!state.names.length) return {};
  if (!state.match) {
    throw new Error(
      "The feature list has not been checked yet. Wait a moment, then run again.");
  }
  if (!state.match.matched.length) {
    throw new Error(
      "None of the selected features are measured in these datasets. Clear or change the list.");
  }
  return { features: state.match.matched };
}

function featureLimitText(context) {
  const state = featureSet(context);
  if (!featureSetActive(context)) {
    return context === "batch-adv"
      ? "Every shared feature is screened unless a number or a list is set."
      : "Every feature is screened unless a number or a list is set.";
  }
  if (!state.match || state.dirty) return "Checking names…";
  const matched = state.match.matched.length;
  const unmatched = state.match.unmatched.length;
  const skipped = unmatched ? ` · ${fmt(unmatched)} not measured` : "";
  let coverage = "";
  if (context === "batch-adv" && (state.match.datasets || []).length > 1) {
    const counts = state.match.datasets.map(item => item.n_matched);
    const min = Math.min(...counts);
    coverage = counts.every(count => count === matched)
      ? ` · in all ${fmt(counts.length)} datasets`
      : ` · only ${fmt(min)} in every dataset`;
  }
  return `${fmt(matched)} feature${matched === 1 ? "" : "s"} from the list${skipped}${coverage}`;
}

// The limit is one setting with two shapes: a number of rows, or an explicit
// list of feature names. Both use the control's own label so switching
// between them is still a change the note can name.
function screenLimitSetting(context) {
  const asFeatures = context === "batch"
    ? batchDirectionValue() === "features"
    : batchAdvFeatures();
  const label = el(featureLimitLabels[context]).textContent.trim() ||
    (asFeatures ? "Feature limit" : "Drug limit");
  if (asFeatures && featureSetActive(context)) {
    const names = featureSet(context).names;
    return [label, `${fmt(names.length)} selected: ${names.join(", ")}`];
  }
  const cap = el(featureLimitInputs[context]).value.trim();
  return [label, cap ? Number(cap) : "All"];
}

function renderFeatureLimit(context) {
  const shows = featureDirection(context);
  el(featureChooseButtons[context]).hidden = !shows;
  el(featureLimitLabels[context]).textContent = shows ? "Feature limit" : "Drug limit";
  const active = shows && featureSetActive(context);
  const numeric = el(featureLimitInputs[context]);
  numeric.disabled = active;
  numeric.placeholder = active ? "List selected" : "All features";
  if (active) numeric.value = "";
  el(featureClearButtons[context]).hidden = !active;
  el(featureChooseButtons[context]).textContent = active ? "Change…" : "Choose…";
  el(featureLimitNotes[context]).textContent = shows ? featureLimitText(context) : "";
  el(featureLimitNotes[context]).parentElement.hidden = !shows;
}

function renderFeatureSelected(context) {
  const state = featureSet(context);
  const info = new Map((state.match?.names || [])
    .map(item => [item.name.toLowerCase(), item]));
  const chips = state.names.map(name => {
    const verdict = info.get(name.toLowerCase());
    const button = document.createElement("button");
    button.type = "button";
    button.className = "chip feature-chip" +
      (verdict && !verdict.matched ? " is-unmatched" : "");
    button.setAttribute("aria-pressed", "true");
    button.title = verdict && !verdict.matched
      ? "Not measured in the selected dataset(s) — click to remove"
      : "Click to remove";
    button.textContent = verdict?.matched ? verdict.match : name;
    button.addEventListener("click", () => {
      removeFeatureNames(context, [name]);
    });
    return button;
  });
  el("feature-dialog-selected").replaceChildren(...chips);
  const unmatched = state.match?.unmatched || [];
  el("feature-dialog-drop-unmatched").hidden = !unmatched.length;
}

function renderFeatureCheck(context) {
  const state = featureSet(context);
  const check = el("feature-dialog-check");
  if (!state.names.length) {
    check.textContent = "No names selected yet.";
    check.classList.remove("error");
  } else if (!state.match || state.dirty) {
    check.textContent = "Checking names…";
    check.classList.remove("error");
  } else {
    const match = state.match;
    let text = `${fmt(match.matched.length)} of ${fmt(match.requested.length)} names measured`;
    if (match.unmatched.length) {
      const shown = match.unmatched.slice(0, 6).join(", ");
      text += ` · not measured: ${shown}` +
        (match.unmatched.length > 6 ? ", …" : "");
    }
    check.textContent = text;
    check.classList.toggle("error", Boolean(match.unmatched.length));
  }
  const use = el("feature-dialog-use");
  const usable = state.match && !state.dirty ? state.match.matched.length : 0;
  const skipped = state.match && !state.dirty ? state.match.unmatched.length : 0;
  use.textContent = usable
    ? `Use ${fmt(usable)} matched${skipped ? ` (skip ${fmt(skipped)})` : ""}`
    : "Use features";
  use.disabled = !state.names.length;
}

function renderFeature(context) {
  renderFeatureLimit(context);
  if (!el("feature-dialog").open || featureDialogContext !== context) return;
  renderFeatureSelected(context);
  renderFeatureCheck(context);
}

async function checkFeatureSet(context) {
  const state = featureSet(context);
  const scope = featureScope(context);
  state.controller?.abort();
  if (!state.names.length || !scope.projects.length || !scope.featureType) {
    state.match = null;
    state.dirty = false;
    renderFeature(context);
    return null;
  }
  const controller = new AbortController();
  state.controller = controller;
  state.dirty = true;
  renderFeature(context);
  try {
    if (el("feature-dialog").open && featureDialogContext === context) {
      setStatus("feature-dialog-status", "");
    }
    const data = await post("/api/feature_match", {
      projects: scope.projects,
      feature_type: scope.featureType,
      geneset_collection: scope.collection || undefined,
      names: state.names
    }, controller.signal);
    if (controller.signal.aborted) return null;
    state.match = data;
    state.dirty = false;
    renderFeature(context);
    return data;
  } catch (error) {
    if (controller.signal.aborted) return null;
    state.match = null;
    state.dirty = false;
    if (el("feature-dialog").open && featureDialogContext === context) {
      setStatus("feature-dialog-status", `Could not check names. ${error.message}`, true);
    }
    renderFeature(context);
    return null;
  } finally {
    if (state.controller === controller) state.controller = null;
  }
}

function scheduleFeatureCheck(context) {
  const state = featureSet(context);
  clearTimeout(state.timer);
  state.timer = setTimeout(() => checkFeatureSet(context), 300);
}

function addFeatureNames(context, names) {
  const state = featureSet(context);
  const seen = new Set(state.names.map(name => name.toLowerCase()));
  let added = 0;
  for (const raw of names) {
    const name = raw.trim();
    if (!name || seen.has(name.toLowerCase())) continue;
    seen.add(name.toLowerCase());
    state.names.push(name);
    added += 1;
  }
  if (!added) return 0;
  state.dirty = true;
  renderFeature(context);
  scheduleFeatureCheck(context);
  return added;
}

function removeFeatureNames(context, names) {
  const state = featureSet(context);
  const drop = new Set(names.map(name => name.toLowerCase()));
  state.names = state.names.filter(name => !drop.has(name.toLowerCase()));
  state.dirty = true;
  renderFeature(context);
  if (state.names.length) scheduleFeatureCheck(context);
  else {
    state.match = null;
    state.dirty = false;
    renderFeature(context);
  }
}

function clearFeatureSet(context) {
  const state = featureSet(context);
  state.names = [];
  state.match = null;
  state.dirty = false;
  state.controller?.abort();
  state.controller = null;
  clearTimeout(state.timer);
  renderFeature(context);
  (context === "batch" ? batchAnalysis : batchAdvAnalysis).invalidate();
}

function featureScopeChanged(context) {
  const state = featureSet(context);
  if (state.names.length) {
    state.dirty = true;
    renderFeature(context);
    scheduleFeatureCheck(context);
  } else {
    renderFeature(context);
  }
}

// Dialog ------------------------------------------------------------------

let featureDialogContext = "batch";
let featureDialogSnapshot = null;
let featureSearchTimer = null;
let featureSearchController = null;

// The dialog edits the list live so the check can run on every change. Cancel
// and Escape roll the set back to what was applied, so experimenting in the
// dialog never silently becomes the screen's input.
function restoreFeatureSelection() {
  if (!featureDialogSnapshot) return;
  const { context, names, match } = featureDialogSnapshot;
  featureDialogSnapshot = null;
  const state = featureSet(context);
  state.names = names;
  state.match = match;
  state.dirty = false;
  state.controller?.abort();
  state.controller = null;
  clearTimeout(state.timer);
  renderFeature(context);
}

function openFeatureDialog(context) {
  featureDialogContext = context;
  const state = featureSet(context);
  featureDialogSnapshot = {
    context,
    names: state.names.slice(),
    match: state.match
  };
  el("feature-dialog-scope").textContent = featureScopeText(context);
  el("feature-dialog-search").value = "";
  el("feature-dialog-paste").value = "";
  el("feature-dialog-paste-wrap").open = false;
  el("feature-dialog-suggest").hidden = true;
  el("feature-dialog-hint").hidden = false;
  el("feature-dialog-hint").textContent = FEATURE_SEARCH_HINT;
  setStatus("feature-dialog-status", "");
  setStatus("feature-dialog-paste-status", "");
  if (!el("feature-dialog").open) el("feature-dialog").showModal();
  renderFeature(context);
  el("feature-dialog-search").focus();
  if (state.names.length) checkFeatureSet(context);
}

async function runFeatureSearch(query, signal) {
  const context = featureDialogContext;
  const scope = featureScope(context);
  const list = el("feature-dialog-suggest");
  const hint = el("feature-dialog-hint");
  if (!scope.projects.length) {
    list.hidden = true;
    hint.hidden = false;
    hint.textContent = "Choose an omics dataset first.";
    return;
  }
  const term = query.trim();
  if (!term) {
    list.hidden = true;
    hint.hidden = false;
    hint.textContent = FEATURE_SEARCH_HINT;
    return;
  }
  const params = new URLSearchParams({
    project: scope.projects[0],
    feature_type: scope.featureType,
    q: term,
    limit: 50
  });
  if (scope.collection) params.set("geneset_collection", scope.collection);
  const data = await api(`/api/feature_catalog?${params}`, { signal });
  const state = featureSet(context);
  const chosen = new Set(state.names.map(name => name.toLowerCase()));
  const items = data.features || [];
  hint.hidden = Boolean(items.length);
  hint.textContent = "No matches. Press Enter to add the typed name anyway, then check it.";
  list.hidden = !items.length;
  list.replaceChildren(...items.map(item => {
    const name = typeof item === "string" ? item : item.feature_id;
    const added = chosen.has(name.toLowerCase());
    const button = document.createElement("button");
    button.type = "button";
    button.className = "picker-option" + (added ? " is-added" : "");
    button.setAttribute("role", "option");
    const label = document.createElement("span");
    label.className = "picker-option-name";
    label.textContent = name;
    const detail = document.createElement("span");
    detail.className = "picker-option-detail";
    detail.textContent = added ? "Added" : featureLabel(scope.featureType);
    button.append(label, detail);
    button.addEventListener("click", () => {
      addFeatureNames(context, [name]);
      runFeatureSearch(el("feature-dialog-search").value).catch(() => {});
    });
    return button;
  }));
}

el("feature-dialog-close").addEventListener("click", () => el("feature-dialog").close());
el("feature-dialog-cancel").addEventListener("click", () => el("feature-dialog").close());
el("feature-dialog").addEventListener("close", restoreFeatureSelection);

for (const context of ["batch", "batch-adv"]) {
  el(featureChooseButtons[context]).addEventListener("click", () => openFeatureDialog(context));
  el(featureClearButtons[context]).addEventListener("click", () => clearFeatureSet(context));
}

el("feature-dialog-search").addEventListener("input", () => {
  clearTimeout(featureSearchTimer);
  const query = el("feature-dialog-search").value;
  if (!featureScope(featureDialogContext).projects.length) {
    runFeatureSearch(query).catch(() => {});
    return;
  }
  featureSearchTimer = setTimeout(() => {
    featureSearchController?.abort();
    const controller = new AbortController();
    featureSearchController = controller;
    runFeatureSearch(query, controller.signal).catch(error => {
      if (controller.signal.aborted) return;
      el("feature-dialog-suggest").hidden = true;
      el("feature-dialog-hint").hidden = false;
      el("feature-dialog-hint").textContent = `Could not search. ${error.message}`;
    });
  }, 250);
});

el("feature-dialog-search").addEventListener("keydown", event => {
  if (event.key !== "Enter") return;
  event.preventDefault();
  const names = parseFeatureNames(el("feature-dialog-search").value);
  if (!names.length) return;
  addFeatureNames(featureDialogContext, names);
  el("feature-dialog-search").value = "";
  el("feature-dialog-suggest").hidden = true;
  el("feature-dialog-hint").hidden = false;
  el("feature-dialog-hint").textContent = FEATURE_SEARCH_HINT;
});

el("feature-dialog-paste").addEventListener("input", () => {
  const text = el("feature-dialog-paste").value;
  setStatus("feature-dialog-paste-status",
    text.trim() ? `${fmt(parseFeatureNames(text).length)} names` : "");
});

el("feature-dialog-add-paste").addEventListener("click", () => {
  const names = parseFeatureNames(el("feature-dialog-paste").value);
  if (!names.length) {
    setStatus("feature-dialog-paste-status", "Paste at least one name.", true);
    return;
  }
  const added = addFeatureNames(featureDialogContext, names);
  el("feature-dialog-paste").value = "";
  setStatus("feature-dialog-paste-status", added
    ? `Added ${fmt(added)} name${added === 1 ? "" : "s"}.`
    : "Those names are already in the list.");
});

el("feature-dialog-clear").addEventListener("click", () => {
  const state = featureSet(featureDialogContext);
  state.names = [];
  state.match = null;
  state.dirty = false;
  renderFeature(featureDialogContext);
  setStatus("feature-dialog-status", "");
});

el("feature-dialog-drop-unmatched").addEventListener("click", () => {
  const state = featureSet(featureDialogContext);
  const unmatched = state.match?.unmatched || [];
  if (unmatched.length) removeFeatureNames(featureDialogContext, unmatched);
});

el("feature-dialog-use").addEventListener("click", async () => {
  const context = featureDialogContext;
  const state = featureSet(context);
  if (!state.names.length) {
    setStatus("feature-dialog-status", "Add at least one name first.", true);
    return;
  }
  let match = state.match;
  if (state.dirty || !match) match = await checkFeatureSet(context);
  if (!match) {
    setStatus("feature-dialog-status",
      "Could not check the names. Fix the dataset selection or try again.", true);
    return;
  }
  if (!match.matched.length) {
    setStatus("feature-dialog-status",
      "None of these names are measured in the selected dataset(s).", true);
    return;
  }
  state.names = match.matched.slice();
  state.match = appliedFeatureMatch(match);
  state.dirty = false;
  el(featureLimitInputs[context]).value = "";
  renderFeature(context);
  featureDialogSnapshot = null;
  el("feature-dialog").close();
  (context === "batch" ? batchAnalysis : batchAdvAnalysis).invalidate();
  setStatus(context === "batch" ? "batch-status" : "batch-adv-status",
    `${fmt(match.matched.length)} features selected. Run the screen to use them.`);
});

renderFeatureLimit("batch");
renderFeatureLimit("batch-adv");

// "Inspect →" on an advanced batch row: open Pair analysis (Advanced) with
// the same anchor, the same datasets and the same thresholds, point it at this
// one feature, and start the run. The pooled number there is the number the
// row just showed, now split per dataset.
async function openAdvancedHitInCross(payload, hit, features) {
  // This function configures the whole Cross panel; mark it primed so the
  // queued hash change does not sync the form a second time.
  crossPanelPrimed = true;
  // The cross panel may never have been shown: without the inventory its
  // dataset chips are empty and the comparison would run on nothing.
  if (!pairsLoaded) await ensurePairFields().catch(() => {});
  crossModel.value = "all";
  crossTumor.value = "all";
  // Pass 1: the metric and feature type selects decide which dataset chips
  // exist, and assigning a value to a select that does not have that option
  // is dropped silently. Fill the lists first, then set each value.
  syncCrossFields();
  crossMetric.value = payload.metric;
  syncCrossFields();
  crossType.value = payload.feature_type;
  syncCrossFields();
  // Pathway screens rank the sets of one collection. Carry it over the same
  // way openPathwayInPair() does: the select has no options until the
  // registry loads, and assigning to a select without a matching option is
  // silently dropped, which would fall back to the default collection and
  // lose the clicked hit's set.
  if (payload.feature_type === "pathway") {
    await syncCollectionVisibility("cross", true);
    const select = el("cross-collection");
    if (select && payload.geneset_collection) {
      select.value = payload.geneset_collection;
    }
  }
  // Pass 2: the chips were rebuilt by the sync above; select exactly the
  // datasets the screen used. A dataset the filter above leaves out is not
  // offered as a chip, so it must not stay in the selection either.
  const offered = side => new Set(pairChoices(crossState.available, `${side}_project`));
  for (const [side, key] of [["drug", "drug_projects"], ["omic", "omic_projects"]]) {
    const available = offered(side);
    crossState[side] = new Set(payload[key].filter(name => available.has(name)));
    renderCrossChips(side);
  }
  // the threshold has to be in place before the combination note is counted
  el("cross-min-samples").value = String(payload.min_samples ?? 3);
  el("cross-dedup").checked = payload.dedup !== false;
  dedupNote("cross-dedup");
  refreshCrossDatasets();
  crossDrug.value = features ? payload.drug : hit.feature_id;
  crossFeature.value = features ? hit.feature_id : payload.feature;
  // refreshCrossSelection() resets the panel, which re-evaluates the run
  // button against the new selection, so the submit below is accepted
  refreshCrossSelection();
  // Assigning the hash queues a hashchange, which renders the same view a
  // second time and scrolls back to the top; that lands while the request
  // is still in flight, before the panel's own scroll to its results.
  location.hash = "cross";
  renderNavigation(true);
  el("cross-form").requestSubmit();
}

wireAnalysis("clin", "Validating in clinical cohorts…", async () => {
  const payload = {
    drug: el("clin-drug").value.trim(),
    feature: el("clin-feature").value.trim(),
    tumor_type: el("clin-tumor").value || "all",
    normalization: el("clin-norm").value
  };
  const data = await post("/api/clinical", payload);
  const meta = Array.isArray(data.meta) ? data.meta[0] : data.meta;
  const aucMeta = Array.isArray(data.auc_meta) ? data.auc_meta[0] : data.auc_meta;
  const count = meta.n_datasets;
  // Sample accounting: cohorts excluded outright or analysed with only part
  // of their labelled samples — "partial" rows ARE in the meta above.
  const ledger = Array.isArray(data.sample_ledger) ? data.sample_ledger : [];
  const ledgerTable = ledger.length
    ? tableBlock(ledger, [
        { key: "cohort", label: "Cohort" },
        { key: "status", label: "Status" },
        { key: "reason", label: "Reason" },
        { key: "n_labelled", label: "Labelled" },
        { key: "n_matched", label: "Matched" }
      ], "Sample accounting (partial cohorts are still pooled)", "",
      "DROMA_clinical_sample_accounting", {
        search: { keys: ["cohort", "status", "reason"], placeholder: "Search cohort or reason" },
        filters: [{ key: "status", label: "Status" }]
      })
    : "";
  const clinicalCharts = [
    ["forest", "Effect sizes", "Per-cohort AUROC with the meta-pooled estimate"],
    ["cohorts", "Cohorts", "Expression by response in each cohort: distribution, box plot and individual samples"],
    ["roc", "ROC", "Within-cohort ROC curves with AUROC and 95% confidence intervals; score direction is selected separately in each cohort"]
  ];
  const pooledAuc = aucMeta && isFinite(aucMeta.effect_size) ? aucMeta.effect_size : data.roc_auc;
  const aucNote = aucMeta && isFinite(aucMeta.ci_lower)
    ? ` (95% CI ${fmt(aucMeta.ci_lower)}–${fmt(aucMeta.ci_upper)}${isFinite(aucMeta.i2) ? `, I² ${fmt(aucMeta.i2)}%` : ""})`
    : "";
  return {
    status: `Pooled AUROC ${fmt(pooledAuc)} across ${fmt(count)} ${count === 1 ? "cohort" : "cohorts"}.`,
    content: tableBlock(data.data, [
      { key: "cohort", label: "Cohort" },
      { key: "tumor_type", label: "Tumor type" },
      { key: "effect_size", label: "Cliff's delta", digits: 4 },
      { key: "p_value", label: "p-value" },
      { key: "auc", label: "AUROC", digits: 4 },
      { key: "n_response", label: "Responders" },
      { key: "n_non_response", label: "Non-responders" }
    ], "Clinical validation results", "No matching cohorts were found.",
      "DROMA_clinical_results", {
        search: { keys: ["cohort", "tumor_type"], placeholder: "Search cohort or tumor type" },
        filters: [{ key: "tumor_type", label: "Tumor type" }]
      }) +
    `<p class="note"><strong>Pooled AUROC</strong> ${esc(fmt(pooledAuc, 4))}${aucNote} — meta-analysis of per-cohort AUCs, not the raw pooled values.</p>` +
    `<p class="note"><strong>Pooled Cliff's delta</strong> ${esc(fmt(meta.effect_size, 4))} (p = ${esc(fmt(meta.p_value))}).</p>` +
    ledgerTable,
    // plots first, matching the Cross panel: figures above the tables
    mount(result) {
      showCrossPlots(result, data.plots, clinicalCharts, {
        before: result.querySelector("h3"),
        figure: {
          name: "DROMA_clinical",
          data: data.plot_data,
          file: format => post("/api/clinical", { ...payload, format })
            .then(body => body.plots)
        }
      });
    }
  };
}, () => true, false, {
  settings: () => [
    ["Drug", clinDrug.value.trim()],
    ["Gene", clinFeature.value.trim()],
    ["Tumor type", tumorLabel(el("clin-tumor").value || "all")],
    ["Normalization", el("clin-norm").selectedOptions[0]?.textContent.trim() ||
      el("clin-norm").value]
  ]
});

// ---- Browse: generic picker (Browse all drugs / features) ----

const picker = {
  root: el("picker-backdrop"),
  title: el("picker-title"),
  scope: el("picker-scope"),
  search: el("picker-search"),
  list: el("picker-list"),
  status: el("picker-status"),
  page: el("picker-page"),
  prev: el("picker-prev"),
  next: el("picker-next"),
  onSelect: null,
  opener: null,
  load: null,
  offset: 0,
  limit: 20,
  total: 0,
  request: null,
  timer: null
};

function pickerClose() {
  picker.request?.abort();
  clearTimeout(picker.timer);
  picker.root.hidden = true;
  picker.onSelect = null;
  // The catalogue is a plain overlay, so the browser does not give the focus
  // back by itself: return it to the control that opened the dialog.
  const opener = picker.opener;
  picker.opener = null;
  if (opener && opener.isConnected) opener.focus({ preventScroll: true });
}

function pickerRow(item, config) {
  const button = document.createElement("button");
  button.type = "button";
  button.className = "picker-option";
  button.setAttribute("role", "option");
  const name = document.createElement("span");
  name.className = "picker-option-name";
  name.textContent = config.nameOf(item);
  const detail = document.createElement("span");
  detail.className = "picker-option-detail";
  detail.textContent = config.detailOf(item);
  button.append(name, detail);
  button.addEventListener("click", () => {
    const value = config.nameOf(item);
    const cb = picker.onSelect;
    pickerClose();
    cb?.(value);
  });
  return button;
}

function pickerRender(items, config) {
  picker.list.replaceChildren(...items.map(item => pickerRow(item, config)));
  const from = picker.total ? picker.offset + 1 : 0;
  const to = Math.min(picker.offset + picker.limit, picker.total);
  picker.page.textContent = `${fmt(from)}–${fmt(to)} of ${fmt(picker.total)}`;
  picker.prev.disabled = picker.offset <= 0;
  picker.next.disabled = picker.offset + picker.limit >= picker.total;
  picker.status.textContent = items.length ? "" : "No matches.";
}

async function pickerFetch(config) {
  picker._config = config;
  picker.request?.abort();
  const controller = new AbortController();
  picker.request = controller;
  picker.status.textContent = "Loading…";
  try {
    const data = await config.fetch(picker.search.value.trim(), picker.offset,
                                    picker.limit, controller.signal);
    picker.total = data.total || 0;
    pickerRender(data.rows || data.drugs || data.features || [], config);
  } catch (error) {
    if (controller.signal.aborted) return;
    picker.status.textContent = `Could not load choices. ${error.message}`;
  } finally {
    if (picker.request === controller) picker.request = null;
  }
}

function openPicker(title, scopeText, config, onSelect, initialQuery = "") {
  picker.title.textContent = title;
  picker.scope.textContent = scopeText;
  picker.onSelect = onSelect;
  picker.offset = 0;
  picker.search.value = initialQuery;
  picker.opener = document.activeElement;
  picker.root.hidden = false;
  el("picker-title").focus({ preventScroll: true });
  pickerFetch(config);
}

el("picker-close").addEventListener("click", pickerClose);
picker.root.addEventListener("mousedown", event => {
  if (event.target === picker.root) pickerClose();
});
picker.prev.addEventListener("click", () => {
  picker.offset = Math.max(0, picker.offset - picker.limit);
  pickerFetch(picker._config);
});
picker.next.addEventListener("click", () => {
  if (picker.offset + picker.limit < picker.total) {
    picker.offset += picker.limit;
    pickerFetch(picker._config);
  }
});
picker.search.addEventListener("input", () => {
  clearTimeout(picker.timer);
  picker.timer = setTimeout(() => {
    picker.offset = 0;
    pickerFetch(picker._config);
  }, 200);
});
document.addEventListener("keydown", event => {
  if (!picker.root.hidden && event.key === "Escape") {
    event.preventDefault();
    pickerClose();
  }
  // The catalogue overlay is not a <dialog>, so the keyboard would walk into
  // the form behind it. Keep the tab ring inside the overlay.
  if (picker.root.hidden || event.key !== "Tab") return;
  const items = [...picker.root.querySelectorAll("button, input, select, textarea, a[href]")]
    .filter(node => !node.disabled && node.offsetParent !== null);
  if (!items.length) return;
  const first = items[0];
  const last = items[items.length - 1];
  const active = document.activeElement;
  const index = items.indexOf(active);
  if (index === -1) {
    // The focus is on a part of the overlay that is not in the tab order
    // (its heading), or it is outside the overlay: the next tab starts the
    // ring instead of walking into the form behind.
    event.preventDefault();
    (event.shiftKey ? last : first).focus();
  } else if (event.shiftKey && index === 0) {
    event.preventDefault();
    last.focus();
  } else if (!event.shiftKey && index === items.length - 1) {
    event.preventDefault();
    first.focus();
  }
});

// A picker configuration backed by /api/drugs, either global or scoped to
// one response dataset and metric.
function drugPickerConfig(project, metric) {
  return {
    _config: null,
    fetch: (query, offset, limit, signal) => {
      const params = new URLSearchParams({ q: query, limit, offset });
      params.set("metric", metric || "auc");
      if (project) params.set("project", project);
      // Browsing a single dataset starts from the drugs measured in the most
      // samples; typing switches back to a plain text search.
      if (project && !query) params.set("sort", "prevalence");
      return api(`/api/drugs?${params}`, { signal });
    },
    nameOf: item => item.drug,
    detailOf: item => (item.n_projects || 0) > 1
      ? `${fmt(item.n_projects)} datasets`
      : (item.n_measured != null ? `${fmt(item.n_measured)} measured samples` : "1 dataset")
  };
}

// Open the drug picker and remember its config for paging/search handlers.
function chooseDrug(title, scopeText, project, metric, onSelect, initialQuery = "") {
  const config = drugPickerConfig(project, metric);
  openPicker(title, scopeText, config, onSelect, initialQuery);
}

// Feature catalogue picker, mirroring chooseDrug(). Pathway entries live in
// the selected gene-set collection, so the picker must search that collection
// rather than fall back to the API's default one.
function chooseFeature(title, scopeText, project, type, onSelect,
                       initialQuery = "", collection = null) {
  const config = {
    fetch: (query, offset, limit, signal) => {
      const params = new URLSearchParams({ project, feature_type: type,
                                           q: query, limit, offset });
      if (type === "pathway" && collection) {
        params.set("geneset_collection", collection);
      }
      // Event catalogues are short and skewed: start with what actually
      // occurs, not with the alphabetically first gene symbols.
      if (!query && isEventType(type)) params.set("sort", "prevalence");
      return api(`/api/feature_catalog?${params}`, { signal });
    },
    nameOf: item => typeof item === "string" ? item : item.feature_id,
    detailOf: () => featureLabel(type)
  };
  openPicker(title, scopeText, config, onSelect, initialQuery);
}

// ---- Feature: Drug Feature panel ----

const dfDrug = el("df-drug");
const dfMetric = el("df-metric");
const dfModel = el("df-model");
const dfTumor = el("df-tumor");
const dfSampleProject = el("df-sample-project");

// The drug field is a search box over the catalogue, never a free text input:
// every run must consume a catalogue value. `dfDrugPicked` records the value
// the user actually selected and the metric it was selected under, so a later
// metric switch re-resolves instead of trusting stale state.
const dfMetricValue = () => dfMetric.value || "auc";
let dfDrugPicked = null;
let dfRequest = null;

async function searchDrugCatalog(query, metric, limit, signal) {
  const params = new URLSearchParams({ metric: metric || "auc", limit });
  if (query) params.set("q", query);
  const data = await api(`/api/drugs?${params}`, { signal });
  const values = (data.drugs || []).map(item => item.drug);
  const total = data.total || 0;
  return {
    values,
    note: total > values.length
      ? `Showing ${values.length} of ${fmt(total)} drugs — keep typing to narrow the list.`
      : ""
  };
}

const closeDfDrug = wireSuggestions(dfDrug,
  (query, signal) => searchDrugCatalog(query, dfMetricValue(), suggestionLimit, signal), {
    limit: suggestionLimit,
    defaultSearch: (_query, signal) =>
      searchDrugCatalog("", dfMetricValue(), suggestionDefaultLimit, signal),
    empty: "Type a drug name to search across all datasets.",
    browse: { label: "Browse all drugs", run: query => browseDrugFeature(query) },
    onPick: value => {
      const metric = dfMetricValue();
      if (dfDrugPicked?.name !== value || dfDrugPicked?.metric !== metric) {
        resetDrugFeature();
      }
      dfDrugPicked = { name: value, metric };
      checkDrugFeatureScope();
    }
  });

// Exact, case-insensitive match of typed text against the metric's catalogue.
// Returns the catalogue entry, whose `n_projects` is the coverage the scope
// line shows; `resolveDrug` is the same lookup reduced to the stored name.
async function drugCatalogEntry(text, metric, signal) {
  const params = new URLSearchParams({ q: text, metric, limit: 50 });
  const data = await api(`/api/drugs?${params}`, { signal });
  return (data.drugs || []).find(entry =>
    entry.drug.toLowerCase() === text.toLowerCase()) ?? null;
}

async function resolveDrug(text, metric, signal) {
  return (await drugCatalogEntry(text, metric, signal))?.drug ?? null;
}

// Bind the Browse all link on the Drug Feature form.
function browseDrugFeature(initialQuery = "") {
  chooseDrug("Choose a drug",
    `Across all drug-response datasets · ${metricLabel(dfMetricValue())}`,
    null, dfMetricValue(), value => {
      dfDrug.value = value;
      dfDrugPicked = { name: value, metric: dfMetricValue() };
      closeDfDrug();
      resetDrugFeature();
      checkDrugFeatureScope();
      submitDrugFeature();
    }, initialQuery);
}
el("df-browse-drugs").addEventListener("click", () => browseDrugFeature());

function dfModelOptions() {
  // Only datasets with a drug-response table can feed this panel. CTRDB is
  // in the inventory (its samples and drugs are browsable) but carries no
  // AUC / IC50 table, so "Clinical" must not be offered here as a filter
  // that can only return nothing.
  const types = [...new Set(projects.filter(p => p.analyzable)
    .map(p => p.dataset_type).filter(Boolean))].sort();
  return ["all", ...types];
}

function syncDrugFeatureOptions() {
  fillSelect(dfMetric, ["auc", "log10_ic50"], dfMetric.value || "auc", metricLabel);
  fillSelect(dfModel, dfModelOptions(), dfModel.value || "all", modelLabel);
  syncDrugFeatureTumorOptions();
  checkDrugFeatureScope();
}

// The tumor filter is applied to the annotated samples of each drug-response
// table, so its values must come from the analyzable datasets — not from
// /api/clinical_options, whose 11 CTRDB tumor types cover less than half of
// the 25 found in the cell line / organoid / xenograft annotations. One union
// per page load, fetched in parallel and kept even on partial failure.
let dfTumorRequest = null;
function syncDrugFeatureTumorOptions() {
  dfTumorRequest ??= Promise.all(
    projects.filter(p => p.analyzable).map(p =>
      api(`/api/tumor_types?project=${encodeURIComponent(p.project_name)}`)
        .then(data => data.tumor_types || [])
        .catch(() => []))
  ).then(pages => {
    const totals = new Map();
    for (const page of pages) {
      for (const t of page) {
        totals.set(t.tumor_type, (totals.get(t.tumor_type) || 0) + (t.n || 0));
      }
    }
    return [...totals.entries()]
      .sort((a, b) => b[1] - a[1] || (a[0] < b[0] ? -1 : 1))
      .map(([name]) => name);
  });
  dfTumorRequest.then(names => {
    const chosen = names.includes(dfTumor.value) ? dfTumor.value : "all";
    fillSelect(dfTumor, ["all", ...names], chosen, tumorLabel);
  }).catch(() => {});
}

function downloadText(filename, text, type = "text/csv;charset=utf-8") {
  const blob = new Blob([text], { type });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.append(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}

async function runDrugFeature(query, signal) {
  setStatus("df-status", "Loading response values…");
  try {
    const params = new URLSearchParams(query);
    const data = await api(`/api/drug_feature?${params}`, { signal });
    if (signal.aborted) return;
    setStatus("df-status", "");
    renderDrugFeature(data, query);
  } catch (error) {
    if (signal.aborted) return;
    setStatus("df-status", `Could not load response values. ${error.message}`, true);
    clearDrugFeature();
  }
}

function resetDrugFeature() {
  dfRequest?.abort();
  dfRequest = null;
  clearDrugFeature();
  setStatus("df-status", "");
  el("df-run").disabled = !dfDrug.value.trim();
}

function clearDrugFeature() {
  el("df-results").hidden = true;
  el("df-summary").replaceChildren();
  el("df-summary-count").textContent = "";
  el("drugfeature-result").replaceChildren();
  dfSampleProject.replaceChildren();
  dfResult = null;
  clearDfPlot();
}

function dfValueColumns(metric) {
  const columns = [
    { key: "sample", label: "Sample" },
    { key: "value", label: metricLabel(metric), digits: 4 },
    { key: "tumor_type", label: "Tumor type" },
    { key: "subtype", label: "Subtype" },
    { key: "model_type", label: "Model type" },
    { key: "gender", label: "Gender" },
    { key: "age", label: "Age" }
  ];
  // IC50 values pinned to a detection limit are bounds, not measurements;
  // the flag column keeps that visible in the table and in the CSV.
  if (metric === "log10_ic50") {
    columns.push({ key: "censor", label: "IC50 flag" });
  }
  return columns;
}

function dfFilenamePart(value) {
  return value.replace(/[^A-Za-z0-9_-]/g, "_");
}

function renderDrugFeature(data, query) {
  const datasets = data.datasets || [];
  if (!datasets.length) {
    setStatus("df-status", `No annotated samples matched these filters for ${query.drug}.`);
    return;
  }
  const drug = data.drug || query.drug;
  const summary = datasets.map(d => ({
    project: projectLabel(d.project),
    metric: d.metric,
    dataset_type: datasetLabel(d.dataset_type),
    n_samples: d.n_samples,
    n_measured: d.n_measured
  }));
  el("df-summary").innerHTML = tableBlock(summary, [
    { key: "project", label: "Dataset" },
    { key: "n_measured", label: "Measured samples" },
    { key: "n_samples", label: "Total samples" },
    { key: "dataset_type", label: "Model type" },
    { key: "metric", label: "Metric" }
  ], "Response by dataset", "No datasets measured this drug.",
  `DROMA_${dfFilenamePart(drug)}_response_summary`, {
    search: { keys: ["project", "dataset_type", "metric"], placeholder: "Search dataset" },
    filters: [{ key: "dataset_type", label: "Model type" }]
  });
  el("df-summary-count").textContent =
    `${fmt(summary.length)} ${summary.length === 1 ? "dataset" : "datasets"}`;

  dfResult = {
    query: { ...query, drug },
    datasets,
    view: "datasets",
    plotProject: datasets[0].project,
    highlight: ""
  };
  const context = [drug, metricLabel(query.metric)];
  if (query.data_type !== "all") context.push(modelLabel(query.data_type));
  if (query.tumor_type !== "all") context.push(tumorLabel(query.tumor_type));
  el("df-plot-context").textContent = context.join(" · ");
  fillSelect(dfSampleProject, datasets.map(d => d.project), datasets[0].project, projectLabel);
  renderDfSamples();
  syncDfViewButtons("datasets");
  syncDfViewAvailability();
  syncDfPlotProjects();
  syncDfHighlight();
  const results = el("df-results");
  results.hidden = false;
  loadDfPlot();
  if (!results.closest("[hidden]") && picker.root.hidden) {
    el("df-plot-title").focus({ preventScroll: true });
    el("df-plot-block").scrollIntoView({ block: "start" });
  }
}

function renderDfSamples() {
  const dataset = dfResult?.datasets.find(d => d.project === dfSampleProject.value);
  if (!dataset) return;
  const { project, metric, values, n_samples, n_measured } = dataset;
  el("df-sample-count").textContent = `${fmt(n_measured)} of ${fmt(n_samples)} measured`;
  const filename = `DROMA_${dfFilenamePart(project)}_${dfFilenamePart(dfResult.query.drug)}_response`;
  el("drugfeature-result").replaceChildren(pagedTable(values, dfValueColumns(metric),
    `${projectLabel(project)} samples`, 10, filename, null, {
      sort: { key: "value", dir: "asc" },
      search: {
        keys: ["sample", "tumor_type", "subtype", "model_type", "gender"],
        placeholder: "Search sample or tumor type"
      },
      filters: [
        { key: "value", label: "Measured only", type: "present" },
        { key: "tumor_type", label: "Tumor type" },
        { key: "model_type", label: "Model type" },
        { key: "gender", label: "Gender" },
        ...(metric === "log10_ic50" ? [{ key: "censor", label: "IC50 flag" }] : [])
      ]
    }));
}

async function openDfPair() {
  const result = dfResult;
  const project = dfSampleProject.value;
  if (!result || !project) return;
  const { drug, metric } = result.query;
  if (!pairsLoaded) await ensurePairFields().catch(() => {});
  if (result !== dfResult || project !== dfSampleProject.value) return;
  // Fill the cascading options before setting the dataset, metric and drug.
  pairPanelPrimed = true;
  modelSelect.value = "all";
  syncPairFields();
  projectSelect.value = project;
  syncPairFields();
  if ([...metricSelect.options].some(option => option.value === metric)) {
    metricSelect.value = metric;
  }
  syncPairFields();
  pairDrug.value = drug;
  syncPairFields();
  closePairDrug();
  location.hash = "pair";
  renderNavigation(true);
  if (projectSelect.value !== project) {
    setStatus("pair-status", `Pair analysis shows ${projectSelect.value ? projectLabel(projectSelect.value) : "no dataset"} for ${metricLabel(metric)}. ${projectLabel(project)} is unavailable.`, true);
  }
}

dfSampleProject.addEventListener("change", renderDfSamples);
el("df-open-pair").addEventListener("click", openDfPair);
el("df-view-data").addEventListener("click", () => {
  const heading = el("df-samples-title");
  heading.focus({ preventScroll: true });
  heading.scrollIntoView({ block: "start" });
});

let dfResult = null;
const dfPlotCache = new Map();
let dfPlotRequest = null;

// Same thresholds as plotDrugFeatureGroups(): a group needs five measured
// values to be drawn, and the age view needs enough annotated samples to
// fit a line and report a correlation.
const DF_MIN_GROUP = 5;
const DF_AGE_MIN = 20;

// A new query resets the figure to the by-dataset view, so the switch must
// show that too instead of keeping a pressed view that is no longer drawn.
function syncDfViewButtons(view) {
  for (const button of document.querySelectorAll("[data-df-view]")) {
    button.setAttribute("aria-pressed", String(button.dataset.dfView === view));
  }
}

// How many groups a dataset can actually draw for a view. The server drops
// groups below five values, so offering a dataset that would fail (or draw a
// single box) is a dead end the page can avoid.
function dfGroupCounts(dataset, view) {
  const rows = dataset?.values || [];
  if (view === "age") {
    const n = rows.filter(row => Number.isFinite(row.age)).length;
    return { n, ok: n >= DF_AGE_MIN, unit: "aged samples" };
  }
  const counts = new Map();
  for (const row of rows) {
    if (!Number.isFinite(row.value)) continue;
    const group = row[view];
    if (!group) continue;
    counts.set(group, (counts.get(group) || 0) + 1);
  }
  const n = [...counts.values()].filter(size => size >= DF_MIN_GROUP).length;
  return { n, ok: n >= 2, unit: "groups" };
}

function dfEligibleProjects(view) {
  return dfResult.datasets
    .filter(dataset => dfGroupCounts(dataset, view).ok)
    .map(dataset => dataset.project);
}

function syncDfViewAvailability() {
  for (const button of document.querySelectorAll("[data-df-view]")) {
    const view = button.dataset.dfView;
    if (view === "datasets") {
      button.disabled = false;
      button.removeAttribute("title");
      continue;
    }
    const ok = dfEligibleProjects(view).length > 0;
    button.disabled = !ok;
    if (ok) {
      button.removeAttribute("title");
    } else {
      button.title = view === "age"
        ? `No dataset has ${DF_AGE_MIN} aged samples`
        : `No dataset has two ${view === "gender" ? "gender" : "tumour type"} groups with ${DF_MIN_GROUP}+ measured samples`;
    }
  }
}

function clearDfPlot() {
  dfPlotRequest?.abort();
  dfPlotRequest = null;
  el("df-plot").replaceChildren();
  setStatus("df-plot-status", "");
}

function syncDfPlotProjects() {
  const select = el("df-plot-project");
  const wrap = el("df-plot-project-wrap");
  const grouped = dfResult.view !== "datasets";
  wrap.hidden = !grouped;
  if (!grouped) return;
  const eligible = dfEligibleProjects(dfResult.view);
  if (!eligible.includes(dfResult.plotProject)) {
    dfResult.plotProject = eligible[0];
  }
  const labels = new Map(eligible.map(project => {
    const dataset = dfResult.datasets.find(entry => entry.project === project);
    const counts = dfGroupCounts(dataset, dfResult.view);
    return [project, `${projectLabel(project)} (${counts.n} ${counts.unit})`];
  }));
  fillSelect(select, eligible, dfResult.plotProject,
    project => labels.get(project) || project);
}

// The views whose figure can mark one tumour type. The by-dataset view
// draws datasets, not tumour types, so there is nothing to mark.
const DF_HIGHLIGHT_VIEWS = new Set(["tumor_type", "age"]);

// The tumour types a dataset measures, in the order the axis would show
// them. These are the only names the server accepts, so the list is built
// from the values the result carries.
function dfHighlightOptions(dataset) {
  const rows = dataset?.values || [];
  const counts = new Map();
  for (const row of rows) {
    if (!Number.isFinite(row.value)) continue;
    const type = row.tumor_type;
    if (!type) continue;
    counts.set(type, (counts.get(type) || 0) + 1);
  }
  return [...counts.keys()].sort((a, b) => a.localeCompare(b));
}

// The highlight is a figure control: it marks one tumour type in the
// figure and leaves the sample table below untouched.
function syncDfHighlight() {
  const select = el("df-highlight");
  const wrap = el("df-highlight-wrap");
  const supported = dfResult && DF_HIGHLIGHT_VIEWS.has(dfResult.view);
  wrap.hidden = !supported;
  if (!supported) {
    dfResult && (dfResult.highlight = "");
    select.replaceChildren(new Option("None", ""));
    return;
  }
  const dataset = dfResult.datasets.find(d => d.project === dfResult.plotProject);
  const options = dfHighlightOptions(dataset);
  select.replaceChildren(new Option("None", ""));
  for (const type of options) {
    select.append(new Option(type, type));
  }
  // A highlight from another dataset does not exist here; drop it.
  if (dfResult.highlight && !options.includes(dfResult.highlight)) {
    dfResult.highlight = "";
  }
  select.value = dfResult.highlight || "";
  select.disabled = options.length === 0;
}

async function loadDfPlot() {
  clearDfPlot();
  const { query, view, plotProject } = dfResult;
  const params = new URLSearchParams({ ...query, view });
  if (view !== "datasets") {
    if (!plotProject) {
      setStatus("df-plot-status", "No dataset in this result has enough values for this view.");
      return;
    }
    params.set("project", plotProject);
  }
  if (dfResult.highlight) {
    params.set("highlight", dfResult.highlight);
  }
  const key = params.toString();
  const controller = new AbortController();
  const { signal } = controller;
  dfPlotRequest = controller;
  try {
    let data = dfPlotCache.get(key);
    if (!data) {
      setBusyStatus("df-plot-status", "Loading distribution…");
      data = await api(`/api/drug_feature_plot?${key}`, { signal });
      if (signal.aborted) return;
      if (!data.plot) throw new Error("The server did not return a figure.");
      dfPlotCache.set(key, data);
    }
    setStatus("df-plot-status", "");
    const caption = view === "datasets"
      ? "Boxes summarize datasets. Points show individual samples on the stored scale without cross-dataset normalization."
      : view === "age"
        ? "One point is one sample with an annotated donor age. The line is a linear fit with its 95% band; the panel reports the Spearman correlation."
        : view === "gender"
          ? "A violin shows the distribution, the box the median and interquartile range, and each dot one donor. The bracket carries the test and the effect size."
          : "Boxes compare tumour types within the selected dataset, ordered by median so the most sensitive group comes first. The subtitle reports the Kruskal-Wallis p-value and any excluded small groups.";
    const plot = figures({ plot: data.plot }, { plot: caption }, {
      name: "DROMA_drug_feature",
      scrollLabel: "Response distribution chart",
      data: data.plot_data,
      file: format => api(`/api/drug_feature_plot?${key}&format=${format}`)
        .then(body => body.plot)
    });
    el("df-plot").innerHTML =
      `<p class="note df-plot-scroll-note">Scroll horizontally to see the full chart.</p>${plot}`;
  } catch (error) {
    if (!signal.aborted) setStatus("df-plot-status", `Could not load figure. ${error.message}`, true);
  } finally {
    if (dfPlotRequest === controller) dfPlotRequest = null;
  }
}

for (const button of document.querySelectorAll("[data-df-view]")) {
  button.addEventListener("click", () => {
    if (!dfResult || button.disabled) return;
    dfResult.view = button.dataset.dfView;
    // A view change can leave the highlight without a figure to apply it
    // to, so it starts over.
    dfResult.highlight = "";
    syncDfViewButtons(dfResult.view);
    syncDfPlotProjects();
    syncDfHighlight();
    loadDfPlot();
  });
}
el("df-plot-project").addEventListener("change", event => {
  if (!dfResult) return;
  dfResult.plotProject = event.target.value;
  // The options belong to the dataset, so the highlight starts over.
  dfResult.highlight = "";
  syncDfHighlight();
  loadDfPlot();
});
el("df-highlight").addEventListener("change", event => {
  if (!dfResult) return;
  dfResult.highlight = event.target.value;
  loadDfPlot();
});

// The user typed text that is not in the current metric's catalogue: say so
// plainly, and when the other metric has it, offer a one-click switch instead
// of letting /api/drug_feature return a cryptic error.
function offerMetricSwitch(text, altName, altMetric) {
  const status = el("df-status");
  status.classList.remove("error");
  status.replaceChildren(document.createTextNode(
    `"${text}" is not measured with ${metricLabel(dfMetricValue())}. ` +
    `It is measured with ${metricLabel(altMetric)}. `));
  const button = document.createElement("button");
  button.type = "button";
  button.className = "text-button";
  button.textContent = `Switch to ${metricLabel(altMetric)}`;
  button.addEventListener("click", () => {
    dfMetric.value = altMetric;
    dfDrug.value = altName;
    dfDrugPicked = { name: altName, metric: altMetric };
    closeDfDrug();
    checkDrugFeatureScope();
    submitDrugFeature();
  });
  status.append(button);
}

async function submitDrugFeature() {
  const text = dfDrug.value.trim();
  if (!text || dfRequest) return;
  const metric = dfMetricValue();
  const query = {
    drug: text,
    metric,
    data_type: dfModel.value || "all",
    tumor_type: dfTumor.value || "all"
  };
  const controller = new AbortController();
  const { signal } = controller;
  dfRequest = controller;
  el("df-run").disabled = true;
  clearDrugFeature();
  try {
    if (dfDrugPicked?.name !== text || dfDrugPicked?.metric !== metric) {
      setStatus("df-status", "Checking the drug name…");
      const canonical = await resolveDrug(text, metric, signal);
      if (signal.aborted) return;
      if (!canonical) {
        const altMetric = metric === "auc" ? "log10_ic50" : "auc";
        const altName = await resolveDrug(text, altMetric, signal);
        if (signal.aborted) return;
        if (altName) {
          offerMetricSwitch(text, altName, altMetric);
        } else {
          setStatus("df-status", `No dataset measures "${text}". Pick a drug from the list.`);
          dfDrug.focus();
          dfDrug.click();
        }
        return;
      }
      dfDrug.value = canonical;
      dfDrugPicked = { name: canonical, metric };
      query.drug = canonical;
    }
    await runDrugFeature(query, signal);
  } catch (error) {
    if (!signal.aborted) {
      setStatus("df-status", `Could not check the drug name. ${error.message}`, true);
    }
  } finally {
    if (dfRequest === controller) {
      dfRequest = null;
      el("df-run").disabled = !dfDrug.value.trim();
    }
  }
}

el("drugfeature-form").addEventListener("submit", event => {
  event.preventDefault();
  submitDrugFeature();
});
dfDrug.addEventListener("input", () => {
  if (dfDrugPicked && dfDrug.value.trim() !== dfDrugPicked.name) dfDrugPicked = null;
  resetDrugFeature();
});
dfMetric.addEventListener("change", closeDfDrug);
for (const select of [dfMetric, dfModel, dfTumor]) {
  select.addEventListener("change", resetDrugFeature);
}

// The scope line answers "is this drug worth a click?" before the form is
// submitted: how many datasets measure it under the chosen metric. A drug
// the catalogue does not know is left unsaid here — the submit path already
// explains an unknown name and offers the other metric.
let dfScopeRequest = null;
function checkDrugFeatureScope() {
  dfScopeRequest?.abort();
  const text = dfDrug.value.trim();
  if (!text) {
    el("df-scope").textContent = "";
    return;
  }
  const controller = new AbortController();
  dfScopeRequest = controller;
  const metric = dfMetricValue();
  drugCatalogEntry(text, metric, controller.signal)
    .then(hit => {
      if (controller.signal.aborted) return;
      const n = hit?.n_projects;
      el("df-scope").textContent = n
        ? `${hit.drug} is measured in ${fmt(n)} ${n === 1 ? "dataset" : "datasets"} with ${metricLabel(metric)}.`
        : "";
    })
    .catch(() => {
      if (!controller.signal.aborted) el("df-scope").textContent = "";
    });
}
dfDrug.addEventListener("input", checkDrugFeatureScope);
dfMetric.addEventListener("change", checkDrugFeatureScope);

// ---- Browse Data: samples / drugs annotation tables ----

const browseForm = {
  samples: {
    project: el("sa-project"), tumor: el("sa-tumor"), q: el("sa-q"),
    status: "sa-status", result: "samples-result",
    summaryLabel: "Sample annotations",
    columns: [
      { key: "SampleID", label: "Sample ID", order: "sample_id" },
      { key: "HarmonizedIdentifier", label: "Cellosaurus ID", order: "harmonized_id" },
      // The table shows the dataset label; the CSV below keeps the id, which
      // is what the annotation table stores and what a join uses.
      { key: "ProjectID", label: "Dataset", order: "dataset",
        format: value => value == null || value === "" ? "–" : projectLabel(value) },
      { key: "TumorType", label: "Tumor type", order: "tumor_type" },
      { key: "MolecularSubtype", label: "Subtype", order: "subtype" },
      { key: "DataType", label: "Model type", order: "model_type" },
      { key: "Gender", label: "Gender", order: "gender" },
      { key: "Age", label: "Age", order: "age", numeric: true },
      // Clinical rows (CTRDB) have no Cellosaurus ID, subtype or age; what
      // they carry instead is the cohort, the treatment and the response.
      // They stay in the same column set so the table keeps its shape.
      { key: "PatientID", label: "Cohort", order: "cohort" },
      { key: "CliUsedDrug", label: "Treatment", order: "treatment" },
      { key: "Response", label: "Response", order: "response" }
    ],
    // The visible table stays lean; the CSV additionally carries the
    // primary/metastatic status that the annotation query already selects.
    csvColumns: [
      { key: "SampleID", label: "Sample ID" },
      { key: "HarmonizedIdentifier", label: "Cellosaurus ID" },
      { key: "ProjectID", label: "Dataset" },
      { key: "TumorType", label: "Tumor type" },
      { key: "MolecularSubtype", label: "Subtype" },
      { key: "DataType", label: "Model type" },
      { key: "Gender", label: "Gender" },
      { key: "Age", label: "Age" },
      { key: "Primary_Metastasis", label: "Primary/Metastatic" },
      { key: "PatientID", label: "Cohort" },
      { key: "CliUsedDrug", label: "Treatment" },
      { key: "Response", label: "Response" }
    ],
    params: () => {
      const p = new URLSearchParams({ kind: "samples", limit: browseState.samples.limit, offset: browseState.samples.offset });
      if (el("sa-project").value) p.set("project", el("sa-project").value);
      if (el("sa-tumor").value && el("sa-tumor").value !== "all") p.set("tumor_type", el("sa-tumor").value);
      const q = el("sa-q").value.trim();
      if (q) p.set("q", q);
      if (browseState.samples.order) {
        p.set("order", browseState.samples.order);
        p.set("order_dir", browseState.samples.orderDir);
      }
      return p;
    }
  },
  drugs: {
    project: el("da-project"), q: el("da-q"),
    status: "da-status", result: "drugs-result",
    summaryLabel: "Drug annotations",
    columns: [
      { key: "DrugName", label: "Drug", order: "drug_name" },
      { key: "ProjectID", label: "Dataset", order: "dataset",
        format: value => value == null || value === "" ? "–" : projectLabel(value) },
      { key: "MOA", label: "Mechanism", order: "moa" },
      { key: "Targets", label: "Targets", order: "targets" },
      { key: "Clinical Phase", label: "Clinical phase", order: "clinical_phase" },
      { key: "Harmonized ID (Pubchem ID)", label: "PubChem ID", order: "pubchem" }
    ],
    params: () => {
      const p = new URLSearchParams({ kind: "drugs", limit: browseState.drugs.limit, offset: browseState.drugs.offset });
      if (el("da-project").value) p.set("project", el("da-project").value);
      const q = el("da-q").value.trim();
      if (q) p.set("q", q);
      if (browseState.drugs.order) {
        p.set("order", browseState.drugs.order);
        p.set("order_dir", browseState.drugs.orderDir);
      }
      return p;
    }
  }
};

const browseState = {
  samples: { offset: 0, total: 0, rows: [], has_more: false, limit: 10,
             order: null, orderDir: "asc" },
  drugs: { offset: 0, total: 0, rows: [], has_more: false, limit: 10,
           order: null, orderDir: "asc" }
};

function browseColumnValue(row, key) {
  return row[key] == null || row[key] === "" ? "–" : row[key];
}

// Shared Browse Data table: a collapsed disclosure (same pattern as the
// analysis result tables) holding a server-paged table. Paging walks the
// API with limit/offset, so only one page of rows is ever in the DOM; the
// page input jumps straight to a page for the very large drug table, and
// the rows-per-page choice is the same 10/20/50 every table offers.
function renderBrowseTable(kind, data) {
  const state = browseState[kind];
  const cfg = browseForm[kind];
  const result = el(cfg.result);
  state.rows = data.rows || [];
  state.total = data.total || 0;
  state.has_more = data.has_more || false;

  const previousDetails = result.querySelector("details");
  const details = document.createElement("details");
  details.className = "disclosure result-details";
  // Keep a reader's collapsed/expanded choice when filters refresh the table.
  details.open = previousDetails ? previousDetails.open : true;
  details.innerHTML = `<summary><span>${esc(cfg.summaryLabel)}</span>
      <span class="disclosure-count">${fmt(state.total)} rows</span></summary>
    <div class="result-details-body">
      <p class="note" data-browse-range></p>
      <div class="result-table" data-browse-table></div>
      <div class="table-pagination" data-browse-pagination>
        <div class="page-buttons">
          <label class="page-jump">Rows
            <select data-browse-size aria-label="Rows per page">
              ${PAGE_SIZES.map(n => `<option value="${n}"${n === state.limit ? " selected" : ""}>${n}</option>`).join("")}
            </select>
          </label>
          <button class="button secondary" type="button" data-browse-page="prev">Previous</button>
          <button class="button secondary" type="button" data-browse-page="next">Next</button>
        </div>
        <label class="page-jump">Page
          <input type="number" min="1" step="1" inputmode="numeric" data-browse-page-input>
          <span data-browse-page-total></span>
        </label>
      </div>
      <div class="table-actions" role="group" aria-label="Download table">
        <span class="figure-status" data-browse-download-status role="status"></span>
        <button class="button secondary" type="button" data-browse-download>Download CSV</button>
      </div>
    </div>`;
  result.replaceChildren(details);

  const tableView = details.querySelector("[data-browse-table]");
  const rangeLabel = details.querySelector("[data-browse-range]");
  const pagination = details.querySelector("[data-browse-pagination]");
  const pageInput = details.querySelector("[data-browse-page-input]");
  const pageTotal = details.querySelector("[data-browse-page-total]");
  const [previous, next] = details.querySelectorAll("[data-browse-page]");
  const downloadButton = details.querySelector("[data-browse-download]");
  const downloadStatus = details.querySelector("[data-browse-download-status]");
  downloadButton.disabled = !state.total;
  downloadButton.textContent = state.total
    ? `Download CSV (${fmt(state.total)} rows)`
    : "Download CSV";
  downloadButton.addEventListener("click", () => downloadBrowse(kind, downloadButton, downloadStatus));

  function showPage() {
    const from = state.total ? state.offset + 1 : 0;
    const to = state.offset + state.rows.length;
    rangeLabel.textContent = state.total
      ? `Showing ${fmt(from)}–${fmt(to)} of ${fmt(state.total)} rows.`
      : `No ${kind} matched these filters.`;
    if (state.rows.length) {
      const numericOf = column => dataTableNumeric(state.rows, column);
      tableView.innerHTML = `<div class="table-frame" tabindex="0" role="region" aria-label="${esc(cfg.summaryLabel)}">
        <table>
          <thead><tr>${sortableTableHead(cfg.columns,
            state.order ? { key: state.order, dir: state.orderDir } : null,
            "data-browse-sort", numericOf)}</tr></thead>
          <tbody>${tableBodyMarkup(state.rows, cfg.columns, 0, null, numericOf)}</tbody>
        </table>
      </div>`;
      // The Browse table is paged by the server, so a header click asks for
      // the first page of the new order instead of re-sorting one page.
      for (const button of tableView.querySelectorAll("[data-browse-sort]")) {
        button.addEventListener("click", () => {
          const key = button.dataset.browseSort;
          if (state.order !== key) {
            state.order = key;
            state.orderDir = "asc";
          } else if (state.orderDir === "asc") {
            state.orderDir = "desc";
          } else {
            state.order = null;
            state.orderDir = "asc";
          }
          goToOffset(0);
        });
      }
    } else {
      tableView.innerHTML = "";
    }
    const pageCount = Math.max(1, Math.ceil(state.total / state.limit));
    const currentPage = Math.floor(state.offset / state.limit) + 1;
    pageTotal.textContent = `of ${fmt(pageCount)}`;
    if (document.activeElement !== pageInput) pageInput.value = currentPage;
    pageInput.max = pageCount;
    previous.disabled = state.offset <= 0;
    next.disabled = !state.has_more;
    pagination.hidden = state.total <= PAGE_SIZES[0];
    // The table is rebuilt on every page change, so the control the reader
    // pressed is gone; give the focus back to the same one.
    if (state.focus === "prev" && !previous.disabled) previous.focus({ preventScroll: true });
    else if (state.focus === "next" && !next.disabled) next.focus({ preventScroll: true });
    else if (state.focus === "input") pageInput.focus({ preventScroll: true });
    state.focus = null;
  }

  function goToOffset(offset) {
    state.offset = Math.max(0, offset);
    const active = document.activeElement;
    state.focus = active === pageInput ? "input"
      : active === previous ? "prev"
      : active === next ? "next" : null;
    loadBrowse(kind);
  }

  previous.addEventListener("click", () => goToOffset(state.offset - state.limit));
  next.addEventListener("click", () => goToOffset(state.offset + state.limit));
  pageInput.addEventListener("change", () => {
    const pageCount = Math.max(1, Math.ceil(state.total / state.limit));
    const wanted = Math.min(Math.max(1, Math.round(Number(pageInput.value) || 1)), pageCount);
    goToOffset((wanted - 1) * state.limit);
  });
  const sizeSelect = details.querySelector("[data-browse-size]");
  sizeSelect.addEventListener("change", () => {
    state.limit = PAGE_SIZES.includes(Number(sizeSelect.value))
      ? Number(sizeSelect.value) : PAGE_SIZES[0];
    goToOffset(0);
  });
  showPage();
  setStatus(cfg.status, "");
}

// Auto-refresh can overlap (tumour options resolve asynchronously, the
// debounced search fires while a page request is in flight), so only the
// newest request for a table is allowed to render.
const browseRequest = { samples: 0, drugs: 0 };

async function loadBrowse(kind) {
  const cfg = browseForm[kind];
  const seq = ++browseRequest[kind];
  // The filters the request is built from are the ones the rows will answer;
  // a later edit of the form must not change what a download of this table
  // exports.
  const params = cfg.params();
  setStatus(cfg.status, `Loading ${kind}…`);
  try {
    const data = await api(`/api/annotations?${params}`);
    if (seq !== browseRequest[kind]) return;
    browseState[kind].params = params;
    renderBrowseTable(kind, data);
  } catch (error) {
    if (seq !== browseRequest[kind]) return;
    setStatus(cfg.status, `Could not load ${kind}. ${error.message}`, true);
  }
}

// Filters apply as soon as they change: annotation tables are cheap paged
// queries, and an explicit "Show" click only stood between the reader and
// the rows they had already chosen.
function reloadBrowse(kind) {
  browseState[kind].offset = 0;
  loadBrowse(kind);
}

// The tumour-type select follows the chosen dataset: values come from
// /api/tumor_types for that dataset, or every dataset's union when browsing
// all. Cached per dataset so switching back and forth does not refetch.
const browseTumorCache = new Map();

async function syncBrowseTumorOptions() {
  const project = el("sa-project").value;
  const select = el("sa-tumor");
  if (browseTumorCache.has(project)) {
    fillBrowseTumorSelect(select, browseTumorCache.get(project));
    return;
  }
  try {
    const data = project
      ? await api(`/api/tumor_types?project=${encodeURIComponent(project)}`)
      : await browseAllTumorTypes();
    // A slower response for a dataset the reader already left must not
    // overwrite the newer dataset's tumour list.
    if (el("sa-project").value !== project) return;
    const types = (data.tumor_types || []).map(t => ({ value: t.tumor_type ?? t.value, n: t.n }));
    browseTumorCache.set(project, types);
    fillBrowseTumorSelect(select, types);
  } catch (error) {
    if (el("sa-project").value !== project) return;
    // A failed option load must not break the table: keep "all" only.
    fillBrowseTumorSelect(select, []);
  }
}

// No single endpoint unions tumour types across datasets, so aggregate the
// per-dataset counts client-side; each dataset is fetched once and cached.
async function browseAllTumorTypes() {
  const names = projects.map(p => p.project_name);
  const pages = await Promise.all(names.map(name =>
    api(`/api/tumor_types?project=${encodeURIComponent(name)}`)
      .then(data => data.tumor_types || [])
      .catch(() => [])));
  const totals = new Map();
  for (const page of pages) {
    for (const t of page) {
      totals.set(t.tumor_type, (totals.get(t.tumor_type) || 0) + (t.n || 0));
    }
  }
  return {
    tumor_types: [...totals.entries()]
      .map(([tumor_type, n]) => ({ tumor_type, n }))
      .sort((a, b) => b.n - a.n || (a.tumor_type < b.tumor_type ? -1 : 1))
  };
}

function fillBrowseTumorSelect(select, types) {
  const chosen = select.value;
  fillSelect(select, ["all", ...types.map(t => t.value)], chosen, value => value === "all" ? "All tumor types" : value);
  for (const option of select.options) {
    const hit = types.find(t => t.value === option.value);
    if (hit) option.textContent = `${hit.value} (${fmt(hit.n)})`;
  }
}

el("sa-project").addEventListener("change", () => {
  // A tumour-type value from the previous dataset may not exist in the new
  // one; reset it so the reload is computed from the filters on screen.
  el("sa-tumor").value = "all";
  syncBrowseTumorOptions();
  reloadBrowse("samples");
});
el("sa-tumor").addEventListener("change", () => reloadBrowse("samples"));
el("da-project").addEventListener("change", () => reloadBrowse("drugs"));

// CSV download walks every page so the file holds all matching rows, not just
// the visible page. The 1000-row page size matches the API's per-request cap.
async function downloadBrowse(kind, button, status) {
  const cfg = browseForm[kind];
  const label = button.textContent;
  button.disabled = true;
  button.textContent = "Preparing…";
  if (status) status.textContent = "";
  try {
    const all = [];
    // Snapshot the filters once: the table may be queried again while the
    // CSV pages are still being fetched, and the file must stay the table
    // the reader actually downloaded -- the one on screen, not the one the
    // form would ask for now.
    const base = browseState[kind].params || cfg.params();
    let offset = 0;
    const pageSize = 1000;
    while (true) {
      const params = new URLSearchParams(base);
      params.set("limit", pageSize);
      params.set("offset", offset);
      const data = await api(`/api/annotations?${params}`);
      all.push(...(data.rows || []));
      if (!data.has_more || !data.rows.length) break;
      offset += pageSize;
    }
    const keys = (cfg.csvColumns || cfg.columns).map(c => c.key);
    const labels = (cfg.csvColumns || cfg.columns).map(c => c.label);
    const lines = [labels.map(k => `"${k.replace(/"/g, '""')}"`).join(",")];
    for (const row of all) {
      lines.push(keys.map(k => `"${String(browseColumnValue(row, k)).replace(/"/g, '""')}"`).join(","));
    }
    downloadText(`DROMA_${kind}_annotations.csv`, lines.join("\n"));
    if (status) status.textContent = `Saved ${fmt(all.length)} rows.`;
  } catch (error) {
    if (status) status.textContent = `Download failed. ${error.message}`;
  } finally {
    button.disabled = false;
    button.textContent = label;
  }
}

for (const kind of ["samples", "drugs"]) {
  el(`${kind}-form`).addEventListener("submit", event => {
    event.preventDefault();
    reloadBrowse(kind);
  });
}

// Live search with a short debounce, matching the analysis pickers' feel:
// typing re-queries the first page without waiting for Enter or a button.
let browseSearchTimer = null;
for (const kind of ["samples", "drugs"]) {
  const input = browseForm[kind].q;
  if (!input) continue;
  input.addEventListener("input", () => {
    clearTimeout(browseSearchTimer);
    browseSearchTimer = setTimeout(() => reloadBrowse(kind), 300);
  });
}

// "All datasets" placeholder is not a project id, so it bypasses the label map
const projectLabelSafe = value => value === "" ? "All datasets" : projectLabel(value);

function syncBrowseProjectOptions() {
  const names = projects.map(p => p.project_name).sort();
  // The drugs view only offers datasets whose response tables carry drug
  // annotations: an omics-only project could never fill that table.
  const drugNames = projects
    .filter(p => (p.drug_count || 0) > 0)
    .map(p => p.project_name)
    .sort();
  fillSelect(el("sa-project"), ["", ...names], el("sa-project").value, projectLabelSafe);
  fillSelect(el("da-project"), ["", ...drugNames], el("da-project").value, projectLabelSafe);
  // Warm one hero draw so the first click does not start from cold.
  if (typeof requestIdleCallback === "function") {
    requestIdleCallback(warmSurprise, { timeout: 2000 });
  } else {
    setTimeout(warmSurprise, 400);
  }
}

// ---- Browse Data whole-library figures ----
// Each figure is a global fact: fetch once per view, cache for the session,
// never recompute on filter changes.

const inventoryCache = new Map();

async function loadInventoryFigure(view) {
  if (inventoryCache.has(view)) return inventoryCache.get(view);
  const loading = {
    matrix: "Loading coverage matrix…",
    counts: "Loading counts figure…",
    tumor_type: "Loading tumor type landscape…"
  };
  setStatus("inventory-status", loading[view] || "Loading figure…");
  const data = await api(`/api/inventory_plot?view=${view}`);
  inventoryCache.set(view, data);
  setStatus("inventory-status", "");
  return data;
}

const INVENTORY_CAPTIONS = {
  matrix: "Dataset coverage: filled shapes indicate data collected; faint dots indicate data not collected",
  counts: "Samples and drug names per dataset; totals are dataset entries and include repeats across datasets",
  tumor_type: "Samples with known tumor type, deduplicated by Cellosaurus ID or sample ID"
};

async function showInventoryFigure(view) {
  const holder = el("inventory-plots");
  try {
    const data = await loadInventoryFigure(view);
    holder.innerHTML = figures({ plot: data.plot }, {
      plot: INVENTORY_CAPTIONS[view] || view
    }, {
      name: `DROMA_inventory_${view}`,
      data: data.plot_data,
      file: format => api(`/api/inventory_plot?view=${view}&top=15&format=${format}`)
        .then(body => body.plot)
    });
    el("inventory-note").hidden = view !== "matrix";
    if (view === "matrix") {
      el("inventory-note").textContent =
        "CTRDB expression is recorded in the dataset catalogue and stored in the clinical database; clinical responses are stored separately from model drug-response matrices. Event analyses compare response by recorded event status.";
    }
  } catch (error) {
    setStatus("inventory-status", `Could not load figure. ${error.message}`, true);
    holder.innerHTML = "";
  }
}

for (const button of document.querySelectorAll("[data-inventory-view]")) {
  button.addEventListener("click", () => {
    for (const other of document.querySelectorAll("[data-inventory-view]")) {
      other.setAttribute("aria-pressed",
        String(other === button));
    }
    showInventoryFigure(button.dataset.inventoryView);
  });
}

async function loadGlobalFigure(cache, key, endpoint, statusEl, plotEl,
                                caption) {
  if (cache.has(key)) return;
  try {
    const data = await api(endpoint);
    cache.set(key, data);
    setStatus(statusEl, "");
    const view = new URLSearchParams(endpoint.split("?")[1] || "").get("view");
    plotEl.innerHTML = figures({ plot: data.plot }, { plot: caption }, {
      name: `DROMA_${view || "figure"}`,
      data: data.plot_data,
      file: format => api(`${endpoint}&format=${format}`).then(body => body.plot)
    });
  } catch (error) {
    setStatus(statusEl, `Could not load figure. ${error.message}`, true);
  }
}

const datasetsLoaded = new Map();
const overlapLoaded = new Map();
const landscapeLoaded = new Map();

function showDrugLandscape(view) {
  for (const button of document.querySelectorAll("[data-landscape-view]")) {
    button.setAttribute("aria-pressed", String(button.dataset.landscapeView === view));
  }
  for (const panel of document.querySelectorAll("[data-landscape-panel]")) {
    panel.hidden = panel.dataset.landscapePanel !== view;
  }
  const moa = view === "moa";
  loadGlobalFigure(landscapeLoaded, view,
    `/api/inventory_plot?view=${view}`,
    moa ? "landscape-moa-status" : "landscape-overlap-status",
    el(moa ? "landscape-moa" : "landscape-overlap"),
    moa
      ? "MOA is annotated for 607 of 56,487 drug names (1.1%); one drug can contribute to multiple mechanisms"
      : "845 of 56,489 drug names are measured by at least two datasets; each bar counts drugs in exactly the connected combination");
}

for (const button of document.querySelectorAll("[data-landscape-view]")) {
  button.addEventListener("click", () => showDrugLandscape(button.dataset.landscapeView));
}

function maybeLoadBrowseFigures(view) {
  // loadGlobalFigure()'s own cache deduplicates; the sets below only mark
  // that a view has been visited so we do not re-request on every hashchange
  if (view === "datasets" && !datasetsLoaded.has("x")) {
    datasetsLoaded.set("x", true);
    // The coverage matrix is the most expensive figure in the app (a few
    // seconds of R on a single-threaded API). Loading it on the landing
    // page blocked every other call, including a first Surprise me click.
    showInventoryFigure("matrix");
  }
  if (view === "samples" && !overlapLoaded.has("x")) {
    loadGlobalFigure(overlapLoaded, "x",
      "/api/inventory_plot?view=sample_overlap",
      "overlap-status", el("overlap-plots"),
      "1,629 of 5,877 samples appear in more than one dataset; each bar counts samples in exactly the connected combination. Identity is the Cellosaurus ID, falling back to the sample ID");
    // Show the unfiltered table right away; the form stays for re-query.
    if (!el("samples-result").hasChildNodes()) loadBrowse("samples");
  }
  if (view === "drugs") {
    const selected = document.querySelector('[data-landscape-view][aria-pressed="true"]');
    showDrugLandscape(selected.dataset.landscapeView);
    if (!el("drugs-result").hasChildNodes()) loadBrowse("drugs");
  }
}

// One row per hash: visible page, tool, mode and the heading to focus.
// Keeping them in one place is what stops a new mode (like #cross) from
// silently falling back to Drug feature.
const routes = {
  overview: { page: "overview", title: "overview" },
  datasets: { page: "datasets", browse: "datasets", title: "datasets" },
  samples: { page: "datasets", browse: "samples", title: "datasets" },
  drugs: { page: "datasets", browse: "drugs", title: "datasets" },
  analysis: { page: "analysis", tool: "drugfeature", title: "analysis" },
  drugfeature: { page: "analysis", tool: "drugfeature", title: "drugfeature" },
  pair: { page: "analysis", tool: "pair", pairMode: "single", title: "pair" },
  cross: { page: "analysis", tool: "pair", pairMode: "cross", title: "cross" },
  batch: { page: "analysis", tool: "batch", batchMode: "single", title: "batch" },
  batch_advanced: { page: "analysis", tool: "batch", batchMode: "advanced", title: "batch-advanced" },
  clinical: { page: "analysis", tool: "clinical", title: "clinical" },
  about: { page: "about", title: "about" }
};

function renderNavigation(focus = false) {
  const route = location.hash.slice(1);
  const view = routes[route] || routes.overview;
  const page = view.page;
  const tool = view.tool || "drugfeature";
  const pairMode = view.pairMode || "single";
  const batchMode = view.batchMode || "single";
  const browseView = view.browse || "datasets";

  for (const panel of document.querySelectorAll("[data-page]")) {
    panel.hidden = panel.dataset.page !== page;
  }
  for (const panel of document.querySelectorAll("[data-browse-panel]")) {
    panel.hidden = panel.dataset.browsePanel !== browseView;
  }
  // Whole-library figures only load when the Browse Data page is actually
  // shown, not on every route change (see maybeLoadBrowseFigures).
  if (page === "datasets" && browseView) maybeLoadBrowseFigures(browseView);
  for (const panel of document.querySelectorAll("[data-tool-panel]")) {
    panel.hidden = panel.dataset.toolPanel !== tool;
  }
  for (const panel of document.querySelectorAll("[data-pair-mode-panel]")) {
    panel.hidden = panel.dataset.pairModePanel !== pairMode;
  }
  for (const panel of document.querySelectorAll("[data-batch-mode-panel]")) {
    panel.hidden = panel.dataset.batchModePanel !== batchMode;
  }
  for (const link of document.querySelectorAll("[data-page-link], [data-tool-link], [data-pair-mode-link], [data-batch-mode-link], [data-browse-link]")) {
    const active = link.dataset.pageLink === page || link.dataset.toolLink === tool ||
      link.dataset.pairModeLink === pairMode || link.dataset.batchModeLink === batchMode ||
      link.dataset.browseLink === browseView;
    if (active) link.setAttribute("aria-current", "page");
    else link.removeAttribute("aria-current");
  }

  // A direct link (#cross, #batch_advanced) primes its own panel as soon as
  // the inventory arrives; primeVisiblePanel() is idempotent, so a later
  // hash change only initialises a panel that has not been shown yet.
  primeVisiblePanel();
  if (focus) {
    const target = el(`${view.title}-title`);
    if (target) target.focus({ preventScroll: true });
    window.scrollTo(0, 0);
  }
}

document.querySelector(".skip-link").addEventListener("click", event => {
  event.preventDefault();
  el("main").focus();
  el("main").scrollIntoView();
});
window.addEventListener("hashchange", () => {
  renderNavigation(true);
  ensureViewData();
});
renderNavigation();
wireGeneSetDialog();

// The landing page asks for the coverage counts and nothing else: the dataset
// inventory and the compatible-pair list belong to views that show them. Each
// request is memoised, so a view change never re-requests what is already here.
let projectsRequest;
let pairFieldsRequest;

function reportProjectsError(error) {
  el("batch-project").replaceChildren(new Option("Datasets unavailable", ""));
  setStatus("browse-status", `Could not load datasets. ${error.message}`, true);
  setStatus("batch-status", "Could not load datasets. Reload the page to try again.", true);
}

function reportPairsError(error) {
  projectSelect.replaceChildren(new Option("Datasets unavailable", ""));
  const message = `Could not load compatible datasets. ${error.message}`;
  setStatus("pair-status", message, true);
  setStatus("cross-status", message, true);
  el("cross-dataset-count").textContent = "Unavailable";
}

function ensureProjects() {
  projectsRequest ??= loadProjects().catch(error => {
    projectsRequest = null;
    throw error;
  });
  return projectsRequest;
}

function ensurePairFields() {
  pairFieldsRequest ??= loadPairFields().catch(error => {
    pairFieldsRequest = null;
    throw error;
  });
  return pairFieldsRequest;
}

function ensureViewData() {
  const view = routes[location.hash.slice(1)] || routes.overview;
  // The landing page and About read the coverage counts that are already
  // loading; neither needs the dataset inventory.
  if (view.page === "overview" || view.page === "about") return;
  ensureProjects().catch(reportProjectsError);
  if (view.page !== "analysis") return;
  if (view.tool === "pair" || view.tool === "batch") {
    ensurePairFields().catch(reportPairsError);
  }
  if (view.tool === "drugfeature" || view.tool === "clinical") {
    loadClinicalOptions().catch(() => { /* Typed drug and gene values can still be used. */ });
  }
}

ensureViewData();
// One coverage request feeds both the landing page and the About page, so
// the two cannot show different counts.
function renderAboutCoverage(coverage) {
  for (const node of document.querySelectorAll("[data-about-count]")) {
    const value = coverage[node.dataset.aboutCount];
    node.textContent = value != null ? fmt(value) : "–";
  }
  el("about-coverage-status").hidden = true;
  el("about-coverage").hidden = false;
}
coverageRequest = api("/api/coverage").then(coverage => {
  renderCoverage(coverage);
  renderAboutCoverage(coverage);
}).catch(error => {
  setStatus("coverage-status", `Coverage counts are currently unavailable. ${error.message}`, true);
  setStatus("about-coverage-status", `Coverage counts are currently unavailable. ${error.message}`, true);
});

// The footer names the engine version the service is running; the health
// endpoint reads it from the loaded package, so it is never typed by hand.
api("/api/health").then(health => {
  const version = health.droma_version;
  if (!version) return;
  const text = `Version ${version}`;
  el("footer-version").textContent = text;
  el("about-version").textContent = text;
}).catch(() => { /* The page works without a version label. */ });

// The datasets view's coverage matrix is loaded on first visit (see
// maybeLoadBrowseFigures): it is the heaviest figure in the app and must
// not block the landing page's API calls.
