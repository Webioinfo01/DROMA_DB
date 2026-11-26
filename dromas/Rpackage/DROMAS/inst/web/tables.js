// tables.js — one table component for the whole site.
//
// The analysis panels and the Browse Data pages read the same rows in
// different ways: sort by a column, narrow by a keyword, filter to one
// dimension, page through the result. The rules are written once here so a
// table does not behave one way on the Cross page and another way on the
// Batch page. Nothing in this file computes a statistic: the rows arrive
// from the API and the component only orders, filters and slices them.
//
// The markup is returned as a string and the controls are handled by
// delegated listeners, so a table can be built inside the same HTML string
// as the rest of a result. Each instance keeps its own state in
// `dataTables`, keyed by the `data-table-id` attribute.
//
// `esc`, `fmt`, `rowsCsv` and `downloadText` are defined by site.js. Both
// scripts are classic (deferred) scripts, so these functions exist by the
// time any table is built.

"use strict";

const DATA_TABLE_PAGE_SIZES = [10, 20, 50];
const dataTables = new Map();
let dataTableSeq = 0;

// Values that mean "nothing here": the annotations and the analysis rows use
// all three spellings. Treating them as empty puts them at the end of a sort
// and keeps them out of a filter's option list.
function dataTableEmpty(value) {
  return value == null || value === "" || value === "—" || value === "–" ||
    value === "-" || value === "NA" || value === "N/A";
}

// A column is numeric when every non-empty value in the rows is a number (or
// a string that parses as one). A declared `numeric` flag wins, which is how
// a table keeps its numeric alignment when the first page happens to contain
// only a placeholder.
function dataTableNumeric(rows, column) {
  if (typeof column.numeric === "boolean") return column.numeric;
  let seen = false;
  for (const row of rows) {
    const value = row[column.key];
    if (dataTableEmpty(value)) continue;
    if (typeof value === "number") {
      if (!Number.isFinite(value)) continue;
      seen = true;
      continue;
    }
    if (typeof value === "boolean") return false;
    const text = String(value).trim();
    if (!text) continue;
    if (!Number.isFinite(Number(text))) return false;
    seen = true;
  }
  return seen;
}

function dataTableText(row, column) {
  return column.format ? String(column.format(row[column.key], row)) :
    fmt(row[column.key], column.digits);
}

function dataTableCompare(a, b, numeric) {
  if (numeric) {
    const x = Number(a);
    const y = Number(b);
    if (Number.isFinite(x) && Number.isFinite(y)) return x - y;
  }
  return String(a).localeCompare(String(b), undefined,
    { numeric: true, sensitivity: "base" });
}

// The sort key is the column key for a browser table and the API order name
// for a server-paged table (`column.order`). Keeping it in one helper means
// the header, the comparator and the Browse request all name a column the
// same way.
function dataTableSortKey(column) {
  return column.order || column.key;
}

function dataTableSortRows(state, rows) {
  const sort = state.sort || state.defaultSort;
  if (!sort) return rows;
  const column = state.columns.find(entry => dataTableSortKey(entry) === sort.key);
  if (!column) return rows;
  const numeric = state.numeric.get(column.key) ?? dataTableNumeric(rows, column);
  const direction = sort.dir === "desc" ? -1 : 1;
  // A default order may keep groups together (ORA: up before down). A column
  // the reader clicked sorts the whole table; the group rule belongs to the
  // default only.
  const groups = !state.sort && sort.groups ? sort.groups : null;
  return rows.map((row, index) => ({ row, index })).sort((left, right) => {
    if (groups) {
      const groupOf = entry => {
        const rank = groups.order.indexOf(String(entry.row[groups.key]));
        return rank < 0 ? groups.order.length : rank;
      };
      const groupOrder = groupOf(left) - groupOf(right);
      if (groupOrder) return groupOrder;
    }
    const a = left.row[column.key];
    const b = right.row[column.key];
    const emptyA = dataTableEmpty(a);
    const emptyB = dataTableEmpty(b);
    if (emptyA && emptyB) return left.index - right.index;
    // Empty cells stay at the end in both directions: "no value" is not the
    // smallest value.
    if (emptyA) return 1;
    if (emptyB) return -1;
    const order = dataTableCompare(a, b, numeric);
    return order ? order * direction : left.index - right.index;
  }).map(entry => entry.row);
}

function dataTableSearchText(state, row) {
  const keys = state.search?.keys || state.columns.map(column => column.key);
  return keys.map(key => {
    const column = state.columnByKey.get(key);
    if (!column) return "";
    // Search both what the API sent and what the cell shows, so a reader can
    // type "CMP (PDO)" as well as the stored id.
    return `${row[key] ?? ""} ${dataTableText(row, column)}`;
  }).join(" ").toLowerCase();
}

function dataTableMatchesSearch(state, row) {
  const query = state.query.trim().toLowerCase();
  if (!query) return true;
  const haystack = dataTableSearchText(state, row);
  // Every word must be present, in any order: "breast 0.01" narrows a table
  // the same way a reader would read it.
  return query.split(/\s+/).every(term => haystack.includes(term));
}

function dataTableFilterValue(state, row, filter) {
  const column = state.filterColumns[filter.key] ?? filter.defaultColumn ?? filter.key;
  return filter.derive ? filter.derive(row, state) : row[column];
}

function dataTableMatchesFilters(state, row) {
  for (const filter of state.filters) {
    const chosen = state.filterValues[filter.key];
    if (chosen == null || chosen === "") continue;
    const value = dataTableFilterValue(state, row, filter);
    if (filter.type === "number") {
      const number = Number(value);
      const limit = Number(chosen);
      if (dataTableEmpty(value) || !Number.isFinite(number) ||
          !Number.isFinite(limit) || number > limit) {
        return false;
      }
    } else if (filter.type === "present") {
      if (dataTableEmpty(value)) return false;
    } else if (String(value) !== String(chosen)) {
      return false;
    }
  }
  return true;
}

function dataTableFilterOptions(state, filter) {
  if (filter.options) {
    return filter.options.map(option =>
      typeof option === "string" ? { value: option, label: option } : option);
  }
  const seen = new Map();
  for (const row of state.rows) {
    const value = dataTableFilterValue(state, row, filter);
    if (dataTableEmpty(value)) continue;
    const key = String(value);
    if (seen.has(key)) continue;
    seen.set(key, filter.format ? String(filter.format(value, row)) : key);
  }
  return [...seen.entries()]
    .sort((a, b) => dataTableCompare(a[1], b[1], false))
    .map(([value, label]) => ({ value, label }));
}

function dataTableView(state) {
  const rows = state.rows.filter(row =>
    dataTableMatchesSearch(state, row) && dataTableMatchesFilters(state, row));
  return dataTableSortRows(state, rows);
}

function dataTableHead(state) {
  return sortableTableHead(state.columns, state.sort || state.defaultSort,
    "data-table-sort", column => state.numeric.get(column.key));
}

// The header row shared by browser tables and the server-paged Browse Data
// tables. `attribute` lets the Browse page use its own delegated listener
// while keeping the same markup, arrows and aria-sort.
function sortableTableHead(columns, sort, attribute, numericOf) {
  return columns.map(column => {
    const key = dataTableSortKey(column);
    const numeric = typeof column.numeric === "boolean" ? column.numeric :
      (numericOf ? numericOf(column) : false);
    const active = sort && sort.key === key;
    const aria = active
      ? sort.dir === "desc" ? "descending" : "ascending" : "none";
    const icon = active ? sort.dir === "desc" ? "↓" : "↑" : "↕";
    return `<th scope="col"${numeric ? ' class="num"' : ""} aria-sort="${aria}">
      <button type="button" class="table-sort" ${attribute}="${esc(key)}">${esc(column.label)}<span class="table-sort-icon" aria-hidden="true">${icon}</span></button>
    </th>`;
  }).join("");
}

function tableBodyMarkup(rows, columns, startIndex, rowAction, numericOf) {
  return rows.map((row, index) => {
    const cells = columns.map(column => {
      const numeric = typeof column.numeric === "boolean" ? column.numeric :
        (numericOf ? numericOf(column) : false);
      return `<td${numeric ? ' class="num"' : ""}>${esc(dataTableText(row, column))}</td>`;
    }).join("");
    const action = rowAction
      ? `<td class="action"><button type="button" class="button secondary row-action" data-table-row-action="${startIndex + index}" aria-label="${esc(`${rowAction.label} ${dataTableText(row, columns[0])}`.trim())}">${esc(rowAction.label)}</button></td>`
      : "";
    return `<tr>${cells}${action}</tr>`;
  }).join("");
}

function dataTableFrame(state, rows, startIndex) {
  const actionHead = state.rowAction ? `<th scope="col">${esc(state.rowAction.header)}</th>` : "";
  return `<div class="table-frame" tabindex="0" role="region" aria-label="${esc(state.label)}" data-table-frame>
    <table>
      <thead><tr>${dataTableHead(state)}${actionHead}</tr></thead>
      <tbody data-table-body>${tableBodyMarkup(rows, state.columns, startIndex,
        state.rowAction, column => state.numeric.get(column.key))}</tbody>
    </table>
  </div>`;
}

function dataTableToolbar(state, view) {
  if (!state.search && !state.filters.length) return "";
  const controls = [];
  if (state.search) {
    controls.push(`<label class="table-search">Search
      <input type="search" data-table-search aria-label="Search ${esc(state.label)}"
        placeholder="${esc(state.search.placeholder || "Search rows")}" autocomplete="off">
    </label>`);
  }
  for (const filter of state.filters) {
    if (filter.type === "number") {
      const bounds = [
        filter.min == null ? "" : ` min="${esc(filter.min)}"`,
        filter.max == null ? "" : ` max="${esc(filter.max)}"`,
        ` step="${esc(filter.step || "any")}"`
      ].join("");
      const input = `<input type="number" data-table-filter="${esc(filter.key)}"${bounds}
        ${filter.columns ? 'aria-label="Maximum p- or q-value"' : ""}
        placeholder="${esc(filter.placeholder || "")}" autocomplete="off">`;
      if (filter.columns) {
        const id = `${state.id}-${filter.key}-column`;
        controls.push(`<div class="table-filter table-threshold">
          <label for="${esc(id)}">${esc(filter.label)}</label>
          <div class="threshold-controls">
            <select id="${esc(id)}" data-table-filter-column="${esc(filter.key)}">
              ${filter.columns.map(column => `<option value="${esc(column.key)}"${column.key === filter.defaultColumn ? " selected" : ""}>${esc(column.label)}</option>`).join("")}
            </select>
            <span aria-hidden="true">≤</span>
            ${input}
          </div>
        </div>`);
      } else {
        controls.push(`<label class="table-filter">${esc(filter.label)}${input}</label>`);
      }
      continue;
    }
    if (filter.type === "present") {
      controls.push(`<label class="table-check">
        <input type="checkbox" data-table-filter="${esc(filter.key)}"> ${esc(filter.label)}
      </label>`);
      continue;
    }
    const options = state.filterOptions.get(filter.key);
    if (!options.length) continue;
    controls.push(`<label class="table-filter">${esc(filter.label)}
      <select data-table-filter="${esc(filter.key)}">
        <option value="">All</option>
        ${options.map(option =>
          `<option value="${esc(option.value)}">${esc(option.label)}</option>`).join("")}
      </select>
    </label>`);
  }
  return `<div class="table-toolbar">
    <div class="table-toolbar-controls">${controls.join("")}</div>
    <p class="table-match" data-table-match role="status" aria-live="polite">${esc(dataTableMatchText(state, view))}</p>
    <button class="text-button table-clear" type="button" data-table-clear hidden>Clear search and filters</button>
  </div>`;
}

function dataTablePager(state, view, page) {
  if (state.size == null) return "";
  return `<div class="table-pagination" data-table-pagination${view.length <= DATA_TABLE_PAGE_SIZES[0] ? " hidden" : ""}>
    <p class="status" role="status" data-table-range>${view.length
      ? `${fmt(page.start + 1)}–${fmt(page.end)} of ${fmt(view.length)}` : ""}</p>
    <div class="page-buttons">
      <label class="page-jump">Rows
        <select data-table-size aria-label="Rows per page">
          ${DATA_TABLE_PAGE_SIZES.map(size =>
            `<option value="${size}"${size === state.size ? " selected" : ""}>${size}</option>`).join("")}
        </select>
      </label>
      <button class="button secondary" type="button" data-table-page="prev"${state.offset <= 0 ? " disabled" : ""}>Previous</button>
      <button class="button secondary" type="button" data-table-page="next"${page.end >= view.length ? " disabled" : ""}>Next</button>
    </div>
  </div>`;
}

function dataTableActions(state) {
  if (state.filename === false) return "";
  return `<div class="table-actions" role="group" aria-label="Download table">
    <span class="figure-status" role="status" data-table-status></span>
    <button class="button secondary" type="button" data-table-csv>Download CSV</button>
  </div>`;
}

function dataTablePage(state, view) {
  const pageSize = state.size == null ? Math.max(1, view.length) : state.size;
  const pageCount = Math.max(1, Math.ceil(view.length / pageSize));
  state.offset = Math.min(Math.max(0, state.offset), (pageCount - 1) * pageSize);
  const start = state.size == null ? 0 : state.offset;
  const end = state.size == null ? view.length : Math.min(view.length, state.offset + state.size);
  return { pageSize, pageCount, start, end, rows: view.slice(start, end) };
}

function dataTableMatchText(state, view) {
  const total = state.rows.length;
  if (view.length === total) return `${fmt(total)} ${total === 1 ? "row" : "rows"}`;
  return `${fmt(view.length)} of ${fmt(total)} rows`;
}

function dataTableEmptyMarkup(state, view) {
  const active = Boolean(state.query.trim()) ||
    Object.values(state.filterValues).some(value => value != null && value !== "");
  const message = state.rows.length && active
    ? "No rows match the current search and filters."
    : (state.emptyMessage || "No rows to show.");
  return `${esc(message)}${active
    ? ' <button class="text-button" type="button" data-table-clear>Clear search and filters</button>'
    : ""}`;
}

function dataTableShell(state, view) {
  const page = dataTablePage(state, view);
  return `<div class="data-table" data-table-id="${state.id}">
    ${dataTableToolbar(state, view)}
    ${view.length ? dataTableFrame(state, page.rows, page.start) :
      '<div class="table-frame" data-table-frame hidden></div>'}
    <p class="note table-empty" data-table-empty${view.length ? " hidden" : ""}>${view.length ? "" : dataTableEmptyMarkup(state, view)}</p>
    ${dataTablePager(state, view, page)}
    ${dataTableActions(state)}
  </div>`;
}

// Update the parts that depend on the current search, filters, sort or page.
// The toolbar itself is left in place: replacing the search input on every
// keystroke would take the caret with it.
function dataTableRefresh(state) {
  const root = document.querySelector(`[data-table-id="${state.id}"]`);
  if (!root) return;
  const view = dataTableView(state);
  state.viewRows = view;
  const page = dataTablePage(state, view);
  const frame = root.querySelector("[data-table-frame]");
  const empty = root.querySelector("[data-table-empty]");
  if (view.length) {
    empty.hidden = true;
    frame.outerHTML = dataTableFrame(state, page.rows, page.start);
  } else {
    frame.hidden = true;
    frame.replaceChildren();
    empty.hidden = false;
    empty.innerHTML = dataTableEmptyMarkup(state, view);
  }
  const match = root.querySelector("[data-table-match]");
  if (match) match.textContent = dataTableMatchText(state, view);
  const clear = root.querySelector(".table-toolbar [data-table-clear]");
  if (clear) {
    clear.hidden = !(state.query.trim() ||
      Object.values(state.filterValues).some(value => value != null && value !== ""));
  }
  const pager = root.querySelector("[data-table-pagination]");
  if (pager) {
    pager.hidden = view.length <= DATA_TABLE_PAGE_SIZES[0];
    const range = pager.querySelector("[data-table-range]");
    if (range) {
      range.textContent = view.length
        ? `${fmt(page.start + 1)}–${fmt(page.end)} of ${fmt(view.length)}` : "";
    }
    const previous = pager.querySelector('[data-table-page="prev"]');
    const next = pager.querySelector('[data-table-page="next"]');
    if (previous) previous.disabled = state.offset <= 0;
    if (next) next.disabled = page.end >= view.length;
    // Keep the keyboard on the pager: at the last page Next is disabled, so
    // hand the focus to Previous instead of dropping it on the body.
    if (state.focus === "prev") {
      if (previous && !previous.disabled) previous.focus({ preventScroll: true });
      else if (next && !next.disabled) next.focus({ preventScroll: true });
    } else if (state.focus === "next") {
      if (next && !next.disabled) next.focus({ preventScroll: true });
      else if (previous && !previous.disabled) previous.focus({ preventScroll: true });
    }
    state.focus = null;
  }
  const csv = root.querySelector("[data-table-csv]");
  if (csv) csv.disabled = view.length === 0;
}

function dataTableCycleSort(state, key) {
  if (!state.columns.some(column => dataTableSortKey(column) === key)) return;
  if (!state.sort || state.sort.key !== key) {
    state.sort = { key, dir: "asc" };
  } else if (state.sort.dir === "asc") {
    state.sort = { key, dir: "desc" };
  } else {
    state.sort = null;
  }
  state.offset = 0;
  dataTableRefresh(state);
}

// Build one table. Options:
//   rows, columns, label, emptyMessage
//   filename      CSV name; false removes the download control
//   pageSize     null for every row, 10/20/50 for a paged table
//   rowAction    {header, label, onClick(row, button)}
//   sort         {key, dir, groups?} default order
//   search       {keys, placeholder} or null
//   filters      [{key, label, type, derive, options, format, min, max, step,
//                   columns, defaultColumn}] columns let a numeric filter choose its column
function dataTable(options) {
  const rows = options.rows || [];
  if (!rows.length) return `<p class="note">${esc(options.emptyMessage || "No rows to show.")}</p>`;
  const columns = options.columns || [];
  const state = {
    id: `data-table-${++dataTableSeq}`,
    rows,
    columns,
    columnByKey: new Map(columns.map(column => [column.key, column])),
    label: options.label || "Table",
    emptyMessage: options.emptyMessage || "No rows to show.",
    filename: options.filename === false ? false :
      (options.filename || `DROMAS_${String(options.label || "table")
        .replace(/[^A-Za-z0-9]+/g, "_").replace(/^_|_$/g, "")}.csv`),
    size: options.pageSize === null ? null :
      (DATA_TABLE_PAGE_SIZES.includes(options.pageSize) ? options.pageSize : 10),
    rowAction: options.rowAction || null,
    search: options.search || null,
    filters: options.filters || [],
    defaultSort: options.sort || null,
    sort: null,
    query: "",
    filterValues: {},
    filterColumns: {},
    filterOptions: new Map(),
    numeric: new Map(),
    offset: 0,
    focus: null,
    searchTimer: null,
    viewRows: []
  };
  for (const column of columns) {
    state.numeric.set(column.key, dataTableNumeric(rows, column));
  }
  for (const filter of state.filters) {
    if (filter.type !== "number" && filter.type !== "present") {
      state.filterOptions.set(filter.key, dataTableFilterOptions(state, filter));
    }
  }
  // A derived filter with one value narrows nothing; keep the toolbar to the
  // dimensions that actually distinguish rows. Explicit filters (Direction)
  // stay even when the current rows happen to be one-sided.
  state.filters = state.filters.filter(filter =>
    filter.options || filter.type === "number" || filter.type === "present" ||
    (state.filterOptions.get(filter.key)?.length || 0) > 1);
  state.viewRows = dataTableView(state);
  dataTables.set(state.id, state);
  // A retuned panel replaces its tables; drop the state whose markup is no
  // longer in the page. The timeout lets the caller insert the new markup
  // first, so a batch of tables built together is not swept away.
  setTimeout(() => {
    for (const id of dataTables.keys()) {
      if (!document.querySelector(`[data-table-id="${id}"]`)) dataTables.delete(id);
    }
  }, 0);
  return dataTableShell(state, state.viewRows);
}

function dataTableState(event) {
  const root = event.target.closest("[data-table-id]");
  return root ? dataTables.get(root.dataset.tableId) : null;
}

function dataTableClear(state, input) {
  state.query = "";
  state.filterValues = {};
  state.offset = 0;
  const root = document.querySelector(`[data-table-id="${state.id}"]`);
  if (!root) return;
  const search = root.querySelector("[data-table-search]");
  if (search) search.value = "";
  for (const control of root.querySelectorAll("[data-table-filter]")) {
    if (control.type === "checkbox") control.checked = false;
    else control.value = "";
  }
  if (input) input.focus({ preventScroll: true });
  dataTableRefresh(state);
}

// --- delegated controls ----------------------------------------------------

document.addEventListener("click", event => {
  const sort = event.target.closest("[data-table-sort]");
  if (sort) {
    const state = dataTableState(event);
    if (state) {
      event.preventDefault();
      dataTableCycleSort(state, sort.dataset.tableSort);
    }
    return;
  }
  const page = event.target.closest("[data-table-page]");
  if (page) {
    const state = dataTableState(event);
    if (state) {
      state.focus = page.dataset.tablePage;
      state.offset += page.dataset.tablePage === "next" ? state.size : -state.size;
      state.offset = Math.max(0, state.offset);
      dataTableRefresh(state);
    }
    return;
  }
  const clear = event.target.closest("[data-table-clear]");
  if (clear) {
    const state = dataTableState(event);
    if (state) {
      event.preventDefault();
      dataTableClear(state, clear.closest(".table-toolbar")?.querySelector("[data-table-search]"));
    }
    return;
  }
  const csv = event.target.closest("[data-table-csv]");
  if (csv) {
    const state = dataTableState(event);
    if (!state) return;
    const keys = state.columns.map(column => column.key);
    const labels = state.columns.map(column => column.label);
    const filename = /\.csv$/i.test(state.filename) ? state.filename : `${state.filename}.csv`;
    downloadText(filename, rowsCsv(state.viewRows, keys, labels));
    const status = csv.parentElement.querySelector("[data-table-status]");
    if (status) status.textContent = `Saved ${fmt(state.viewRows.length)} rows.`;
    return;
  }
  const action = event.target.closest("[data-table-row-action]");
  if (action) {
    const state = dataTableState(event);
    const row = state?.viewRows[Number(action.dataset.tableRowAction)];
    if (row) state.rowAction.onClick(row, action);
  }
});

document.addEventListener("input", event => {
  const search = event.target.closest("[data-table-search]");
  if (search) {
    const state = dataTableState(event);
    if (!state) return;
    state.query = search.value;
    clearTimeout(state.searchTimer);
    state.searchTimer = setTimeout(() => {
      state.offset = 0;
      dataTableRefresh(state);
    }, 120);
    return;
  }
  const filter = event.target.closest('input[data-table-filter]');
  if (filter) {
    const state = dataTableState(event);
    if (!state || filter.validity.badInput || filter.validity.rangeUnderflow ||
        filter.validity.rangeOverflow) return;
    state.filterValues[filter.dataset.tableFilter] =
      filter.type === "checkbox" ? (filter.checked ? "1" : "") : filter.value;
    clearTimeout(state.searchTimer);
    state.searchTimer = setTimeout(() => {
      state.offset = 0;
      dataTableRefresh(state);
    }, 200);
  }
});

document.addEventListener("change", event => {
  const column = event.target.closest("[data-table-filter-column]");
  if (column) {
    const state = dataTableState(event);
    if (!state) return;
    state.filterColumns[column.dataset.tableFilterColumn] = column.value;
    state.offset = 0;
    dataTableRefresh(state);
    return;
  }
  const filter = event.target.closest('select[data-table-filter]');
  if (filter) {
    const state = dataTableState(event);
    if (!state) return;
    state.filterValues[filter.dataset.tableFilter] = filter.value;
    state.offset = 0;
    dataTableRefresh(state);
    return;
  }
  const size = event.target.closest("[data-table-size]");
  if (size) {
    const state = dataTableState(event);
    if (!state) return;
    state.size = DATA_TABLE_PAGE_SIZES.includes(Number(size.value))
      ? Number(size.value) : DATA_TABLE_PAGE_SIZES[0];
    state.offset = 0;
    dataTableRefresh(state);
  }
});
