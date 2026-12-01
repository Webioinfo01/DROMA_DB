'use strict';
const $ = id => document.getElementById(id);
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const num = value => Number(value || 0).toLocaleString('en-US', { maximumFractionDigits: 1 });
const bytes = value => value == null ? '—' : `${num(value / 1024 ** 3)} GB`;
const date = (value, short = false) => value ? new Date(value * 1000).toLocaleString('en-US', short ? { month: '2-digit', day: '2-digit', hour: '2-digit', minute: '2-digit' } : {}) : '—';
const names = { public: 'Public HTTPS', web: 'Website', api: 'R API', mcp: 'MCP service' };
const states = { healthy: 'Healthy', slow: 'Slow', down: 'Stopped', unresponsive: 'Unresponsive', unknown: 'Awaiting check', stale: 'Stale record' };
const pages = {
  overview: ['Overview', 'Follow every layer from the public endpoint to the analysis engine.'],
  services: ['Services', 'Inspect probe results, processes, versions and certificates.'],
  usage: ['Usage', 'Inspect requests, tool calls and response times.'],
  logs: ['Events & logs', 'Trace failures through the event timeline.'],
  account: ['Account & sessions', 'Review signed-in devices and manage active sessions.'],
};
let csrf = '', activePage = 'overview', paused = false, lastActivity = 0, refreshing = false;
let currentStatus, currentHistory = [], currentUsage;

async function api(path, options = {}) {
  const headers = { ...options.headers };
  if (options.method) headers['X-CSRF-Token'] = csrf;
  const response = await fetch(`/admin/api/${path}`, { ...options, headers, cache: 'no-store' });
  if (response.status === 401) { location.replace('/admin/login'); throw new Error('Please sign in again'); }
  const data = await response.json();
  if (!response.ok) throw new Error(data.error || `Request failed (${response.status})`);
  return data;
}
function notice(message, bad = false) {
  $('notice').textContent = message;
  $('notice').className = `notice${bad ? ' error' : ''}`;
  $('notice').hidden = !message;
}
const tag = state => `<span class="tag ${esc(state)}">${esc(states[state] || state)}</span>`;
const empty = message => `<p class="empty">${esc(message)}</p>`;
function table(headers, rows) {
  return rows.length ? `<table><thead><tr>${headers.map(h => `<th>${esc(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(row => `<tr>${row.map((cell, i) => `<td${i === 0 ? ' class="wrap"' : ''}>${cell}</td>`).join('')}</tr>`).join('')}</tbody></table>` : empty('No records in the selected period.');
}
function details(rows) {
  return `<dl class="detail-list">${rows.map(([key, value]) => `<div><dt>${esc(key)}</dt><dd>${esc(value ?? '—')}</dd></div>`).join('')}</dl>`;
}
function events(rows, limit = 100) {
  return rows.length ? rows.slice(0, limit).map(e => `<div class="event"><time>${esc(date(e.ts, true))}</time><div>${esc(e.message)}</div></div>`).join('') : empty('No status changes or sign-in events yet.');
}
function bars(rows) {
  if (!rows.length) return empty('Request trends will appear after collection starts.');
  const max = Math.max(...rows.map(r => r.count), 1), width = 800, step = width / rows.length;
  const marks = rows.map((r, i) => `<rect x="${i * step + 1}" y="${95 - r.count / max * 85}" width="${Math.max(1, step - 3)}" height="${r.count / max * 85}" fill="#729a7e"><title>${esc(date(r.ts))} · ${num(r.count)} requests</title></rect>${r.errors ? `<rect x="${i * step + 1}" y="${95 - r.errors / max * 85}" width="${Math.max(1, step - 3)}" height="${r.errors / max * 85}" fill="#bb4e40"/>` : ''}`).join('');
  return `<svg viewBox="0 0 800 100" preserveAspectRatio="none" role="img" aria-label="Requests per hour; red indicates errors"><path d="M0 95H800" stroke="#e1e6dc"/>${marks}</svg><div class="chart-axis"><span>${esc(date(rows[0].ts, true))}</span><span>${esc(date(rows.at(-1).ts, true))}</span></div>`;
}
function paintStatus(s) {
  currentStatus = s;
  $('updated').textContent = s.now ? `Collected ${date(s.now, true)}` : 'Awaiting first collection';
  const components = s.components || {};
  const allHealthy = Object.keys(components).length === 4 && Object.values(components).every(c => c.state === 'healthy');
  $('overall').textContent = s.stale ? 'Awaiting collection / stale record' : allHealthy ? 'All services healthy' : 'Attention required; see details';
  $('overall').className = `tag ${s.stale ? 'stale' : allHealthy ? 'healthy' : 'slow'}`;
  $('service-cards').innerHTML = ['public', 'web', 'api', 'mcp'].map((key, index) => {
    const c = components[key] || {}, state = s.stale ? 'stale' : c.state || 'unknown';
    return `<article class="service-card"><div class="service-top"><span class="mono">0${index + 1} / ${key.toUpperCase()}</span>${tag(state)}</div><div class="service-name">${names[key]}</div><p class="service-number">${c.ms == null ? '—' : num(c.ms)}<small>ms</small></p><p class="footnote">${esc(c.message || 'Awaiting probe result')}</p>${key === 'mcp' && c.tools ? `<p class="footnote">${num(c.tools)} tools · query verified</p>` : ''}</article>`;
  }).join('');
  const r = s.system || {};
  $('resources').innerHTML = [['Memory', r.memory_percent, `${bytes(r.memory_available)} available / ${bytes(r.memory_total)}`], ['Disk', r.disk_percent, `${bytes(r.disk_free)} available / ${bytes(r.disk_total)}`], ['Swap', r.swap_percent, `${bytes(r.swap_used)} used / ${bytes(r.swap_total)}`]].map(([label, percent, note]) => `<div class="resource-line"><div><span>${label} <strong>${percent == null ? '—' : num(percent) + '%'}</strong></span><span class="mono">${esc(note)}</span></div><meter min="0" max="100" low="70" high="90" optimum="0" value="${Number(percent || 0)}" aria-label="${label} usage"></meter></div>`).join('');
  $('load').textContent = `LOAD ${r.load ? r.load.map(v => num(v)).join(' / ') : '—'}`;
  $('machine-note').textContent = `${r.cpus || '—'} logical cores · memory uses MemAvailable · up ${num((r.uptime || 0) / 86400)} days`;
  $('commit').textContent = `CHECKOUT ${s.commit || '—'}`;
  $('service-details').innerHTML = table(['Check', 'State', 'Duration', 'Last checked', 'Result'], Object.entries(names).map(([key, name]) => {
    const c = components[key] || {};
    return [esc(name), tag(c.state || 'unknown'), c.ms == null ? '—' : num(c.ms) + ' ms', esc(date(c.checked, true)), esc(c.message || 'Awaiting check')];
  }));
  $('units').innerHTML = table(['Service', 'Process', 'State', 'Memory', 'Restarts'], Object.entries(s.units || {}).map(([, u]) => [esc(u.unit), esc(u.pid), esc(u.substate), bytes(u.memory), num(u.restarts)]));
  const health = components.api?.health || {}, cert = s.certificate || {};
  $('versions').innerHTML = details([['Checkout', s.commit], ['R package', health.droma_version ? `droma ${health.droma_version}` : '—'], ['R version', health.r_version], ['Database', health.database], ['Certificate remaining', cert.days == null ? (cert.error || 'Awaiting check') : cert.days + ' days'], ['Certificate expires', date(cert.expires)]]);
  $('collection-warnings').innerHTML = (s.warnings || []).length ? s.warnings.map(w => `<p class="error-text">${esc(w)}</p>`).join('') : empty('Collection is healthy; no warnings.');
  $('tasks').innerHTML = s.tasks?.length ? s.tasks.map(t => `<div class="event"><time>${esc(t.task_id || t.id || '')}</time><div>${esc(t.status || 'unknown')} · ${esc(t.stage || '')} ${t.done != null ? `${num(t.done)} / ${num(t.total)}` : ''}</div></div>`).join('') : empty('No queryable tasks in recent logs.');
}
function paintHistory(rows) {
  currentHistory = rows;
  const colors = { healthy: '#729a7e', slow: '#d4a75a', down: '#bb4e40', unresponsive: '#bb4e40', unknown: '#dce2d9' };
  $('health-chart').innerHTML = rows.length ? Object.entries(names).map(([key, name]) => `<div class="health-strip"><span>${name}</span><svg viewBox="0 0 800 18" preserveAspectRatio="none" role="img" aria-label="${name} status history">${rows.map((r, i) => `<rect x="${i * 800 / rows.length}" y="1" width="${800 / rows.length}" height="16" fill="${colors[r.components[key]?.state] || colors.unknown}"><title>${esc(date(r.now))} · ${esc(states[r.components[key]?.state] || 'No record')}</title></rect>`).join('')}</svg></div>`).join('') : empty('Status history appears after the first collection.');
  $('history-note').textContent = rows.length ? `Recorded interval ${date(rows[0].now, true)} — ${date(rows.at(-1).now, true)}. Green is healthy, yellow is slow, red is a failure.` : 'Accumulating monitoring records.';
}
function stats(data) {
  const h = data.http, t = data.tools;
  return [['HTTP requests', h.count, `${num(h.errors)} errors`], ['MCP tool calls', t.count, `${num(t.errors)} failures`], ['HTTP P95', `${num(h.p95_ms)} ms`, '95% of requests are faster']].map(([label, value, note]) => `<div><p class="stat-label">${label}</p><p class="stat-value">${typeof value === 'number' ? num(value) : value}</p><p class="stat-note">${note}</p></div>`).join('');
}
function paintUsage(data, overview = false) {
  const root = overview ? 'usage-summary' : 'usage-totals';
  $(root).innerHTML = stats(data);
  $(overview ? 'traffic-chart' : 'usage-chart').innerHTML = bars(data.timeline);
  if (overview) return;
  $('usage-since').textContent = `Records begin at ${date(data.since)}; periods without data are not counted as zero.`;
  for (const [id, channel] of [['tool-table', 'tools'], ['http-table', 'http']]) {
    $(id).innerHTML = table([channel === 'tools' ? 'Tool' : 'Route', 'Calls', 'Errors', 'Mean duration'], data[channel].routes.map(r => [esc(r.name), num(r.count), num(r.errors), num(r.avg_ms) + ' ms']));
  }
}
function logParams() {
  return new URLSearchParams({ service: $('log-service').value, level: $('log-level').value, since: $('log-since').value, q: $('log-query').value });
}
// A filter change refreshes at once, but two reads can overlap: the answer of
// the older request must not replace the newer one's.
let logRead = 0;
async function loadLogs() {
  if (paused) return;
  const seq = ++logRead;
  const params = logParams(), data = await api(`logs?${params}`);
  if (seq !== logRead) return;
  const target = $('log-content');
  const atBottom = target.scrollTop + target.clientHeight >= target.scrollHeight - 30;
  target.textContent = data.lines.length ? data.lines.join('\n') : 'No logs match the selected filters.';
  if (atBottom) target.scrollTop = target.scrollHeight;
  $('download-logs').href = `/admin/api/logs?${params}&download=1`;
  $('log-note').textContent = `Updated ${new Date().toLocaleTimeString('en-US')} · up to 150 entries · pause to read`;
}
// An explicit filter change is a request to see the new selection: leave the
// paused reading state, then read. The search box waits for a pause in typing.
function reloadLogs() {
  paused = false;
  $('pause-logs').textContent = 'Pause refresh';
  loadLogs().catch(e => notice(e.message, true));
}
for (const id of ['log-service', 'log-level', 'log-since']) $(id).addEventListener('change', reloadLogs);
let logQueryTimer;
$('log-query').addEventListener('input', () => {
  clearTimeout(logQueryTimer);
  logQueryTimer = setTimeout(reloadLogs, 300);
});
async function loadPage() {
  if (activePage === 'usage') paintUsage(await api(`usage?hours=${$('usage-hours').value}`));
  if (activePage === 'logs') {
    await loadLogs();
    $('all-events').innerHTML = events(await api('events'));
  }
  if (activePage === 'account') {
    const rows = await api('sessions');
    $('sessions').innerHTML = table(['Device', 'Source IP', 'Signed in', 'Last active'], rows.map(s => [esc((s.current ? 'Current device · ' : '') + s.agent), esc(s.ip), esc(date(s.created, true)), esc(date(s.seen, true))]));
  }
}
async function route() {
  activePage = location.hash.slice(1) in pages ? location.hash.slice(1) : 'overview';
  document.querySelectorAll('[data-page]').forEach(node => { node.hidden = node.dataset.page !== activePage; });
  document.querySelectorAll('[data-view]').forEach(node => { if (node.dataset.view === activePage) node.setAttribute('aria-current', 'page'); else node.removeAttribute('aria-current'); });
  const [title, description] = pages[activePage];
  $('page-title').textContent = title; $('page-description').textContent = description;
  $('breadcrumb').textContent = `DROMA / ${title}`;
  document.title = `${title} · DROMA Admin`;
  try { await loadPage(); } catch (error) { notice(error.message, true); }
}
async function refresh() {
  if (document.hidden || refreshing) return;
  refreshing = true;
  try {
    paintStatus(await api('status'));
    await loadPage();
    if (activePage === 'overview') {
      const [history, usage, rows] = await Promise.all([api('history'), api('usage'), api('events')]);
      paintHistory(history); paintUsage(usage, true); $('recent-events').innerHTML = events(rows, 4);
    }
    if (currentStatus.stale) notice('Collection is not ready or is stale; check the background service.');
    else if ($('notice').textContent.startsWith('Collection')) notice('');
  } catch (error) { notice(`Refresh failed: ${error.message}`, true); }
  finally { refreshing = false; }
}
$('logout').addEventListener('click', async () => { try { await api('logout', { method: 'POST' }); location.replace('/admin/login'); } catch (e) { notice(e.message, true); } });
$('revoke-sessions').addEventListener('click', async () => { if (!confirm('Sign out all devices, including the current session?')) return; try { await api('revoke', { method: 'POST' }); location.replace('/admin/login'); } catch (e) { notice(e.message, true); } });
$('check-now').addEventListener('click', async event => { event.currentTarget.disabled = true; try { const r = await api('check', { method: 'POST' }); notice(r.message); } catch (e) { notice(e.message, true); } finally { event.currentTarget.disabled = false; } });
$('usage-hours').addEventListener('change', () => loadPage().catch(e => notice(e.message, true)));
$('pause-logs').addEventListener('click', event => { paused = !paused; event.currentTarget.textContent = paused ? 'Resume refresh' : 'Pause refresh'; if (!paused) loadLogs().catch(e => notice(e.message, true)); });
$('log-filters').addEventListener('submit', event => { event.preventDefault(); reloadLogs(); });
window.addEventListener('hashchange', route);
document.addEventListener('visibilitychange', () => { if (!document.hidden) refresh(); });
for (const event of ['pointerdown', 'keydown', 'wheel', 'touchstart', 'focus']) document.addEventListener(event, () => {
  if (csrf && Date.now() - lastActivity > 60000) { lastActivity = Date.now(); api('keepalive', { method: 'POST' }).catch(() => {}); }
}, { passive: true, capture: true });
(async () => {
  try {
    const me = await api('me'); csrf = me.csrf;
    $('admin-name').textContent = me.username; $('account-name').textContent = me.username;
    $('session-kind').textContent = me.remember ? 'Remembered device' : 'Temporary session';
    $('session-length').textContent = me.remember ? '30 days (expires after 7 days idle)' : '12 hours (expires after 30 minutes idle)';
    await route(); await refresh(); setInterval(refresh, 10000);
  } catch (error) { notice(error.message, true); }
})();
