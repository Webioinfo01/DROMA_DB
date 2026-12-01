'use strict';
const $ = id => document.getElementById(id);
const esc = value => String(value ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const num = value => Number(value || 0).toLocaleString('zh-CN', { maximumFractionDigits: 1 });
const bytes = value => value == null ? '—' : `${num(value / 1024 ** 3)} GB`;
const date = (value, short = false) => value ? new Date(value * 1000).toLocaleString('zh-CN', short ? { month: '2-digit', day: '2-digit', hour: '2-digit', minute: '2-digit' } : {}) : '—';
const names = { public: '公网 HTTPS', web: '网站首页', api: 'R API', mcp: 'MCP 服务' };
const states = { healthy: '正常', slow: '响应缓慢', down: '已停止', unresponsive: '无响应', unknown: '等待检测', stale: '记录过期' };
const pages = {
  overview: ['运行总览', '从公网入口到分析引擎，查看每一层的状态。'],
  services: ['服务详情', '查看检测结果、进程、版本与证书。'],
  usage: ['使用统计', '了解请求、工具调用与响应耗时。'],
  logs: ['事件与日志', '沿着异常时间线，找到故障原因。'],
  account: ['账号与会话', '查看登录设备，管理当前有效会话。'],
};
let csrf = '', activePage = 'overview', paused = false, lastActivity = 0, refreshing = false;
let currentStatus, currentHistory = [], currentUsage;

async function api(path, options = {}) {
  const headers = { ...options.headers };
  if (options.method) headers['X-CSRF-Token'] = csrf;
  const response = await fetch(`/admin/api/${path}`, { ...options, headers, cache: 'no-store' });
  if (response.status === 401) { location.replace('/admin/login'); throw new Error('请重新登录'); }
  const data = await response.json();
  if (!response.ok) throw new Error(data.error || `请求失败 (${response.status})`);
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
  return rows.length ? `<table><thead><tr>${headers.map(h => `<th>${esc(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(row => `<tr>${row.map((cell, i) => `<td${i === 0 ? ' class="wrap"' : ''}>${cell}</td>`).join('')}</tr>`).join('')}</tbody></table>` : empty('所选时间内暂无记录。');
}
function details(rows) {
  return `<dl class="detail-list">${rows.map(([key, value]) => `<div><dt>${esc(key)}</dt><dd>${esc(value ?? '—')}</dd></div>`).join('')}</dl>`;
}
function events(rows, limit = 100) {
  return rows.length ? rows.slice(0, limit).map(e => `<div class="event"><time>${esc(date(e.ts, true))}</time><div>${esc(e.message)}</div></div>`).join('') : empty('暂无状态变化或登录事件。');
}
function bars(rows) {
  if (!rows.length) return empty('统计开始后，请求趋势将在这里出现。');
  const max = Math.max(...rows.map(r => r.count), 1), width = 800, step = width / rows.length;
  const marks = rows.map((r, i) => `<rect x="${i * step + 1}" y="${95 - r.count / max * 85}" width="${Math.max(1, step - 3)}" height="${r.count / max * 85}" fill="#729a7e"><title>${esc(date(r.ts))} · ${num(r.count)} 次请求</title></rect>${r.errors ? `<rect x="${i * step + 1}" y="${95 - r.errors / max * 85}" width="${Math.max(1, step - 3)}" height="${r.errors / max * 85}" fill="#bb4e40"/>` : ''}`).join('');
  return `<svg viewBox="0 0 800 100" preserveAspectRatio="none" role="img" aria-label="每小时请求量；红色为错误"><path d="M0 95H800" stroke="#e1e6dc"/>${marks}</svg><div class="chart-axis"><span>${esc(date(rows[0].ts, true))}</span><span>${esc(date(rows.at(-1).ts, true))}</span></div>`;
}
function paintStatus(s) {
  currentStatus = s;
  $('updated').textContent = s.now ? `采集于 ${date(s.now, true)}` : '等待首次采集';
  const components = s.components || {};
  const allHealthy = Object.keys(components).length === 4 && Object.values(components).every(c => c.state === 'healthy');
  $('overall').textContent = s.stale ? '等待采集 / 记录过期' : allHealthy ? '所有服务正常' : '存在异常，请查看详情';
  $('overall').className = `tag ${s.stale ? 'stale' : allHealthy ? 'healthy' : 'slow'}`;
  $('service-cards').innerHTML = ['public', 'web', 'api', 'mcp'].map((key, index) => {
    const c = components[key] || {}, state = s.stale ? 'stale' : c.state || 'unknown';
    return `<article class="service-card"><div class="service-top"><span class="mono">0${index + 1} / ${key.toUpperCase()}</span>${tag(state)}</div><div class="service-name">${names[key]}</div><p class="service-number">${c.ms == null ? '—' : num(c.ms)}<small>ms</small></p><p class="footnote">${esc(c.message || '等待检测结果')}</p>${key === 'mcp' && c.tools ? `<p class="footnote">${num(c.tools)} 个工具 · 查询验证通过</p>` : ''}</article>`;
  }).join('');
  const r = s.system || {};
  $('resources').innerHTML = [['内存', r.memory_percent, `${bytes(r.memory_available)} 可用 / ${bytes(r.memory_total)}`], ['磁盘', r.disk_percent, `${bytes(r.disk_free)} 可用 / ${bytes(r.disk_total)}`], ['Swap', r.swap_percent, `${bytes(r.swap_used)} 已用 / ${bytes(r.swap_total)}`]].map(([label, percent, note]) => `<div class="resource-line"><div><span>${label} <strong>${percent == null ? '—' : num(percent) + '%'}</strong></span><span class="mono">${esc(note)}</span></div><meter min="0" max="100" low="70" high="90" optimum="0" value="${Number(percent || 0)}" aria-label="${label}占用"></meter></div>`).join('');
  $('load').textContent = `LOAD ${r.load ? r.load.map(v => num(v)).join(' / ') : '—'}`;
  $('machine-note').textContent = `${r.cpus || '—'} 个逻辑核心 · 内存按 MemAvailable 计算 · 已运行 ${num((r.uptime || 0) / 86400)} 天`;
  $('commit').textContent = `CHECKOUT ${s.commit || '—'}`;
  $('service-details').innerHTML = table(['检测项', '状态', '耗时', '最后检查', '结果'], Object.entries(names).map(([key, name]) => {
    const c = components[key] || {};
    return [esc(name), tag(c.state || 'unknown'), c.ms == null ? '—' : num(c.ms) + ' ms', esc(date(c.checked, true)), esc(c.message || '等待检测')];
  }));
  $('units').innerHTML = table(['服务', '进程', '状态', '内存', '重启次数'], Object.entries(s.units || {}).map(([, u]) => [esc(u.unit), esc(u.pid), esc(u.substate), bytes(u.memory), num(u.restarts)]));
  const health = components.api?.health || {}, cert = s.certificate || {};
  $('versions').innerHTML = details([['代码检出', s.commit], ['R 包', health.droma_version ? `droma ${health.droma_version}` : '—'], ['R 版本', health.r_version], ['数据库', health.database], ['证书剩余', cert.days == null ? (cert.error || '等待检测') : cert.days + ' 天'], ['证书到期', date(cert.expires)]]);
  $('collection-warnings').innerHTML = (s.warnings || []).length ? s.warnings.map(w => `<p class="error-text">${esc(w)}</p>`).join('') : empty('采集正常，无额外提示。');
  $('tasks').innerHTML = s.tasks?.length ? s.tasks.map(t => `<div class="event"><time>${esc(t.task_id || t.id || '')}</time><div>${esc(t.status || 'unknown')} · ${esc(t.stage || '')} ${t.done != null ? `${num(t.done)} / ${num(t.total)}` : ''}</div></div>`).join('') : empty('最近日志中没有可查询的任务记录。');
}
function paintHistory(rows) {
  currentHistory = rows;
  const colors = { healthy: '#729a7e', slow: '#d4a75a', down: '#bb4e40', unresponsive: '#bb4e40', unknown: '#dce2d9' };
  $('health-chart').innerHTML = rows.length ? Object.entries(names).map(([key, name]) => `<div class="health-strip"><span>${name}</span><svg viewBox="0 0 800 18" preserveAspectRatio="none" role="img" aria-label="${name}历史状态">${rows.map((r, i) => `<rect x="${i * 800 / rows.length}" y="1" width="${800 / rows.length}" height="16" fill="${colors[r.components[key]?.state] || colors.unknown}"><title>${esc(date(r.now))} · ${esc(states[r.components[key]?.state] || '无记录')}</title></rect>`).join('')}</svg></div>`).join('') : empty('首次采集后会显示状态历史。');
  $('history-note').textContent = rows.length ? `记录区间 ${date(rows[0].now, true)} — ${date(rows.at(-1).now, true)}。绿色正常，黄色缓慢，红色异常。` : '正在积累监测记录。';
}
function stats(data) {
  const h = data.http, t = data.tools;
  return [['HTTP 请求', h.count, `${num(h.errors)} 次错误`], ['MCP 工具调用', t.count, `${num(t.errors)} 次失败`], ['HTTP P95', `${num(h.p95_ms)} ms`, '95% 请求低于该耗时']].map(([label, value, note]) => `<div><p class="stat-label">${label}</p><p class="stat-value">${typeof value === 'number' ? num(value) : value}</p><p class="stat-note">${note}</p></div>`).join('');
}
function paintUsage(data, overview = false) {
  const root = overview ? 'usage-summary' : 'usage-totals';
  $(root).innerHTML = stats(data);
  $(overview ? 'traffic-chart' : 'usage-chart').innerHTML = bars(data.timeline);
  if (overview) return;
  $('usage-since').textContent = `统计记录始于 ${date(data.since)}；尚未积累的时间不计为零。`;
  for (const [id, channel] of [['tool-table', 'tools'], ['http-table', 'http']]) {
    $(id).innerHTML = table([channel === 'tools' ? '工具' : '路由', '调用', '错误', '平均耗时'], data[channel].routes.map(r => [esc(r.name), num(r.count), num(r.errors), num(r.avg_ms) + ' ms']));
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
  target.textContent = data.lines.length ? data.lines.join('\n') : '所选条件下没有日志。';
  if (atBottom) target.scrollTop = target.scrollHeight;
  $('download-logs').href = `/admin/api/logs?${params}&download=1`;
  $('log-note').textContent = `最近更新 ${new Date().toLocaleTimeString('zh-CN')} · 最多 150 条 · 可暂停后阅读`;
}
// An explicit filter change is a request to see the new selection: leave the
// paused reading state, then read. The search box waits for a pause in typing.
function reloadLogs() {
  paused = false;
  $('pause-logs').textContent = '暂停刷新';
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
    $('sessions').innerHTML = table(['设备', '来源 IP', '登录时间', '最近操作'], rows.map(s => [esc((s.current ? '当前设备 · ' : '') + s.agent), esc(s.ip), esc(date(s.created, true)), esc(date(s.seen, true))]));
  }
}
async function route() {
  activePage = location.hash.slice(1) in pages ? location.hash.slice(1) : 'overview';
  document.querySelectorAll('[data-page]').forEach(node => { node.hidden = node.dataset.page !== activePage; });
  document.querySelectorAll('[data-view]').forEach(node => { if (node.dataset.view === activePage) node.setAttribute('aria-current', 'page'); else node.removeAttribute('aria-current'); });
  const [title, description] = pages[activePage];
  $('page-title').textContent = title; $('page-description').textContent = description;
  $('breadcrumb').textContent = `DROMA / ${title}`;
  document.title = `${title} · DROMA 管理后台`;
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
    if (currentStatus.stale) notice('采集结果尚未就绪或已过期，请查看后台服务状态。');
    else if ($('notice').textContent.startsWith('采集结果')) notice('');
  } catch (error) { notice(`暂时无法刷新：${error.message}`, true); }
  finally { refreshing = false; }
}
$('logout').addEventListener('click', async () => { try { await api('logout', { method: 'POST' }); location.replace('/admin/login'); } catch (e) { notice(e.message, true); } });
$('revoke-sessions').addEventListener('click', async () => { if (!confirm('退出所有设备，包括当前会话？')) return; try { await api('revoke', { method: 'POST' }); location.replace('/admin/login'); } catch (e) { notice(e.message, true); } });
$('check-now').addEventListener('click', async event => { event.currentTarget.disabled = true; try { const r = await api('check', { method: 'POST' }); notice(r.message); } catch (e) { notice(e.message, true); } finally { event.currentTarget.disabled = false; } });
$('usage-hours').addEventListener('change', () => loadPage().catch(e => notice(e.message, true)));
$('pause-logs').addEventListener('click', event => { paused = !paused; event.currentTarget.textContent = paused ? '继续刷新' : '暂停刷新'; if (!paused) loadLogs().catch(e => notice(e.message, true)); });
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
    $('session-kind').textContent = me.remember ? '已记住此设备' : '临时会话';
    $('session-length').textContent = me.remember ? '30 天（闲置 7 天过期）' : '12 小时（闲置 30 分钟过期）';
    await route(); await refresh(); setInterval(refresh, 10000);
  } catch (error) { notice(error.message, true); }
})();
