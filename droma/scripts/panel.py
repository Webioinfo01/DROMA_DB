#!/usr/bin/env python3
"""droma service panel: the web API and the MCP adapter, side by side.

A separate process with no dependency on either service: it reads their log
files and probes their ports, so one going down never hides the other's
status. The page shows up/down, PID, uptime, the API health fields and the
tail of both logs. It is for local inspection only and binds to loopback.

Environment:
    DROMA_PANEL_PORT      listen port (default 8010)
    DROMA_PANEL_API_PORT  web API port (default DROMA_PORT or 8000)
    DROMA_PANEL_MCP_PORT  MCP port (default DROMA_MCP_PORT or 8001)
    DROMA_LOG_DIR         log directory (default <repo>/scratch/logs)
"""

from __future__ import annotations

import json
import os
import re
import socket
import subprocess
import time
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PANEL_PORT = int(os.environ.get("DROMA_PANEL_PORT", "8010"))
API_PORT = int(os.environ.get(
    "DROMA_PANEL_API_PORT", os.environ.get("DROMA_PORT", "8000")))
MCP_PORT = int(os.environ.get(
    "DROMA_PANEL_MCP_PORT", os.environ.get("DROMA_MCP_PORT", "8001")))
LOG_DIR = Path(os.environ.get("DROMA_LOG_DIR", ROOT / "scratch" / "logs"))
TAIL_LINES = 18

_proc_cache: dict[int, tuple[float, int | None, str]] = {}


def port_open(port: int, timeout: float = 0.4) -> bool:
    try:
        with socket.create_connection(("127.0.0.1", port), timeout=timeout):
            return True
    except OSError:
        return False


def api_health(port: int) -> dict:
    started = time.monotonic()
    try:
        with urllib.request.urlopen(
                f"http://127.0.0.1:{port}/api/health", timeout=2) as resp:
            body = json.load(resp)
        return {"up": True, "health": body,
                "ms": round((time.monotonic() - started) * 1000)}
    except Exception as exc:  # noqa: BLE001 - any failure is "down"
        return {"up": False, "error": str(exc),
                "ms": round((time.monotonic() - started) * 1000)}


def _run(cmd: list[str]) -> str:
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=2)
        return out.stdout
    except (OSError, subprocess.SubprocessError):
        return ""


def process_info(port: int) -> tuple[int | None, str]:
    """Listening PID and its elapsed time, cached for a few seconds."""
    now = time.monotonic()
    cached = _proc_cache.get(port)
    if cached and now - cached[0] < 5:
        return cached[1], cached[2]
    pid = None
    for token in _run(["lsof", "-nP", f"-iTCP:{port}", "-sTCP:LISTEN", "-t"]).split():
        if token.isdigit():
            pid = int(token)
            break
    etime = _run(["ps", "-p", str(pid), "-o", "etime="]).strip() if pid else ""
    _proc_cache[port] = (now, pid, etime)
    return pid, etime


def tail_lines(path: Path, limit: int = TAIL_LINES) -> list[str]:
    try:
        size = path.stat().st_size
        with path.open("rb") as fh:
            fh.seek(max(0, size - 65536))
            data = fh.read()
    except OSError:
        return []
    lines = [line for line in data.decode("utf-8", "replace").splitlines()
             if line.strip()]
    # Startup noise that would otherwise fill the whole tail: one plumber
    # warning per endpoint, and the FastMCP banner frame and artwork.
    lines = [line for line in lines
             if "cannot be used to set default value" not in line
             and "Deploy free" not in line
             and not re.search(r"[\u2580-\u259f]", line)
             and not re.fullmatch(r"[\s\u2500-\u257f]*", line)]
    return lines[-limit:]


def status() -> dict:
    api = api_health(API_PORT)
    api_pid, api_etime = process_info(API_PORT)
    mcp_pid, mcp_etime = process_info(MCP_PORT)
    return {
        "now": time.strftime("%H:%M:%S"),
        "api": {
            "port": API_PORT,
            "up": api["up"],
            "ms": api["ms"],
            "health": api.get("health"),
            "error": api.get("error"),
            "pid": api_pid,
            "etime": api_etime,
            "log": str(LOG_DIR / "api.log"),
            "lines": tail_lines(LOG_DIR / "api.log"),
        },
        "mcp": {
            "port": MCP_PORT,
            "up": port_open(MCP_PORT),
            "target": f"http://127.0.0.1:{API_PORT}",
            "pid": mcp_pid,
            "etime": mcp_etime,
            "log": str(LOG_DIR / "mcp.log"),
            "lines": tail_lines(LOG_DIR / "mcp.log"),
        },
    }


PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>droma services</title>
<style>
:root {
  --bg: #0e1116; --card: #161b22; --line: #262d38; --text: #d7dee8;
  --dim: #7d8896; --ok: #3ecf8e; --bad: #f0616d; --warn: #e3b341;
}
* { box-sizing: border-box; }
body {
  margin: 0; padding: 24px; background: var(--bg); color: var(--text);
  font: 14px/1.5 -apple-system, "Helvetica Neue", "PingFang SC", sans-serif;
}
header { display: flex; align-items: baseline; gap: 12px; margin-bottom: 18px; }
h1 { font-size: 18px; margin: 0; font-weight: 600; letter-spacing: .2px; }
#stamp { color: var(--dim); font-size: 12px; }
.grid { display: grid; grid-template-columns: 1fr 1fr; gap: 16px; }
@media (max-width: 900px) { .grid { grid-template-columns: 1fr; } }
.card { background: var(--card); border: 1px solid var(--line); border-radius: 10px; }
.head { display: flex; align-items: center; gap: 10px; padding: 14px 16px; border-bottom: 1px solid var(--line); }
.dot { width: 10px; height: 10px; border-radius: 50%; background: var(--dim); flex: none; }
.dot.up { background: var(--ok); box-shadow: 0 0 10px rgba(62, 207, 142, .55); }
.dot.down { background: var(--bad); box-shadow: 0 0 10px rgba(240, 97, 109, .55); }
.name { font-weight: 600; }
.state { margin-left: auto; font-size: 12px; color: var(--dim); }
.meta { display: grid; grid-template-columns: 76px 1fr; gap: 4px 10px; padding: 12px 16px; font-size: 13px; }
.meta dt { color: var(--dim); }
.meta dd { margin: 0; font-variant-numeric: tabular-nums; }
.logs { border-top: 1px solid var(--line); padding: 10px 12px 12px; }
.logs .label { color: var(--dim); font-size: 12px; margin: 0 0 6px 4px; }
pre {
  margin: 0; height: 300px; overflow: auto; padding: 10px;
  background: #0b0e12; border: 1px solid var(--line); border-radius: 8px;
  font: 12px/1.55 ui-monospace, SFMono-Regular, Menlo, monospace;
  color: #aab4c0; white-space: pre-wrap; word-break: break-all;
}
pre .err { color: var(--bad); }
pre .warn { color: var(--warn); }
#banner { display: none; margin-bottom: 14px; padding: 10px 14px; border-radius: 8px;
  background: rgba(240, 97, 109, .12); border: 1px solid rgba(240, 97, 109, .35); color: var(--bad); }
</style>
</head>
<body>
<header>
  <h1>droma services</h1>
  <span id="stamp">loading…</span>
</header>
<div id="banner">Panel cannot reach itself (/status failed)</div>
<div class="grid">
  <section class="card">
    <div class="head"><span class="dot" id="api-dot"></span>
      <span class="name">Web / R API</span><span class="state" id="api-state"></span></div>
    <dl class="meta">
      <dt>Port</dt><dd id="api-port"></dd>
      <dt>Process</dt><dd id="api-pid"></dd>
      <dt>Uptime</dt><dd id="api-etime"></dd>
      <dt>Response</dt><dd id="api-ms"></dd>
      <dt>Database</dt><dd id="api-db"></dd>
      <dt>Size</dt><dd id="api-scale"></dd>
      <dt>Version</dt><dd id="api-version"></dd>
    </dl>
    <div class="logs"><p class="label" id="api-log"></p><pre id="api-lines"></pre></div>
  </section>
  <section class="card">
    <div class="head"><span class="dot" id="mcp-dot"></span>
      <span class="name">MCP adapter</span><span class="state" id="mcp-state"></span></div>
    <dl class="meta">
      <dt>Port</dt><dd id="mcp-port"></dd>
      <dt>Process</dt><dd id="mcp-pid"></dd>
      <dt>Uptime</dt><dd id="mcp-etime"></dd>
      <dt>Forwards to</dt><dd id="mcp-target"></dd>
    </dl>
    <div class="logs"><p class="label" id="mcp-log"></p><pre id="mcp-lines"></pre></div>
  </section>
</div>
<script>
const $ = id => document.getElementById(id);
const esc = s => s.replace(/[&<>]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;'}[c]));
const bad = line => /->\\s*[45]\\d\\d\\b|Traceback|\\bError\\b|\\berror\\b/.test(line);
const warn = line => /Warning|WARNING|warn/.test(line);

function setLines(el, lines) {
  el.innerHTML = lines.length
    ? lines.map(l => `<span class="${bad(l) ? 'err' : warn(l) ? 'warn' : ''}">${esc(l)}</span>`).join('\\n')
    : '<span>(no logs yet)</span>';
  el.scrollTop = el.scrollHeight;
}

function paint(side, s) {
  $(side + '-dot').className = 'dot ' + (s.up ? 'up' : 'down');
  $(side + '-state').textContent = s.up ? 'Running' : 'Stopped';
  $(side + '-port').textContent = ':' + s.port;
  $(side + '-pid').textContent = s.pid ? s.pid : '—';
  $(side + '-etime').textContent = s.etime || '—';
  $(side + '-log').textContent = s.log;
  setLines($(side + '-lines'), s.lines || []);
  if (side === 'api') {
    const h = s.health || {};
    $(side + '-ms').textContent = s.up ? s.ms + ' ms' : (s.error || '—');
    $(side + '-db').textContent = h.database || '—';
    $(side + '-scale').textContent = h.n_tables
      ? `${h.n_tables} tables · ${h.n_projects} projects` : '—';
    $(side + '-version').textContent = h.droma_version
      ? `droma ${h.droma_version} · R ${h.r_version}` : '—';
  } else {
    $(side + '-target').textContent = s.target;
  }
}

async function load() {
  try {
    const r = await fetch('/status', {cache: 'no-store'});
    if (!r.ok) throw new Error(r.status);
    const s = await r.json();
    paint('api', s.api); paint('mcp', s.mcp);
    $('stamp').textContent = 'Updated ' + s.now + ' · refreshes every 2 s';
    $('banner').style.display = 'none';
    document.title = (s.api.up ? '' : '⚠ web ') + (s.mcp.up ? '' : '⚠ mcp ') + 'droma services';
  } catch (e) {
    $('banner').style.display = 'block';
    $('stamp').textContent = 'Panel error: ' + e;
  }
}
load();
setInterval(load, 2000);
</script>
</body>
</html>
"""


class Handler(BaseHTTPRequestHandler):
    def do_GET(self) -> None:  # noqa: N802 - http.server API
        if self.path in ("/", "/index.html"):
            self._send(200, "text/html; charset=utf-8", PAGE.encode())
        elif self.path == "/status":
            self._send(200, "application/json; charset=utf-8",
                       json.dumps(status()).encode())
        else:
            self._send(404, "text/plain; charset=utf-8", b"not found")

    def _send(self, code: int, kind: str, body: bytes) -> None:
        self.send_response(code)
        self.send_header("Content-Type", kind)
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args) -> None:  # keep the panel's own log quiet
        pass


if __name__ == "__main__":
    server = ThreadingHTTPServer(("127.0.0.1", PANEL_PORT), Handler)
    print(f"droma panel on http://127.0.0.1:{PANEL_PORT}/ "
          f"(api :{API_PORT}, mcp :{MCP_PORT})", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
