"""Read-only collection. Browser requests read a cache and never probe R."""

import json
import os
import re
import shutil
import socket
import ssl
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from urllib.parse import urlsplit

import httpx

SERVICES = {"api": "droma-api", "mcp": "droma-mcp", "nginx": "nginx", "admin": "droma-admin"}
PROBE_HEADERS = {"X-Droma-Monitor": "1", "User-Agent": "DROMA-Monitor/1"}


def run(args, timeout=4):
    try:
        result = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
        if result.returncode:
            raise RuntimeError(result.stderr.strip()[:250] or "command failed")
        return result.stdout
    except (OSError, subprocess.SubprocessError) as exc:
        raise RuntimeError(str(exc)) from exc


def classify(active, success, failures):
    if not active:
        return "down"
    if success:
        return "healthy"
    return "slow" if failures < 3 else "unresponsive"


def resource_status(meminfo=Path("/proc/meminfo")):
    memory = {}
    try:
        for line in meminfo.read_text().splitlines():
            name, value = line.split(":", 1)
            memory[name] = int(value.split()[0]) * 1024
    except OSError:
        pass
    total, available = memory.get("MemTotal", 0), memory.get("MemAvailable", 0)
    swap, swap_free = memory.get("SwapTotal", 0), memory.get("SwapFree", 0)
    disk = shutil.disk_usage("/")
    try:
        uptime = float(Path("/proc/uptime").read_text().split()[0])
    except OSError:
        uptime = None
    return {
        "memory_total": total, "memory_available": available,
        "memory_percent": round(100 * (total - available) / total, 1) if total else None,
        "swap_total": swap, "swap_used": swap - swap_free,
        "swap_percent": round(100 * (swap - swap_free) / swap, 1) if swap else 0,
        "disk_total": disk.total, "disk_free": disk.free,
        "disk_percent": round(100 * disk.used / disk.total, 1),
        "load": list(os.getloadavg()), "cpus": os.cpu_count(), "uptime": uptime,
    }


def import_access(store, path):
    if not path.exists():
        return
    stat = path.stat()
    key = "access_cursor"
    previous = json.loads(store.meta(key, "{}"))
    if previous.get("inode") and previous["inode"] != stat.st_ino:
        rotated = Path(str(path) + ".1")
        if rotated.exists() and rotated.stat().st_ino == previous["inode"]:
            import_access(store, rotated)
    offset = previous.get("offset", 0) if previous.get("inode") == stat.st_ino else 0
    if offset > stat.st_size:
        offset = 0
    rows = []
    with path.open("rb") as source:
        source.seek(offset)
        for _ in range(5000):
            position = source.tell()
            line = source.readline(65536)
            if not line:
                break
            if not line.endswith(b"\n") and len(line) >= 65536:
                while line and not line.endswith(b"\n"):
                    line = source.readline(65536)
                continue
            if not line.endswith(b"\n"):
                source.seek(position)
                break
            try:
                r = json.loads(line)
                uri = r["uri"]
                if uri.startswith("/admin") or str(r.get("monitor", "")) == "1":
                    continue
                uri = re.sub(r"/api/tasks/[^/]+", "/api/tasks/:id", uri)
                rows.append((f"http:{stat.st_ino}:{position}", float(r["ts"]), "http", uri[:200],
                             int(r["status"]), float(r["seconds"]) * 1000))
            except (ValueError, KeyError, TypeError):
                continue
        offset = source.tell()
    store.add_requests(rows)
    store.set_meta(key, json.dumps({"inode": stat.st_ino, "offset": offset}))


def import_tools(store, entries):
    rows = []
    for entry in entries:
        message = entry.get("MESSAGE", "")
        if not isinstance(message, str) or "DROMA_TOOL " not in message:
            continue
        try:
            r = json.loads(message.split("DROMA_TOOL ", 1)[1])
            if not r.get("monitor"):
                rows.append(("tool:" + entry["__CURSOR"], float(r["ts"]), "tools",
                             r["tool"][:100], 200 if r["ok"] else 500, float(r["ms"])))
        except (ValueError, KeyError, TypeError):
            continue
    store.add_requests(rows)
    if entries:
        store.set_meta("tool_cursor", entries[-1]["__CURSOR"])


def service_info(name):
    text = run(["systemctl", "show", SERVICES[name], "--property=ActiveState,SubState,MainPID,MemoryCurrent,NRestarts,ActiveEnterTimestamp"])
    fields = dict(line.split("=", 1) for line in text.splitlines() if "=" in line)
    return {"active": fields.get("ActiveState") == "active", "unit": SERVICES[name],
            "substate": fields.get("SubState", "unknown"), "pid": fields.get("MainPID"),
            "memory": int(fields["MemoryCurrent"]) if fields.get("MemoryCurrent", "").isdigit() else None,
            "restarts": int(fields.get("NRestarts", 0)), "started": fields.get("ActiveEnterTimestamp", "")}


def journal(service, limit=150, since="-1 hour"):
    if service not in SERVICES:
        raise ValueError("Unknown service")
    return run(["journalctl", "-u", SERVICES[service], "--since", since,
                "-n", str(limit), "--no-pager", "-o", "short-iso"])


def read_logs(service, level="all", query="", since="1h"):
    if service not in (*SERVICES, "proxy") or level not in ("all", "error", "warning"):
        raise ValueError("Invalid log filter")
    periods = {"15m": "-15 minutes", "1h": "-1 hour", "24h": "-24 hours"}
    if since not in periods:
        raise ValueError("Invalid log period")
    if service == "proxy":
        path = Path("/var/log/nginx/droma-error.log")
        with path.open("rb") as source:
            source.seek(max(0, path.stat().st_size - 128000))
            lines = source.read().decode("utf-8", "replace").splitlines()[-300:]
        # Nginx error records have a different timestamp format from journald.
        cutoff = time.time() - {"15m": 900, "1h": 3600, "24h": 86400}[since]
        filtered = []
        for line in lines:
            try:
                if datetime.strptime(line[:19], "%Y/%m/%d %H:%M:%S").timestamp() >= cutoff:
                    filtered.append(line)
            except ValueError:
                pass
        lines = filtered
    else:
        lines = journal(service, 300, periods[since]).splitlines()
    if level == "error":
        lines = [line for line in lines if re.search(r"error|failed|exception|traceback|-> 5\d\d|\[crit\]|\[emerg\]", line, re.I)]
    elif level == "warning":
        lines = [line for line in lines if re.search(r"warn|error|failed|exception", line, re.I)]
    if query:
        lines = [line for line in lines if query.lower() in line.lower()]
    return lines[-150:]


def json_rpc(client, url, body, headers):
    with client.stream("POST", url, json=body, headers=headers) as response:
        response.raise_for_status()
        session_id = response.headers.get("mcp-session-id")
        if response.status_code == 202:
            return {}, session_id
        if "application/json" in response.headers.get("content-type", ""):
            data = json.loads(response.read())
        else:
            data = None
            for line in response.iter_lines():
                if line.startswith("data: "):
                    candidate = json.loads(line[6:])
                    if candidate.get("id") == body.get("id"):
                        data = candidate
                        break
            if data is None:
                raise ValueError("MCP response was incomplete")
        if data.get("error"):
            raise ValueError(str(data["error"].get("message", "MCP error")))
        return data.get("result", {}), session_id


def probe_mcp(url):
    started, session_id = time.monotonic(), None
    headers = {**PROBE_HEADERS, "Accept": "application/json, text/event-stream"}
    with httpx.Client(timeout=5, trust_env=False) as client:
        try:
            _, session_id = json_rpc(client, url, {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
                "protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "DROMA-Monitor", "version": "1"}}}, headers)
            if session_id:
                headers["mcp-session-id"] = session_id
            json_rpc(client, url, {"jsonrpc": "2.0", "method": "notifications/initialized"}, headers)
            tools, _ = json_rpc(client, url, {"jsonrpc": "2.0", "id": 2, "method": "tools/list"}, headers)
            result, _ = json_rpc(client, url, {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {
                "name": "database_coverage", "arguments": {}}}, headers)
            if result.get("isError"):
                raise ValueError("MCP tool could not reach the API")
            content = result.get("content", [])
            summary = next(json.loads(b["text"]) for b in content if b["type"] == "text")
            if summary.get("status") != "ok":
                raise ValueError("MCP coverage probe failed")
            return {"ok": True, "ms": round((time.monotonic() - started) * 1000), "tools": len(tools["tools"]),
                    "message": "Handshake, tool discovery and database query succeeded"}
        finally:
            if session_id:
                try:
                    client.delete(url, headers=headers, timeout=2)
                except httpx.HTTPError:
                    pass


def probe_http(url, homepage=False):
    started = time.monotonic()
    with httpx.Client(timeout=5, trust_env=False) as client:
        response = client.get(url, headers=PROBE_HEADERS)
        response.raise_for_status()
        if homepage:
            if "DROMA" not in response.text:
                raise ValueError("Unexpected homepage")
            health = {}
        else:
            health = response.json()
            if health.get("status") != "ok":
                raise ValueError("Health status is not ok")
    return {"ok": True, "ms": round((time.monotonic() - started) * 1000), "health": health,
            "message": "Homepage is reachable" if homepage else "Health check succeeded"}


def certificate(origin):
    host = urlsplit(origin).hostname
    with socket.create_connection((host, 443), timeout=4) as connection:
        with ssl.create_default_context().wrap_socket(connection, server_hostname=host) as tls:
            expires = ssl.cert_time_to_seconds(tls.getpeercert()["notAfter"])
    return {"expires": expires, "days": int((expires - time.time()) / 86400)}


class Monitor:
    def __init__(self, config, store):
        self.config, self.store = config, store
        self.lock = threading.Lock()
        self.snapshot = {"now": None, "components": {}, "tasks": [], "system": {}}
        self.failures = {}
        self.last_deep = self.last_sample = 0

    def current(self):
        with self.lock:
            return {**self.snapshot, "stale": not self.snapshot["now"] or time.time() - self.snapshot["now"] > 60}

    def check(self, name, call, unit=None):
        try:
            result = call()
            self.failures[name] = 0
        except Exception as exc:
            self.failures[name] = self.failures.get(name, 0) + 1
            result = {"ok": False, "ms": None, "message": str(exc)[:300]}
        active = unit.get("active", True) if unit else True
        result.update(state=classify(active, result["ok"], self.failures[name]), checked=time.time(), service=unit)
        return result

    def collect(self, force=False):
        old = self.current()
        units, warnings = {}, []
        for name in SERVICES:
            try:
                units[name] = service_info(name)
            except RuntimeError as exc:
                warnings.append(f"{name}: {exc}")
        deep = force or time.time() - self.last_deep >= 60
        components = dict(old["components"])
        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs = {"api": pool.submit(self.check, "api", lambda: probe_http(self.config.api_url + "/api/health"), units.get("api"))}
            if deep:
                jobs.update({
                    "web": pool.submit(self.check, "web", lambda: probe_http(self.config.api_url + "/", True), units.get("api")),
                    "mcp": pool.submit(self.check, "mcp", lambda: probe_mcp(self.config.mcp_url), units.get("mcp")),
                    "public": pool.submit(self.check, "public", lambda: probe_http(self.config.origin + "/api/health"), units.get("nginx")),
                })
            for name, future in jobs.items():
                components[name] = future.result()
        if deep:
            self.last_deep = time.time()
            try:
                cert = certificate(self.config.origin)
            except Exception as exc:
                cert = {"error": str(exc)[:200]}
        else:
            cert = old.get("certificate", {})
        for name, result in components.items():
            previous = old["components"].get(name)
            if previous and result["state"] != previous["state"]:
                self.store.event("health", f"{name}: {previous['state']} → {result['state']} · {result['message']}")
        for source, importer in (("Access log", lambda: import_access(self.store, self.config.access_log)), ("MCP call log", self.import_journal)):
            try:
                importer()
            except (OSError, RuntimeError, ValueError) as exc:
                warnings.append(f"{source}: {exc}")
        tasks = []
        try:
            text = journal("api", 100)
            ids = list(dict.fromkeys(re.findall(r"/api/tasks/(\d{14}-\d{6})", text)))[-3:]
            with httpx.Client(timeout=2, trust_env=False) as client:
                for task_id in ids:
                    response = client.get(self.config.api_url + "/api/tasks/" + task_id, headers=PROBE_HEADERS)
                    if response.status_code == 200:
                        tasks.append({**response.json(), "task_id": task_id})
        except (RuntimeError, httpx.HTTPError):
            pass
        try:
            commit = run(["git", "-c", f"safe.directory={self.config.repo}", "-C", str(self.config.repo), "rev-parse", "--short", "HEAD"]).strip()
        except RuntimeError:
            commit = "unknown"
        snapshot = {"now": time.time(), "components": components, "units": units,
                    "system": resource_status(), "certificate": cert, "tasks": tasks,
                    "commit": commit, "warnings": warnings}
        with self.lock:
            self.snapshot = snapshot
        if time.time() - self.last_sample >= 60:
            self.store.record_sample(snapshot)
            self.store.prune()
            self.last_sample = time.time()

    def import_journal(self):
        args = ["journalctl", "-u", "droma-mcp", "--no-pager", "-o", "json", "-g", "DROMA_TOOL ", "-n", "2000"]
        cursor = self.store.meta("tool_cursor")
        if cursor:
            args += ["--after-cursor", cursor]
        else:
            args += ["--since", "-1 hour"]
        try:
            text = run(args)
        except RuntimeError:
            if not cursor:
                raise
            text = run(args[:-2] + ["--since", "-1 hour"])
        import_tools(self.store, [json.loads(line) for line in text.splitlines() if line.startswith("{")])
