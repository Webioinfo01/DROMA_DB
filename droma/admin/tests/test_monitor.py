import json
import time

from droma.admin.monitor import classify, import_access, import_tools, resource_status
from droma.admin.store import Store


def test_slow_active_service_is_distinct_from_stopped_service():
    assert classify(True, False, 1) == "slow"
    assert classify(True, False, 3) == "unresponsive"
    assert classify(False, False, 1) == "down"
    assert classify(True, True, 0) == "healthy"


def test_access_ingestion_excludes_probes_admin_and_deduplicates(tmp_path):
    store = Store(tmp_path / "admin.sqlite")
    path = tmp_path / "access.jsonl"
    rows = [
        {"ts": time.time(), "method": "GET", "uri": "/api/drugs", "status": 200, "seconds": 0.1},
        {"ts": time.time(), "method": "GET", "uri": "/admin/api/status", "status": 200, "seconds": 0.1},
        {"ts": time.time(), "method": "POST", "uri": "/mcp", "status": 200, "seconds": 0.2, "monitor": "1"},
    ]
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    import_access(store, path)
    import_access(store, path)
    usage = store.usage(24)
    assert usage["http"]["count"] == 1
    assert usage["http"]["routes"][0]["name"] == "/api/drugs"
    with path.open("a") as f:
        f.write(json.dumps({**rows[0], "status": 500}) + "\n")
    import_access(store, path)
    assert store.usage(24)["http"]["errors"] == 1


def test_tool_metrics_keep_failures_and_exclude_monitoring(tmp_path):
    store = Store(tmp_path / "admin.sqlite")
    ts = time.time()
    rows = [
        {"__CURSOR": "one", "MESSAGE": 'DROMA_TOOL ' + json.dumps({"ts": ts, "tool": "drug_catalog", "ok": True, "ms": 12, "monitor": False})},
        {"__CURSOR": "two", "MESSAGE": 'DROMA_TOOL ' + json.dumps({"ts": ts, "tool": "drug_omic_pair", "ok": False, "ms": 22, "monitor": False})},
        {"__CURSOR": "three", "MESSAGE": 'DROMA_TOOL ' + json.dumps({"ts": ts, "tool": "database_coverage", "ok": True, "ms": 3, "monitor": True})},
    ]
    import_tools(store, rows)
    import_tools(store, rows)
    usage = store.usage(24)
    assert usage["tools"]["count"] == 2
    assert usage["tools"]["errors"] == 1
    assert usage["tools"]["p95_ms"] >= 12
    assert {r["name"] for r in usage["tools"]["routes"]} == {"drug_catalog", "drug_omic_pair"}
    assert sum(row["count"] for row in usage["timeline"]) == 0


def test_oversized_access_line_does_not_block_future_records(tmp_path):
    store = Store(tmp_path / "admin.sqlite")
    path = tmp_path / "access.jsonl"
    row = {"ts": time.time(), "method": "GET", "uri": "/api/drugs", "status": 200, "seconds": 0.1}
    line = json.dumps(row) + "\n"
    path.write_text(line + ("x" * 70000) + "\n" + line)
    import_access(store, path)
    assert store.usage(24)["http"]["count"] == 2


def test_access_rotation_keeps_the_unread_tail(tmp_path):
    store = Store(tmp_path / "admin.sqlite")
    path = tmp_path / "access.jsonl"
    row = {"ts": time.time(), "method": "GET", "uri": "/api/drugs", "status": 200, "seconds": 0.1}
    path.write_text(json.dumps(row) + "\n")
    import_access(store, path)
    with path.open("a") as source:
        source.write(json.dumps(row) + "\n")
    path.rename(str(path) + ".1")
    path.write_text(json.dumps(row) + "\n")
    import_access(store, path)
    assert store.usage(24)["http"]["count"] == 3


def test_machine_memory_uses_available_instead_of_free(tmp_path):
    mem = tmp_path / "meminfo"
    mem.write_text("MemTotal: 1000 kB\nMemFree: 50 kB\nMemAvailable: 700 kB\nSwapTotal: 200 kB\nSwapFree: 190 kB\n")
    result = resource_status(meminfo=mem)
    assert result["memory_percent"] == 30
    assert result["swap_percent"] == 5
