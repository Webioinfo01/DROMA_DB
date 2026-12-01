"""MCP contracts, with only the HTTP boundary replaced. No R service needed."""

import asyncio
import base64
import json

import httpx
import pytest
from fastmcp import Client
from starlette.requests import Request

import server


PLOT_CALLS = [
    ("library_overview", {}, "/api/inventory_plot", ["matrix"]),
    ("drug_response_profile", {"drug": "Paclitaxel"},
     "/api/drug_feature_plot", ["datasets"]),
    ("drug_omic_pair", {"project": "CCLE", "drug": "Paclitaxel", "feature": "TP53"},
     "/api/pair", ["scatter", "forest"]),
    ("cross_dataset_pair", {}, "/api/tasks/screen-1/result", ["grid", "forest"]),
    ("batch_screen", {"project": "CCLE", "drug": "Paclitaxel"},
     "/api/tasks/screen-1/result", ["volcano"]),
    ("batch_screen_advanced", {"drug_projects": ["CCLE"], "omic_projects": ["CCLE"],
                               "drug": "Paclitaxel"},
     "/api/tasks/screen-1/result", ["volcano"]),
    ("enrich", {"collection": "hallmark", "genes": ["TP53"]},
     "/api/enrich", ["gsea", "ora"]),
    ("clinical_validate", {"drug": "Paclitaxel", "feature": "TP53"},
     "/api/clinical", ["forest", "cohorts", "roc"]),
]
FILE_BYTES = {"png": b"\x89PNG\r\n\x1a\n", "svg": b"<svg xmlns='http://www.w3.org/2000/svg'/>",
              "pdf": b"%PDF-1.4\n"}
MIME = {"png": "image/png", "svg": "image/svg+xml", "pdf": "application/pdf"}


def json_block(result):
    return json.loads(next(block.text for block in result.content if block.type == "text"))


@pytest.fixture
def api(monkeypatch):
    requests = []
    plot_names = {path: names for _, _, path, names in PLOT_CALLS}
    task_kind = ["advanced"]
    task_params = [{}]

    def respond(request):
        params = (json.loads(request.content) if request.method == "POST"
                  else dict(request.url.params))
        requests.append((request.url.path, params))
        path = request.url.path
        if path == "/api/tasks":
            task_kind[0] = params["kind"]
            task_params[0] = params["params"]
            return httpx.Response(200, json={"task_id": "screen-1"})
        if path == "/api/tasks/screen-1":
            return httpx.Response(200, json={"status": "done"})
        fmt = params.get("format", "png")
        names = plot_names.get(path, [])
        if path == "/api/tasks/screen-1/result":
            names = ["grid", "forest"] if task_kind[0] == "cross" else ["volcano"]
        encoded = base64.b64encode(FILE_BYTES[fmt]).decode()
        rows = [{"feature_id": "TP53", "effect_size": 0.2, "p_value": 0.01}]
        body = {
            "status": "ok", "view": names[0] if names else "datasets",
            "drug": "Paclitaxel", "feature": "TP53", "project": "CCLE",
            "feature_type": "mRNA", "metric": "auc", "meta": {},
            "data": rows, "n_datasets": 1, "datasets": [{
                "project": "CCLE", "dataset_type": "CellLine", "n_samples": 3,
                "n_measured": 3}],
            "n_combinations": 1, "n_features": 100, "n_significant": 1,
            "reason": "", "skipped": [], "roc_auc": 0.6,
            "dedup": task_params[0].get("dedup", True),
            "pairs": {"CCLE": {"samples": ["A"], "expression": [1.5], "drug": [0.2]}},
            "plots": {name: encoded for name in names}, "plot": encoded,
            "plot_data": {name: rows for name in names},
        }
        if path in ("/api/inventory_plot", "/api/drug_feature_plot"):
            body["plot_data"] = rows
        if path == "/api/enrich":
            body.update(collection="hallmark", method="both", source_kind="list",
                        data={"gsea": rows, "ora": rows})
        if params.get("plot_data") in (False, "false", "0"):
            body["plot_data"] = None
        return httpx.Response(200, json=body)

    with httpx.Client(transport=httpx.MockTransport(respond)) as client:
        monkeypatch.setattr(server, "_client", client)
        yield requests


def test_screen_waits_for_its_turn_in_the_server_queue(monkeypatch):
    """The server queues screens itself: one submit, then poll until the
    task has run. A queued status with a position is not an error."""
    submits = []
    statuses = iter([
        {"status": "queued", "queue_position": 2},
        {"status": "queued", "queue_position": 1},
        {"status": "running", "queue_position": 0, "stage": "computing", "progress": 0.5},
        {"status": "done", "queue_position": 0},
    ])

    def respond(request):
        path = request.url.path
        if path == "/api/tasks":
            submits.append(json.loads(request.content))
            return httpx.Response(200, json={"status": "queued", "task_id": "screen-1"})
        if path == "/api/tasks/screen-1":
            return httpx.Response(200, json=next(statuses))
        if path == "/api/tasks/screen-1/result":
            return httpx.Response(200, json={"status": "ok", "plots": {}, "data": []})
        raise AssertionError(path)

    monkeypatch.setattr(server, "POLL_SECONDS", 0)
    with httpx.Client(transport=httpx.MockTransport(respond)) as client:
        monkeypatch.setattr(server, "_client", client)
        result = server._run_task("advanced", {"drug": "Paclitaxel"})
    assert len(submits) == 1
    assert result["status"] == "ok"


def test_full_queue_is_reported_at_once(monkeypatch):
    """A 429 from the API means the queue is full; the adapter says so instead
    of retrying a submit the server has already refused."""
    submits = []

    def respond(request):
        submits.append(request.url.path)
        return httpx.Response(429, json={"status": "queue_full",
                                         "message": "The screen queue is full (20 waiting)"})

    with httpx.Client(transport=httpx.MockTransport(respond)) as client:
        monkeypatch.setattr(server, "_client", client)
        monkeypatch.setattr(server, "POLL_SECONDS", 0)
        with pytest.raises(server.ToolError, match="queue is full"):
            server._run_task("advanced", {"drug": "Paclitaxel"})
    assert submits == ["/api/tasks"]


def test_a_poll_failure_releases_its_unfinished_task(monkeypatch):
    posts = []
    def post(path, payload):
        posts.append(path)
        return {"task_id": "screen-1"} if path == "/api/tasks" else {"status": "cancelling"}
    def get(path, params=None):
        raise server.ToolError("connection lost")
    monkeypatch.setattr(server, "_post", post)
    monkeypatch.setattr(server, "_get", get)
    with pytest.raises(server.ToolError, match="connection lost"):
        server._run_task("batch", {"project": "CCLE", "drug": "Paclitaxel"})
    assert posts == ["/api/tasks", "/api/tasks/screen-1/cancel"]


@pytest.mark.parametrize("peer,forwarded,expected", [
    ("127.0.0.1", "203.0.113.1", "203.0.113.1"),
    ("203.0.113.2", "203.0.113.1", "203.0.113.2"),
    ("127.0.0.1", "invalid,header", None),
])
def test_mcp_forwards_the_client_without_allowing_a_remote_header_override(monkeypatch, peer, forwarded, expected):
    request = Request({"type": "http", "client": (peer, 1234),
                       "headers": [(b"x-real-ip", forwarded.encode())]})
    monkeypatch.setattr(server, "get_http_request", lambda: request)
    assert server._headers().get("X-Real-IP") == expected


def test_a_screen_that_never_gets_its_turn_gives_up_after_queue_wait(monkeypatch):
    """QUEUE_WAIT bounds the wait for a turn: a screen that is still queued
    when it runs out is cancelled and reported, not waited on forever."""
    ticks = iter([0.0, 1.0, 2.0, 3.0, 4.0, 100.0])
    calls = []

    def monotonic():
        value = next(ticks)
        calls.append(value)
        return value

    monkeypatch.setattr(server.time, "monotonic", monotonic)
    monkeypatch.setattr(server, "QUEUE_WAIT", 5.0)
    monkeypatch.setattr(server, "POLL_SECONDS", 0)
    paths = []

    def respond(request):
        path = request.url.path
        paths.append(path)
        if path == "/api/tasks":
            return httpx.Response(200, json={"status": "queued", "task_id": "screen-1"})
        if path == "/api/tasks/screen-1/cancel":
            return httpx.Response(200, json={"status": "cancelled"})
        if path == "/api/tasks/screen-1":
            return httpx.Response(200, json={"status": "queued", "queue_position": 3})
        raise AssertionError(path)

    with httpx.Client(transport=httpx.MockTransport(respond)) as client:
        monkeypatch.setattr(server, "_client", client)
        with pytest.raises(server.ToolError, match="request budget"):
            server._run_task("advanced", {"drug": "Paclitaxel"})
    # the waiter is taken back out of the queue, not left behind to run later
    assert "/api/tasks/screen-1/cancel" in paths


def test_the_request_budget_also_stops_a_screen_that_is_running(monkeypatch):
    """A long running screen must not leave the MCP request alive indefinitely."""
    ticks = iter([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0])
    monkeypatch.setattr(server.time, "monotonic", lambda: next(ticks))
    monkeypatch.setattr(server, "QUEUE_WAIT", 1.0)
    monkeypatch.setattr(server, "POLL_SECONDS", 0)
    statuses = iter([{"status": "queued", "queue_position": 1},
                     {"status": "running", "progress": 0.1},
                     {"status": "running", "progress": 0.9},
                     {"status": "done"}])

    def respond(request):
        path = request.url.path
        if path == "/api/tasks":
            return httpx.Response(200, json={"status": "queued", "task_id": "screen-1"})
        if path == "/api/tasks/screen-1":
            return httpx.Response(200, json=next(statuses))
        if path == "/api/tasks/screen-1/result":
            return httpx.Response(200, json={"status": "ok"})
        if path == "/api/tasks/screen-1/cancel":
            return httpx.Response(200, json={"status": "cancelling"})
        raise AssertionError(path)

    with httpx.Client(transport=httpx.MockTransport(respond)) as client:
        monkeypatch.setattr(server, "_client", client)
        with pytest.raises(server.ToolError, match="request budget"):
            server._run_task("advanced", {"drug": "Paclitaxel"})


@pytest.mark.parametrize("name,args,path,names", PLOT_CALLS)
@pytest.mark.parametrize("fmt", ["svg", "pdf"])
def test_vector_files_keep_mime_names_and_source_data(api, name, args, path, names, fmt):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool(name, {**args, "format": fmt,
                                                   "include_plot_data": True})
        summary = json_block(result)
        assert [f["name"] for f in summary["figures"]] == names
        assert set(summary["plot_data"]) == set(names)
        for figure in summary["figures"]:
            block = result.content[figure["content_index"]]
            assert block.type == "resource"
            assert block.resource.model_dump(by_alias=True)["mimeType"] == MIME[fmt]
            assert str(block.resource.uri).endswith(f"/{figure['name']}.{fmt}")
            assert base64.b64decode(block.resource.blob) == FILE_BYTES[fmt]
        assert next(p for pth, p in api if pth == path)["format"] == fmt
        if name == "cross_dataset_pair":
            assert summary["plot_data"]["grid"] == [
                {"dataset": "CCLE", "sample": "A", "feature": 1.5, "drug": 0.2}]

    asyncio.run(run())


@pytest.mark.parametrize("name,args,path,names", PLOT_CALLS)
def test_default_png_and_optional_text_only_result(api, name, args, path, names):
    async def run():
        async with Client(server.mcp) as client:
            default = await client.call_tool(name, args)
            compact = await client.call_tool(name, {**args, "include_plots": False,
                                                   "include_plot_data": True})
        assert "plot_data" not in json_block(default)
        assert [b.type for b in default.content] == ["text"] + ["image"] * len(names)
        assert all(b.model_dump(by_alias=True)["mimeType"] == "image/png"
                   for b in default.content[1:])
        assert [b.type for b in compact.content] == ["text"]
        assert json_block(compact)["figures"] == []
        assert set(json_block(compact)["plot_data"]) == set(names)

    asyncio.run(run())


def test_schema_guides_clients_and_marks_the_one_writer(api):
    async def run():
        async with Client(server.mcp) as client:
            tools = {t.name: t for t in await client.list_tools()}
        assert len(tools) == 19
        for name, tool in tools.items():
            assert tool.annotations.model_dump(by_alias=True)["readOnlyHint"] == (name != "save_gene_set")
        assert tools["save_gene_set"].annotations.model_dump(by_alias=True)["destructiveHint"] is True
        properties = tools["drug_omic_pair"].model_dump(by_alias=True)["inputSchema"]["properties"]
        assert properties["metric"]["enum"] == ["auc", "log10_ic50"]
        assert {a["type"] for a in properties["project"]["anyOf"]} == {"string", "array"}
        assert properties["format"]["enum"] == ["png", "svg", "pdf"]
        for name in ("cross_dataset_pair", "batch_screen_advanced"):
            flag = tools[name].model_dump(by_alias=True)["inputSchema"]["properties"]["dedup"]
            assert flag["type"] == "boolean"
            assert flag["default"] is True

    asyncio.run(run())


@pytest.mark.parametrize("name,args", [
    ("cross_dataset_pair", {}),
    ("batch_screen_advanced", {"drug_projects": ["CCLE"], "omic_projects": ["CCLE", "GDSC"],
                               "drug": "Paclitaxel"}),
])
@pytest.mark.parametrize("dedup", [True, False])
def test_pooling_mode_is_forwarded_and_reported(api, name, args, dedup):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool(name, {**args, "dedup": dedup, "include_plots": False})
        submitted = next(params for path, params in api if path == "/api/tasks")
        assert submitted["params"]["dedup"] is dedup
        assert json_block(result)["dedup"] is dedup

    asyncio.run(run())


def test_null_and_additional_figures_keep_their_content_indices():
    encoded = base64.b64encode(FILE_BYTES["png"]).decode()
    blocks = server._analysis_result({}, {
        "plots": {"forest": None, "scatter": encoded, "extra": encoded},
    }, ("scatter", "forest"), "png", True, False)
    summary = json.loads(blocks[0].text)
    assert [f["name"] for f in summary["figures"]] == ["scatter", "extra"]
    assert [f["content_index"] for f in summary["figures"]] == [1, 2]
    assert len(blocks) == 3


@pytest.mark.parametrize("arguments", [
    {"metric": "IC50"}, {"min_samples": 0}, {"format": "jpeg"},
    {"feature_type": "transcriptome"},
])
def test_invalid_arguments_fail_before_calling_the_api(api, arguments):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool("drug_omic_pair", {
                "project": "CCLE", "drug": "Paclitaxel", "feature": "TP53", **arguments,
            }, raise_on_error=False)
        assert result.is_error
        assert not api

    asyncio.run(run())


def test_pair_accepts_multiple_projects(api):
    async def run():
        async with Client(server.mcp) as client:
            await client.call_tool("drug_omic_pair", {
                "project": ["CCLE", "GDSC2"], "drug": "Paclitaxel", "feature": "TP53",
            })
        assert api[0][1]["project"] == ["CCLE", "GDSC2"]

    asyncio.run(run())


@pytest.mark.parametrize("name,args,path,names", [PLOT_CALLS[4], PLOT_CALLS[5]])
def test_screen_preview_reports_its_limit(api, name, args, path, names):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool(name, args)
        summary = json_block(result)
        assert summary["n_returned"] == len(summary["top_hits"]) == 1
        assert summary["truncated"] is True
        assert "top_n=0" in summary["result_note"]

    asyncio.run(run())


def test_single_dataset_hits_can_be_truncated_when_pooled_hits_are_complete():
    data = {"top_hits": [{"feature_id": "TP53"}], "n_features": 1,
            "single_hits": [{"feature_id": "ABCB1"}], "n_single": 4}
    server._screen_preview(data)
    assert data["n_returned"] == 1
    assert data["n_single_returned"] == 1
    assert data["single_truncated"] is True
    assert data["truncated"] is True
    assert "top_n=0" in data["result_note"]


def test_explicit_event_source_is_not_silently_ignored_for_multiple_projects(api):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool("drug_omic_pair", {
                "project": ["CCLE", "GDSC2"], "omic_project": "GDSC",
                "drug": "Dabrafenib", "feature": "BRAF", "feature_type": "mutation_gene",
            }, raise_on_error=False)
        assert result.is_error
        assert "cross_dataset_pair" in result.content[0].text
        assert not api

    asyncio.run(run())


def test_screen_rejects_more_than_twenty_explicit_labels(api):
    async def run():
        async with Client(server.mcp) as client:
            result = await client.call_tool("batch_screen", {
                "project": "CCLE", "drug": "Paclitaxel", "labels": [f"G{i}" for i in range(21)],
            }, raise_on_error=False)
        assert result.is_error
        assert not api

    asyncio.run(run())
