"""MCP contracts, with only the HTTP boundary replaced. No R service needed."""

import asyncio
import base64
import json

import httpx
import pytest
from fastmcp import Client

import server


PLOT_CALLS = [
    ("library_overview", {}, "/api/inventory_plot", ["matrix"]),
    ("drug_response_profile", {"drug": "Paclitaxel"},
     "/api/drug_feature_plot", ["datasets"]),
    ("drug_omic_pair", {"project": "CCLE", "drug": "Paclitaxel", "feature": "TP53"},
     "/api/pair", ["scatter", "forest"]),
    ("cross_dataset_pair", {}, "/api/cross", ["grid", "forest"]),
    ("batch_screen", {"project": "CCLE", "drug": "Paclitaxel"},
     "/api/batch", ["volcano"]),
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

    def respond(request):
        params = (json.loads(request.content) if request.method == "POST"
                  else dict(request.url.params))
        requests.append((request.url.path, params))
        path = request.url.path
        if path == "/api/tasks":
            return httpx.Response(200, json={"task_id": "screen-1"})
        if path == "/api/tasks/screen-1":
            return httpx.Response(200, json={"status": "done"})
        fmt = params.get("format", "png")
        names = plot_names.get(path, [])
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
