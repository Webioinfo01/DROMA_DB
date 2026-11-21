"""End-to-end smoke test for the DROMAS MCP adapter.

Requires a running plumber API (set DROMAS_API_URL) and the fastmcp client.

    DROMAS_API_URL=http://127.0.0.1:8787 .venv/bin/python smoke_test.py
"""

from __future__ import annotations

import asyncio
import json
import os

from fastmcp import Client

os.environ.setdefault("DROMAS_API_URL", "http://127.0.0.1:8787")

from server import mcp  # noqa: E402


def _json_block(result) -> dict:
    for block in result.content:
        if getattr(block, "type", None) == "text":
            return json.loads(block.text)
    raise AssertionError("no text block in tool result")


def _count_images(result) -> int:
    return sum(1 for b in result.content if getattr(b, "type", None) == "image")


async def main() -> None:
    async with Client(mcp) as client:
        tools = {tool.name for tool in await client.list_tools()}
        expected = {
            "list_projects",
            "list_metrics",
            "list_tumor_types",
            "list_clinical_options",
            "list_features",
            "database_coverage",
            "drug_omic_pair",
            "batch_screen",
            "clinical_validate",
        }
        assert expected <= tools, tools

        coverage = _json_block(await client.call_tool("database_coverage", {}))
        assert coverage["n_datasets"] >= 20
        assert coverage["n_samples"] > 0
        assert coverage["n_drugs"] > 0
        assert coverage["n_response_samples"] <= coverage["n_samples"]

        metrics = _json_block(await client.call_tool("list_metrics",
                                                     {"project": "CCLE"}))
        assert {m["name"] for m in metrics["metrics"]} == {"auc", "log10_ic50"}
        assert all("lower" in m["direction"].lower() for m in metrics["metrics"])

        projects = _json_block(await client.call_tool("list_projects", {}))
        assert projects["n"] >= 20
        cmp_row = next(p for p in projects["projects"] if p["project"] == "CMP")
        assert not cmp_row["analyzable"]
        assert {s["subset"] for s in cmp_row["subsets"]} == {
            "broad_cellline",
            "sanger_cellline",
            "sanger_pdo",
        }

        tumors = _json_block(await client.call_tool("list_tumor_types",
                                                    {"project": "CCLE"}))
        assert any(t["tumor_type"] == "breast cancer" for t in tumors["tumor_types"])

        clinical_opts = _json_block(await client.call_tool("list_clinical_options", {}))
        assert any(d["value"] == "Paclitaxel" for d in clinical_opts["drugs"])
        assert any(t["value"] == "breast cancer" for t in clinical_opts["tumor_types"])

        cmp_features = _json_block(await client.call_tool(
            "list_features",
            {"project": "CMP", "query": "TP53", "limit": 5,
             "subset": "sanger_pdo"},
        ))
        assert cmp_features["table"] == "cmp_mrna_sanger_pdo"

        pair = await client.call_tool(
            "drug_omic_pair",
            {"project": "CCLE", "drug": "Paclitaxel", "feature": "CACNA1H"},
        )
        pair_data = _json_block(pair)
        assert pair_data["metric"] == "auc"
        assert abs(pair_data["datasets"][0]["effect"] - 0.1063) < 0.01
        assert _count_images(pair) >= 1

        batch = await client.call_tool(
            "batch_screen",
            {
                "project": "CCLE",
                "drug": "Paclitaxel",
                "max_features": 300,
                "top_n": 5,
            },
        )
        batch_data = _json_block(batch)
        assert batch_data["omics_project"] == "CCLE"
        assert batch_data["n_features"] <= 300
        assert _count_images(batch) == 1

        clinical = await client.call_tool(
            "clinical_validate",
            {
                "drug": "Paclitaxel",
                "feature": "CACNA1H",
                "tumor_type": "breast cancer",
            },
        )
        clinical_data = _json_block(clinical)
        assert abs(clinical_data["roc_auc"] - 0.669) < 0.01
        assert _count_images(clinical) == 2

    print("MCP smoke test passed: 9 tools, discovery + pair/batch/clinical with images")


if __name__ == "__main__":
    asyncio.run(main())
