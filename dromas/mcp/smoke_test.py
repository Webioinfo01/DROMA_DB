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
            "list_features",
            "drug_omic_pair",
            "batch_screen",
            "clinical_validate",
        }
        assert expected <= tools, tools

        projects = _json_block(await client.call_tool("list_projects", {}))
        assert projects["n"] >= 20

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

    print("MCP smoke test passed: 5 tools, pair/batch/clinical return data + images")


if __name__ == "__main__":
    asyncio.run(main())
