"""Local-mode smoke test: the MCP server must run the analysis on its own.

This is the mode a user gets on their own machine — no API service to
start. It spawns the plumber API as a child process, so it needs the
DROMAS R package installed and the databases reachable.

    DROMAS_DB=$PWD/Input/droma.sqlite \
    DROMAS_CTRDB=$PWD/Input/ctrdb.sqlite \
    .venv/bin/python local_smoke_test.py
"""

from __future__ import annotations

import asyncio
import json
import os

from fastmcp import Client

import server


def _json_block(result) -> dict:
    for block in result.content:
        if getattr(block, "type", None) == "text":
            return json.loads(block.text)
    raise AssertionError("no text block in tool result")


async def main() -> None:
    server._prepare_backend()
    assert server.API_URL.startswith("http://127.0.0.1:"), server.API_URL
    try:
        async with Client(server.mcp) as client:
            coverage = _json_block(await client.call_tool("database_coverage", {}))
            assert coverage["n_datasets"] >= 20
            assert coverage["n_samples"] > 0

            catalog = _json_block(await client.call_tool(
                "drug_catalog", {"query": "paclitaxel", "limit": 3},
            ))
            assert catalog["total"] >= 1

            pair = await client.call_tool(
                "drug_omic_pair",
                {"project": "CCLE", "drug": "Paclitaxel", "feature": "CACNA1H"},
            )
            assert sum(1 for b in pair.content if b.type == "image") >= 1
    finally:
        server._local_api.stop()

    print("Local mode smoke test passed: plumber spawned, 3 tool calls, child stopped")


if __name__ == "__main__":
    asyncio.run(main())
