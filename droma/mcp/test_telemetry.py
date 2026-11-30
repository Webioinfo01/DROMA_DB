import asyncio
import json

from fastmcp import Client, FastMCP

from telemetry import ToolTelemetry


def test_real_tool_calls_record_success_and_failure_without_arguments(capsys):
    app = FastMCP("telemetry-test")
    app.add_middleware(ToolTelemetry())

    @app.tool
    def catalog(query: str):
        return {"answer": query}

    @app.tool
    def broken(secret: str):
        raise ValueError("test failure")

    async def run():
        async with Client(app) as client:
            await client.call_tool("catalog", {"query": "private-query"})
            await client.call_tool("broken", {"secret": "private-argument"}, raise_on_error=False)
    asyncio.run(run())
    captured = capsys.readouterr()
    assert "DROMA_TOOL " not in captured.out
    rows = [json.loads(line.split("DROMA_TOOL ", 1)[1]) for line in captured.err.splitlines() if line.startswith("DROMA_TOOL ")]
    assert len(rows) == 2
    assert rows[0]["tool"] == "catalog" and rows[0]["ok"]
    assert rows[1]["tool"] == "broken" and not rows[1]["ok"]
    assert all(r["ms"] >= 0 for r in rows)
    assert "private-query" not in json.dumps(rows)
    assert "private-argument" not in json.dumps(rows)
