"""Optional tool timing records for the administrator console; no arguments."""

import json
import sys
import time

from fastmcp.server.dependencies import get_http_request
from fastmcp.server.middleware import Middleware


class ToolTelemetry(Middleware):
    async def on_call_tool(self, context, call_next):
        started, ok, monitor = time.monotonic(), False, False
        try:
            request = get_http_request()
            monitor = request.headers.get("x-droma-monitor") == "1"
        except RuntimeError:
            pass
        try:
            result = await call_next(context)
            ok = not getattr(result, "is_error", getattr(result, "isError", False))
            return result
        finally:
            print("DROMA_TOOL " + json.dumps({
                "ts": time.time(), "tool": context.message.name, "ok": ok,
                "ms": round((time.monotonic() - started) * 1000, 2), "monitor": monitor,
            }), file=sys.stderr, flush=True)
