import os
from dataclasses import dataclass
from pathlib import Path


@dataclass
class Config:
    state_dir: Path = Path("/var/lib/droma-admin")
    origin: str = "https://droma.webioinfo.top"
    api_url: str = "http://127.0.0.1:8000"
    mcp_url: str = "http://127.0.0.1:8001/mcp"
    access_log: Path = Path("/var/log/nginx/droma-usage.jsonl")
    repo: Path = Path(__file__).resolve().parents[2]
    collect: bool = True

    @classmethod
    def from_env(cls):
        return cls(
            state_dir=Path(os.environ.get("DROMA_ADMIN_STATE", "/var/lib/droma-admin")),
            origin=os.environ.get("DROMA_ADMIN_ORIGIN", "https://droma.webioinfo.top").rstrip("/"),
            api_url=os.environ.get("DROMA_ADMIN_API", "http://127.0.0.1:8000"),
            mcp_url=os.environ.get("DROMA_ADMIN_MCP", "http://127.0.0.1:8001/mcp"),
        )
