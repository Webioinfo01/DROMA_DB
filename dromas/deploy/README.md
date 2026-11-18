# Deployment

Two containers, one compute implementation:

```
browser ──▶ api (plumber + DROMAS R package) ──▶ droma.sqlite / ctrdb.sqlite (read-only)
MCP client ──▶ mcp (fastmcp) ──▶ api
```

## Start

From this directory (`dromas/dromas/deploy`):

```bash
# databases stay outside git; point the volume at the real files
ls ../../Input/droma.sqlite ../../Input/ctrdb.sqlite

docker compose up -d --build
```

- Web UI: <http://localhost:8000/>
- API: <http://localhost:8000/api/health>
- Swagger: <http://localhost:8000/__docs__/>
- MCP (streamable HTTP): `http://localhost:8001/mcp`

The API image compiles R packages from source, so the first build takes
roughly 15–25 minutes; later builds reuse the layer cache.

## Resource budget

| Service | `mem_limit` | Typical RSS |
|---|---:|---:|
| `api` | 512 MB | 250–450 MB (18k-gene screen peaks around 450 MB) |
| `mcp` | 128 MB | 40–70 MB |

The compose file enforces both limits. If the host is smaller than ~1 GB,
raise `api.mem_limit` rather than lowering it: the full transcriptome screen
needs the matrix in memory.

## Database mounting

`../../Input` is mounted read-only at `/data`. The service opens both
databases with `immutable=1`, so no WAL/lock files are created next to them. Because
`immutable=1` ignores `-wal` content, checkpoint after any external write:
`sqlite3 Input/droma.sqlite "PRAGMA wal_checkpoint(TRUNCATE);"` (with no other
process holding the file), otherwise the service keeps serving the old
snapshot.
To use a frozen paper snapshot instead, mount it and set `DROMAS_DB`:

```yaml
    environment:
      DROMAS_DB: /data/snapshots/droma_v1.0.0.sqlite
    volumes:
      - ../../Input:/data:ro
      - ../data/snapshots:/data/snapshots:ro
```

## Without Docker

```bash
# API
DROMAS_DB=$PWD/Input/droma.sqlite \
DROMAS_CTRDB=$PWD/Input/ctrdb.sqlite \
DROMAS_PORT=8000 \
Rscript dromas/Rpackage/DROMAS/inst/api/plumber.R

# MCP
cd dromas/mcp
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
DROMAS_API_URL=http://127.0.0.1:8000 .venv/bin/python server.py
```
