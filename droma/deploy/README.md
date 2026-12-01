# Deployment

Two containers, one compute implementation:

```
browser ──▶ api (plumber + droma R package) ──▶ droma.sqlite / ctrdb.sqlite (read-only)
MCP client ──▶ mcp (fastmcp) ──▶ api
```

`deploy/server/` is the bare-metal shape of the same service for the lab
server: conda instead of the images, systemd instead of compose, the same
code and the same data. Its README is the runbook.

## Start

From this directory (`droma_database/droma/deploy`):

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
| `api` | 2 GB | Depends on loaded matrices; the matrix cache is capped at 60% of the container limit |
| `mcp` | 128 MB | 40–70 MB |

The compose file enforces both limits. Allow additional memory for the host
and other services; transcriptome-wide screens need room for their matrices.

## Pathway scores

`Input/pathway.sqlite` holds the precomputed GSVA scores (one table per
dataset and gene-set collection). It sits next to `droma.sqlite`, so the
existing `/data` mount already serves it as `/data/pathway.sqlite`; no extra
volume is needed. `DROMA_PATHWAY_DB` overrides the default path. The image
does not install GSVA: pathway features require compatible precomputed
tables. Download `pathway.sqlite` with the other databases from
[Zenodo](https://zenodo.org/records/24709485); see the
[data guide](../../Input/README.md).

## Database mounting

`../../Input` is mounted read-only at `/data`. The service opens both
databases with `immutable=1`, so no WAL/lock files are created next to them. Because
`immutable=1` ignores `-wal` content, checkpoint after any external write:
`sqlite3 Input/droma.sqlite "PRAGMA wal_checkpoint(TRUNCATE);"` (with no other
process holding the file), otherwise the service keeps serving the old
snapshot.
The frozen paper snapshot lives in `Input/snapshots/`, covered by the same
mount. To use it, override `DROMA_DB`:

```yaml
    environment:
      DROMA_DB: /data/snapshots/droma_v1.0.0.sqlite
    volumes:
      - ../../Input:/data:ro
```

## Gene sets

Generate the built-in GMT collections from the repository root with
`Rscript droma/scripts/make-msigdb-gmt.R` after installing `msigdbr`.
Pathway scores and enrichment read GMT collections from
`$DROMA_MSIGDB_DIR` (default: `Input/others/gene/msigdb`, mounted read-only
with the rest of `Input`). Collections saved from the web page are written to
`$DROMA_GENESETS_DIR` (default: `<msigdb>/custom`); in a container that
directory must be a writable volume, otherwise the "Add gene sets" action
fails with a permission error:

```yaml
    environment:
      DROMA_GENESETS_DIR: /data/custom-genesets
    volumes:
      - ../../Input/others/gene/msigdb/custom:/data/custom-genesets
```

`DROMA_GSVA_WORKERS` (default `min(8, cores, sets)`, `1` = serial) sets how
many workers the one-off GSVA computation uses; `DROMA_GSVA_CACHE_SIZE`
(default 6) caps how many computed score matrices are kept. Both are
performance knobs only and hold no semantically meaningful state.
MSigDB is CC BY 4.0 — keep the attribution in any redistribution. The
`KEGG_LEGACY` / `KEGG_MEDICUS` subsets carry extra conditions.

Pathway scores come from `pathway.sqlite` next to the database (or
`DROMA_PATHWAY_DB`), distributed in the Zenodo archive. They are
read like any other matrix, not loaded as a block: a pair analysis reads only
the pathway rows it names (about 50 ms against 5 s for the largest whole
table), and a screen keeps its score table in the matrix cache under the same
byte limit as an mRNA table. Starting up, the API checks every precomputed
table the way a read does -- expression table, sample count and the
missing-value rule -- and logs `pathway scores: N of M precomputed tables
usable`, listing the rest with the reason; a table whose inputs changed is
computed on request instead (seconds to minutes), so this is the line to
look at when a pathway request turns slow. The scores are frozen data, like
every other feature table: the GSVA version that built them is recorded for
provenance, not enforced.

## Without Docker

For local work, one command starts everything (API, MCP and the status panel)
under restart loops:

```bash
droma/scripts/dev-stack.sh start    # api :8760, mcp :8001, panel :8010
droma/scripts/dev-stack.sh status
droma/scripts/dev-stack.sh stop
```

PIDs go to `scratch/run/`, logs to `scratch/logs/`; ports can be overridden
with `DROMA_PORT`, `DROMA_MCP_PORT` and `DROMA_PANEL_PORT`. The api also
watches the R source it loads at boot: saving a file under `R/` or
`inst/api/` (or `DESCRIPTION` / `NAMESPACE`) restarts the process within a
second or two, so the next request runs the new code. Web assets are read per
request and need only a page reload; either way, a restart drops the tasks
and screen caches the process held, so re-run the screen after a change. The
individual commands, for a setup outside this checkout:

```bash
# API
DROMA_DB=$PWD/Input/droma.sqlite \
DROMA_CTRDB=$PWD/Input/ctrdb.sqlite \
DROMA_MSIGDB_DIR=$PWD/Input/others/gene/msigdb \
DROMA_PORT=8000 \
Rscript droma/Rpackage/droma/inst/api/plumber.R
# DROMA_MATRIX_CACHE_MB=800 sets the matrix cache budget (0 disables it).

# MCP
cd droma/mcp
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
DROMA_API_URL=http://127.0.0.1:8000 .venv/bin/python server.py
```

The API process keeps the matrices it has read (`DROMA_MATRIX_CACHE_MB`,
default 800 MB) so that a second screen of the same datasets does not read
them again; under a cgroup memory limit it caps itself at 60 % of it, and
`docker-compose.yml` gives the API 2 GB for that reason. Starting up, it
builds the catalogues -- the project list, the coverage counts, the pair
inventory and the gene-set registry -- before the port opens, so the first
request of a fresh process does not pay for them. It also keeps the
results of its last few screens (their downloads are served from them), and
runs a long screen as a task in slices, so the process answers other
requests while one runs. A synchronous screen is kept as well: the page asks
for the same screen three times -- to show it, for the table behind its
figure, and per export format -- and the repeats answer from the first run
instead of screening again. What another request waits for is the longest
slice: a few hundred milliseconds during the statistics, and a few seconds
for a cold read of the widest table or for the final pooling with its
figure. The cache decides how often the cold read happens; a screen over
the same datasets is warm the second time.

The API script loads the checkout it lives in, so a copy of the repository
needs no install step. Run `droma/scripts/install-r-package.sh` only when
something runs the *installed* package instead: the containers, or an MCP
adapter that does not sit next to a checkout.

## Public deployment (one server, web + MCP)

The same host serves both interfaces. A reverse proxy exposes the website
and `/mcp` on one HTTPS domain; application ports stay on loopback. The
running public service and nginx setup are documented in
[server/README.md](server/README.md#exposure).

```
                    ┌──────────────────────── host ────────────────────────┐
 client browser ──▶ │ 8000  plumber: web UI + /api/*  (one R process)      │
 agent (MCP)    ──▶ │ 8001  fastmcp: /mcp  ──▶ api:8000 (loopback)        │
                    └──────────────────────────────────────────────────────┘
```

- **One entry**: the web page and the API share port 8000 (the plumber
  process serves the static page and the routes). A reverse proxy can put
  `/mcp` on the same domain by forwarding that path to 8001.
- **TLS**: terminate it at a reverse proxy (caddy/nginx) in front of both
  ports. Do not expose 8000/8001 directly to the internet.
- **Auth**: the public DROMA service allows anonymous use and leaves
  `DROMA_API_KEY` unset. For a deployment that requires a shared key, set
  the same value for both containers before `docker compose up`:

  ```bash
  export DROMA_API_KEY=$(openssl rand -hex 24)
  docker compose up -d --build
  ```

  With the key set, the API requires `Authorization: Bearer <key>` on
  non-loopback requests and the MCP server rejects inbound calls without
  it. Loopback is decided by the TCP peer address (`REMOTE_ADDR`), never
  by headers, so a remote client cannot get the exemption by forging
  `Host: 127.0.0.1`; the MCP → API hop and health checks keep working
  without extra plumbing. A reverse proxy on the same host also reaches
  the API from loopback; enforce any access policy at that proxy as well.
  An empty key allows anonymous requests to both interfaces.

### Client configuration (public MCP)

```json
{
  "mcpServers": {
    "droma": {
      "url": "https://droma.webioinfo.top/mcp"
    }
  }
}
```

The public service needs no authentication headers. For a deployment with
a shared key, add `"headers": { "Authorization": "Bearer <DROMA_API_KEY>" }`
to the server entry.

## Local mode (user's own machine)

A user with the droma R package and their own sqlite does not need any
service: the MCP server starts the plumber API itself on a loopback port
and stops it on exit. Configure one stdio entry:

```json
{
  "mcpServers": {
    "droma": {
      "command": "/abs/path/droma/mcp/.venv/bin/python",
      "args": ["server.py"],
      "env": {
        "DROMA_MCP_TRANSPORT": "stdio",
        "DROMA_DB": "/abs/path/Input/droma.sqlite",
        "DROMA_CTRDB": "/abs/path/Input/ctrdb.sqlite"
      }
    }
  }
}
```

Setting `DROMA_API_URL` switches the same server to the remote mode
(connect to an existing API instead of spawning one).
