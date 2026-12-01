"""droma MCP adapter.

A thin, stateless forwarder in front of the droma plumber API. It performs no
statistics of its own: every number and every figure comes from the R package,
so the web page and the MCP client can never disagree.

Environment:
    DROMA_API_URL   base URL of the plumber service (default http://127.0.0.1:8000)
    DROMA_MCP_PORT  listen port (default 8001)
    DROMA_MCP_HOST  listen address (default 0.0.0.0; a server behind a proxy
                     sets 127.0.0.1 so nothing is reachable but the proxy)
"""

from __future__ import annotations

import hashlib
import ipaddress
import json
import os
import sys
import time
from pathlib import Path
from typing import Annotated, Any, Literal
from urllib.parse import quote

# fastmcp's startup banner queries PyPI for a newer release. That outbound
# call inherits the host's proxy variables, and on a host with a SOCKS proxy
# it aborts the server with "Using SOCKS proxy, but the 'socksio' package is
# not installed". The check is cosmetic, so it is off by default; set
# FASTMCP_CHECK_FOR_UPDATES=stable to opt back in.
os.environ.setdefault("FASTMCP_CHECK_FOR_UPDATES", "off")

import httpx
from mcp.types import BlobResourceContents, EmbeddedResource, ImageContent, TextContent
from fastmcp import FastMCP
from fastmcp.exceptions import ToolError
from fastmcp.server.dependencies import get_http_request
from pydantic import Field

API_URL = os.environ.get("DROMA_API_URL", "http://127.0.0.1:8000").rstrip("/")
API_KEY = os.environ.get("DROMA_API_KEY", "")
TIMEOUT = float(os.environ.get("DROMA_API_TIMEOUT", "600"))

Metric = Literal["auc", "log10_ic50"]
FeatureType = Literal["mRNA", "cnv", "meth", "proteinms", "proteinrppa",
                      "mutation_gene", "mutation_site", "fusion", "pathway"]
PlotFormat = Annotated[Literal["png", "svg", "pdf"], Field(
    description="PNG preview (default), or SVG/PDF embedded file resources.")]
IncludePlots = Annotated[bool, Field(
    description="Include figure content. False returns text only; the R API may still render figures.")]
IncludePlotData = Annotated[bool, Field(
    description="Include the source rows behind each figure (can be large). Default false.")]
MinSamples = Annotated[int, Field(ge=3)]
NonnegativeInt = Annotated[int, Field(ge=0)]
PositiveInt = Annotated[int, Field(ge=1)]
Probability = Annotated[float, Field(ge=0, le=1)]
EffectThreshold = Annotated[float, Field(ge=0)]
PlotContent = TextContent | ImageContent | EmbeddedResource
READ_ONLY = {"readOnlyHint": True, "destructiveHint": False, "openWorldHint": False}

mcp = FastMCP(
    "droma",
    instructions=(
        "DROMA (Drug Response Omics association MAp): drug response and "
        "omics association analysis on harmonized pharmacogenomic "
        "databases. Drug sensitivity metrics: 'auc' (default) "
        "or 'log10_ic50'; for both, lower values mean greater sensitivity. "
        "Start with list_projects, drug_catalog and list_features to discover "
        "valid names; use list_clinical_options for clinical validation. "
        "Every analysis returns a JSON summary and R-rendered figures. "
        "Plot tools share format ('png', 'svg', 'pdf'), include_plots "
        "(default true) and include_plot_data (default false). PNG is an "
        "inline image; SVG/PDF are embedded file resources, not download URLs. "
        "The figures manifest identifies each content block. Keep source data "
        "off unless needed. Screen top_hits may be a preview: check truncated "
        "and use top_n=0 for all tested rows. Prefer use_q=true when screening "
        "many hypotheses. save_gene_set is the only tool that saves user data."
    ),
)

if os.environ.get("DROMA_MCP_TELEMETRY") == "1":
    from telemetry import ToolTelemetry
    mcp.add_middleware(ToolTelemetry())

# Inbound shared-secret auth for the remote (http) mode, mirroring the
# plumber filter. Loopback/stdio clients are not HTTP-exposed, so the
# middleware only matters when the server is reachable over the network.
if API_KEY:
    from fastmcp.exceptions import ToolError as _McpToolError
    from fastmcp.server.dependencies import get_http_request
    from fastmcp.server.middleware import Middleware, MiddlewareContext

    class _AuthMiddleware(Middleware):
        def on_request(self, context: MiddlewareContext, call_next):
            try:
                request = get_http_request()
            except RuntimeError:
                request = None  # stdio/memory transports have none
            if request is not None:
                token = (request.headers.get("authorization") or "")
                token = token.removeprefix("Bearer ").strip()
                if token != API_KEY:
                    raise _McpToolError("401 unauthorized")
            return call_next(context)

    mcp.add_middleware(_AuthMiddleware())


# trust_env=False: the API is an internal service; never route it through
# HTTP(S)_PROXY / ALL_PROXY from the host environment.
_client = httpx.Client(timeout=TIMEOUT, trust_env=False)


def _headers() -> dict[str, str]:
    headers = {"Authorization": f"Bearer {API_KEY}"} if API_KEY else {}
    try:
        request = get_http_request()
    except RuntimeError:
        return headers  # stdio/in-memory clients have no remote IP
    peer = request.client.host if request.client else ""
    source = request.headers.get("x-real-ip", peer) if peer in ("127.0.0.1", "::1") else peer
    try:
        headers["X-Real-IP"] = str(ipaddress.ip_address(source))
    except ValueError:
        pass
    return headers


def _get(path: str, params: dict[str, Any] | None = None) -> dict:
    try:
        response = _client.get(f"{API_URL}{path}", params=params,
                               headers=_headers())
    except httpx.HTTPError as exc:
        raise ToolError(f"droma API unreachable at {API_URL}: {exc}") from exc
    return _decode(response)


def _post(path: str, payload: dict[str, Any]) -> dict:
    try:
        response = _client.post(f"{API_URL}{path}", json=payload,
                                headers=_headers())
    except httpx.HTTPError as exc:
        raise ToolError(f"droma API unreachable at {API_URL}: {exc}") from exc
    return _decode(response)


def _decode(response: httpx.Response) -> dict:
    try:
        body = response.json()
    except ValueError as exc:
        raise ToolError(
            f"droma API returned non-JSON ({response.status_code})"
        ) from exc
    if response.status_code >= 400 or body.get("status") == "error":
        raise ToolError(body.get("message", f"HTTP {response.status_code}"))
    return body


# Total budget for one screen call, queueing and running together, and how
# often to ask. The API queues screens itself: a submit answers at once with
# the task's id and the task runs when its turn comes. The budget fits
# inside the proxy's idle timeout; the server also applies its own
# per-screen execution deadline.
QUEUE_WAIT = float(os.environ.get("DROMA_MCP_QUEUE_WAIT", "600"))
POLL_SECONDS = 0.5


def _run_task(kind: str, params: dict[str, Any], format: str | None = None,
              include_plot_data: bool = False) -> dict:
    """Run a screen as a task and return what the synchronous endpoint would.

    The synchronous endpoint holds the R process for the whole screen, so a
    second caller only sees a call that does not answer. A task is submitted
    once and polled: the server queues it behind the screens already waiting
    and starts it in turn, and a request for a screen that is already queued
    or running attaches to it instead of computing it again. `params` is sent
    as given: the API recognises a twin by comparing it field for field with
    the task's own.

    Raises ToolError when the task fails, is cancelled, the queue is full,
    or queueing and execution exceed QUEUE_WAIT seconds in total.
    """
    task_id = _post("/api/tasks", {"kind": kind, "params": params})["task_id"]
    deadline = time.monotonic() + QUEUE_WAIT
    try:
        while True:
            state = _get(f"/api/tasks/{task_id}")
            status = state.get("status")
            if status == "cancelled":
                raise ToolError(state.get("message") or "The screen was stopped before it finished.")
            if status == "done":
                break
            if status in ("error", "missing"):
                raise ToolError(state.get("message") or f"The screen {status}.")
            if time.monotonic() > deadline:
                raise ToolError(
                    f"The screen exceeded the {int(QUEUE_WAIT)} s request budget "
                    "including queueing; its work was stopped. Please try a smaller screen."
                )
            time.sleep(POLL_SECONDS)
    except ToolError:
        # a caller that gave up, lost its connection or hit the budget must not
        # leave its screen holding the slot or a queue place for everybody else
        try:
            _post(f"/api/tasks/{task_id}/cancel", {})
        except ToolError:
            pass
        raise

    query = {"format": format} if format else {}
    if include_plot_data:
        query["plot_data"] = "1"
    result = _get(f"/api/tasks/{task_id}/result", query)
    if status == "cancelled" or result.get("status") == "cancelled":
        raise ToolError("The screen was stopped before it finished.")
    return result


def _text(payload: Any) -> TextContent:
    return TextContent(
        type="text",
        text=json.dumps(payload, ensure_ascii=False, indent=2, default=str),
    )


def _analysis_result(summary: dict, data: dict, preferred: tuple[str, ...],
                     format: PlotFormat, include_plots: bool,
                     include_plot_data: bool) -> list[PlotContent]:
    """Keep figure names, bytes and source rows together without storing files."""
    plots = (data.get("plots") or {}) if include_plots else {}
    ordered = [name for name in preferred if plots.get(name)]
    ordered += [name for name in sorted(plots) if name not in ordered and plots[name]]
    mime = {"png": "image/png", "svg": "image/svg+xml", "pdf": "application/pdf"}[format]
    content: list[PlotContent] = []
    figures = []
    for name in ordered:
        encoded = plots[name]
        figure = {"name": name, "format": format, "mime_type": mime,
                  "content_index": len(content) + 1}
        if format == "png":
            content.append(ImageContent(type="image", data=encoded, mimeType=mime))
        else:
            digest = hashlib.sha256(encoded.encode()).hexdigest()[:16]
            uri = f"droma://figures/{digest}/{quote(name, safe='')}.{format}"
            figure["uri"] = uri
            content.append(EmbeddedResource(type="resource", resource=BlobResourceContents(
                uri=uri, mimeType=mime, blob=encoded,
            )))
        figures.append(figure)
    summary["figures"] = figures
    if include_plot_data:
        summary["plot_data"] = data.get("plot_data") or {}
    return [_text(summary), *content]


def _screen_preview(summary: dict) -> None:
    """Make a capped result distinguishable from the complete tested table."""
    summary["n_returned"] = len(summary["top_hits"])
    summary["truncated"] = summary["n_returned"] < summary["n_features"]
    # The advanced screen caps its one-dataset rows with the same top_n.
    if "n_single" in summary:
        summary["n_single_returned"] = len(summary["single_hits"])
        summary["single_truncated"] = summary["n_single_returned"] < summary["n_single"]
        summary["truncated"] = summary["truncated"] or summary["single_truncated"]
    if summary["truncated"]:
        summary["result_note"] = "top_hits is a preview; use top_n=0 for all tested rows."


def _metric_blurb(metric: str) -> str:
    if metric == "auc":
        return "AUC (0-1); lower = more sensitive"
    return "log10 IC50 (log10 uM); lower = more sensitive"


# --- local mode: own a plumber subprocess ---------------------------------
#
# The MCP adapter is a thin forwarder by design, so the local (stdio) mode
# simply starts the plumber API itself on a random loopback port and points
# API_URL at it. Users install the droma R package once and configure a
# single stdio MCP entry; no manual two-process setup.

import atexit
import shutil
import signal
import socket
import subprocess
import tempfile


def _free_port() -> int:
    """Pick a free loopback port inside plumber's accepted range.

    The OS ephemeral range can sit entirely below 1024 (macOS hands out
    ports like 49152+ or, in restricted sandboxes, sub-1024 ones), and
    plumber rejects anything outside 1024-49151. Probe the valid range
    directly instead of trusting the OS hint.
    """
    for port in range(8900, 8999):
        with socket.socket() as s:
            s.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
            try:
                s.bind(("127.0.0.1", port))
            except OSError:
                continue
            return port
    raise RuntimeError("no free port in the 8900-8999 range")


def _plumber_script() -> str:
    """Path to the API entry point the local mode runs.

    In a checkout the source tree wins: `inst/api/plumber.R` loads that tree
    with pkgload (see the script), so the MCP local mode serves the files on
    disk instead of an installed copy that may lag. A released MCP adapter
    has no checkout next to it and falls back to the installed package.
    `DROMA_PKG_DIR` points at a checkout explicitly.
    """
    override = os.environ.get("DROMA_PKG_DIR", "")
    if override:
        candidate = Path(override) / "inst" / "api" / "plumber.R"
        if not candidate.is_file():
            raise SystemExit(
                f"DROMA_PKG_DIR={override} does not contain inst/api/plumber.R"
            )
        return str(candidate)
    checkout = Path(__file__).resolve().parents[1] / "Rpackage" / "droma"
    candidate = checkout / "inst" / "api" / "plumber.R"
    if candidate.is_file():
        return str(candidate)
    result = subprocess.run(
        ["Rscript", "-e",
         'cat(normalizePath(system.file("api/plumber.R", package="droma")))'],
        capture_output=True, text=True, check=True,
    )
    script = result.stdout.strip()
    if not script.endswith("plumber.R"):
        raise SystemExit(
            "droma R package not found; install it first or set "
            "DROMA_API_URL to use a remote API"
        )
    return script


class _LocalApi:
    """Own the plumber subprocess for the local (stdio) MCP mode."""

    def __init__(self) -> None:
        self.proc: subprocess.Popen | None = None
        self.base: str | None = None
        self._log = tempfile.NamedTemporaryFile(
            prefix="droma-plumber-", suffix=".log", delete=False
        )

    def start(self) -> str:
        global API_URL
        port = _free_port()
        env = {**os.environ, "DROMA_PORT": str(port)}
        self.proc = subprocess.Popen(
            ["Rscript", _plumber_script()], env=env,
            stdout=self._log, stderr=subprocess.STDOUT,
            # Own process group: Rscript may exec into R or spawn it as a
            # child, and only the group kill reaches the R process itself.
            start_new_session=True,
        )
        self.base = f"http://127.0.0.1:{port}"
        for _ in range(120):  # plumber needs a few seconds to load the package
            if self.proc.poll() is not None:
                raise RuntimeError(
                    "plumber subprocess exited during startup:\n"
                    + self._log_tail()
                )
            try:
                if _client.get(f"{self.base}/api/health",
                               headers=_headers()).status_code == 200:
                    API_URL = self.base
                    return self.base
            except httpx.HTTPError:
                pass
            time.sleep(0.5)
        self.stop()
        raise RuntimeError("plumber did not become healthy within 60 s:\n"
                           + self._log_tail())

    def _log_tail(self, lines: int = 20) -> str:
        try:
            with open(self._log.name, "r", errors="replace") as fh:
                return "".join(fh.readlines()[-lines:])
        except OSError:
            return "(no log)"

    def stop(self) -> None:
        if not self.proc or self.proc.poll() is not None:
            return
        try:
            group = os.getpgid(self.proc.pid)
        except ProcessLookupError:
            group = None
        if group is not None:
            try:
                os.killpg(group, signal.SIGTERM)
            except ProcessLookupError:
                pass
        else:
            self.proc.terminate()
        try:
            self.proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            if group is not None:
                try:
                    os.killpg(group, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            else:
                self.proc.kill()
            self.proc.wait(timeout=5)


_local_api: _LocalApi | None = None


def _prepare_backend() -> None:
    """Local mode: spawn plumber unless a remote API is configured."""
    global _local_api
    if os.environ.get("DROMA_API_URL"):
        return
    if not shutil.which("Rscript"):
        raise SystemExit(
            "droma local mode needs Rscript on PATH (install the droma "
            "R package, or set DROMA_API_URL to use a remote API)"
        )
    _local_api = _LocalApi()
    url = _local_api.start()
    atexit.register(_local_api.stop)
    signal.signal(signal.SIGTERM, lambda *_: (_local_api.stop(), sys.exit(0)))
    print(f"droma: local plumber API on {url}", file=sys.stderr)


@mcp.tool(annotations=READ_ONLY)
def list_projects() -> list[TextContent]:
    """List every droma project with its dataset type and available drug metrics.

    Returns project name, dataset type (CellLine/PDO/PDC/PDX/Clinical/...),
    sample and drug counts, available metrics ('auc', 'log10_ic50'), omics
    feature types and `feature_scales`: the scale each omics table is stored
    on ('log2(TPM+1)', 'z-score', 'log2 ratio', '0-1 fraction',
    'log2 microarray', 'categorical'). A z-score table is irreversible and
    must not be pooled with a log2(TPM+1) one. For CTRDB, `ctrdb_scales`
    tallies its 46 cohorts by the scale they came from and names the ones
    not used; `cohorts` lists each cohort with its tumor type, treatment,
    sample and response counts and scale ('log2(CPM+1)' for RNA-seq counts;
    microarray cohorts keep their platform log2, so the label is what is
    stored, not a promise that the cohorts are directly poolable).

    `project` is the id every other tool takes; `label` is the name to show
    a reader. The three CMP datasets are one merged Cell Model Passports
    RNA-seq release split by sequencing centre, so they read 'CMP (Broad)',
    'CMP (Sanger)' and 'CMP (PDO)'. Either spelling is accepted as input.
    """
    data = _get("/api/projects")
    compact = [
        {
            "project": item["project_name"],
            "label": item.get("project_label", item["project_name"]),
            "dataset_type": item["dataset_type"],
            "samples": item["sample_count"],
            "drugs": item["drug_count"],
            "analyzable": item["analyzable"],
            "metrics": item["metrics"],
            "feature_types": item["feature_types"],
            "feature_scales": item.get("feature_scales") or {},
            **({"ctrdb_scales": item["ctrdb_scales"]}
               if item.get("ctrdb_scales") else {}),
            **({"cohorts": [
                {k: c[k] for k in ("cohort", "tumor_type", "drugs", "samples",
                                   "labelled", "responders", "non_responders",
                                   "scale", "usable")}
                for c in item["cohorts"]]}
               if item.get("cohorts") else {}),
        }
        for item in data["projects"]
    ]
    return [_text({"n": data["n"], "projects": compact})]


@mcp.tool(annotations=READ_ONLY)
def database_coverage() -> list[TextContent]:
    """Summarize what the droma database holds.

    Counts are deduplicated across datasets: samples are distinct harmonized
    model identifiers, drugs are distinct compounds across every response
    table, and `samples_with_response` counts the models that carry drug
    response data.
    """
    return [_text(_get("/api/coverage"))]


@mcp.tool(annotations=READ_ONLY)
def list_metrics(project: str) -> list[TextContent]:
    """Describe the drug sensitivity metrics available in one project.

    Each metric entry carries its label, unit, direction and the table it is
    read from. Both metrics are lower = more sensitive.

    Args:
        project: project name, e.g. "CCLE" (see list_projects). The display
            label works too, e.g. "CMP (Broad)".
    """
    data = _get("/api/metrics", {"project": project})
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def list_tumor_types(project: str) -> list[TextContent]:
    """List tumor types annotated in one project (for the tumor_type filter).

    Args:
        project: project name, e.g. "CCLE" (see list_projects). The display
            label works too, e.g. "CMP (Broad)".
    """
    data = _get("/api/tumor_types", {"project": project})
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def list_clinical_options() -> list[TextContent]:
    """List the drugs and tumor types available in the CTRDB clinical layer.

    These are the valid values for the `drug` and `tumor_type` arguments of
    clinical_validate. Counts are annotated samples per value.
    """
    data = _get("/api/clinical_options")
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def list_features(
    project: str,
    feature_type: FeatureType = "mRNA",
    query: str | None = None,
    limit: PositiveInt = 50,
    gene_set_collection: str | None = None,
) -> list[TextContent]:
    """Search feature ids (genes, proteins, events, gene sets) of one project.

    Args:
        project: project name, e.g. "CCLE" (see list_projects). The display
            label works too, e.g. "CMP (Broad)".
        feature_type: "mRNA", "cnv", "meth", "proteinms", "proteinrppa",
            "mutation_gene", "mutation_site", "fusion", or "pathway" for GSVA
            gene-set scores (see list_gene_sets). Pathway scores need mRNA on
            its measured scale; HKUPDO and LICOB store z-scores and have no
            pathway feature.
        query: optional case-insensitive substring filter, e.g. "TP53".
        limit: maximum number of ids to return.
        gene_set_collection: collection id used when feature_type="pathway";
            omit for the default Hallmark collection.
    """
    params: dict[str, Any] = {
        "project": project,
        "type": feature_type,
        "q": query or "",
        "limit": limit,
    }
    if gene_set_collection is not None:
        params["geneset_collection"] = gene_set_collection
    data = _get("/api/features", params)
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def list_gene_sets(
    collection: str | None = None,
    query: str | None = None,
    limit: PositiveInt = 50,
) -> list[TextContent]:
    """List gene-set collections, or the sets inside one collection.

    Collections are the built-in MSigDB GMT files plus any collection saved by
    you (see save_gene_set). They are the vocabulary for feature_type =
    "pathway" in drug_omic_pair / cross_dataset_pair / batch_screen and for
    the enrichment tool.

    Args:
        collection: collection id, e.g. "h.all.v2026.1.Hs". Omit to list every
            collection with its set count.
        query: case-insensitive substring filter on set names.
        limit: maximum number of sets to return when a collection is given.
    """
    if collection:
        data = _get("/api/genesets", {
            "collection": collection, "q": query or "", "limit": limit,
        })
    else:
        data = _get("/api/genesets")
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def gene_set_genes(collection: str, set: str) -> list[TextContent]:
    """Member genes of one gene set.

    Args:
        collection: collection id (see list_gene_sets).
        set: set name inside that collection, e.g. "HALLMARK_EMT".
    """
    data = _get("/api/genesets", {"collection": collection, "set": set})
    return [_text(data)]


@mcp.tool(annotations={"readOnlyHint": False, "destructiveHint": True, "openWorldHint": False})
def save_gene_set(
    name: str,
    genes: str,
    description: str = "",
) -> list[TextContent]:
    """Save a custom gene set from typed gene symbols.

    Creates a one-set collection named `name`; it then appears in
    list_gene_sets and can be used as a pathway feature type or as the
    vocabulary for enrich. Saving again under an existing custom name
    replaces that collection; built-in collection names are refused.
    Uploaded GMT files are a web-only affordance; an
    AI client should pass the gene list here instead. Deletion stays on the
    web page.

    Args:
        name: set (and collection) name, [A-Za-z0-9_.:-] only,
            e.g. "MY_SIGNATURE".
        genes: gene symbols separated by commas, spaces or newlines.
        description: optional free text stored with the set.
    """
    data = _post("/api/genesets", {
        "mode": "single", "name": name, "genes": genes,
        "description": description,
    })
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def enrich(
    collection: str,
    method: Literal["gsea", "ora", "both"] = "both",
    ora_direction: Literal["both", "positive", "negative"] = "both",
    source: dict[str, Any] | None = None,
    ranking: list[dict[str, Any]] | None = None,
    genes: list[str] | None = None,
    universe: list[str] | None = None,
    p_threshold: Probability = 0.05,
    effect_threshold: EffectThreshold = 0.0,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """ORA and pre-ranked GSEA on a screen result or a pasted gene list.

    Two ways to supply the input:

    1. Screen source — pass the parameters of the screen you want explained
       (same field names as batch_screen):
       {"kind": "screen", "direction": "features", "drug_project": "CCLE",
        "omics_project": "CCLE", "drug": "Paclitaxel", "metric": "auc",
        "feature_type": "mRNA", "p_threshold": 0.05, "use_q": false,
        "effect_threshold": 0.2,
        "min_samples": 3}
       The engine regenerates the full ranking, so nothing is read from a
       truncated top-N table. Add {"kind": "advanced", "drug_projects": [...],
        "omic_projects": [...], ...} to enrich a pooled advanced screen.
        Include "dedup": False if that screen pooled all combinations.
    2. List source — pass `ranking` (list of {feature_id, effect_size,
       p_value}) and/or `genes` + `universe` for a pasted list.

    GSEA ranks by sign(effect) * -log10(p); ORA uses the features that passed
    the screen thresholds with the screened features as background. Set
    `source.use_q` to true to apply the ORA cutoff to adjusted q-values.

    ORA can be split by the sign of the effect: `positive` keeps features
    whose high values go with high response (the resistant end, drawn coral
    as "Resistance"), `negative` the sensitive end (cobalt, "Sensitivity").
    Each direction gets its own BH family; the background universe is the
    same for both. The split needs a ranking (screen or pasted ranking); a
    pasted `genes` list has no sign, so it only accepts the default `both`.

    Returns the manuscript's Fig. 4c/4d figures (directional ORA lollipops,
    GSEA running-score plots) and the full enrichment tables (NES and FDR).
    Source rows are optional.

    Args:
        collection: gene-set collection id (list_gene_sets).
        method: "gsea", "ora" or "both".
        ora_direction: "both" (default), "positive" or "negative"; ignored
            when method is "gsea".
        source: screen parameters (see above); alternative to ranking/genes.
        ranking: full ranking rows for a pasted list.
        genes: hit genes for a pasted ORA list.
        universe: background genes; omit to use the collection.
        p_threshold: screen p-value threshold for ORA hits (screen source).
        effect_threshold: screen |effect| threshold for ORA hits.
    """
    payload: dict[str, Any] = {
        "collection": collection,
        "method": method,
        "ora_direction": ora_direction,
        "source": source or {},
        "format": format,
        "plot_data": include_plot_data,
    }
    if source is None:
        payload["source"] = {"kind": "list"}
        if ranking is not None:
            payload["source"]["ranking"] = ranking
        if genes is not None:
            payload["source"]["genes"] = genes
        if universe is not None:
            payload["source"]["universe"] = universe
        payload["source"]["p_threshold"] = p_threshold
        payload["source"]["effect_threshold"] = effect_threshold
    data = _post("/api/enrich", payload)
    summary = {
        "collection": data["collection"],
        "method": data["method"],
        "source_kind": data["source_kind"],
        "meta": data["meta"],
        "gsea": data["data"].get("gsea"),
        "ora": data["data"].get("ora"),
    }
    return _analysis_result(summary, data, ("gsea", "ora"), format,
                            include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def drug_catalog(
    query: str | None = None,
    project: str | None = None,
    metric: Metric = "auc",
    limit: Annotated[int, Field(ge=1, le=500)] = 50,
    offset: NonnegativeInt = 0,
    sort: Literal["name", "prevalence"] = "name",
) -> list[TextContent]:
    """Search the drug catalogue across every dataset.

    This is the discovery path for the `drug` argument of the analysis
    tools (drug_omic_pair, batch_screen, clinical_validate): use it before
    guessing a drug name.

    Args:
        query: optional case-insensitive substring, e.g. "paclitaxel".
        project: restrict to one project; None = every project with the
            requested metric (counts per project are returned).
        metric: "auc" (default) or "log10_ic50".
        limit: maximum number of drugs (max 500).
        offset: paging offset.
        sort: "name" (default) or "prevalence" (most measured first,
            single project with empty query only).
    """
    params: dict[str, Any] = {
        "metric": metric,
        "limit": limit,
        "offset": offset,
        "sort": sort,
    }
    if query is not None:
        params["q"] = query
    if project is not None:
        params["project"] = project
    data = _get("/api/drugs", params)
    return [_text(data)]


@mcp.tool(annotations=READ_ONLY)
def drug_response_profile(
    drug: str,
    metric: Metric = "auc",
    project: str | None = None,
    tumor_type: str = "all",
    data_type: str = "all",
    view: Literal["datasets", "tumor_type", "subtype", "gender", "age"] = "datasets",
    highlight: str | None = None,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """Show how one drug's response is distributed across datasets, or
    grouped inside one dataset.

    Returns per-dataset sample counts (n_samples / n_measured) and the
    R-rendered distribution figure the web Drug Feature page shows.
    include_plot_data adds the values behind the selected figure.

    Args:
        drug: drug name, e.g. "Paclitaxel" (see drug_catalog).
        metric: "auc" (default) or "log10_ic50".
        project: restrict to one project; None = every measuring dataset.
        tumor_type: "all" or a tumor type filter.
        data_type: "all" or a model type filter (cell line / organoid ...).
        view: "datasets" (across datasets, default), "tumor_type",
            "subtype", "gender", or "age" (donor age against response,
            with a fitted line). The grouped views need exactly one
            `project`; read `highlight_options` in the summary for the
            tumor types that project measures.
        highlight: optional tumor type to mark in the "tumor_type" and
            "age" views; one value from `highlight_options`. A name the
            project does not measure is an error, not a silent no-op.
    """
    params: dict[str, Any] = {
        "drug": drug,
        "metric": metric,
        "tumor_type": tumor_type,
        "data_type": data_type,
    }
    if project is not None:
        params["project"] = project
    data = _get("/api/drug_feature", params)
    summary = {
        "drug": data["drug"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "n_datasets": data["n_datasets"],
        "datasets": [
            {
                "project": d["project"],
                "dataset_type": d["dataset_type"],
                "n_samples": d["n_samples"],
                "n_measured": d["n_measured"],
            }
            for d in data["datasets"]
        ],
    }
    # The figure must answer the same filtered query as the table: a project
    # or tumor/model filter that only narrowed the summary would leave the
    # picture showing a different population than the counts beside it.
    plot_params: dict[str, Any] = {
        "drug": drug, "metric": metric, "view": view,
        "tumor_type": tumor_type, "data_type": data_type,
        "format": format,
    }
    if project is not None:
        plot_params["project"] = project
    if highlight is not None:
        plot_params["highlight"] = highlight
    plot = _get("/api/drug_feature_plot", plot_params)
    # The figure states which tumour types it could have marked, so a caller
    # discovers the valid `highlight` values by asking, not by guessing.
    summary.update({
        "view": plot.get("view", view),
        "highlight": plot.get("highlight"),
        "highlight_options": plot.get("highlight_options", []),
    })
    return _analysis_result(summary, {
        "plots": {view: plot.get("plot")},
        "plot_data": {view: plot.get("plot_data")},
    }, (view,), format, include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def library_overview(
    view: Literal["matrix", "counts", "sample_overlap", "drug_overlap", "moa", "tumor_type"] = "matrix",
    top: PositiveInt = 15,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """Whole-library shape figures (same as the web Browse Data tab).

    Args:
        view: "matrix" (project x feature-type coverage, default),
            "counts" (per-dataset sample/drug counts with an axis break
            for large outliers), "sample_overlap" (blue UpSet of exact
            shared-sample combinations), "drug_overlap" (coral UpSet of
            exact shared-drug combinations; excludes single-dataset
            names), "moa" (amber mechanism-of-action lollipop chart of
            annotated drugs), or
            "tumor_type" (tumor types by organ system, unique samples,
            Cellosaurus-deduplicated).
        top: intersections or categories to show, where applicable.
    """
    data = _get("/api/inventory_plot", {"view": view, "top": top, "format": format})
    return _analysis_result({"view": data["view"]}, {
        "plots": {view: data.get("plot")},
        "plot_data": {view: data.get("plot_data")},
    }, (view,), format, include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def search_annotations(
    kind: Literal["samples", "drugs"] = "samples",
    query: str | None = None,
    project: str | None = None,
    tumor_type: str | None = None,
    limit: Annotated[int, Field(ge=1, le=1000)] = 20,
    offset: NonnegativeInt = 0,
    order: str | None = None,
    order_dir: Literal["asc", "desc"] = "asc",
) -> list[TextContent]:
    """Search sample or drug annotation tables.

    Args:
        kind: "samples" (sample_anno) or "drugs" (drug_anno).
        query: optional case-insensitive substring across text columns.
        project: optional project filter.
        tumor_type: optional tumor type filter (samples only).
        limit: max rows (max 1000); offset for paging.
        order: optional sort column. Samples: "sample_id",
            "harmonized_id", "dataset", "tumor_type", "subtype",
            "model_type", "gender", "age", "cohort", "treatment",
            "response". Drugs: "drug_name", "dataset", "moa", "targets",
            "clinical_phase", "pubchem". Omit for the stable default order.
        order_dir: "asc" (default) or "desc"; empty values sort last.
    """
    params: dict[str, Any] = {"kind": kind, "limit": limit, "offset": offset}
    if query is not None:
        params["q"] = query
    if project is not None:
        params["project"] = project
    if tumor_type is not None:
        params["tumor_type"] = tumor_type
    if order is not None:
        params["order"] = order
        params["order_dir"] = order_dir
    return [_text(_get("/api/annotations", params))]


@mcp.tool(annotations=READ_ONLY)
def drug_omic_pair(
    project: str | list[str],
    drug: str,
    feature: str,
    metric: Metric = "auc",
    feature_type: FeatureType = "mRNA",
    tumor_type: str = "all",
    zscore: bool = True,
    omic_project: str | None = None,
    min_samples: MinSamples = 3,
    surface: Literal["light", "dark", "card"] = "light",
    gene_set_collection: str | None = None,
    include_samples: bool = False,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """Test one drug against one omics feature (E-group analysis).

    Continuous features (mRNA, cnv, meth, protein) use Spearman correlation
    per dataset with Fisher-z pooling; per-dataset 95% intervals use an
    approximate Fisher-z interval (unavailable for n <= 3 or perfect rho).
    Figures are a scatter plot and, for multiple datasets, a forest plot.

    Event features (mutation_gene, mutation_site, fusion) are stored as event
    lists, so the test is a two-group Wilcoxon comparison: samples recorded
    with the event vs samples in the same event table without it. Samples that
    never appear in the table are not profiled and are excluded (never treated
    as negative). The effect size is Cliff's delta (negative = the event group
    has lower response, i.e. more sensitive since high AUC/IC50 means
    resistant); the result reports recorded / not-recorded / excluded counts.
    Event figures are the manuscript's event panel (Fig. 3d): both groups,
    individual samples and the test result.

    Args:
        project: one project name or a list of projects (e.g. ["CCLE","GDSC2"]).
            The display label works too, e.g. "CMP (PDO)".
        drug: drug name, e.g. "Paclitaxel" (see drug_catalog).
        feature: feature id, e.g. "CACNA1H", "BRAF" or "BCR--ABL1".
        metric: "auc" (default) or "log10_ic50"; both are lower = more sensitive.
        feature_type: omics layer; event types (mutation_gene, mutation_site,
            fusion) switch to the group comparison described above. "pathway"
            scores gene sets with GSVA; it needs mRNA on its measured scale,
            so HKUPDO and LICOB (z-scores) are refused.
        tumor_type: "all" or a tumor type filter applied through sample_anno.
        zscore: z-score expression within each dataset (continuous features
            only; ignored for event features).
        omic_project: optional project that provides the omics matrix; set it
            to a project other than `project` for cross-dataset pairing
            (samples matched through harmonized ids). None = auto. For an
            event feature with several projects it is refused; use
            cross_dataset_pair instead.
        min_samples: minimum matched samples a dataset needs to be analysed
            (default 3, the floor Spearman requires). Raise it to demand
            better-powered pairs; a dataset below it is reported as skipped.
        surface: "light" (default, white background) or "dark" (transparent
            background with light marks, for display on a dark background).
            The front page card adds "card": the same card layout with dark
            marks for the white card on the warm band.
        gene_set_collection: collection id used when feature_type="pathway";
            omit for the default Hallmark collection (see list_gene_sets).
        include_samples: include each tested sample, its tumor annotation,
            feature or event status, drug value and available IC50 flag.
            False by default to keep the summary small.
    """
    # The engine reads an event table from one project only: with several
    # projects it drops omic_project and falls back to each project's own
    # table, which is not what a caller who named a source asked for.
    if (omic_project is not None and isinstance(project, list) and len(project) > 1
            and feature_type in ("mutation_gene", "mutation_site", "fusion")):
        raise ToolError(
            "omic_project cannot be used with an event feature and several "
            "projects; pass one project, or use cross_dataset_pair"
        )
    payload: dict[str, Any] = {
        "project": project,
        "drug": drug,
        "feature": feature,
        "metric": metric,
        "feature_type": feature_type,
        "tumor_type": tumor_type,
        "zscore": zscore,
        "min_samples": min_samples,
        "surface": surface,
        "format": format,
    }
    if omic_project is not None:
        payload["omic_project"] = omic_project
    if gene_set_collection is not None:
        payload["geneset_collection"] = gene_set_collection
    data = _post("/api/pair", payload)
    summary = {
        "feature": data["feature"],
        "drug": data["drug"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "datasets": data["data"],
        "meta": data["meta"],
        "merged": data.get("merged"),
        "feature_transform": data.get("feature_transform"),
        "sample_counts": {
            name: {key: pair[key] for key in ("n_matched", "n_incomplete", "n_excluded")
                   if key in pair}
            for name, pair in data.get("pairs", {}).items()
        },
    }
    if include_samples:
        summary["sample_data"] = {
            name: pair.get("sample_data", [])
            for name, pair in data.get("pairs", {}).items()
        }
    return _analysis_result(summary, data, ("scatter", "forest"), format,
                            include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def cross_dataset_pair(
    drug_projects: list[str] | None = None,
    omic_projects: list[str] | None = None,
    drug: str = "Paclitaxel",
    feature: str = "CACNA1H",
    feature_type: FeatureType = "mRNA",
    metric: Metric = "auc",
    tumor_type: str = "all",
    min_samples: MinSamples = 3,
    gene_set_collection: str | None = None,
    censor_filter: Literal["all", "measured"] = "all",
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
    dedup: bool = True,
) -> list[PlotContent]:
    """Pair every drug dataset with every omics dataset (E+ advanced analysis).

    Continuous features use Spearman correlation and a grid of scatter
    panels in the manuscript's colours (Fig. 3a family): teal white-edged
    points, a fitted line without its band, and rho / p / n as each panel's
    subtitle. Event features use Wilcoxon rank sum, Cliff's delta and a grid of
    the manuscript's event panels (violin, box, one dot per sample, the test
    and delta on a bracket; Fig. 3d). Only
    samples present in the event table enter the recorded or no-record group.
    `combinations` holds the studies used for the pooled estimate, with raw
    `p` and BH-adjusted `q` within those studies. `overlap` lists combinations
    that shared response samples, and `skipped` gives the reasons for
    combinations that could not be tested. With dedup=True (default),
    overlapping combinations of the same response dataset are filtered,
    preferring those with the most matched samples. With dedup=False all
    eligible combinations are pooled; when response values are reused, the
    pooled CI and p-value are nominal.

    Hosted screens share the web FIFO queue. Each source IP may have two
    unfinished screens and start ten per minute. Full queues and exceeded
    limits return errors; the request budget includes waiting for other users.

    Args:
        drug_projects: drug-response datasets; None = every dataset with the
            requested metric.
        omic_projects: omics datasets; None = every dataset with the requested
            feature type.
        drug: drug name, e.g. "Paclitaxel" (see drug_catalog).
        feature: feature id, e.g. "CACNA1H".
        feature_type: "mRNA" (default), "cnv", "meth", "proteinrppa", "proteinms",
            "pathway", "mutation_gene", "mutation_site", or "fusion".
        metric: "auc" (default) or "log10_ic50".
        tumor_type: "all" or a tumor type filter applied through sample_anno.
        min_samples: minimum samples per combination, or per event group (default 3).
        gene_set_collection: collection id used when feature_type="pathway";
            omit for the default Hallmark collection (see list_gene_sets).
        censor_filter: "all" (default) or "measured" (log10_ic50 only).
        dedup: True (default) excludes combinations sharing samples with a
            retained combination of the same response dataset, preferring
            those with the most matched samples. Disjoint combinations can
            both be retained. False pools all eligible combinations; pooled
            CI and p-values are nominal when response values are reused.
    """
    payload: dict[str, Any] = {
        "drug_projects": drug_projects or ["auto"],
        "omic_projects": omic_projects or ["auto"],
        "drug": drug,
        "feature": feature,
        "feature_type": feature_type,
        "metric": metric,
        "tumor_type": tumor_type,
        "min_samples": min_samples,
        "censor_filter": censor_filter,
        "dedup": dedup,
        "format": format,
    }
    if gene_set_collection is not None:
        payload["geneset_collection"] = gene_set_collection
    data = _run_task("cross", payload, format=format, include_plot_data=include_plot_data)
    summary = {
        "feature": data["feature"],
        "drug": data["drug"],
        "feature_type": data["feature_type"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "n_combinations": data["n_combinations"],
        "combinations": data["data"],
        "meta": data["meta"],
        "overlap": data.get("overlap", []),
        "dedup": data.get("dedup", True),
        "skipped": data["skipped"],
    }
    if include_plot_data:
        # The API sends grid points once, in pairs. Match the web's CSV rows.
        rows = []
        for dataset, pair in (data.get("pairs") or {}).items():
            if feature_type in ("mutation_gene", "mutation_site", "fusion"):
                for group, prefix in (("No record", "no"), ("Event", "event")):
                    rows.extend({"dataset": dataset, "sample": sample,
                                 "group": group, "drug": value}
                                for sample, value in zip(pair[f"{prefix}_samples"],
                                                         pair[f"{prefix}_values"]))
            else:
                rows.extend({"dataset": dataset, "sample": sample,
                             "feature": feature, "drug": value}
                            for sample, feature, value in zip(pair["samples"],
                                                             pair["expression"], pair["drug"]))
        data["plot_data"] = {**(data.get("plot_data") or {}), "grid": rows}
    return _analysis_result(summary, data, ("grid", "forest"), format,
                            include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def batch_screen(
    project: str,
    drug: str | None = None,
    feature: str | None = None,
    omics_project: str | None = None,
    direction: Literal["features", "drugs"] = "features",
    feature_type: FeatureType = "mRNA",
    metric: Metric = "auc",
    p_threshold: Probability = 0.05,
    effect_threshold: EffectThreshold = 0.0,
    label_top: Annotated[int, Field(ge=0, le=10)] = 5,
    labels: Annotated[list[str], Field(max_length=20)] | None = None,
    max_features: PositiveInt | None = None,
    features: list[str] | None = None,
    min_samples: MinSamples = 3,
    top_n: NonnegativeInt = 50,
    surface: Literal["light", "dark"] = "light",
    gene_set_collection: str | None = None,
    censor_filter: Literal["all", "measured"] = "all",
    use_q: bool = False,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """Screen one anchor against every item of the other side (F-group analysis).

    `direction="features"` fixes a drug and screens molecular features.
    `direction="drugs"` fixes a feature and screens drugs. Continuous features
    use Spearman correlation. Event features use Wilcoxon rank sum and Cliff's
    delta in both directions. Results include BH-adjusted p-values and a volcano
    plot. `omics_project` reports the source of the features.

    Uses the same bounded FIFO queue as Advanced screens and the website.
    At most two unfinished screens and ten new screens per minute are allowed
    per source IP on the hosted service. Reduce max_features on a timeout.

    Args:
        project: drug-response project name.
        drug: drug name; required when direction is "features" (see drug_catalog).
        feature: feature id; required when direction is "drugs".
        omics_project: omics project; defaults to `project`.
        direction: "features" (default) or "drugs".
        feature_type: "mRNA" (default), "cnv", "meth", "proteinrppa", "proteinms",
            "pathway", "mutation_gene", "mutation_site", or "fusion".
        metric: "auc" (default) or "log10_ic50"; both lower = more sensitive.
        p_threshold: significance cutoff used to flag hits and draw the volcano.
        use_q: False uses raw p-values. True uses BH-adjusted q-values for
            hit counts, the volcano axis and the automatic labels.
        effect_threshold: minimum |effect size| for a hit.
        label_top: how many of the most extreme hits to label per direction
            (0-10, so the figure carries at most 20 automatic labels).
        labels: explicit feature ids to label instead of the automatic tails
            (at most 20, matched case-insensitively against the screened
            table). A name the screen did not test is reported in
            `labels_unmatched`; a tested feature that missed the thresholds is
            labelled all the same and keeps the colour of its group. The
            figure's CSV says which rows were labelled (`labelled`).
        max_features: optional cap for a quick exploratory run.
        features: optional explicit ids to screen instead of every row:
            feature ids when direction="features", drug names when
            direction="drugs". Names are matched case-insensitively; names no
            dataset measures travel back in `feature_match.unmatched` and are
            not screened. Mutually exclusive with max_features.
        min_samples: minimum matched samples per test, or per event group (default 3).
        top_n: number of top rows to include in the summary. 0 returns every
            tested row, so a search over the result covers the whole screen.
        surface: "light" (default, white background) or "dark" (transparent
            background with light marks, for display on a dark background).
        gene_set_collection: collection id used when feature_type="pathway";
            omit for the default Hallmark collection (see list_gene_sets).
        censor_filter: "all" (default) or "measured" (log10_ic50 only for event screens).
    """
    payload: dict[str, Any] = {
        "project": project,
        "direction": direction,
        "feature_type": feature_type,
        "metric": metric,
        "p_threshold": p_threshold,
        "use_q": use_q,
        "effect_threshold": effect_threshold,
        "label_top": label_top,
        "min_samples": min_samples,
        "top_n": top_n,
        "surface": surface,
        "censor_filter": censor_filter,
        "format": format,
        "plot_data": include_plot_data,
    }
    if direction == "features":
        payload["drug"] = drug
    else:
        payload["feature"] = feature
    if labels is not None:
        payload["labels"] = list(labels)
    if omics_project is not None:
        payload["omic_project"] = omics_project
    if max_features is not None:
        payload["max_features"] = max_features
    if features is not None:
        payload["features"] = list(features)
    if gene_set_collection is not None:
        payload["geneset_collection"] = gene_set_collection
    data = _run_task("batch", payload, format=format, include_plot_data=include_plot_data)
    summary = {
        "project": data["project"],
        "omics_project": data.get("omics_project", project),
        "direction": data.get("direction", direction),
        "drug": data.get("drug"),
        "feature": data.get("feature"),
        "feature_type": data["feature_type"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "n_features": data["n_features"],
        "n_significant": data["n_significant"],
        "use_q": data.get("use_q", False),
        "n_labelled": data.get("n_labelled"),
        "labels_unmatched": data.get("labels_unmatched"),
        "feature_match": data.get("feature_match"),
        "top_hits": data["data"],
        "reason": data.get("reason"),
    }
    _screen_preview(summary)
    return _analysis_result(summary, data, ("volcano",), format,
                            include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def batch_screen_advanced(
    drug_projects: list[str],
    omic_projects: list[str],
    drug: str | None = None,
    feature: str | None = None,
    direction: Literal["features", "drugs"] = "features",
    feature_type: FeatureType = "mRNA",
    metric: Metric = "auc",
    p_threshold: Probability = 0.05,
    effect_threshold: EffectThreshold = 0.0,
    label_top: Annotated[int, Field(ge=0, le=10)] = 5,
    labels: Annotated[list[str], Field(max_length=20)] | None = None,
    max_features: PositiveInt | None = None,
    features: list[str] | None = None,
    min_samples: MinSamples = 3,
    top_n: NonnegativeInt = 50,
    gene_set_collection: str | None = None,
    censor_filter: Literal["all", "measured"] = "all",
    use_q: bool = False,
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
    dedup: bool = True,
) -> list[PlotContent]:
    """Screen one anchor across every combination of the selected datasets.

    Both directions support continuous features and recorded events. Each item
    pools the per-combination Spearman correlations or Cliff's deltas using
    the same model as `cross_dataset_pair`. Results include the pooled effect,
    p-value, BH q-value, study count, I2 and total sample count. An item that
    only one dataset could test (after the overlap rule) is not pooled: it is
    returned in `single_hits` with that dataset's own effect, p-value and
    group sizes, and both views share one BH correction. `skipped` gives the
    reasons for unusable combinations. `overlap` lists combinations that
    shared response samples. With dedup=True (default), overlapping
    combinations of the same response dataset are filtered, preferring those
    with the most matched samples. With dedup=False all eligible combinations
    are pooled; CI and p-values are nominal when response values are reused.

    Shares the FIFO queue with the website, batch_screen and cross_dataset_pair.
    Hosted limits: one running screen, twenty waiting, two unfinished per IP,
    ten new screens/minute/IP, and a 600 s request budget including queueing.

    Args:
        drug_projects: drug-response project names.
        omic_projects: omics project names.
        drug: drug name; required when direction is "features" (see drug_catalog).
        feature: feature id; required when direction is "drugs".
        direction: "features" (default) or "drugs".
        feature_type: "mRNA" (default), "cnv", "meth", "proteinrppa", "proteinms",
            "pathway", "mutation_gene", "mutation_site", or "fusion".
        metric: "auc" (default) or "log10_ic50"; both lower = more sensitive.
        p_threshold: significance cutoff used to flag hits and draw the volcano.
        use_q: False uses raw p-values. True uses BH-adjusted q-values for
            hit counts, the volcano axis and the automatic labels.
        effect_threshold: minimum |effect size| for a hit.
        label_top: how many of the most extreme pooled hits to label per
            direction (0-10, so at most 20 automatic labels).
        labels: explicit feature ids to label instead of the automatic tails
            (at most 20, matched case-insensitively). A name the screen did
            not test is reported in `labels_unmatched`.
        max_features: keep the first N items the selected datasets share, so
            the limit is the number of pooled rows (default: every item).
        features: optional explicit ids to pool instead of every shared item:
            feature ids when direction="features", drug names when
            direction="drugs". Names are matched case-insensitively per
            dataset; a dataset that measures none of them is reported in
            `skipped` instead of failing the run. `feature_match` says which
            ids were found and which were found nowhere. Mutually exclusive
            with max_features.
        min_samples: minimum samples per test, or per event group (default 3).
        top_n: number of top pooled rows to include in the summary. 0 returns
            every pooled row.
        gene_set_collection: collection id used when feature_type="pathway";
            omit for the default Hallmark collection (see list_gene_sets).
        censor_filter: "all" (default) or "measured" (log10_ic50 only for event screens).
        dedup: True (default) excludes combinations sharing samples with a
            retained combination of the same response dataset, preferring
            those with the most matched samples. Disjoint combinations can
            both be retained. False pools all eligible combinations; pooled
            CI and p-values are nominal when response values are reused.
    """
    payload: dict[str, Any] = {
        "drug_projects": list(drug_projects),
        "omic_projects": list(omic_projects),
        "direction": direction,
        "feature_type": feature_type,
        "metric": metric,
        "p_threshold": p_threshold,
        "use_q": use_q,
        "effect_threshold": effect_threshold,
        "label_top": label_top,
        "min_samples": min_samples,
        "top_n": top_n,
        "censor_filter": censor_filter,
        "dedup": dedup,
    }
    if direction == "features":
        payload["drug"] = drug
    else:
        payload["feature"] = feature
    if max_features is not None:
        payload["max_features"] = max_features
    if labels is not None:
        payload["labels"] = list(labels)
    if features is not None:
        payload["features"] = list(features)
    if gene_set_collection is not None:
        payload["geneset_collection"] = gene_set_collection
    # A task, not the synchronous call: the same body and the same answer,
    # but a second caller is told a screen is running instead of waiting on a
    # call that says nothing, and the same screen is not computed twice.
    data = _run_task("advanced", payload, format=format,
                     include_plot_data=include_plot_data)
    summary = {
        "direction": data.get("direction", direction),
        "feature_type": data["feature_type"],
        "metric": data["metric"],
        "metric_note": _metric_blurb(metric),
        "n_combinations": data["n_combinations"],
        "n_features": data["n_features"],
        "n_significant": data["n_significant"],
        "use_q": data.get("use_q", False),
        "n_labelled": data.get("n_labelled"),
        "labels_unmatched": data.get("labels_unmatched"),
        "feature_match": data.get("feature_match"),
        "top_hits": data["data"],
        "n_single": data.get("n_single", 0),
        "single_hits": data.get("single", []),
        "datasets": data.get("summary", []),
        "overlap": data.get("overlap", []),
        "dedup": data.get("dedup", True),
        "skipped": data.get("skipped", []),
    }
    _screen_preview(summary)
    return _analysis_result(summary, data, ("volcano",), format,
                            include_plots, include_plot_data)


@mcp.tool(annotations=READ_ONLY)
def clinical_validate(
    drug: str,
    feature: str,
    tumor_type: str = "all",
    normalization: Literal["none", "zscore"] = "none",
    format: PlotFormat = "png",
    include_plots: IncludePlots = True,
    include_plot_data: IncludePlotData = False,
) -> list[PlotContent]:
    """Validate a drug x feature association in CTRDB clinical cohorts (G group).

    Cohorts are compared with Cliff's delta (responders vs non-responders) and
    pooled with an inverse-variance meta-analysis. Returns per-cohort effects,
    the pooled effect, and three manuscript-style figures: the AUROC forest,
    per-cohort response distributions (violin, box and individual samples),
    and per-cohort ROC curves with 95% CIs. ROC directions are chosen within
    each cohort; raw expression from different cohorts is not pooled into
    one curve. ROC CIs use the forest's Hanley-McNeil logit-scale method.

    Two discrimination numbers are reported and they are not interchangeable:
    `roc_auc` is the meta-pooled per-cohort AUC (the headline number, 0.63
    for the Paclitaxel / CACNA1H breast example) and `merged_roc_auc` is the
    AUC of the raw pooled samples (0.68 for the same example). The raw pool
    partly ranks by cohort, because the cohorts differ in both response rate
    and expression scale; the web Clinical tab shows the meta-pooled one as
    the headline.

    Args:
        drug: drug name, e.g. "Paclitaxel" (see drug_catalog).
        feature: gene symbol, e.g. "CACNA1H".
        tumor_type: "all" or a tumor type such as "breast cancer".
        normalization: "none" (default) or "zscore" applied per cohort.

    Note: the clinical layer has no AUC/IC50 choice; response is a binary
    Response / Non_response label.
    """
    data = _post(
        "/api/clinical",
        {
            "drug": drug,
            "feature": feature,
            "tumor_type": tumor_type,
            "normalization": normalization,
            "format": format,
        },
    )
    summary = {
        "feature": data["feature"],
        "drug": data["drug"],
        "cohorts": data["data"],
        "meta": data["meta"],
        "roc_auc": data["roc_auc"],
        "merged_roc_auc": data.get("merged_roc_auc"),
    }
    return _analysis_result(summary, data, ("forest", "cohorts", "roc"), format,
                            include_plots, include_plot_data)


if __name__ == "__main__":
    _prepare_backend()
    transport = os.environ.get("DROMA_MCP_TRANSPORT", "http")
    if transport == "stdio":
        mcp.run(transport="stdio")
    else:
        mcp.run(
            transport="http",
            host=os.environ.get("DROMA_MCP_HOST", "0.0.0.0"),
            port=int(os.environ.get("DROMA_MCP_PORT", "8001")),
        )
