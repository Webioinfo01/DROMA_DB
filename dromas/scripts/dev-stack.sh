#!/usr/bin/env bash
# Bring the whole local DROMAS stack up or down with one command.
#
#   dromas/scripts/dev-stack.sh start    # api + mcp + panel
#   dromas/scripts/dev-stack.sh stop
#   dromas/scripts/dev-stack.sh status
#
# Endpoints (all loopback):
#   api    http://127.0.0.1:$DROMAS_PORT/           web page + /api/*
#   mcp    http://127.0.0.1:$DROMAS_MCP_PORT/mcp    forwards to the api
#   panel  http://127.0.0.1:$DROMAS_PANEL_PORT/     status + log tails
#
# Every service runs under a small restart loop: an exit is appended to its
# log and the service comes back after 3 s, so a crash shows up on the panel
# instead of silently disappearing. The api additionally watches the R source
# it loads at boot: a saved function restarts the process by itself, because
# `pkgload::load_all()` runs once and a live process keeps the old code.
# PIDs live in scratch/run/, logs in scratch/logs/. This is a development
# helper; the deployment path is dromas/deploy/.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RUN="$ROOT/scratch/run"
LOG="$ROOT/scratch/logs"
API_PORT="${DROMAS_PORT:-8760}"
MCP_PORT="${DROMAS_MCP_PORT:-8001}"
PANEL_PORT="${DROMAS_PANEL_PORT:-8010}"
PYTHON="$ROOT/dromas/mcp/.venv/bin/python"

# The command a service runs. It is built here instead of being passed on the
# command line, so the supervisor's own argv stays free of the service's
# paths: `pkill -f plumber.R` is the documented way to restart the API by
# hand, and if the supervisor matched that pattern the kill would take down
# the supervisor as well -- the API would then stay down instead of coming
# back on its own.
service_argv() {
  case "$1" in
    api)
      SERVICE_ARGV=(env "DROMAS_DB=$ROOT/Input/droma.sqlite"
                    "DROMAS_CTRDB=$ROOT/Input/ctrdb.sqlite"
                    "DROMAS_PORT=$API_PORT"
                    Rscript "$ROOT/dromas/Rpackage/DROMAS/inst/api/plumber.R")
      ;;
    mcp)
      SERVICE_ARGV=(env "DROMAS_API_URL=http://127.0.0.1:$API_PORT"
                    "DROMAS_MCP_PORT=$MCP_PORT"
                    "$PYTHON" "$ROOT/dromas/mcp/server.py")
      ;;
    panel)
      SERVICE_ARGV=(env "DROMAS_PANEL_API_PORT=$API_PORT"
                    "DROMAS_PANEL_MCP_PORT=$MCP_PORT"
                    "DROMAS_PANEL_PORT=$PANEL_PORT"
                    "DROMAS_LOG_DIR=$LOG"
                    python3 "$ROOT/dromas/scripts/panel.py")
      ;;
    *)
      echo "unknown service: $1" >&2
      exit 2
      ;;
  esac
}

# Paths the api reads once, at boot. Web assets are not here: the page and
# its asset hashes are read per request, so editing them needs no restart.
api_watch_paths() {
  printf '%s\0' \
    "$ROOT/dromas/Rpackage/DROMAS/R" \
    "$ROOT/dromas/Rpackage/DROMAS/inst/api" \
    "$ROOT/dromas/Rpackage/DROMAS/DESCRIPTION" \
    "$ROOT/dromas/Rpackage/DROMAS/NAMESPACE"
}

# Did a file the api loaded at boot change after the stamp was taken?
api_sources_newer() {
  local stamp="$1" path
  while IFS= read -r -d '' path; do
    if [[ -d "$path" ]]; then
      [[ -n "$(find "$path" -type f -newer "$stamp" -print 2>/dev/null)" ]] &&
        return 0
    elif [[ "$path" -nt "$stamp" ]]; then
      return 0
    fi
  done < <(api_watch_paths)
  return 1
}

# Stop the api when its source changes; the supervisor's loop starts it again
# with the new code. Without this, `pkgload::load_all()` would keep serving
# the functions the process booted with until someone killed it by hand.
watch_api_sources() {
  local child="$1" stamp="$2"
  while kill -0 "$child" 2>/dev/null; do
    if api_sources_newer "$stamp"; then
      echo "[dev-stack] api source changed; restarting api" >> "$LOG/api.log"
      kill "$child" 2>/dev/null
      return 0
    fi
    sleep 1
  done
}

# Internal: one supervisor per service, started detached from `start`.
if [[ "${1:-}" == "__supervise" ]]; then
  name="$2"
  set +e
  service_argv "$name"
  echo $$ > "$RUN/$name.loop.pid"
  # Job control gives the service its own process group, so a kill aimed at
  # that group takes the service down and leaves this supervisor standing to
  # restart it.
  set -m
  while : ; do
    # The stamp marks what the child loaded; an edit after it restarts the
    # child instead of leaving the old functions live.
    touch "$RUN/$name.stamp"
    "${SERVICE_ARGV[@]}" >> "$LOG/$name.log" 2>&1 &
    child=$!
    echo "$child" > "$RUN/$name.pid"
    watcher=""
    if [[ "$name" == "api" ]]; then
      watch_api_sources "$child" "$RUN/$name.stamp" &
      watcher=$!
    fi
    wait "$child"
    rc=$?
    if [[ -n "$watcher" ]]; then
      kill "$watcher" 2>/dev/null
      wait "$watcher" 2>/dev/null
    fi
    echo "[dev-stack] $name exited rc=$rc at $(date '+%F %T')" >> "$LOG/$name.log"
    sleep 3
  done
fi

pid_alive() {
  local pid="${1:-}"
  [[ -n "$pid" ]] && kill -0 "$pid" 2>/dev/null
}

port_up() {
  curl -s -m 1 -o /dev/null "http://127.0.0.1:$1/" 2>/dev/null
}

# start <name>
start() {
  local name="$1"
  if pid_alive "$(cat "$RUN/$name.loop.pid" 2>/dev/null || true)"; then
    echo "  $name    already running" >&2
    return 0
  fi
  local port
  case "$name" in
    api)   port="$API_PORT" ;;
    mcp)   port="$MCP_PORT" ;;
    panel) port="$PANEL_PORT" ;;
  esac
  if port_up "$port"; then
    echo "  $name    port $port is taken by a process this script does not own; skipping" >&2
    return 1
  fi
  nohup bash "$0" __supervise "$name" >/dev/null 2>&1 &
  for _ in $(seq 1 40); do
    pid_alive "$(cat "$RUN/$name.pid" 2>/dev/null || true)" && return 0
    sleep 0.25
  done
  echo "  $name    did not come up; see $LOG/$name.log" >&2
  return 1
}

stop() {
  local name="$1"
  local loop child
  loop="$(cat "$RUN/$name.loop.pid" 2>/dev/null || true)"
  child="$(cat "$RUN/$name.pid" 2>/dev/null || true)"
  # Kill the supervisor first so nothing restarts the child behind our back,
  # then the child itself.
  pid_alive "$loop" && kill "$loop" 2>/dev/null || true
  pid_alive "$child" && kill "$child" 2>/dev/null || true
  rm -f "$RUN/$name.loop.pid" "$RUN/$name.pid"
}

status() {
  printf '%-6s %-24s %-8s %-7s %s\n' SERVICE ENDPOINT PID UPTIME STATE
  local name port url pid etime state
  for name in api mcp panel; do
    case "$name" in
      api)   port="$API_PORT";   url="http://127.0.0.1:$API_PORT/" ;;
      mcp)   port="$MCP_PORT";   url="http://127.0.0.1:$MCP_PORT/mcp" ;;
      panel) port="$PANEL_PORT"; url="http://127.0.0.1:$PANEL_PORT/" ;;
    esac
    pid="$(cat "$RUN/$name.pid" 2>/dev/null || true)"
    if pid_alive "$pid"; then
      etime="$(ps -p "$pid" -o etime= 2>/dev/null | tr -d ' ')"
      state="up"
    else
      etime="-"
      pid="-"
      state="down"
    fi
    printf '%-6s %-24s %-8s %-7s %s\n' "$name" "$url" "$pid" "$etime" "$state"
  done
}

require_mcp_venv() {
  [[ -x "$PYTHON" ]] && return 0
  echo "missing $PYTHON" >&2
  echo "create it with: cd $ROOT/dromas/mcp && python3 -m venv .venv && .venv/bin/pip install -r requirements.txt" >&2
  exit 1
}

mkdir -p "$RUN" "$LOG"

case "${1:-}" in
  start)
    require_mcp_venv
    start api
    start mcp
    start panel
    echo
    status
    echo
    echo "panel:  http://127.0.0.1:$PANEL_PORT/"
    echo "web:    http://127.0.0.1:$API_PORT/"
    echo "mcp:    http://127.0.0.1:$MCP_PORT/mcp"
    echo "logs:   $LOG/{api,mcp,panel}.log"
    ;;
  stop)
    for name in panel mcp api; do
      stop "$name"
      echo "  $name    stopped"
    done
    ;;
  status)
    status
    ;;
  *)
    echo "usage: $(basename "$0") start|stop|status" >&2
    exit 2
    ;;
esac
