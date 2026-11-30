# DROMA administrator monitoring implementation plan

**Goal:** Deploy a password-protected monitoring console at `/admin/` for the
single administrator, without changing public web/MCP access.

**Architecture:** An independent Starlette service on loopback port 8010 owns
authentication, sessions, collection and a separate SQLite history database.
Nginx preserves the `/admin/` prefix. The existing local panel and R engine stay
unchanged. MCP middleware emits argument-free tool timing records to journald.

**Tech stack:** Python, Starlette, Uvicorn, Argon2id, httpx, SQLite, plain
HTML/CSS/JavaScript, systemd and nginx.

## 1. Authentication and storage

Create `droma/admin/{config,store,app,manage}.py` and
`droma/admin/tests/test_admin.py`. Test unauthenticated API denial, correct and
incorrect login, cookie flags, CSRF/origin enforcement, idle and absolute
expiry, logout/revocation, persistent sessions and rate limiting. Provision the
account through an SSH-only CLI using stdin; no credentials in source or argv.

## 2. Monitoring and usage

Create `droma/admin/monitor.py` and tests for fault classification, bounded log
ingestion, exclusion of probes/admin traffic and record deduplication. Collect
systemd state, resources, local API, HTTPS and real MCP handshake/tool calls.
Keep the last result with a timestamp; distinguish slow/failed/stale results.
Persist one-minute samples and state changes for 30 days. Read journals through
fixed service names; never run shell text supplied by a web request.

Add optional MCP timing middleware and test successful/failed tools without
logging arguments. Add nginx JSON access timing records for HTTP statistics;
HTTP requests and MCP tools remain separate counters.

## 3. Console

Create `droma/admin/static/{login,index}.html`, `admin.css`, `admin.js` and
`login.js`. Provide overview, services, usage, logs/events and account/session
views. Use a compact Chinese operations layout, mobile navigation, timestamps,
30-day history, log filtering/pause/download, manual probes and session
revocation. Poll cached data every ten seconds only while visible.

## 4. Deployment

Add pinned `droma/admin/requirements.txt`, a restricted `droma-admin.service`,
nginx `/admin/` routing and deployment instructions. Use a dedicated OS user,
independent virtualenv and `/var/lib/droma-admin` with no public listener.
Verify unit/config syntax and install a rollback copy of nginx configuration.

## 5. Acceptance

Run Python regression tests, browser desktop/mobile login/logout and monitoring
flows, public unauthenticated denial, cookie/CSRF tests, a real MCP call and
public homepage/API checks. Confirm credentials never appear in tracked files,
admin interfaces require sessions, services autostart and only loopback exposes
8010. Commit/push only task changes to main/server and deploy that commit.
