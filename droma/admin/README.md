# Administrator console

The private console is <https://droma.webioinfo.top/admin/>. Public web and
MCP endpoints keep anonymous access. This service has its own process, login,
virtualenv and state database; it does not load R or the research databases.

## What it monitors

- Overview: HTTPS entry, homepage, API and MCP health, resource use and events.
- Services: systemd state, PID, memory, restarts, checkout revision and certificate.
- Usage: HTTP routes and real MCP tool calls, counts, failures and timing.
- Logs: fixed service journals and nginx errors, filtering, pause and download.
- Account: active sessions, logout and revoke all sessions.

Collection runs every 15 seconds; deeper HTTP/MCP checks run every minute.
MCP checks initialize a session, list tools and call `database_coverage`.
Browser polling reads the cache every ten seconds and pauses in hidden tabs.
Snapshots are stored once per minute; history and metrics expire after 30 days.
Local probes carry `X-Droma-Monitor: 1` and are excluded from usage statistics.
Missing history is not counted as downtime or zero traffic.

HTTP metrics use query-free nginx JSON records. Tool metrics come from
`DROMA_TOOL` journald entries, enabled by `DROMA_MCP_TELEMETRY=1`. They record
only time, tool, duration, success and probe flag; arguments and results are
not recorded. Counts begin at deployment, not at the server's first launch.
Recent task details are discovered from task IDs in the API journal; this is
not a list of every historical job. A same-host public probe does not measure
connectivity from other networks.

## Authentication

Provision the single account through SSH; no registration or default password.
Passwords use Argon2id. Sessions use random opaque cookies, with only their
SHA-256 hashes stored server-side. Cookies are Secure, HttpOnly, SameSite=Strict,
host-only and scoped to `/admin/`. All private HTML/API/log routes share the
same authentication guard. State-changing requests check Origin and CSRF.

Idle expiry is 30 minutes and absolute expiry 12 hours. With "remember me"
ticked at login the cookie is persistent, idle expiry is 7 days and absolute
expiry 30 days; the account page shows which kind the current session is.
Automatic polling does
not extend idle expiry; actual browser interaction sends a keepalive. Password
reset and revoke-all invalidate stored sessions. Five failed logins from one
source within five minutes trigger a temporary block; nginx also limits login
request frequency. Credentials, cookies and the state database never enter Git.

## Server setup

Use the existing conda Python only to create an independent virtualenv:

```bash
cd /home/ubuntu/droma
/home/ubuntu/miniforge3/envs/droma/bin/python -m venv /home/ubuntu/droma-admin-venv
/home/ubuntu/droma-admin-venv/bin/pip install -r droma/admin/requirements.txt
sudo apt-get install -y acl
sudo useradd --system --home-dir /var/lib/droma-admin --no-create-home \
  --shell /usr/sbin/nologin droma-admin
sudo usermod -a -G adm droma-admin
sudo setfacl -m u:droma-admin:--x /home/ubuntu
sudo install -d -o droma-admin -g droma-admin -m 0700 /var/lib/droma-admin

# Reads the password interactively, never from command-line arguments.
sudo -u droma-admin /home/ubuntu/droma-admin-venv/bin/python \
  -m droma.admin.manage mugpeng

sudo cp droma/deploy/server/droma-admin.service /etc/systemd/system/
sudo cp droma/deploy/server/droma-mcp.service /etc/systemd/system/
sudo cp droma/deploy/server/droma-usage.logrotate /etc/logrotate.d/droma-usage
sudo cp droma/deploy/server/nginx.conf /etc/nginx/sites-available/droma
sudo nginx -t
sudo systemctl daemon-reload
sudo systemctl enable --now droma-admin
sudo systemctl restart droma-mcp
sudo systemctl reload nginx
```

Nginx accepts the probe flag only from this server's loopback/public source
addresses and overwrites the forwarded header; public clients cannot opt out
of HTTP or tool accounting by supplying it.

The OS account can read journals/nginx logs through `adm`, but has no sudo or
service-control privileges. systemd limits memory/CPU and makes the filesystem
read-only except its state directory. Port 8010 stays on loopback. State lives
in `/var/lib/droma-admin/admin.sqlite`, mode 0600, outside the checkout.

Run the same `manage` command to reset the password. A reset also revokes all
sessions. No application restart is needed. For automated initial setup use
`--password-stdin` over SSH; never place the password in an argument or file.

Normal deployments use `deploy.sh` and restart the admin service if installed.
When changing dependencies, update the independent virtualenv too. Nginx
configuration still requires `nginx -t` and a reload.

## Verification

```bash
python -m pytest droma/admin/tests -q
curl -i https://droma.webioinfo.top/admin/api/status  # 401 without login
sudo systemctl is-active droma-admin
sudo journalctl -u droma-admin -n 30 --no-pager
ss -tln | grep 8010                                # 127.0.0.1 only
```

Also verify browser login/logout, cookie expiry/revocation, CSRF rejection,
mobile layout, logs and a real MCP call in the usage table. Authentication
tests use disposable credentials; never put the live password in tests.
