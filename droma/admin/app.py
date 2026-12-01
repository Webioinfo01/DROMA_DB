"""Authenticated monitoring API. All private routes share one session guard."""

import asyncio
import hmac
import ipaddress
import logging
from contextlib import asynccontextmanager
from datetime import datetime, timedelta, timezone
from pathlib import Path

from starlette.applications import Starlette
from starlette.middleware.base import BaseHTTPMiddleware
from starlette.responses import FileResponse, JSONResponse, RedirectResponse, Response
from starlette.routing import Mount, Route
from starlette.staticfiles import StaticFiles

from .config import Config
from .monitor import Monitor, read_logs
from .store import LoginLimited, Store

COOKIE = "__Secure-droma_admin"
STATIC = Path(__file__).parent / "static"
LOG = logging.getLogger("droma.admin")


def error(message, code):
    return JSONResponse({"error": message}, status_code=code)


class SessionGuard(BaseHTTPMiddleware):
    async def dispatch(self, request, call_next):
        path = request.url.path
        public = path in {"/admin/login", "/admin/api/login", "/admin/static/admin.css",
                          "/admin/static/login.js", "/admin/static/admin.js"}
        if request.method not in ("GET", "HEAD"):
            if request.headers.get("origin") != request.app.state.config.origin:
                return self.protect(error("Invalid request origin; refresh and try again", 403))
        if not public:
            token = request.cookies.get(COOKIE, "")
            session = request.app.state.store.session(token, touch=not path.startswith("/admin/api/"))
            if not session:
                response = error("Session expired; please sign in again", 401) if path.startswith("/admin/api/") else RedirectResponse("/admin/login", status_code=303)
                return self.protect(response)
            request.state.session = session
            if request.method not in ("GET", "HEAD"):
                supplied = request.headers.get("x-csrf-token", "")
                if not hmac.compare_digest(supplied.encode(), session["csrf"].encode()):
                    return self.protect(error("Session validation failed; refresh and try again", 403))
        response = await call_next(request)
        return self.protect(response)

    @staticmethod
    def protect(response):
        response.headers.update({
            "Cache-Control": "no-store, private", "X-Content-Type-Options": "nosniff",
            "Referrer-Policy": "no-referrer", "X-Frame-Options": "DENY",
            "Content-Security-Policy": "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; connect-src 'self'; base-uri 'none'; frame-ancestors 'none'; form-action 'self'",
        })
        return response


def create_app(config=None, store=None):
    config = config or Config.from_env()

    @asynccontextmanager
    async def lifespan(app):
        app.state.store = store or Store(config.state_dir / "admin.sqlite")
        if not app.state.store.has_admin():
            raise RuntimeError("Provision the administrator with python -m droma.admin.manage first")
        monitor = Monitor(config, app.state.store)
        app.state.monitor = monitor
        app.state.trigger = asyncio.Event()
        app.state.login_lock = asyncio.Lock()

        async def collect():
            while True:
                force = app.state.trigger.is_set()
                app.state.trigger.clear()
                try:
                    await asyncio.to_thread(monitor.collect, force)
                except Exception:
                    LOG.exception("Monitoring collection failed")
                try:
                    await asyncio.wait_for(app.state.trigger.wait(), timeout=15)
                except TimeoutError:
                    pass

        task = asyncio.create_task(collect()) if config.collect else None
        yield
        if task:
            task.cancel()
            try:
                await task
            except asyncio.CancelledError:
                pass

    async def login_page(request):
        return FileResponse(STATIC / "login.html")

    async def index(request):
        return FileResponse(STATIC / "index.html")

    async def login(request):
        if request.headers.get("content-type", "").split(";")[0] != "application/json":
            return error("Use the login form", 415)
        try:
            data = await request.json()
            username, password = data["username"], data["password"]
            remember = data.get("remember", False)
            if (not isinstance(username, str) or not isinstance(password, str) or len(username) > 100
                    or len(password) > 1024 or not isinstance(remember, bool)):
                raise ValueError()
        except (ValueError, KeyError, TypeError):
            return error("Enter a username and password", 400)
        peer = request.client.host if request.client else "unknown"
        ip = request.headers.get("x-real-ip", peer) if peer in ("127.0.0.1", "::1") else peer
        try:
            ip = str(ipaddress.ip_address(ip))
        except ValueError:
            ip = peer
        try:
            async with request.app.state.login_lock:
                result = await asyncio.to_thread(request.app.state.store.login, username, password, ip,
                                                 request.headers.get("user-agent", ""), remember)
        except LoginLimited:
            response = error("Too many attempts; try again in five minutes", 429)
            response.headers["Retry-After"] = "300"
            return response
        if result is None:
            return error("Incorrect username or password", 401)
        token, csrf = result
        response = JSONResponse({"username": username, "csrf": csrf})
        lifetime = Store.lifetime(remember)[1]
        response.set_cookie(COOKIE, token, max_age=lifetime,
                            expires=datetime.now(timezone.utc) + timedelta(seconds=lifetime),
                            path="/admin/", secure=True, httponly=True, samesite="strict")
        return response

    async def me(request):
        session = request.state.session
        idle, absolute = Store.lifetime(session["remember"])
        return JSONResponse({"username": session["username"], "csrf": session["csrf"],
                             "expires": session["created"] + absolute, "remember": bool(session["remember"])})

    async def logout(request):
        request.app.state.store.revoke(request.cookies.get(COOKIE))
        response = JSONResponse({"ok": True})
        response.delete_cookie(COOKIE, path="/admin/", secure=True, httponly=True, samesite="strict")
        return response

    async def revoke(request):
        request.app.state.store.revoke()
        return JSONResponse({"ok": True})

    async def keepalive(request):
        request.app.state.store.session(request.cookies.get(COOKIE))
        return JSONResponse({"ok": True})

    def period(request):
        value = int(request.query_params.get("hours", "24"))
        if value not in (1, 6, 24, 168, 720):
            raise ValueError()
        return value

    async def status(request):
        return JSONResponse(request.app.state.monitor.current())

    async def history(request):
        try:
            return JSONResponse(request.app.state.store.history(period(request)))
        except ValueError:
            return error("Invalid time range", 400)

    async def usage(request):
        try:
            return JSONResponse(request.app.state.store.usage(period(request)))
        except ValueError:
            return error("Invalid time range", 400)

    async def events(request):
        return JSONResponse(request.app.state.store.events())

    async def sessions(request):
        return JSONResponse(request.app.state.store.sessions(request.cookies.get(COOKIE)))

    async def check(request):
        request.app.state.trigger.set()
        return JSONResponse({"ok": True, "message": "Check requested; results will refresh automatically"}, status_code=202)

    async def logs(request):
        params = request.query_params
        try:
            lines = await asyncio.to_thread(read_logs, params.get("service", "api"), params.get("level", "all"),
                                            params.get("q", "")[:200], params.get("since", "1h"))
        except ValueError:
            return error("Invalid log filter", 400)
        except (OSError, RuntimeError):
            return error("Log temporarily unavailable", 503)
        if params.get("download") == "1":
            return Response("\n".join(lines), media_type="text/plain", headers={"Content-Disposition": 'attachment; filename="droma-log.txt"'})
        return JSONResponse({"lines": lines})

    routes = [Route("/admin/login", login_page), Route("/admin/", index),
              Route("/admin/api/login", login, methods=["POST"]),
              Route("/admin/api/me", me), Route("/admin/api/status", status),
              Route("/admin/api/history", history), Route("/admin/api/usage", usage),
              Route("/admin/api/events", events), Route("/admin/api/sessions", sessions),
              Route("/admin/api/logs", logs), Route("/admin/api/logout", logout, methods=["POST"]),
              Route("/admin/api/revoke", revoke, methods=["POST"]),
              Route("/admin/api/check", check, methods=["POST"]),
              Route("/admin/api/keepalive", keepalive, methods=["POST"]),
              Mount("/admin/static", StaticFiles(directory=STATIC))]
    app = Starlette(routes=routes, lifespan=lifespan)
    app.state.config = config
    app.add_middleware(SessionGuard)
    return app
