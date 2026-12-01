"""Private credentials, revocable sessions and bounded monitoring history."""

import hashlib
import hmac
import json
import math
import secrets
import sqlite3
import time
from contextlib import contextmanager
from pathlib import Path

from argon2 import PasswordHasher
from argon2.exceptions import VerificationError

HASHER = PasswordHasher(memory_cost=32768, time_cost=3, parallelism=2)
IDLE_SECONDS = 1800
SESSION_SECONDS = 43200
# "Remember me": the cookie outlives the browser, the session a week without
# use, and thirty days from login however often it is used.
REMEMBER_IDLE_SECONDS = 7 * 86400
REMEMBER_SECONDS = 30 * 86400
RETENTION_SECONDS = 30 * 86400


class LoginLimited(Exception):
    pass


class Store:
    def __init__(self, path, clock=time.time):
        self.path = Path(path)
        self.clock = clock
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.connect() as db:
            db.executescript("""
                PRAGMA journal_mode=WAL;
                CREATE TABLE IF NOT EXISTS administrator(username TEXT PRIMARY KEY, password_hash TEXT NOT NULL);
                CREATE TABLE IF NOT EXISTS sessions(token_hash TEXT PRIMARY KEY, username TEXT, csrf TEXT, created REAL, seen REAL, ip TEXT, agent TEXT, remember INTEGER NOT NULL DEFAULT 0);
                CREATE TABLE IF NOT EXISTS failures(ip TEXT, ts REAL);
                CREATE INDEX IF NOT EXISTS failure_lookup ON failures(ip,ts);
                CREATE TABLE IF NOT EXISTS samples(ts REAL PRIMARY KEY, payload TEXT);
                CREATE TABLE IF NOT EXISTS events(id INTEGER PRIMARY KEY, ts REAL, kind TEXT, message TEXT);
                CREATE TABLE IF NOT EXISTS requests(id TEXT PRIMARY KEY, ts REAL, channel TEXT, name TEXT, status INTEGER, ms REAL);
                CREATE INDEX IF NOT EXISTS request_time ON requests(ts);
                CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT);
            """)
            db.execute("INSERT OR IGNORE INTO meta VALUES('started',?)", (str(clock()),))
            # the live database predates remembered sessions
            columns = {row[1] for row in db.execute("PRAGMA table_info(sessions)")}
            if "remember" not in columns:
                db.execute("ALTER TABLE sessions ADD COLUMN remember INTEGER NOT NULL DEFAULT 0")
        self.path.chmod(0o600)

    @contextmanager
    def connect(self):
        db = sqlite3.connect(self.path, timeout=10)
        db.row_factory = sqlite3.Row
        try:
            with db:
                yield db
        finally:
            db.close()

    def has_admin(self):
        with self.connect() as db:
            return db.execute("SELECT 1 FROM administrator").fetchone() is not None

    def set_admin(self, username, password):
        if not username or len(username) > 100 or len(password) < 12 or len(password) > 1024:
            raise ValueError("Use a username and a password of 12–1024 characters")
        hashed = HASHER.hash(password)
        with self.connect() as db:
            db.execute("DELETE FROM administrator")
            db.execute("INSERT INTO administrator VALUES(?,?)", (username, hashed))
            db.execute("DELETE FROM sessions")
            db.execute("DELETE FROM failures")
        self.event("account", "Administrator password set; previous sessions revoked")

    def login(self, username, password, ip, agent, remember=False):
        now = self.clock()
        with self.connect() as db:
            failures = db.execute("SELECT COUNT(*) FROM failures WHERE ip=? AND ts>?", (ip, now - 300)).fetchone()[0]
            if failures >= 5:
                raise LoginLimited()
            admin = db.execute("SELECT * FROM administrator").fetchone()
        valid = False
        if admin:
            try:
                valid = HASHER.verify(admin["password_hash"], password)
            except VerificationError:
                pass
            valid = valid and hmac.compare_digest(username.encode(), admin["username"].encode())
        if not valid:
            with self.connect() as db:
                db.execute("INSERT INTO failures VALUES(?,?)", (ip, now))
            self.event("auth", "Administrator sign-in failed")
            return None
        token, csrf = secrets.token_urlsafe(32), secrets.token_urlsafe(32)
        idle, absolute = self.lifetime(remember)
        with self.connect() as db:
            db.execute("DELETE FROM sessions WHERE seen<? OR created<?", (now - IDLE_SECONDS, now - SESSION_SECONDS))
            db.execute("DELETE FROM sessions WHERE remember=1 AND (seen<? OR created<?)",
                       (now - REMEMBER_IDLE_SECONDS, now - REMEMBER_SECONDS))
            db.execute("DELETE FROM failures WHERE ip=?", (ip,))
            db.execute("INSERT INTO sessions VALUES(?,?,?,?,?,?,?,?)", (
                self.token_hash(token), admin["username"], csrf, now, now, ip[:100], agent[:250],
                1 if remember else 0))
        self.event("auth", "Administrator signed in" + (" (remember this device)" if remember else ""))
        return token, csrf

    @staticmethod
    def lifetime(remember):
        return (REMEMBER_IDLE_SECONDS, REMEMBER_SECONDS) if remember else (IDLE_SECONDS, SESSION_SECONDS)

    @staticmethod
    def token_hash(token):
        return hashlib.sha256(token.encode()).hexdigest()

    def session(self, token, touch=True):
        if not token or len(token) > 200:
            return None
        hashed, now = self.token_hash(token), self.clock()
        with self.connect() as db:
            row = db.execute("SELECT * FROM sessions WHERE token_hash=?", (hashed,)).fetchone()
            if not row:
                return None
            idle, absolute = self.lifetime(row["remember"])
            if now - row["seen"] > idle or now - row["created"] > absolute:
                db.execute("DELETE FROM sessions WHERE token_hash=?", (hashed,))
                return None
            if touch:
                db.execute("UPDATE sessions SET seen=? WHERE token_hash=?", (now, hashed))
            return dict(row)

    def revoke(self, token=None):
        with self.connect() as db:
            if token:
                db.execute("DELETE FROM sessions WHERE token_hash=?", (self.token_hash(token),))
            else:
                db.execute("DELETE FROM sessions")
        self.event("auth", "Administrator session revoked")

    def sessions(self, token):
        now = self.clock()
        with self.connect() as db:
            rows = db.execute("SELECT * FROM sessions ORDER BY seen DESC").fetchall()
        live = [r for r in rows
                if now - r["seen"] <= self.lifetime(r["remember"])[0]
                and now - r["created"] <= self.lifetime(r["remember"])[1]]
        return [{"created": r["created"], "seen": r["seen"], "ip": r["ip"], "agent": r["agent"],
                 "remember": bool(r["remember"]),
                 "current": r["token_hash"] == self.token_hash(token)} for r in live]

    def event(self, kind, message):
        with self.connect() as db:
            db.execute("INSERT INTO events(ts,kind,message) VALUES(?,?,?)", (self.clock(), kind, message[:1000]))

    def events(self):
        with self.connect() as db:
            return [dict(r) for r in db.execute("SELECT * FROM events ORDER BY id DESC LIMIT 100")]

    def meta(self, key, default=None):
        with self.connect() as db:
            row = db.execute("SELECT value FROM meta WHERE key=?", (key,)).fetchone()
            return row[0] if row else default

    def set_meta(self, key, value):
        with self.connect() as db:
            db.execute("INSERT OR REPLACE INTO meta VALUES(?,?)", (key, str(value)))

    def record_sample(self, snapshot):
        thin = {"now": snapshot["now"], "system": snapshot.get("system", {}),
                "components": {k: {"state": v["state"], "ms": v.get("ms")}
                               for k, v in snapshot["components"].items()}}
        with self.connect() as db:
            db.execute("INSERT OR REPLACE INTO samples VALUES(?,?)", (snapshot["now"], json.dumps(thin)))

    def history(self, hours):
        with self.connect() as db:
            rows = db.execute("SELECT payload FROM samples WHERE ts>? ORDER BY ts", (self.clock() - hours * 3600,)).fetchall()
        step = max(1, math.ceil(len(rows) / 240))
        return [json.loads(r[0]) for r in rows[::step]]

    def add_requests(self, rows):
        with self.connect() as db:
            db.executemany("INSERT OR IGNORE INTO requests VALUES(?,?,?,?,?,?)", rows)

    def usage(self, hours):
        since = self.clock() - hours * 3600
        result = {"since": max(since, float(self.meta("started"))), "hours": hours}
        with self.connect() as db:
            for channel in ("http", "tools"):
                rows = db.execute("SELECT name,status,ms,ts FROM requests WHERE channel=? AND ts>?", (channel, since)).fetchall()
                groups = {}
                for r in rows:
                    g = groups.setdefault(r["name"], {"name": r["name"], "count": 0, "errors": 0, "total_ms": 0})
                    g["count"] += 1
                    g["errors"] += r["status"] >= 400
                    g["total_ms"] += r["ms"]
                durations = sorted(r["ms"] for r in rows)
                result[channel] = {
                    "count": len(rows), "errors": sum(r["status"] >= 400 for r in rows),
                    "p95_ms": durations[max(0, math.ceil(len(rows) * .95) - 1)] if rows else 0,
                    "routes": sorted(({**g, "avg_ms": round(g["total_ms"] / g["count"], 1)} for g in groups.values()), key=lambda g: -g["count"])[:30],
                }
            result["timeline"] = [dict(r) for r in db.execute("""SELECT CAST(ts/3600 AS INTEGER)*3600 AS ts,
                COUNT(*) AS count,SUM(status>=400) AS errors FROM requests WHERE ts>? AND channel='http' GROUP BY 1 ORDER BY 1""", (since,))]
        return result

    def prune(self):
        now = self.clock()
        with self.connect() as db:
            for table in ("samples", "events", "requests"):
                db.execute(f"DELETE FROM {table} WHERE ts<?", (now - RETENTION_SECONDS,))
            db.execute("DELETE FROM failures WHERE ts<?", (now - 300,))
            db.execute("DELETE FROM sessions WHERE (remember=0 AND (seen<? OR created<?)) OR (remember=1 AND (seen<? OR created<?))",
                       (now - IDLE_SECONDS, now - SESSION_SECONDS, now - REMEMBER_IDLE_SECONDS, now - REMEMBER_SECONDS))
