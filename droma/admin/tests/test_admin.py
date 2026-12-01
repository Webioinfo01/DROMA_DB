import time

import pytest
from starlette.testclient import TestClient

from droma.admin.app import create_app
from droma.admin.config import Config
from droma.admin.store import Store

ORIGIN = "https://droma.webioinfo.top"
PASSWORD = "a-test-password-not-a-real-credential"


@pytest.fixture
def setup(tmp_path):
    store = Store(tmp_path / "admin.sqlite")
    store.set_admin("testadmin", PASSWORD)
    config = Config(state_dir=tmp_path, origin=ORIGIN, collect=False)
    with TestClient(create_app(config, store), base_url=ORIGIN) as client:
        yield client, store


def login(client):
    response = client.post("/admin/api/login", json={
        "username": "testadmin", "password": PASSWORD,
    }, headers={"Origin": ORIGIN})
    assert response.status_code == 200
    return response.json()["csrf"]


def test_all_private_endpoints_require_a_session(setup):
    client, _ = setup
    for path in ("status", "history", "usage", "logs", "events", "sessions"):
        assert client.get("/admin/api/" + path).status_code == 401
    response = client.get("/admin/", follow_redirects=False)
    assert response.status_code == 303
    assert response.headers["location"] == "/admin/login"
    assert client.get("/admin/static/index.html", follow_redirects=False).status_code == 303


def test_login_cookie_and_database_do_not_contain_plain_password(setup):
    client, store = setup
    response = client.post("/admin/api/login", json={
        "username": "testadmin", "password": PASSWORD,
    }, headers={"Origin": ORIGIN})
    assert response.status_code == 200
    cookie = response.headers["set-cookie"].lower()
    for part in ("secure", "httponly", "samesite=strict", "path=/admin/"):
        assert part in cookie
    assert client.get("/admin/api/me").json()["username"] == "testadmin"
    with store.connect() as db:
        hashed = db.execute("SELECT password_hash FROM administrator").fetchone()[0]
        assert hashed.startswith("$argon2id$")
        assert PASSWORD not in hashed
        session = db.execute("SELECT token_hash FROM sessions").fetchone()[0]
        assert session != client.cookies.get("__Secure-droma_admin")


def test_login_requires_same_origin_json_and_throttles_bad_passwords(setup):
    client, _ = setup
    payload = {"username": "testadmin", "password": "wrong-password"}
    assert client.post("/admin/api/login", json=payload).status_code == 403
    assert client.post("/admin/api/login", json=payload,
                       headers={"Origin": "https://other.example"}).status_code == 403
    for _ in range(5):
        assert client.post("/admin/api/login", json=payload,
                           headers={"Origin": ORIGIN}).status_code == 401
    assert client.post("/admin/api/login", json=payload,
                       headers={"Origin": ORIGIN}).status_code == 429


def test_csrf_logout_and_session_revocation(setup):
    client, _ = setup
    csrf = login(client)
    assert client.post("/admin/api/logout", headers={"Origin": ORIGIN}).status_code == 403
    assert client.post("/admin/api/logout", headers={"Origin": ORIGIN, "X-CSRF-Token": "invalid-\N{SNOWMAN}".encode()}).status_code == 403
    headers = {"Origin": ORIGIN, "X-CSRF-Token": csrf}
    assert client.post("/admin/api/logout", headers=headers).status_code == 200
    assert client.get("/admin/api/status").status_code == 401
    csrf = login(client)
    headers["X-CSRF-Token"] = csrf
    assert client.post("/admin/api/revoke", headers=headers).status_code == 200
    assert client.get("/admin/api/me").status_code == 401


def test_automatic_polling_does_not_extend_idle_session(setup):
    client, store = setup
    login(client)
    with store.connect() as db:
        original = db.execute("SELECT seen FROM sessions").fetchone()[0]
    client.get("/admin/api/status")
    with store.connect() as db:
        assert db.execute("SELECT seen FROM sessions").fetchone()[0] == original


def test_idle_expiry_absolute_expiry_and_password_reset(tmp_path):
    now = [10000.0]
    store = Store(tmp_path / "state.sqlite", clock=lambda: now[0])
    store.set_admin("testadmin", PASSWORD)
    token, _ = store.login("testadmin", PASSWORD, "local", "browser")
    now[0] += 1801
    assert store.session(token) is None
    token, _ = store.login("testadmin", PASSWORD, "local", "browser")
    for _ in range(25):
        now[0] += 1700
        store.session(token)
    now[0] += 1000
    assert store.session(token) is None
    token, _ = store.login("testadmin", PASSWORD, "local", "browser")
    store.set_admin("testadmin", "a-different-long-test-password")
    assert store.session(token) is None


def test_remembered_session_survives_a_closed_browser_and_a_week_off(tmp_path):
    now = [10000.0]
    store = Store(tmp_path / "state.sqlite", clock=lambda: now[0])
    store.set_admin("testadmin", PASSWORD)
    short, _ = store.login("testadmin", PASSWORD, "local", "browser")
    long_, _ = store.login("testadmin", PASSWORD, "local", "browser", remember=True)
    # a week away is too long for an ordinary session and fine for a remembered one
    now[0] += 6 * 86400
    assert store.session(short, touch=False) is None
    assert store.session(long_, touch=False) is not None
    # eight days without use ends even a remembered session
    now[0] += 2 * 86400
    assert store.session(long_, touch=False) is None
    # thirty days from login is the hard end, however often it is used
    long_, _ = store.login("testadmin", PASSWORD, "local", "browser", remember=True)
    for _ in range(28):
        now[0] += 86400
        assert store.session(long_) is not None
    now[0] += 3 * 86400
    assert store.session(long_) is None
    # a password reset still ends remembered sessions
    long_, _ = store.login("testadmin", PASSWORD, "local", "browser", remember=True)
    store.set_admin("testadmin", "a-different-long-test-password")
    assert store.session(long_) is None


def test_login_cookie_remembers_only_when_asked(setup):
    client, _ = setup
    payload = {"username": "testadmin", "password": PASSWORD}
    response = client.post("/admin/api/login", json=payload, headers={"Origin": ORIGIN})
    assert "max-age=43200" in response.headers["set-cookie"].lower()
    response = client.post("/admin/api/login", json={**payload, "remember": True}, headers={"Origin": ORIGIN})
    cookie = response.headers["set-cookie"].lower()
    assert f"max-age={30 * 86400}" in cookie and "expires=" in cookie
    # a remembered session is reported as such, so the page can say so
    assert client.get("/admin/api/me").json()["remember"] is True
    assert client.post("/admin/api/login", json={**payload, "remember": "yes"},
                       headers={"Origin": ORIGIN}).status_code == 400


def test_history_is_persistent_and_expired_records_are_removed(tmp_path):
    path = tmp_path / "history.sqlite"
    store = Store(path)
    store.record_sample({"now": time.time(), "components": {
        "api": {"state": "healthy", "ms": 12}}, "system": {"memory_percent": 25}})
    again = Store(path)
    assert again.history(24)[0]["components"]["api"]["ms"] == 12
    with store.connect() as db:
        db.execute("INSERT INTO events(ts,kind,message) VALUES(?,?,?)", (1, "test", "expired"))
    store.prune()
    assert not any(row["message"] == "expired" for row in store.events())


def test_unknown_log_services_and_bad_history_ranges_are_rejected(setup):
    client, _ = setup
    login(client)
    assert client.get("/admin/api/logs?service=../../etc/passwd").status_code == 400
    assert client.get("/admin/api/history?hours=invalid").status_code == 400
    assert client.get("/admin/api/history?hours=99999").status_code == 400
