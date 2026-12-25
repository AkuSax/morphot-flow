"""Phone front end for the s06 blinded registration audit.

Serves a touch-friendly page over the local network so the reviewer can answer on a phone. All
decisions stay in ``phase2.s06.ui.session``: queue loading and integrity/order checks (``load_queue``),
the one-instance-per-mode lock, answer validation (``normalize_answer``), the append-only response log
and practice feedback. Answers land in the same ``responses/<mode>/events.jsonl`` that the desktop app
writes and ``phase2.s06.audit.score`` reads; each event also carries ``ui: s06-mobile-...``.

Nothing leaves this computer: the phone talks to this process directly. Every request needs the access
code printed at start-up. Only PNGs listed in a loaded queue or the practice file are served; private/
and key files are refused by ``guard_path``.

    .\\run.ps1 python -m phase2.s06.mobile.server            # then open the printed URL on the phone
"""
from __future__ import annotations

import argparse
import json
import math
import os
import secrets
import socket
import threading
import time
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Callable
from urllib.parse import parse_qs, urlparse

from phase2.production.registration.gui import detect_panel_boxes
from phase2.s06.ui.session import (
    DEFAULT_ROOT,
    MODE_PATTERN,
    PRACTICE_MODE,
    AuditError,
    AuditSession,
    PracticeMissingError,
    PracticeSession,
    QueueMissingError,
    ResponseLog,
    _now_iso,
    guard_path,
    load_practice,
    load_queue,
    normalize_answer,
    practice_complete,
    replay,
)

UI_VERSION = "s06-mobile-0.1.0"
HERE = Path(__file__).resolve().parent
PAGES = {"/": "app.html", "/index.html": "app.html", "/toy.html": "toy.html", "/toy": "toy.html"}
KEY_ALPHABET = "abcdefghjkmnpqrstuvwxyz23456789"
DEFAULT_PORT = 8765
MAX_BODY = 16_384


class ApiError(Exception):
    def __init__(self, status: int, message: str) -> None:
        super().__init__(message)
        self.status = status


def _answer_view(ev: dict[str, Any] | None) -> dict[str, Any] | None:
    if not ev:
        return None
    return {k: ev.get(k) for k in ("judgment", "he_um", "tx_um", "flag", "flag_reason")}


class Hub:
    """Holds one session per mode for the life of the server. Every call runs under one lock."""

    def __init__(self, root: Path | str = DEFAULT_ROOT, *, clock: Callable[[], float] = time.time,
                 require_practice: bool = True) -> None:
        self.root = Path(root).resolve()
        self.clock = clock
        self.require_practice = require_practice
        self.lock = threading.RLock()
        self.sessions: dict[str, AuditSession] = {}
        self.opened: dict[tuple[str, str], float] = {}
        self.geometry: dict[str, dict[str, Any]] = {}
        self._practice_items = None

    # ------------------------------------------------------------ discovery
    def practice_items(self):
        if self._practice_items is None:
            self._practice_items = load_practice(self.root)
        return self._practice_items

    def queue_modes(self) -> list[str]:
        modes = []
        for p in sorted(self.root.glob("queue_*.json")):
            m = p.stem[len("queue_"):]
            if MODE_PATTERN.match(m) and m != PRACTICE_MODE:
                modes.append(m)
        order = {"reduced": 0, "full": 1}
        return sorted(modes, key=lambda m: (order.get(m, 2), m))

    def practice_done(self) -> bool:
        try:
            items = self.practice_items()
        except (PracticeMissingError, ValueError, OSError):
            return True  # no tutorial prepared: nothing to require
        live = replay(ResponseLog(self.root, PRACTICE_MODE).read()).live
        return all(p.item in live for p in items)

    def status(self) -> dict[str, Any]:
        with self.lock:
            try:
                items = self.practice_items()
                live = replay(ResponseLog(self.root, PRACTICE_MODE).read()).live
                practice = {"total": len(items), "done": sum(1 for p in items if p.item in live), "ready": True, "reason": None}
            except (PracticeMissingError, ValueError, OSError) as exc:
                practice = {"total": 0, "done": 0, "ready": False, "reason": f"Practice not available: {exc}"}
            prac_ok = (not self.require_practice) or self.practice_done()
            modes = []
            for mode in self.queue_modes():
                entry: dict[str, Any] = {"mode": mode, "total": 0, "done": 0, "ready": False, "reason": None}
                try:
                    q = load_queue(self.root, mode)
                    live = replay(ResponseLog(self.root, mode).read()).live
                    entry.update(total=len(q.items), done=sum(1 for it in q.items if it.item in live), ready=prac_ok)
                    if not prac_ok:
                        entry["reason"] = "Finish the practice items first."
                except (AuditError, ValueError, OSError, json.JSONDecodeError) as exc:
                    try:
                        raw = json.loads((self.root / f"queue_{mode}.json").read_text(encoding="utf-8"))
                        entry["total"] = len(raw.get("items", []))
                        entry["done"] = len(replay(ResponseLog(self.root, mode).read()).live)
                    except (OSError, ValueError):
                        pass
                    entry["reason"] = str(exc)[:1].upper() + str(exc)[1:] + "."
                modes.append(entry)
            return {"practice": practice, "modes": modes, "window_um": 30.0}

    # ------------------------------------------------------------ sessions
    def session(self, mode: str) -> AuditSession:
        if not isinstance(mode, str) or not MODE_PATTERN.match(mode):
            raise ApiError(400, "invalid mode")
        s = self.sessions.get(mode)
        if s is not None:
            return s
        try:
            if mode == PRACTICE_MODE:
                s = PracticeSession(self.root, self.practice_items(), clock=self.clock)
            else:
                if self.require_practice and not self.practice_done():
                    raise ApiError(409, "Finish the practice items first.")
                q = load_queue(self.root, mode)
                s = AuditSession(self.root, mode, q.items, window_um=q.window_um, clock=self.clock)
        except QueueMissingError as exc:
            raise ApiError(404, f"{exc}") from exc
        except (AuditError, ValueError, OSError) as exc:
            raise ApiError(409, f"{exc}") from exc
        s._extra["ui"] = UI_VERSION
        self.sessions[mode] = s
        return s

    def _item(self, s: AuditSession, index: Any, item: Any) -> int:
        if not isinstance(index, int) or isinstance(index, bool) or not (0 <= index < s.total):
            raise ApiError(400, "item index out of range")
        if s.items[index].item != item:
            raise ApiError(409, "item does not match its position; reload the page")
        return index

    def _geometry(self, s: AuditSession, png: str) -> dict[str, Any]:
        if png not in self.geometry:
            g = detect_panel_boxes(guard_path(self.root, png), window_um=s.window_um)
            self.geometry[png] = {
                p.name: [p.x0, p.y0, p.x1, p.y1] for p in (g.he_panel, g.tx_panel)
            } | {"size": [g.image_width, g.image_height]}
        return self.geometry[png]

    def items(self, mode: str) -> dict[str, Any]:
        with self.lock:
            s = self.session(mode)
            s.state = replay(s.log.read())
            return {
                "mode": mode,
                "window_um": s.window_um,
                "items": [{"item": it.item, "answer": _answer_view(s.state.live.get(it.item))} for it in s.items],
            }

    def open(self, mode: str, index: Any, item: Any) -> dict[str, Any]:
        with self.lock:
            s = self.session(mode)
            i = self._item(s, index, item)
            self.opened[(mode, item)] = self.clock()
            try:
                geom = self._geometry(s, s.items[i].png)
            except (ValueError, OSError) as exc:
                raise ApiError(409, f"panel frames not found in this image ({exc}); answer Uncertain and flag poor image") from exc
            return {"geometry": geom}

    def png_path(self, mode: str, item: str) -> Path:
        with self.lock:
            s = self.session(mode)
            for it in s.items:
                if it.item == item:
                    path = guard_path(self.root, it.png)
                    if not path.is_file():
                        raise ApiError(404, "image missing")
                    return path
        raise ApiError(404, "unknown item")

    def submit(self, body: dict[str, Any]) -> dict[str, Any]:
        with self.lock:
            mode = body.get("mode")
            s = self.session(mode)
            item = body.get("item")
            i = self._item(s, body.get("index"), item)
            if mode != PRACTICE_MODE:
                try:
                    load_queue(self.root, mode)  # re-check hashes and audit order before every write
                except (AuditError, ValueError, OSError) as exc:
                    raise ApiError(409, f"{exc}") from exc
            flag = body.get("flag", False)
            reason = body.get("flag_reason") or None
            try:
                he, tx, flag_v, reason_v = normalize_answer(
                    body.get("judgment"), body.get("he_um"), body.get("tx_um"), flag=flag, flag_reason=reason
                )
            except ValueError as exc:
                raise ApiError(400, str(exc)) from exc
            now = self.clock()
            t_open = self.opened.get((mode, item), now)
            wall = max(0.0, now - t_open)
            active = body.get("active_seconds")
            if isinstance(active, bool) or not isinstance(active, (int, float)) or not math.isfinite(active) or active < 0:
                active = wall
            active = min(float(active), wall)
            event = s._event(
                "submit",
                item=item,
                judgment=body.get("judgment"),
                he_um=he,
                tx_um=tx,
                flag=flag_v,
                flag_reason=reason_v,
                t_open=_now_iso(t_open),
                t_submit=_now_iso(now),
                active_seconds=round(active, 3),
            )
            s.log.append(event)
            s.state = replay(s.log.read())
            self.opened[(mode, item)] = now
            out: dict[str, Any] = {"answer": _answer_view(event)}
            if isinstance(s, PracticeSession):
                out["feedback"] = s.feedback_for(event)
                t = s.practice_items[item].truth
                out["truth"] = {"he_um": t.he_um and list(t.he_um), "tx_um": t.tx_um and list(t.tx_um)}
            return out

    def retract(self, body: dict[str, Any]) -> dict[str, Any]:
        with self.lock:
            s = self.session(body.get("mode"))
            i = self._item(s, body.get("index"), body.get("item"))
            s.enter(i)
            if s.undo_last_submission() is None:
                raise ApiError(409, "this item has no answer to remove")
            return {"ok": True}

    def note(self, body: dict[str, Any]) -> dict[str, Any]:
        with self.lock:
            s = self.session(body.get("mode"))
            if s.mode == PRACTICE_MODE:
                raise ApiError(400, "notes are for audit items only")
            try:
                s.add_note(body.get("item"), body.get("text"))
            except (PermissionError, ValueError) as exc:
                raise ApiError(400, str(exc)) from exc
            return {"ok": True}


def make_handler(hub: Hub, key: str):
    class Handler(BaseHTTPRequestHandler):
        server_version = "s06-mobile"
        sys_version = ""

        def log_message(self, fmt: str, *args: Any) -> None:  # quiet: no item codes in the console
            return

        def _send(self, status: int, body: bytes, ctype: str, *, cache: str = "no-store") -> None:
            self.send_response(status)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", cache)
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, data: Any) -> None:
            self._send(status, json.dumps(data).encode("utf-8"), "application/json; charset=utf-8")

        def _authorised(self, query: dict[str, list[str]]) -> bool:
            given = self.headers.get("X-Audit-Key") or (query.get("k") or [""])[0]
            return secrets.compare_digest(given.strip().lower().encode(), key.encode())

        def _body(self) -> dict[str, Any]:
            n = int(self.headers.get("Content-Length") or 0)
            if n <= 0 or n > MAX_BODY:
                raise ApiError(400, "bad request body")
            try:
                data = json.loads(self.rfile.read(n).decode("utf-8"))
            except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                raise ApiError(400, "bad JSON") from exc
            if not isinstance(data, dict):
                raise ApiError(400, "bad JSON")
            return data

        def _route(self, method: str) -> None:
            url = urlparse(self.path)
            query = parse_qs(url.query)
            path = url.path
            try:
                if method == "GET" and path in PAGES:
                    page = (HERE / PAGES[path]).read_bytes()
                    self._send(200, page, "text/html; charset=utf-8")
                    return
                if not (path.startswith("/api/") or path == "/png"):
                    raise ApiError(404, "not found")
                if not self._authorised(query):
                    raise ApiError(401, "wrong access code")
                one = lambda name: (query.get(name) or [""])[0]
                if method == "GET" and path == "/api/status":
                    self._json(200, hub.status())
                elif method == "GET" and path == "/api/items":
                    self._json(200, hub.items(one("mode")))
                elif method == "GET" and path == "/png":
                    data = hub.png_path(one("mode"), one("item")).read_bytes()
                    self._send(200, data, "image/png", cache="private, max-age=3600")
                elif method == "POST" and path == "/api/open":
                    b = self._body()
                    self._json(200, hub.open(b.get("mode"), b.get("index"), b.get("item")))
                elif method == "POST" and path == "/api/submit":
                    self._json(200, hub.submit(self._body()))
                elif method == "POST" and path == "/api/retract":
                    self._json(200, hub.retract(self._body()))
                elif method == "POST" and path == "/api/note":
                    self._json(200, hub.note(self._body()))
                else:
                    raise ApiError(404, "not found")
            except ApiError as exc:
                self._json(exc.status, {"error": str(exc)})
            except Exception as exc:  # keep the server alive; never echo paths
                self._json(500, {"error": f"server error: {type(exc).__name__}"})

        def do_GET(self) -> None:
            self._route("GET")

        def do_POST(self) -> None:
            self._route("POST")

    return Handler


def load_or_make_key(path: Path) -> str:
    try:
        k = path.read_text(encoding="utf-8").strip().lower()
        if len(k) >= 6 and all(c in KEY_ALPHABET for c in k):
            return k
    except OSError:
        pass
    k = "".join(secrets.choice(KEY_ALPHABET) for _ in range(6))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(k + "\n", encoding="utf-8")
    return k


def lan_addresses() -> list[str]:
    found: list[str] = []
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            s.connect(("10.255.255.255", 1))  # no packet is sent; picks the default-route interface
            found.append(s.getsockname()[0])
    except OSError:
        pass
    try:
        for info in socket.getaddrinfo(socket.gethostname(), None, socket.AF_INET):
            ip = info[4][0]
            if ip not in found and not ip.startswith("127."):
                found.append(ip)
    except OSError:
        pass
    return found


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Phone front end for the s06 overlay audit (local network only).")
    ap.add_argument("--root", default=str(DEFAULT_ROOT), help="audit root (default local/phase2/s06/audit)")
    ap.add_argument("--port", type=int, default=DEFAULT_PORT)
    ap.add_argument("--host", default="0.0.0.0", help="0.0.0.0 = reachable from the phone on the same Wi-Fi")
    ap.add_argument("--new-code", action="store_true", help="make a new access code")
    args = ap.parse_args(argv)

    root = Path(args.root).resolve()
    key_file = root.parent / "mobile" / "access_code.txt"
    if args.new_code and key_file.exists():
        key_file.unlink()
    key = load_or_make_key(key_file)
    hub = Hub(root)
    httpd = ThreadingHTTPServer((args.host, args.port), make_handler(hub, key))
    print("\nOverlay review for your phone is running. Keep this window open while you review.\n")
    print(f"  Access code: {key}\n")
    ips = lan_addresses() if args.host == "0.0.0.0" else [args.host]
    for ip in ips:
        print(f"  On the phone (same Wi-Fi):  http://{ip}:{args.port}/?k={key}")
    print(f"  On this computer:           http://127.0.0.1:{args.port}/?k={key}")
    print("\nIf the phone cannot connect: allow Python through Windows Firewall on private networks,")
    print("check that the Wi-Fi is set to Private, or connect the computer to your phone's hotspot.")
    print("Press Ctrl+C to stop. Answers are already saved after every tap of Usable/Uncertain/Unusable.\n")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
        for s in hub.sessions.values():
            lock = s.log.path.parent / "app.lock"
            try:
                if lock.read_text(encoding="utf-8").strip() == str(os.getpid()):
                    lock.unlink()
            except OSError:
                pass
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
