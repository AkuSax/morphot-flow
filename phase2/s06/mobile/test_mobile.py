"""Tests for the phone front end. Temp directories and synthetic PNGs only (fixtures from test_ui).

    .\\run.ps1 python -m unittest phase2.s06.mobile.test_mobile -v
"""
from __future__ import annotations

import json
import shutil
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

from phase2.s06.audit.score import live_submissions
from phase2.s06.mobile.server import UI_VERSION, Hub, make_handler
from phase2.s06.ui.test_ui import FakeClock, make_audit_root

KEY = "abc234"


class ServerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = Path(tempfile.mkdtemp())
        self.root = make_audit_root(self.tmp, modes=("reduced", "full"))
        self.clock = FakeClock()
        self.hub = Hub(self.root, clock=self.clock)
        self.httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(self.hub, KEY))
        self.base = f"http://127.0.0.1:{self.httpd.server_address[1]}"
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)
        self.thread.start()

    def tearDown(self) -> None:
        self.httpd.shutdown()
        self.httpd.server_close()
        shutil.rmtree(self.tmp, ignore_errors=True)

    def call(self, path: str, body=None, key: str | None = KEY):
        req = urllib.request.Request(self.base + path, method="POST" if body is not None else "GET")
        if key is not None:
            req.add_header("X-Audit-Key", key)
        if body is not None:
            req.add_header("Content-Type", "application/json")
            req.data = json.dumps(body).encode()
        try:
            with urllib.request.urlopen(req) as r:
                raw = r.read()
                return r.status, (json.loads(raw) if r.headers.get_content_type() == "application/json" else raw)
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read() or b"{}")

    def answer(self, mode, i, item, judgment, he=None, tx=None, **kw):
        self.call("/api/open", {"mode": mode, "index": i, "item": item})
        self.clock.advance(12)
        return self.call("/api/submit", {"mode": mode, "index": i, "item": item, "judgment": judgment,
                                         "he_um": he, "tx_um": tx, "active_seconds": 9.5, **kw})

    def do_practice(self):
        st, data = self.call("/api/items?mode=practice")
        self.assertEqual(st, 200)
        for i, it in enumerate(data["items"]):
            st, out = self.answer("practice", i, it["item"], "uncertain")
            self.assertEqual(st, 200, out)
            self.assertIn("feedback", out)
            self.assertIn("lines", out["feedback"])

    def test_pages_are_public_but_api_needs_the_code(self) -> None:
        st, page = self.call("/", key=None)
        self.assertEqual(st, 200)
        self.assertIn(b"Overlay review", page)
        st, page = self.call("/toy.html", key=None)
        self.assertEqual(st, 200)
        self.assertEqual(self.call("/api/status", key=None)[0], 401)
        self.assertEqual(self.call("/api/status", key="wrong1")[0], 401)
        self.assertEqual(self.call("/api/status")[0], 200)

    def test_audit_waits_for_practice_then_writes_the_shared_log(self) -> None:
        st, out = self.call("/api/items?mode=reduced")
        self.assertEqual(st, 409)
        self.do_practice()
        st, data = self.call("/api/items?mode=reduced")
        self.assertEqual(st, 200)
        first = data["items"][0]["item"]
        st, out = self.answer("reduced", 0, first, "usable", [14.0, 15.0], [15.0, 15.0])
        self.assertEqual(st, 200, out)
        self.assertNotIn("feedback", out)  # no feedback during the audit
        live = live_submissions(self.root, "reduced")
        ev = live[first]
        self.assertEqual(ev["ui"], UI_VERSION)
        self.assertEqual(ev["he_um"], [14.0, 15.0])
        self.assertEqual(ev["active_seconds"], 9.5)
        self.assertEqual(ev["schema"], "s06.audit_response.v1")

    def test_validation_and_item_mismatch(self) -> None:
        self.do_practice()
        _, data = self.call("/api/items?mode=reduced")
        it = data["items"][1]["item"]
        self.assertEqual(self.answer("reduced", 1, it, "usable", [1.0, 1.0])[0], 400)  # one click only
        self.assertEqual(self.answer("reduced", 1, it, "unusable", [1.0, 1.0])[0], 400)
        self.assertEqual(self.answer("reduced", 1, it, "usable", [1.0, 1.0], [31.0, 1.0])[0], 400)
        self.assertEqual(self.answer("reduced", 1, it, "uncertain", flag=True)[0], 400)  # flag needs reason
        self.assertEqual(self.answer("reduced", 0, it, "uncertain")[0], 409)  # wrong position
        st, _ = self.answer("reduced", 1, it, "uncertain", flag=True, flag_reason="poor_image")
        self.assertEqual(st, 200)
        # active time can never exceed wall time since the item was opened
        self.call("/api/open", {"mode": "reduced", "index": 1, "item": it})
        self.clock.advance(3)
        self.call("/api/submit", {"mode": "reduced", "index": 1, "item": it, "judgment": "uncertain", "active_seconds": 999})
        self.assertEqual(live_submissions(self.root, "reduced")[it]["active_seconds"], 3.0)

    def test_retract_and_order_rule(self) -> None:
        self.do_practice()
        _, data = self.call("/api/items?mode=reduced")
        it = data["items"][0]["item"]
        self.answer("reduced", 0, it, "unusable")
        st, status = self.call("/api/status")
        full = next(m for m in status["modes"] if m["mode"] == "full")
        self.assertFalse(full["ready"])  # reduced started but not finished
        self.assertEqual(self.call("/api/items?mode=full")[0], 409)
        self.assertEqual(self.call("/api/retract", {"mode": "reduced", "index": 0, "item": it})[0], 200)
        self.assertNotIn(it, live_submissions(self.root, "reduced"))
        self.assertEqual(self.call("/api/retract", {"mode": "reduced", "index": 0, "item": it})[0], 409)

    def test_only_queue_images_are_served(self) -> None:
        self.do_practice()
        _, data = self.call("/api/items?mode=reduced")
        it = data["items"][0]["item"]
        st, png = self.call(f"/png?mode=reduced&item={it}&k={KEY}", key=None)
        self.assertEqual(st, 200)
        self.assertTrue(png.startswith(b"\x89PNG"))
        self.assertEqual(self.call("/png?mode=reduced&item=../private/x")[0], 404)
        self.assertEqual(self.call(f"/png?mode=reduced&item={it}", key=None)[0], 401)
        st, geo = self.call("/api/open", {"mode": "reduced", "index": 0, "item": it})
        self.assertEqual(st, 200)
        self.assertEqual(set(geo["geometry"]), {"he", "tx", "size"})

    def test_notes_only_after_completion(self) -> None:
        self.do_practice()
        _, data = self.call("/api/items?mode=reduced")
        items = [d["item"] for d in data["items"]]
        self.assertEqual(self.call("/api/note", {"mode": "reduced", "item": items[0], "text": "blurry"})[0], 400)
        for i, it in enumerate(items):
            self.answer("reduced", i, it, "uncertain")
        self.assertEqual(self.call("/api/note", {"mode": "reduced", "item": items[0], "text": "blurry"})[0], 200)


if __name__ == "__main__":
    unittest.main()
