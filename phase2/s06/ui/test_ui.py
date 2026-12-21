"""Tests for the s06 human audit UI. Temp directories and synthetic 880x440 PNGs only.

Run from the repository root:
    .\\run.ps1 python -m unittest phase2.s06.ui.test_ui -v
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import tempfile
import unittest
from pathlib import Path

from PIL import Image, ImageDraw

from phase2.production.registration.gui import detect_panel_boxes
from phase2.s06.ui import session as S
from phase2.s06.ui.session import (
    AuditSession,
    InstanceLockError,
    PracticeMissingError,
    PracticeSession,
    QueueIntegrityError,
    QueueMissingError,
    ResponseLog,
    guard_path,
    load_practice,
    load_queue,
    normalize_answer,
    practice_complete,
    replay,
)


class FakeClock:
    def __init__(self, t: float = 1_000_000.0) -> None:
        self.t = t

    def __call__(self) -> float:
        return self.t

    def advance(self, seconds: float) -> None:
        self.t += seconds


def write_overlay(path: Path) -> None:
    """Synthetic 880x440 dual-panel overlay with black square spines (same layout as s04 overlays)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    img = Image.new("RGB", (880, 440), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    for x0, x1 in ((40, 420), (480, 860)):
        draw.rectangle([x0, 30, x1, 410], outline=(0, 0, 0), width=2)
    draw.ellipse([200, 200, 220, 220], fill=(120, 60, 140))
    draw.ellipse([640, 200, 660, 220], fill=(200, 40, 40))
    img.save(path)


def write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


ITEMS = [
    {"item": "a1b2c3d4", "png": "overlays/a1b2c3d4.png"},
    {"item": "e5f6a7b8", "png": "overlays/e5f6a7b8.png"},
    {"item": "c9d0e1f2", "png": "overlays/c9d0e1f2.png"},
]


def make_audit_root(base: Path, *, items=ITEMS, modes=("reduced",)) -> Path:
    root = base / "audit"
    for it in items:
        write_overlay(root / it["png"])
    for mode in modes:
        write_json(
            root / f"queue_{mode}.json",
            {"schema": "s06.audit_queue.v1", "mode": mode, "window_um": 30.0, "pixel_um": 0.2125, "items": items},
        )
    practice = [
        {
            "item": "p01",
            "png": "practice/p01.png",
            "truth": {"kind": "usable", "he_um": [10.0, 10.0], "tx_um": [20.0, 10.0], "tolerance_um": 5.0,
                      "basis": "assumed_native_alignment", "construction": "aligned"},
            "lesson": "Matching nuclei sit at the same position in both panels.",
        },
        {
            "item": "p02",
            "png": "practice/p02.png",
            "truth": {"kind": "unusable", "he_um": None, "tx_um": None, "tolerance_um": 5.0,
                      "basis": "known_injection", "construction": "mismatched"},
            "lesson": "Different tissue in the two panels means Unusable.",
        },
        {
            "item": "p03",
            "png": "practice/p03.png",
            "truth": {"kind": "usable", "he_um": [5.0, 5.0], "tx_um": [20.0, 5.0], "tolerance_um": 5.0,
                      "basis": "known_injection", "construction": "displaced"},
            "lesson": "A displaced example: the two positions are 15 um apart on purpose.",
        },
    ]
    for p in practice:
        write_overlay(root / p["png"])
    write_json(root / "practice" / "practice.json", {"schema": "s06.practice.v1", "items": practice})
    seal(root)
    return root


def seal(root: Path) -> None:
    """Write a build receipt for every queue file in root (what phase2.s06.audit.build does)."""
    queues = []
    for q in sorted(root.glob("queue_*.json")):
        data = json.loads(q.read_text(encoding="utf-8"))
        queues.append({"mode": data["mode"], "n_items": len(data["items"]),
                       "queue_sha256": hashlib.sha256(q.read_bytes()).hexdigest()})
    write_json(root / "build_receipt.json", {"schema": "s06.audit_build_receipt.v1", "queues": queues})


class QueueLoadingTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="s06ui_"))
        self.root = make_audit_root(self._tmp)

    def tearDown(self) -> None:
        shutil.rmtree(self._tmp, ignore_errors=True)

    def test_queue_loads_and_keeps_randomized_order(self) -> None:
        spec = load_queue(self.root, "reduced")
        self.assertEqual([i.item for i in spec.items], [it["item"] for it in ITEMS])
        self.assertEqual(spec.window_um, 30.0)

    def test_any_lowercase_mode_name_is_accepted(self) -> None:
        write_json(
            self.root / "queue_escalation.json",
            {"schema": "s06.audit_queue.v1", "mode": "escalation", "window_um": 30.0, "pixel_um": 0.2125,
             "items": ITEMS[:1]},
        )
        self.assertEqual(len(load_queue(self.root, "escalation", verify=False).items), 1)

    def test_missing_queue_gives_clear_message(self) -> None:
        with self.assertRaises(QueueMissingError) as ctx:
            load_queue(self.root, "targeted")
        self.assertEqual(str(ctx.exception), "targeted queue not prepared yet")

    def test_invalid_mode_names_are_refused(self) -> None:
        for bad in ("Reduced", "tutorial", "../x", "a b"):
            with self.assertRaises(ValueError):
                load_queue(self.root, bad)

    def test_queue_items_with_metadata_are_refused(self) -> None:
        write_json(
            self.root / "queue_full.json",
            {"schema": "s06.audit_queue.v1", "mode": "full", "window_um": 30.0, "pixel_um": 0.2125,
             "items": [{"item": "x1", "png": "overlays/a1b2c3d4.png", "sample": "S1"}]},
        )
        with self.assertRaises(ValueError):
            load_queue(self.root, "full", verify=False)

    def test_duplicate_overlay_under_different_items_is_allowed(self) -> None:
        dup = [{"item": "r1", "png": "overlays/a1b2c3d4.png"}, {"item": "r2", "png": "overlays/a1b2c3d4.png"}]
        write_json(
            self.root / "queue_full.json",
            {"schema": "s06.audit_queue.v1", "mode": "full", "window_um": 30.0, "pixel_um": 0.2125, "items": dup},
        )
        self.assertEqual(len(load_queue(self.root, "full", verify=False).items), 2)

    def test_practice_loads_and_missing_is_reported(self) -> None:
        items = load_practice(self.root)
        self.assertEqual([p.item for p in items], ["p01", "p02", "p03"])
        self.assertEqual(items[0].truth.kind, "usable")
        empty = Path(tempfile.mkdtemp(prefix="s06ui_empty_"))
        try:
            with self.assertRaises(PracticeMissingError):
                load_practice(empty)
        finally:
            shutil.rmtree(empty, ignore_errors=True)


class PrivatePathTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="s06priv_"))
        self.root = make_audit_root(self._tmp)

    def tearDown(self) -> None:
        shutil.rmtree(self._tmp, ignore_errors=True)

    def test_private_directory_is_refused(self) -> None:
        with self.assertRaises(ValueError):
            guard_path(self.root, self.root / "private" / "anything.json")
        with self.assertRaises(ValueError):
            guard_path(self.root, "private/queue_reduced.json")

    def test_key_named_files_are_refused(self) -> None:
        for name in ("overlay_key.json", "answer_key.txt", "keys.json"):
            with self.assertRaises(ValueError):
                guard_path(self.root, name)

    def test_paths_outside_root_are_refused(self) -> None:
        with self.assertRaises(ValueError):
            guard_path(self.root, self._tmp / "elsewhere.json")
        with self.assertRaises(ValueError):
            guard_path(self.root, "../outside.json")

    def test_png_pointing_into_private_is_refused(self) -> None:
        write_json(
            self.root / "queue_full.json",
            {"schema": "s06.audit_queue.v1", "mode": "full", "window_um": 30.0, "pixel_um": 0.2125,
             "items": [{"item": "x1", "png": "private/leak.png"}]},
        )
        with self.assertRaises(ValueError):
            load_queue(self.root, "full", verify=False)


class JudgmentValidationTests(unittest.TestCase):
    def test_usable_requires_both_clicks(self) -> None:
        with self.assertRaises(ValueError):
            normalize_answer("usable", None, None)
        with self.assertRaises(ValueError):
            normalize_answer("usable", [1, 1], None)
        he, tx, flag, reason = normalize_answer("usable", [1, 2], [3, 4])
        self.assertEqual((he, tx, flag, reason), ([1.0, 2.0], [3.0, 4.0], False, None))

    def test_unusable_takes_no_clicks(self) -> None:
        with self.assertRaises(ValueError):
            normalize_answer("unusable", [1, 1], None)
        self.assertEqual(normalize_answer("unusable", None, None)[:2], (None, None))

    def test_uncertain_allows_zero_to_two_clicks(self) -> None:
        self.assertEqual(normalize_answer("uncertain", None, None)[:2], (None, None))
        self.assertEqual(normalize_answer("uncertain", [1, 1], None)[:2], ([1.0, 1.0], None))
        self.assertEqual(normalize_answer("uncertain", [1, 1], [2, 2])[:2], ([1.0, 1.0], [2.0, 2.0]))

    def test_points_outside_window_are_refused(self) -> None:
        with self.assertRaises(ValueError):
            normalize_answer("uncertain", [31.0, 1.0], None)
        with self.assertRaises(ValueError):
            normalize_answer("uncertain", [float("nan"), 1.0], None)

    def test_flag_needs_reason_and_reason_needs_flag(self) -> None:
        with self.assertRaises(ValueError):
            normalize_answer("uncertain", None, None, flag=True, flag_reason=None)
        with self.assertRaises(ValueError):
            normalize_answer("uncertain", None, None, flag=False, flag_reason="poor_image")
        self.assertEqual(
            normalize_answer("uncertain", None, None, flag=True, flag_reason="poor_image")[2:],
            (True, "poor_image"),
        )

    def test_unknown_judgment_is_refused(self) -> None:
        with self.assertRaises(ValueError):
            normalize_answer("maybe", None, None)


class SessionTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="s06sess_"))
        self.root = make_audit_root(self._tmp)
        self.spec = load_queue(self.root, "reduced")
        self.clock = FakeClock()

    def tearDown(self) -> None:
        shutil.rmtree(self._tmp, ignore_errors=True)

    def new_session(self) -> AuditSession:
        return AuditSession(self.root, "reduced", self.spec.items, clock=self.clock)

    def log_lines(self) -> list[str]:
        p = self.root / "responses" / "reduced" / "events.jsonl"
        return p.read_text(encoding="utf-8").splitlines() if p.exists() else []

    def test_submit_is_persisted_immediately_and_validated(self) -> None:
        s = self.new_session()
        with self.assertRaises(ValueError):
            s.submit("usable")  # no clicks yet
        s.click("he", 5.0, 6.0)
        s.click("tx", 7.0, 8.0)
        ev = s.submit("usable")
        self.assertEqual(ev["type"], "submit")
        self.assertEqual(ev["schema"], "s06.audit_response.v1")
        self.assertEqual(ev["item"], "a1b2c3d4")
        self.assertEqual(len(self.log_lines()), 1)
        self.assertEqual(json.loads(self.log_lines()[0])["judgment"], "usable")

    def test_undo_click_then_undo_previous_click(self) -> None:
        s = self.new_session()
        s.click("he", 1.0, 1.0)
        s.click("tx", 2.0, 2.0)
        self.assertEqual(s.undo_click(), "tx")
        self.assertIsNone(s.pending_tx)
        self.assertEqual(s.undo_click(), "he")
        self.assertIsNone(s.pending_he)
        self.assertIsNone(s.undo_click())

    def test_undo_last_submission_writes_retract_and_returns_to_item(self) -> None:
        s = self.new_session()
        s.submit("unusable")
        s.go_relative(1)
        s.submit("uncertain")
        before = len(self.log_lines())
        item = s.undo_last_submission()
        self.assertEqual(item, "e5f6a7b8")
        self.assertEqual(s.current.item, "e5f6a7b8")
        self.assertNotIn("e5f6a7b8", s.state.live)
        self.assertIn("a1b2c3d4", s.state.live)
        lines = self.log_lines()
        self.assertEqual(len(lines), before + 1)  # append-only: nothing deleted
        self.assertEqual(json.loads(lines[-1])["type"], "retract")

    def test_resume_after_reload_goes_to_first_unanswered(self) -> None:
        s = self.new_session()
        s.submit("unusable")
        s.go_relative(1)
        s.submit("uncertain")
        resumed = self.new_session()
        self.assertEqual(resumed.index, 2)
        self.assertEqual(resumed.progress()["done"], 2)
        resumed.submit("unusable")
        self.assertTrue(self.new_session().is_complete)

    def test_revision_is_a_new_submit_without_retract(self) -> None:
        s = self.new_session()
        s.submit("unusable")
        s.enter(0)
        s.click("he", 3.0, 3.0)
        s.click("tx", 4.0, 4.0)
        s.submit("usable")
        types = [json.loads(line)["type"] for line in self.log_lines()]
        # No retract: a crash between two writes can never leave the item unanswered.
        self.assertEqual(types, ["submit", "submit"])
        self.assertEqual(replay([json.loads(x) for x in self.log_lines()]).live["a1b2c3d4"]["judgment"], "usable")

    def test_clicks_are_reloaded_for_a_revisited_item(self) -> None:
        s = self.new_session()
        s.click("he", 3.0, 3.0)
        s.click("tx", 4.0, 4.0)
        s.submit("usable")
        s.go_relative(1)
        s.go_relative(-1)
        self.assertEqual(s.pending_he, [3.0, 3.0])
        self.assertEqual(s.pending_tx, [4.0, 4.0])

    def test_notes_refused_before_completion_and_accepted_after(self) -> None:
        s = self.new_session()
        s.submit("unusable")
        with self.assertRaises(PermissionError):
            s.add_note("a1b2c3d4", "early note")
        s.go_relative(1)
        s.submit("unusable")
        s.go_relative(1)
        s.submit("uncertain")
        self.assertTrue(s.is_complete)
        with self.assertRaises(ValueError):
            s.add_note("a1b2c3d4", "   ")
        with self.assertRaises(ValueError):
            s.add_note("not-an-item", "hello")
        s.add_note("a1b2c3d4", "The nucleus was out of focus.")
        self.assertEqual(s.state.notes[-1]["text"], "The nucleus was out of focus.")
        self.assertEqual(s.state.live["a1b2c3d4"]["judgment"], "unusable")  # notes never change judgments

    def test_eta_uses_prior_then_median(self) -> None:
        s = self.new_session()
        p = s.progress()
        self.assertEqual(p["eta_basis"], "prior")
        self.assertEqual(p["eta_minutes"], math.ceil(50.0 * 3 / 60))
        for idx, duration in ((0, 20), (1, 40)):
            s.enter(idx)
            self.clock.advance(duration)
            s.submit("unusable")
        self.assertEqual(s.progress()["eta_basis"], "prior")  # still fewer than 3 submissions
        s.enter(2)
        self.clock.advance(60)
        s.submit("unusable")
        p = s.progress()
        self.assertEqual(p["eta_basis"], "median")
        self.assertEqual(p["per_item_seconds"], 40.0)
        self.assertEqual(p["remaining"], 0)
        self.assertEqual(p["eta_minutes"], 0)

    def test_active_time_caps_long_pauses(self) -> None:
        s = self.new_session()
        self.clock.advance(3600)  # a break before any interaction
        s.submit("unusable")
        self.assertEqual(json.loads(self.log_lines()[-1])["active_seconds"], S.IDLE_CAP_S)

    def test_eta_function_directly(self) -> None:
        self.assertEqual(S.eta_seconds([], 10), (500.0, 50.0, "prior"))
        self.assertEqual(S.eta_seconds([10, 20], 2), (100.0, 50.0, "prior"))
        self.assertEqual(S.eta_seconds([10, 20, 60], 2), (40.0, 20.0, "median"))

    def test_torn_final_line_is_ignored_and_next_write_is_clean(self) -> None:
        s = self.new_session()
        s.submit("unusable")
        path = self.root / "responses" / "reduced" / "events.jsonl"
        with open(path, "a", encoding="utf-8") as fh:
            fh.write('{"type": "submit", "item": "e5f')  # crash mid-write
        reloaded = self.new_session()
        self.assertEqual(list(reloaded.state.live), ["a1b2c3d4"])
        reloaded.submit("unusable")
        self.assertEqual(len(ResponseLog(self.root, "reduced").read()), 2)

    def test_corrupt_middle_line_is_an_error(self) -> None:
        path = self.root / "responses" / "reduced" / "events.jsonl"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text('{"type": "submit"\n{"type": "submit"}\n', encoding="utf-8")
        with self.assertRaises(ValueError):
            ResponseLog(self.root, "reduced").read()

    def test_replay_rebuilds_state_from_events_only(self) -> None:
        events = [
            {"type": "submit", "item": "a1b2c3d4", "judgment": "unusable"},
            {"type": "submit", "item": "e5f6a7b8", "judgment": "uncertain"},
            {"type": "retract", "item": "a1b2c3d4"},
            {"type": "submit", "item": "a1b2c3d4", "judgment": "usable"},
            {"type": "note", "item": "e5f6a7b8", "text": "ok"},
        ]
        state = replay(events)
        self.assertEqual(state.live["a1b2c3d4"]["judgment"], "usable")
        self.assertEqual(state.stack, ["e5f6a7b8", "a1b2c3d4"])
        self.assertEqual(len(state.notes), 1)
        with self.assertRaises(ValueError):
            replay([{"type": "score", "item": "x"}])

    def test_evaluation_events_contain_no_feedback_or_practice_fields(self) -> None:
        s = self.new_session()
        self.assertFalse(hasattr(s, "feedback_for"))
        s.click("he", 1.0, 1.0)
        s.click("tx", 2.0, 2.0)
        ev = s.submit("usable")
        self.assertEqual(
            set(ev),
            {"type", "item", "mode", "judgment", "he_um", "tx_um", "flag", "flag_reason", "t_open", "t_submit",
             "active_seconds", "app_version", "schema"},
        )
        blob = json.dumps(ev) + "".join(self.log_lines())
        for word in ("distance", "within", "expected", "lesson", "truth"):
            self.assertNotIn(word, blob)

    def test_writes_stay_inside_audit_root(self) -> None:
        base = self._tmp
        s = self.new_session()
        s.submit("unusable")
        s.go_relative(1)
        s.submit("uncertain")
        s.undo_last_submission()
        files = [p for p in base.rglob("*") if p.is_file()]
        self.assertTrue(files)
        for p in files:
            self.assertTrue(str(p.resolve()).startswith(str(self.root.resolve())), p)


class PracticeTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="s06prac_"))
        self.root = make_audit_root(self._tmp)
        self.items = load_practice(self.root)

    def tearDown(self) -> None:
        shutil.rmtree(self._tmp, ignore_errors=True)

    def test_feedback_distances_for_assumed_alignment_never_calls_it_definitive(self) -> None:
        s = PracticeSession(self.root, self.items, clock=FakeClock())
        s.click("he", 13.0, 14.0)  # 5.0 um from expected H&E (10, 10)
        s.click("tx", 20.0, 10.0)  # exact
        ev = s.submit("usable")
        self.assertTrue(ev["practice"])
        self.assertEqual(ev["mode"], "practice")
        fb = s.feedback_for(ev)
        self.assertEqual(fb["distance_he_um"], 5.0)
        self.assertEqual(fb["distance_tx_um"], 0.0)
        self.assertTrue(fb["within_tolerance"])
        self.assertTrue(fb["judgment_correct"])
        self.assertIn(S.ASSUMPTION_NOTE, fb["lines"])
        blob = " ".join(fb["lines"]).lower()
        self.assertNotIn("correct positions", blob)
        self.assertNotIn("your judgment: correct", blob)
        self.assertIn("same position", fb["lesson"])
        self.assertTrue((self.root / "responses" / "practice" / "events.jsonl").is_file())
        self.assertFalse((self.root / "responses" / "reduced" / "events.jsonl").exists())

    def test_feedback_outside_tolerance_and_wrong_kind_on_known_injection(self) -> None:
        s = PracticeSession(self.root, self.items, clock=FakeClock())
        s.click("he", 16.0, 10.0)  # 6 um away
        s.click("tx", 20.0, 10.0)
        fb = s.feedback_for(s.submit("usable"))
        self.assertFalse(fb["within_tolerance"])
        self.assertTrue(any("Within 5 µm of the assumed positions: no" in line for line in fb["lines"]))
        s.go_relative(1)
        fb2 = s.feedback_for(s.submit("uncertain"))  # truth is unusable; no clicks given
        self.assertFalse(fb2["judgment_correct"])
        self.assertEqual(fb2["expected"], "unusable")
        self.assertIn("Your judgment: not the expected one.", fb2["lines"])
        self.assertNotIn(S.ASSUMPTION_NOTE, fb2["lines"])  # known_injection item

    def test_displaced_feedback_reports_both_distances_and_own_gap(self) -> None:
        s = PracticeSession(self.root, self.items, clock=FakeClock())
        s.go_relative(2)
        s.click("he", 5.0, 5.0)
        s.click("tx", 20.0, 5.0)
        fb = s.feedback_for(s.submit("usable"))
        self.assertEqual(fb["distance_he_um"], 0.0)
        self.assertEqual(fb["distance_tx_um"], 0.0)
        self.assertEqual(fb["own_gap_um"], 15.0)
        text = " ".join(fb["lines"])
        self.assertIn("15.00 µm, more than 5 µm", text)
        self.assertIn("displaced on purpose", text)
        self.assertIn("Correct positions", text)

    def test_tutorial_completion_requires_every_example(self) -> None:
        self.assertFalse(practice_complete(self.root, self.items))
        s = PracticeSession(self.root, self.items, clock=FakeClock())
        s.click("he", 10.0, 10.0)
        s.click("tx", 20.0, 10.0)
        s.submit("usable")
        s.go_relative(1)
        s.submit("unusable")
        s.go_relative(1)
        s.click("he", 5.0, 5.0)
        s.click("tx", 20.0, 5.0)
        s.submit("usable")
        self.assertTrue(practice_complete(self.root, self.items))

    def test_basis_and_construction_are_validated(self) -> None:
        bad = self.root / "practice" / "practice.json"
        original = bad.read_text(encoding="utf-8")
        try:
            data = json.loads(original)
            data["items"][0]["truth"]["basis"] = "guess"
            write_json(bad, data)
            with self.assertRaises(ValueError):
                load_practice(self.root)
            data = json.loads(original)
            data["items"][2]["truth"]["he_um"] = [20.0, 5.0]  # same as tx: not displaced
            write_json(bad, data)
            with self.assertRaises(ValueError):
                load_practice(self.root)
        finally:
            bad.write_text(original, encoding="utf-8")
        self.assertEqual(len(load_practice(self.root)), 3)

    def test_truth_coordinates_outside_window_are_refused(self) -> None:
        bad = self.root / "practice" / "practice.json"
        data = json.loads(bad.read_text(encoding="utf-8"))
        data["items"][0]["truth"]["he_um"] = [31.0, 1.0]
        write_json(bad, data)
        with self.assertRaises(ValueError):
            load_practice(self.root)


class GuiReuseTests(unittest.TestCase):
    def test_synthetic_overlay_geometry_is_detected(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="s06geo_"))
        try:
            p = tmp / "o.png"
            write_overlay(p)
            geom = detect_panel_boxes(p, window_um=30.0)
            self.assertAlmostEqual(geom.he_panel.aspect_ratio, 1.0, delta=0.02)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def _tk_available() -> tuple[bool, str]:
    try:
        import tkinter as tk

        root = tk.Tk()
        root.withdraw()
        root.destroy()
        return True, ""
    except Exception as exc:  # noqa: BLE001 - any Tk startup failure means no display here
        return False, str(exc)


TK_OK, TK_REASON = _tk_available()


@unittest.skipUnless(TK_OK, f"no Tk display available: {TK_REASON}")
class TkSmokeTests(unittest.TestCase):
    def setUp(self) -> None:
        import tkinter as tk

        self._tmp = Path(tempfile.mkdtemp(prefix="s06tk_"))
        self.root = make_audit_root(self._tmp, modes=("reduced",))
        self.tk = tk.Tk()
        self.tk.withdraw()

    def tearDown(self) -> None:
        self.tk.destroy()
        shutil.rmtree(self._tmp, ignore_errors=True)

    def test_app_constructs_and_resumes_in_evaluation(self) -> None:
        from phase2.s06.ui.app import AuditApp

        app = AuditApp(self.tk, self.root, "reduced", skip_tutorial=True)
        self.assertEqual(app.phase, "audit")
        self.assertIsNotNone(app.session)
        self.assertEqual(app.session.index, 0)
        self.assertNotIn("feedback", app.feedback_var.get().lower())

    def _mapped_app(self, root: Path, *, skip: bool, begin_practice: bool = False):
        from phase2.s06.ui.app import AuditApp

        self.tk.deiconify()
        self.tk.update()
        app = AuditApp(self.tk, root, "reduced", skip_tutorial=skip)
        if begin_practice:
            app._begin_practice()
        self.tk.update()
        app._redraw()
        return app

    def test_evaluation_hover_shows_no_mirror_crosshair(self) -> None:
        from types import SimpleNamespace

        from phase2.production.registration.gui import um_to_canvas

        app = self._mapped_app(self.root, skip=True)
        self.assertIsNotNone(app._transform)
        cx, cy = um_to_canvas("he", 10.0, 10.0, app._geometry, app._transform)
        app._on_motion(SimpleNamespace(x=int(cx), y=int(cy)))
        self.assertEqual(len(app.canvas.find_withtag("hover")), 2)  # own panel crosshair only

    def test_practice_mirror_crosshair_appears_only_after_answer(self) -> None:
        from types import SimpleNamespace

        from phase2.production.registration.gui import um_to_canvas

        app = self._mapped_app(self.root, skip=False, begin_practice=True)
        self.assertEqual(app.phase, "practice")
        cx, cy = um_to_canvas("he", 10.0, 10.0, app._geometry, app._transform)
        app._on_motion(SimpleNamespace(x=int(cx), y=int(cy)))
        self.assertEqual(len(app.canvas.find_withtag("hover")), 2)  # not yet answered
        app.session.click("he", 10.0, 10.0)
        app.session.click("tx", 20.0, 10.0)
        app._judge("usable")
        app._on_motion(SimpleNamespace(x=int(cx), y=int(cy)))
        self.assertEqual(len(app.canvas.find_withtag("hover")), 4)  # answered: mirror allowed

    def test_click_maps_canvas_to_um(self) -> None:
        from types import SimpleNamespace

        from phase2.production.registration.gui import um_to_canvas

        app = self._mapped_app(self.root, skip=True)
        for panel, (x, y) in (("he", (7.5, 21.0)), ("tx", (18.0, 4.5))):
            cx, cy = um_to_canvas(panel, x, y, app._geometry, app._transform)
            app._on_click(SimpleNamespace(x=round(cx), y=round(cy)))
            got = app.session.pending_he if panel == "he" else app.session.pending_tx
            self.assertIsNotNone(got)
            # One canvas pixel at the fitted scale is well below 0.2 um.
            self.assertAlmostEqual(got[0], x, delta=0.2)
            self.assertAlmostEqual(got[1], y, delta=0.2)

    def test_missing_queue_shows_message(self) -> None:
        from phase2.s06.ui.app import AuditApp

        app = AuditApp(self.tk, self.root, "targeted", skip_tutorial=True)
        self.assertEqual(app.phase, "message")
        self.assertIn("targeted queue not prepared yet", app.message_var.get())

    def test_tutorial_gate_runs_before_evaluation(self) -> None:
        from phase2.s06.ui.app import AuditApp

        app = AuditApp(self.tk, self.root, "reduced")
        self.assertEqual(app.phase, "slides")
        self.assertIsNone(app.session)


class IntegrityTests(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = Path(tempfile.mkdtemp(prefix="s06ui_int_"))
        self.root = make_audit_root(self._tmp, modes=("reduced", "escalation"))

    def tearDown(self) -> None:
        shutil.rmtree(self._tmp, ignore_errors=True)

    def test_sealed_queue_loads(self) -> None:
        self.assertEqual(len(load_queue(self.root, "reduced").items), 3)

    def test_modified_queue_refused(self) -> None:
        q = self.root / "queue_reduced.json"
        data = json.loads(q.read_text(encoding="utf-8"))
        data["items"] = data["items"][:2]
        write_json(q, data)
        with self.assertRaises(QueueIntegrityError):
            load_queue(self.root, "reduced")

    def test_count_mismatch_refused(self) -> None:
        r = json.loads((self.root / "build_receipt.json").read_text(encoding="utf-8"))
        r["queues"][1]["n_items"] = 68
        write_json(self.root / "build_receipt.json", r)
        with self.assertRaises(QueueIntegrityError):
            load_queue(self.root, "reduced")

    def test_missing_receipt_refused(self) -> None:
        (self.root / "build_receipt.json").unlink()
        with self.assertRaises(QueueIntegrityError):
            load_queue(self.root, "reduced")

    def test_unlisted_queue_refused(self) -> None:
        write_json(self.root / "queue_targeted.json", {"schema": "s06.audit_queue.v1", "mode": "targeted",
                                                       "window_um": 30.0, "pixel_um": 0.2125, "items": ITEMS[:1]})
        with self.assertRaises(QueueIntegrityError):
            load_queue(self.root, "targeted")

    def test_followup_needs_finished_reduced(self) -> None:
        with self.assertRaises(QueueIntegrityError):
            load_queue(self.root, "escalation")
        s = AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        for _ in range(3):
            s.submit("unusable")
            s.go_relative(1)
        self.assertEqual(len(load_queue(self.root, "escalation").items), 3)

    def test_census_order_rules(self) -> None:
        tmp = Path(tempfile.mkdtemp(prefix="s06ui_ord_"))
        try:
            root = make_audit_root(tmp, modes=("reduced", "full"))
            self.assertEqual(len(load_queue(root, "full").items), 3)       # census-only path is open
            s = AuditSession(root, "reduced", load_queue(root, "reduced").items, clock=FakeClock())
            s.submit("unusable")
            with self.assertRaises(QueueIntegrityError):                      # reduced half done
                load_queue(root, "full")
            for _ in range(2):
                s.go_relative(1)
                s.submit("unusable")
            f = AuditSession(root, "full", load_queue(root, "full").items, clock=FakeClock())
            f.submit("unusable")
            self.assertEqual(len(load_queue(root, "full").items), 3)  # resume census
            with self.assertRaises(QueueIntegrityError):                      # census has begun
                load_queue(root, "reduced")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_revision_writes_no_retract(self) -> None:
        s = AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        s.submit("unusable")
        s.go_to(0)
        s.submit("uncertain")
        kinds = [e["type"] for e in ResponseLog(self.root, "reduced").read()]
        self.assertEqual(kinds, ["submit", "submit"])
        self.assertEqual(s.state.live[ITEMS[0]["item"]]["judgment"], "uncertain")

    def test_undo_targets_item_on_screen(self) -> None:
        s = AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        s.submit("unusable")
        s.go_to(1)
        s.submit("unusable")
        s.go_to(0)
        self.assertEqual(s.undo_last_submission(), ITEMS[0]["item"])
        self.assertIn(ITEMS[1]["item"], s.state.live)
        self.assertNotIn(ITEMS[0]["item"], s.state.live)
        s.go_to(2)
        self.assertIsNone(s.undo_last_submission())

    def test_unterminated_complete_line_is_kept(self) -> None:
        log = ResponseLog(self.root, "reduced")
        log.path.parent.mkdir(parents=True, exist_ok=True)
        log.path.write_text(json.dumps({"type": "submit", "item": ITEMS[0]["item"], "judgment": "unusable"}),
                            encoding="utf-8")
        self.assertEqual(len(log.read()), 1)
        log.append({"type": "submit", "item": ITEMS[1]["item"], "judgment": "unusable"})
        self.assertEqual([e["item"] for e in log.read()], [ITEMS[0]["item"], ITEMS[1]["item"]])

    def test_torn_line_is_dropped(self) -> None:
        log = ResponseLog(self.root, "reduced")
        log.path.parent.mkdir(parents=True, exist_ok=True)
        log.path.write_text('{"type": "submit", "item": "a1b2', encoding="utf-8")
        self.assertEqual(log.read(), [])
        log.append({"type": "submit", "item": ITEMS[1]["item"], "judgment": "unusable"})
        self.assertEqual([e["item"] for e in log.read()], [ITEMS[1]["item"]])

    def test_second_process_is_locked_out(self) -> None:
        from phase2.s06.ui import session as sess
        AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        lock = self.root / "responses" / "reduced" / "app.lock"
        self.assertTrue(lock.exists())
        lock.write_text("424242", encoding="utf-8")
        orig = sess._pid_alive
        sess._pid_alive = lambda pid: True
        try:
            with self.assertRaises(InstanceLockError):
                AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        finally:
            sess._pid_alive = orig
        sess._pid_alive = lambda pid: False  # dead owner: lock is replaced
        try:
            AuditSession(self.root, "reduced", load_queue(self.root, "reduced").items, clock=FakeClock())
        finally:
            sess._pid_alive = orig
        self.assertEqual(lock.read_text(encoding="utf-8"), str(os.getpid()))


class LauncherTests(unittest.TestCase):
    def test_skip_tutorial_needs_dev_env(self) -> None:
        from phase2.s06.ui.app import main

        os.environ.pop("MORPH_S06_DEV", None)
        self.assertEqual(main(["--mode", "reduced", "--skip-tutorial"]), 2)

    def test_launcher_has_no_skip_switch(self) -> None:
        text = (Path(__file__).parent / "audit.ps1").read_text(encoding="utf-8")
        self.assertNotIn("skip-tutorial", text)

    def test_bad_mode_is_rejected_without_starting_a_window(self) -> None:
        from phase2.s06.ui.app import main

        self.assertEqual(main(["--mode", "Bad Mode"]), 2)

    def test_launcher_script_exists_and_targets_the_app_module(self) -> None:
        text = (Path(__file__).parent / "audit.ps1").read_text(encoding="utf-8")
        self.assertIn("phase2.s06.ui.app", text)
        self.assertIn("run.ps1", text)


if __name__ == "__main__":
    unittest.main()

