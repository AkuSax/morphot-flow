"""Headless unit tests for the s04 graphical blinded registration review UI.

Validates all 13 required UI/geometry/persistence/scoring cases against freshly generated
synthetic overlays rendered with the exact ``phase2.b1.overlays.render`` layout (known
ground-truth landmark coordinates), plus read-only verification of the 288 existing PNGs
when present locally. Runs 100% headless with ``-W error`` without opening any GUI window.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import tempfile
import unittest

import numpy as np
from PIL import Image

from phase2.b1 import overlays as b1_overlays
from phase2.production.registration import (
    DEFAULT_PIXEL_UM,
    DEFAULT_WINDOW_UM,
    read_review_csv,
    score_review_marks,
    write_blinded_review_csv,
)
from phase2.production.registration.gui import (
    DEFAULT_OVERLAYS_DIR,
    DisplayTransform,
    ReviewSessionController,
    canvas_to_um,
    detect_panel_boxes,
    main as gui_main,
    refuse_key_path,
    restore_from_backup,
    um_to_canvas,
    verify_overlays_geometry,
)


def _render_synthetic_overlay(
    out_path: Path,
    *,
    he_xy_um: tuple[float, float] = (14.2, 16.8),
    tx_xy_um: tuple[float, float] = (15.5, 16.1),
    all_black_he: bool = False,
) -> None:
    """Render a synthetic overlay PNG using the exact ``phase2.b1.overlays.render`` function."""
    px = DEFAULT_PIXEL_UM
    half = DEFAULT_WINDOW_UM / 2.0
    crop_px = int(math.ceil(half / px)) * 2 + 1
    if all_black_he:
        crop = np.zeros((crop_px, crop_px, 3), dtype=np.uint8)
    else:
        crop = np.full((crop_px, crop_px, 3), 240, dtype=np.uint8)
        # Paint a synthetic dark nucleus dot at he_xy_um.
        cx_px = int(round(he_xy_um[0] / px))
        cy_px = int(round(he_xy_um[1] / px))
        yy, xx = np.ogrid[:crop_px, :crop_px]
        mask = (xx - cx_px) ** 2 + (yy - cy_px) ** 2 <= 8**2
        crop[mask] = (60, 20, 120)

    centre_um = (1000.0, 2000.0)
    x0, y0 = centre_um[0] - half, centre_um[1] - half
    rng = np.random.default_rng(7)
    offsets = rng.normal(0.0, 0.8, size=(40, 2))
    pts = np.column_stack([
        x0 + tx_xy_um[0] + offsets[:, 0],
        y0 + tx_xy_um[1] + offsets[:, 1],
    ])
    b1_overlays.render(out_path, crop, pts, centre_um, px)


def _make_session_fixture(root: Path, codes: list[str]) -> tuple[Path, Path]:
    ov_dir = root / "overlays"
    ov_dir.mkdir(parents=True, exist_ok=True)
    base_png = ov_dir / f"{codes[0]}.png"
    _render_synthetic_overlay(base_png)
    for code in codes[1:]:
        shutil.copy2(base_png, ov_dir / f"{code}.png")
    csv_path = root / "blinded_review_sheet.csv"
    write_blinded_review_csv(csv_path, codes)
    return csv_path, ov_dir


def _passing_row(code: str, err_um: float) -> dict[str, str]:
    return {
        "code": code,
        "he_x_um": "10.0000",
        "he_y_um": "10.0000",
        "tx_x_um": f"{10.0 + err_um:.6f}",
        "tx_y_um": "10.0000",
        "usable(y/n)": "y",
        "note": "",
    }


class TestOverlayGeometryAndTransforms(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory()
        cls.root = Path(cls._tmp.name)
        cls.png_path = cls.root / "syn_normal.png"
        cls.black_png_path = cls.root / "syn_black.png"
        _render_synthetic_overlay(cls.png_path, he_xy_um=(12.3, 18.7), tx_xy_um=(21.4, 7.6))
        _render_synthetic_overlay(cls.black_png_path, all_black_he=True)
        cls.geom = detect_panel_boxes(cls.png_path)

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def test_detect_panel_boxes_normal_and_all_black_he(self) -> None:
        self.assertEqual((self.geom.image_width, self.geom.image_height), (880, 440))
        self.assertAlmostEqual(self.geom.he_panel.aspect_ratio, 1.0, delta=0.02)
        self.assertAlmostEqual(self.geom.tx_panel.aspect_ratio, 1.0, delta=0.02)
        self.assertLess(self.geom.he_panel.x1, self.geom.tx_panel.x0)

        black_geom = detect_panel_boxes(self.black_png_path)
        self.assertAlmostEqual(black_geom.he_panel.x0, self.geom.he_panel.x0, delta=1.5)
        self.assertAlmostEqual(black_geom.he_panel.x1, self.geom.he_panel.x1, delta=1.5)
        self.assertAlmostEqual(black_geom.tx_panel.x0, self.geom.tx_panel.x0, delta=1.5)
        self.assertAlmostEqual(black_geom.tx_panel.x1, self.geom.tx_panel.x1, delta=1.5)

    def test_native_resolution_roundtrip_under_0_15_um(self) -> None:
        tf = DisplayTransform(canvas_width=880, canvas_height=440, image_width=880, image_height=440)
        points = [(0.0, 0.0), (15.0, 15.0), (30.0, 30.0), (4.25, 27.8), (29.9, 0.1)]
        for panel in ("he", "tx"):
            for x_um, y_um in points:
                cx, cy = um_to_canvas(panel, x_um, y_um, self.geom, tf)
                # Simulate integer pixel rounding of mouse click.
                hit = canvas_to_um(round(cx), round(cy), self.geom, tf)
                self.assertIsNotNone(hit)
                got_panel, gx, gy = hit  # type: ignore[misc]
                self.assertEqual(got_panel, panel)
                self.assertLess(math.hypot(gx - x_um, gy - y_um), 0.15)

    def test_resized_windows_preserve_physical_coordinates(self) -> None:
        sizes = [(640, 360), (1024, 768), (1600, 900), (1200, 400), (800, 900)]
        for cw, ch in sizes:
            tf = DisplayTransform(canvas_width=cw, canvas_height=ch, image_width=880, image_height=440)
            for panel, (x_um, y_um) in (("he", (12.3, 18.7)), ("tx", (21.4, 7.6))):
                cx, cy = um_to_canvas(panel, x_um, y_um, self.geom, tf)
                hit = canvas_to_um(cx, cy, self.geom, tf)
                self.assertIsNotNone(hit)
                self.assertEqual(hit[0], panel)  # type: ignore[index]
                self.assertAlmostEqual(hit[1], x_um, places=9)  # type: ignore[index]
                self.assertAlmostEqual(hit[2], y_um, places=9)  # type: ignore[index]

    def test_zoomed_and_panned_views_preserve_physical_coordinates(self) -> None:
        configs = [(1.5, 0.0, 0.0), (2.0, -120.0, 80.0), (4.0, 250.0, -140.0)]
        for zoom, pan_x, pan_y in configs:
            tf = DisplayTransform(
                canvas_width=1120,
                canvas_height=680,
                image_width=880,
                image_height=440,
                zoom=zoom,
                pan_x=pan_x,
                pan_y=pan_y,
            )
            for panel, (x_um, y_um) in (("he", (7.5, 22.1)), ("tx", (26.0, 3.3))):
                cx, cy = um_to_canvas(panel, x_um, y_um, self.geom, tf)
                hit = canvas_to_um(cx, cy, self.geom, tf)
                self.assertIsNotNone(hit)
                self.assertEqual(hit[0], panel)  # type: ignore[index]
                self.assertAlmostEqual(hit[1], x_um, places=9)  # type: ignore[index]
                self.assertAlmostEqual(hit[2], y_um, places=9)  # type: ignore[index]

    def test_high_dpi_scaling_preserves_physical_coordinates(self) -> None:
        for dpi_scale in (1.25, 1.5, 2.0):
            tf = DisplayTransform(
                canvas_width=1120,
                canvas_height=680,
                image_width=880,
                image_height=440,
                zoom=1.5,
                pan_x=30.0,
                pan_y=-20.0,
                dpi_scale=dpi_scale,
            )
            for panel, (x_um, y_um) in (("he", (15.0, 15.0)), ("tx", (2.5, 28.5))):
                cx, cy = um_to_canvas(panel, x_um, y_um, self.geom, tf)
                hit = canvas_to_um(cx, cy, self.geom, tf)
                self.assertIsNotNone(hit)
                self.assertEqual(hit[0], panel)  # type: ignore[index]
                self.assertAlmostEqual(hit[1], x_um, places=9)  # type: ignore[index]
                self.assertAlmostEqual(hit[2], y_um, places=9)  # type: ignore[index]

    def test_panel_boundaries_and_outside_rejections(self) -> None:
        tf = DisplayTransform(canvas_width=880, canvas_height=440, image_width=880, image_height=440)
        # Exact corners inside both panels succeed.
        for panel in ("he", "tx"):
            for corner in ((0.0, 0.0), (30.0, 0.0), (0.0, 30.0), (30.0, 30.0)):
                cx, cy = um_to_canvas(panel, corner[0], corner[1], self.geom, tf)
                hit = canvas_to_um(cx, cy, self.geom, tf)
                self.assertIsNotNone(hit)
                self.assertEqual(hit[0], panel)  # type: ignore[index]

        # Just outside panel borders, gap between panels, and margins are rejected cleanly.
        mid_gap_x = (self.geom.he_panel.x1 + self.geom.tx_panel.x0) / 2.0
        outside_img_points = [
            (self.geom.he_panel.x0 - 3.0, 200.0),
            (self.geom.he_panel.x1 + 3.0, 200.0),
            (mid_gap_x, 200.0),
            (self.geom.tx_panel.x0 - 3.0, 200.0),
            (self.geom.tx_panel.x1 + 3.0, 200.0),
            (200.0, self.geom.he_panel.y0 - 3.0),
            (200.0, self.geom.he_panel.y1 + 3.0),
            (5.0, 5.0),
            (875.0, 435.0),
        ]
        for ix, iy in outside_img_points:
            cx, cy = tf.image_to_canvas(ix, iy)
            self.assertIsNone(canvas_to_um(cx, cy, self.geom, tf))


class TestReviewSessionControllerWorkflow(unittest.TestCase):
    def test_wrong_panel_order_missing_entries_and_outside_clicks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            codes = ["a001", "a002", "a003"]
            csv_path, ov_dir = _make_session_fixture(Path(tmp), codes)
            ctrl = ReviewSessionController(csv_path, ov_dir)
            geom = detect_panel_boxes(ctrl.current_png_path)
            tf = ctrl.make_transform(880, 440, geom)

            # Click outside both panels -> rejected, nothing stored.
            bad = ctrl.handle_canvas_click(2.0, 2.0, geom, tf)
            self.assertFalse(bad["accepted"])
            self.assertIsNone(ctrl.pending_he)
            self.assertIsNone(ctrl.pending_tx)

            # Click RIGHT panel (tx) BEFORE left panel (he) -> assigned strictly to tx.
            tx_cx, tx_cy = um_to_canvas("tx", 18.0, 11.0, geom, tf)
            r_tx = ctrl.handle_canvas_click(tx_cx, tx_cy, geom, tf)
            self.assertTrue(r_tx["accepted"])
            self.assertEqual(r_tx["panel"], "tx")
            self.assertIsNone(ctrl.pending_he)
            self.assertIsNotNone(ctrl.pending_tx)

            # Missing H&E mark -> cannot save as usable.
            with self.assertRaises(ValueError):
                ctrl.save_current_usable()

            # Click LEFT panel (he) -> now both set and save succeeds.
            he_cx, he_cy = um_to_canvas("he", 14.0, 12.0, geom, tf)
            r_he = ctrl.handle_canvas_click(he_cx, he_cy, geom, tf)
            self.assertTrue(r_he["accepted"])
            self.assertEqual(r_he["panel"], "he")

            res = ctrl.save_current_usable(advance=True)
            self.assertEqual(res["action"], "record")
            self.assertEqual(ctrl.current_code, "a002")

    def test_interrupted_session_resumes_from_first_incomplete(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            codes = ["b001", "b002", "b003", "b004"]
            csv_path, ov_dir = _make_session_fixture(Path(tmp), codes)
            ctrl1 = ReviewSessionController(csv_path, ov_dir)
            geom = detect_panel_boxes(ctrl1.current_png_path)
            tf = ctrl1.make_transform(880, 440, geom)

            for _ in range(2):
                hx, hy = um_to_canvas("he", 10.0, 10.0, geom, tf)
                tx, ty = um_to_canvas("tx", 11.0, 10.5, geom, tf)
                ctrl1.handle_canvas_click(hx, hy, geom, tf)
                ctrl1.handle_canvas_click(tx, ty, geom, tf)
                ctrl1.save_current_usable(advance=True)

            # Simulate closing and reopening the app.
            ctrl2 = ReviewSessionController(csv_path, ov_dir)
            summary = ctrl2.progress_summary()
            self.assertEqual(summary["total"], 4)
            self.assertEqual(summary["completed"], 2)
            self.assertEqual(summary["remaining"], 2)
            self.assertEqual(summary["current_code"], "b003")
            self.assertEqual(summary["queue_position"], 3)

    def test_duplicate_overwrite_protection_undo_amend_and_jsonl_history(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            codes = ["c001", "c002"]
            csv_path, ov_dir = _make_session_fixture(Path(tmp), codes)
            ctrl = ReviewSessionController(csv_path, ov_dir)
            geom = detect_panel_boxes(ctrl.current_png_path)
            tf = ctrl.make_transform(880, 440, geom)

            # Click H&E twice then undo -> restores first H&E click.
            hx1, hy1 = um_to_canvas("he", 10.0, 10.0, geom, tf)
            hx2, hy2 = um_to_canvas("he", 20.0, 20.0, geom, tf)
            ctrl.handle_canvas_click(hx1, hy1, geom, tf)
            ctrl.handle_canvas_click(hx2, hy2, geom, tf)
            self.assertAlmostEqual(ctrl.pending_he[0], 20.0, places=6)  # type: ignore[index]
            undone = ctrl.undo_last_click()
            self.assertEqual(undone, "he")
            self.assertAlmostEqual(ctrl.pending_he[0], 10.0, places=6)  # type: ignore[index]

            # Complete first save.
            tx, ty = um_to_canvas("tx", 10.5, 10.5, geom, tf)
            ctrl.handle_canvas_click(tx, ty, geom, tf)
            rec = ctrl.save_current_usable(advance=False)
            self.assertEqual(rec["action"], "record")

            # Attempt duplicate overwrite without amend reason -> blocked by PermissionError.
            ctrl.handle_canvas_click(hx2, hy2, geom, tf)
            ctrl.handle_canvas_click(tx, ty, geom, tf)
            with self.assertRaises(PermissionError):
                ctrl.save_current_usable(advance=False)

            # Amend with explicit reason -> succeeds and appends to JSONL history.
            amd = ctrl.save_current_usable(allow_amend_reason="re-centered nucleus", advance=False)
            self.assertEqual(amd["action"], "amend")
            hist_lines = Path(amd["history"]).read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(hist_lines), 2)
            self.assertEqual(json.loads(hist_lines[0])["action"], "record")
            self.assertEqual(json.loads(hist_lines[1])["action"], "amend")
            self.assertEqual(json.loads(hist_lines[1])["reason"], "re-centered nucleus")

    def test_backup_recovery_restores_previous_csv_state(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            codes = ["d001", "d002"]
            csv_path, ov_dir = _make_session_fixture(Path(tmp), codes)
            ctrl = ReviewSessionController(csv_path, ov_dir)
            geom = detect_panel_boxes(ctrl.current_png_path)
            tf = ctrl.make_transform(880, 440, geom)

            hx, hy = um_to_canvas("he", 12.0, 12.0, geom, tf)
            tx, ty = um_to_canvas("tx", 12.5, 12.5, geom, tf)
            ctrl.handle_canvas_click(hx, hy, geom, tf)
            ctrl.handle_canvas_click(tx, ty, geom, tf)
            ctrl.save_current_usable(advance=True)

            # Now d001 is completed; record d002 so .bak holds state with only d001 completed.
            ctrl.handle_canvas_click(hx, hy, geom, tf)
            ctrl.handle_canvas_click(tx, ty, geom, tf)
            rec2 = ctrl.save_current_usable(advance=False)
            self.assertTrue(Path(rec2["backup"]).is_file())
            self.assertEqual(ctrl.progress_summary()["completed"], 2)

            # Restore from .bak and confirm exactly 1 completed row (d001).
            restore_from_backup(csv_path)
            ctrl_restored = ReviewSessionController(csv_path, ov_dir)
            self.assertEqual(ctrl_restored.progress_summary()["completed"], 1)
            self.assertEqual(ctrl_restored.progress_summary()["current_code"], "d002")

    def test_mark_unusable_requires_reason(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            codes = ["u001", "u002"]
            csv_path, ov_dir = _make_session_fixture(Path(tmp), codes)
            ctrl = ReviewSessionController(csv_path, ov_dir)
            with self.assertRaises(ValueError):
                ctrl.save_current_unusable(reason="   ")
            res = ctrl.save_current_unusable(reason="no visible nucleus", advance=True)
            self.assertEqual(res["action"], "record")
            self.assertEqual(ctrl.current_code, "u002")
            rows = read_review_csv(csv_path)
            self.assertEqual(rows[0]["usable(y/n)"], "n")
            self.assertEqual(rows[0]["note"], "no visible nucleus")

    def test_refuses_key_path_and_metadata_leakage(self) -> None:
        with self.assertRaises(ValueError):
            refuse_key_path("local/phase2/b1-s01/vm/overlay_key.json")
        with self.assertRaises(ValueError):
            refuse_key_path("some_key.json")
        self.assertEqual(gui_main(["--csv", "overlay_key.json"]), 1)

        with tempfile.TemporaryDirectory() as tmp:
            bad_csv = Path(tmp) / "leaky.csv"
            bad_csv.write_text("code,he_x_um,he_y_um,tx_x_um,tx_y_um,usable(y/n),note,sample\nc1,,,,,,,S1\n", encoding="utf-8")
            ov_dir = Path(tmp) / "overlays"
            ov_dir.mkdir()
            with self.assertRaises(ValueError):
                ReviewSessionController(bad_csv, ov_dir)


class TestExactScoringBoundariesAndRealGeometry(unittest.TestCase):
    def test_exact_5_0_um_and_10_landmarks_boundaries(self) -> None:
        codes = [f"s{i:02d}" for i in range(12)]
        key = {c: {"sample": "SYN1"} for c in codes}

        # 5.0 um passes; 5.0001 um fails.
        r_eq = score_review_marks([_passing_row(c, 5.0) for c in codes], key, expected_total_overlays=12)
        self.assertEqual(r_eq["per_sample"]["SYN1"]["n_within_tol"], 12)
        self.assertEqual(r_eq["per_sample"]["SYN1"]["status"], "pass")

        r_over = score_review_marks([_passing_row(c, 5.0001) for c in codes], key, expected_total_overlays=12)
        self.assertEqual(r_over["per_sample"]["SYN1"]["n_within_tol"], 0)
        self.assertEqual(r_over["per_sample"]["SYN1"]["status"], "fail")

        # 10/12 passing -> pass; 9/12 passing -> fail.
        rows_10 = [_passing_row(c, 1.0) for c in codes[:10]] + [_passing_row(c, 6.0) for c in codes[10:]]
        r_10 = score_review_marks(rows_10, key, expected_total_overlays=12)
        self.assertEqual(r_10["per_sample"]["SYN1"]["status"], "pass")
        self.assertTrue(r_10["per_sample"]["SYN1"]["threshold_attained"])
        self.assertTrue(r_10["per_sample"]["SYN1"]["review_complete"])

        rows_9 = [_passing_row(c, 1.0) for c in codes[:9]] + [_passing_row(c, 6.0) for c in codes[9:]]
        r_9 = score_review_marks(rows_9, key, expected_total_overlays=12)
        self.assertEqual(r_9["per_sample"]["SYN1"]["status"], "fail")
        self.assertFalse(r_9["per_sample"]["SYN1"]["threshold_attained"])
        self.assertTrue(r_9["per_sample"]["SYN1"]["review_complete"])

    def test_verify_all_288_real_overlays_geometry_readonly(self) -> None:
        if not DEFAULT_OVERLAYS_DIR.is_dir():
            self.skipTest("local overlays directory not present")
        res = verify_overlays_geometry(DEFAULT_OVERLAYS_DIR)
        self.assertTrue(res["verified"], msg=str(res))
        self.assertEqual(res["n_pngs"], 288)
        self.assertEqual(res["n_detected"], 288)
        self.assertEqual(res["n_failed"], 0)
        self.assertGreaterEqual(res["min_aspect_ratio"], 0.98)
        self.assertLessEqual(res["max_aspect_ratio"], 1.02)


if __name__ == "__main__":
    unittest.main()
