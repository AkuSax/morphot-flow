"""Offline tests for the s06 fiducial geometry, overlay audit and review-subset logic.

Synthetic data only. Run from the repository root:

    local\\stage2a\\venv\\Scripts\\python.exe -B -W error -m unittest phase2.s06.visium.test_fiducials_overlays -v
"""
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from phase2.s05.sweden import overlays as ov
from phase2.s06.visium import geometry as g
from phase2.s06.visium import run_checks as rc

DIA = 60.0                 # full-resolution fiducial diameter (px)
PITCH = 1.43 * DIA         # Visium frame pitch (px)
GLASS, DISK = 10, 60       # glass and fiducial darkness (uint8-like values)
SIZE = 600                 # full-resolution synthetic frame side (px)


def frame_centres(n=3, centre=300.0):
    """n x n grid of true fiducial centres at the frame pitch, full-resolution coordinates."""
    k = np.arange(n) - (n - 1) / 2
    return np.array([[centre + i * PITCH, centre + j * PITCH] for i in k for j in k])


def make_frame(centres, scale, dia=DIA, glass=GLASS, disk=DISK, dark_disks=()):
    """Working-scale image: glass, optional dark (value, cx, cy, radius) discs, then fiducial disks.
    Centres are full-resolution; pixel index i of the image sits at coordinate i."""
    h = int(round(SIZE * scale))
    w = int(round(SIZE * scale))
    img = np.full((h, w), glass, dtype=np.float32)
    rr, cc = np.mgrid[0:h, 0:w]
    for val, x, y, rad in dark_disks:
        img[(cc - x * scale) ** 2 + (rr - y * scale) ** 2 <= (rad * scale) ** 2] = val
    for x, y in centres:
        img[(cc - x * scale) ** 2 + (rr - y * scale) ** 2 <= (dia / 2 * scale) ** 2] = disk
    return img


class FiducialCentroidTests(unittest.TestCase):
    def test_refines_to_true_centre(self):
        true = frame_centres()
        for scale in (1.0, 0.5):
            for off in ((5.0, -3.0), (0.5, 0.5)):
                with self.subTest(scale=scale, off=off):
                    img = make_frame(true, scale)
                    rec = true + np.array(off)
                    offs, clean = g.fiducial_centroids(img, scale, rec, DIA)
                    self.assertTrue(clean.all())
                    np.testing.assert_allclose(offs, np.tile(-np.array(off), (len(true), 1)), atol=1.0)

    def test_dark_background_is_not_clean(self):
        true = frame_centres()
        for scale in (1.0, 0.5):
            with self.subTest(scale=scale):
                # Dark disc (180) covers the ring at 0.75 diameter around the first fiducial.
                img = make_frame(true, scale, dark_disks=[(180, true[0, 0], true[0, 1], 70)])
                offs, clean = g.fiducial_centroids(img, scale, true, DIA)
                self.assertFalse(clean[0])
                self.assertTrue(clean[-1])

    def test_edge_fiducial_is_nan_and_not_clean(self):
        true = np.vstack([frame_centres(), [[20.0, 300.0]]])
        for scale in (1.0, 0.5):
            with self.subTest(scale=scale):
                img = make_frame(true, scale)
                offs, clean = g.fiducial_centroids(img, scale, true, DIA)
                self.assertFalse(clean[-1])
                self.assertTrue(np.isnan(offs[-1]).all())
                self.assertTrue(clean[:-1].all())


class FiducialDisplacementTests(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        self.xy = rng.uniform(50, 550, size=(20, 2))
        self.um = 0.5

    def test_uniform_translation(self):
        t = np.array([3.0, -4.0])
        off = np.tile(t, (len(self.xy), 1))
        clean = np.ones(len(self.xy), dtype=bool)
        d = g.fiducial_displacement(off, clean, self.xy, self.um)
        self.assertEqual(d["n_clean"], len(self.xy))
        self.assertAlmostEqual(d["global_um"], np.linalg.norm(t) * self.um, places=6)
        self.assertAlmostEqual(d["global_dx_um"], t[0] * self.um, places=6)
        self.assertAlmostEqual(d["global_dy_um"], t[1] * self.um, places=6)
        self.assertAlmostEqual(d["local_p95_um"], 0.0, places=6)
        self.assertAlmostEqual(d["scale_rel"], 0.0, places=6)

    def test_scale_deviation_reported(self):
        centre = self.xy.mean(axis=0)
        off = 0.002 * (self.xy - centre)
        clean = np.ones(len(self.xy), dtype=bool)
        d = g.fiducial_displacement(off, clean, self.xy, self.um)
        self.assertAlmostEqual(d["scale_rel"], 0.002, places=4)

    def test_fewer_than_three_clean_returns_count_only(self):
        clean = np.zeros(len(self.xy), dtype=bool)
        clean[:2] = True
        off = np.zeros((len(self.xy), 2))
        self.assertEqual(g.fiducial_displacement(off, clean, self.xy, self.um), {"n_clean": 2})


class FiducialVisibilityTests(unittest.TestCase):
    def test_frame_present_gives_large_z(self):
        true = frame_centres()
        for scale in (1.0, 0.5):
            with self.subTest(scale=scale):
                img = make_frame(true, scale)
                v = g.fiducial_visibility(img, scale, true, DIA, PITCH)
                self.assertGreater(v["z"], 3)
                self.assertGreater(v["median_true"], v["median_ctrl"])

    def test_flat_image_gives_small_z(self):
        img = np.full((SIZE, SIZE), GLASS, dtype=np.float32)
        v = g.fiducial_visibility(img, 1.0, frame_centres(), DIA, PITCH)
        self.assertLess(v["z"], 3)


def make_he(size=800):
    yy, xx = np.mgrid[0:size, 0:size]
    rgb = np.stack([xx * 255 // size, yy * 255 // size, np.full_like(xx, 128)], axis=-1).astype(np.uint8)
    return Image.fromarray(rgb)


class AuditPngTests(unittest.TestCase):
    BOX = (100, 120, 500, 520)
    D = 30.0

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(1)
        cls.he = make_he()
        cls.xy = np.array([[x, y] for x in np.arange(130, 480, 60.0) for y in np.arange(150, 500, 60.0)])
        cls.xy = cls.xy + rng.uniform(-3, 3, cls.xy.shape)
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def _render(self, name, box, xy):
        path = self.dir / name
        ov.render_crop(self.he, box, xy, self.D).save(path, format="PNG")
        return path

    def test_faithful_render_passes(self):
        png = self._render("ok.png", self.BOX, self.xy)
        a = rc.audit_png(png, self.he.crop(self.BOX), self.BOX, self.xy, self.D)
        self.assertTrue(a["size_ok"])
        self.assertEqual(a["bg_equal"], 1.0)
        self.assertGreaterEqual(a["marks_explained"], 0.99)
        self.assertGreaterEqual(a["marks_recalled"], 0.99)

    def test_shifted_box_breaks_background(self):
        shifted = (self.BOX[0] + 7, self.BOX[1], self.BOX[2] + 7, self.BOX[3])
        png = self._render("shift_box.png", shifted, self.xy)
        a = rc.audit_png(png, self.he.crop(self.BOX), self.BOX, self.xy, self.D)
        self.assertLess(a["bg_equal"], 0.999)

    def test_shifted_xy_breaks_marks(self):
        png = self._render("ok_xy.png", self.BOX, self.xy)
        a = rc.audit_png(png, self.he.crop(self.BOX), self.BOX, self.xy + np.array([10.0, 0.0]), self.D)
        self.assertTrue(a["marks_explained"] < 0.99 or a["marks_recalled"] < 0.99)


def audit(**kw):
    base = dict(size_ok=True, bg_equal=1.0, marks_explained=1.0, marks_recalled=1.0)
    base.update(kw)
    return base


def local(**kw):
    base = dict(evaluable=True, auc=0.95, margin=0.2, shift_pitch=0.1, in_on_mask=0.95)
    base.update(kw)
    return base


class OverlayFlagTests(unittest.TestCase):
    def test_clean_case_has_no_flags(self):
        self.assertEqual(rc.overlay_flags(dict(audit=audit(), local=local())), [])

    def test_background_mismatch(self):
        f = rc.overlay_flags(dict(audit=audit(bg_equal=0.5), local=local()))
        self.assertIn("background_mismatch", f)
        f = rc.overlay_flags(dict(audit=audit(size_ok=False), local=local()))
        self.assertIn("background_mismatch", f)

    def test_marks_mismatch(self):
        f = rc.overlay_flags(dict(audit=audit(marks_explained=0.5), local=local()))
        self.assertIn("marks_mismatch", f)
        f = rc.overlay_flags(dict(audit=audit(marks_recalled=0.5), local=local()))
        self.assertIn("marks_mismatch", f)

    def test_in_tissue_spots_off_mask(self):
        f = rc.overlay_flags(dict(audit=audit(), local=local(in_on_mask=0.5)))
        self.assertEqual(f, ["in_tissue_spots_off_mask"])

    def test_local_contrast_weak(self):
        self.assertIn("local_contrast_weak", rc.overlay_flags(dict(audit=audit(), local=local(auc=0.6))))
        self.assertIn("local_contrast_weak", rc.overlay_flags(dict(audit=audit(), local=local(margin=0.0))))

    def test_local_shift_at_search_edge(self):
        f = rc.overlay_flags(dict(audit=audit(), local=local(shift_pitch=0.5)))
        self.assertEqual(f, ["local_shift_at_search_edge"])

    def test_local_shift_gt_25um(self):
        f = rc.overlay_flags(dict(audit=audit(), local=local(shift_pitch=0.3)))
        self.assertEqual(f, ["local_shift_gt_25um"])

    def test_non_evaluable_skips_local_checks(self):
        f = rc.overlay_flags(dict(audit=audit(), local=dict(evaluable=False, in_on_mask=None)))
        self.assertEqual(f, [])


class CropMetricsTests(unittest.TestCase):
    def setUp(self):
        # Tissue lies left of a wavy edge near x = 400. A straight vertical edge would make y-shifts
        # and vertical flips reproduce the native AUC exactly, so margin > 0 could never hold.
        size = 800
        yy, xx = np.mgrid[0:size, 0:size]

        def edge(y):
            return 400 + 30 * np.sin(np.asarray(y) / 37.0)

        self.dark = np.where(xx < edge(yy), 200.0, 5.0).astype(np.float32)
        rng = np.random.default_rng(3)
        self.xy = np.c_[rng.uniform(300, 500, 300), rng.uniform(200, 400, 300)]
        self.flags = self.xy[:, 0] < edge(self.xy[:, 1])
        self.cov = self.flags.astype(float)

    def test_straddling_box_is_evaluable(self):
        box = (300, 200, 500, 400)
        m = rc.crop_metrics(self.dark, 1.0, box, self.xy, self.flags, [], self.cov, 40.0, 30.0)
        self.assertTrue(self.flags.any() and (~self.flags).any())
        self.assertTrue(m["evaluable"])
        self.assertGreater(m["auc"], 0.9)
        self.assertGreater(m["margin"], 0)

    def test_box_inside_tissue_not_evaluable(self):
        box = (100, 200, 200, 300)
        xy = np.c_[np.linspace(100, 190, 10), np.full(10, 250.0)]
        flags = np.ones(len(xy), dtype=bool)
        m = rc.crop_metrics(self.dark, 1.0, box, xy, flags, [], np.ones(len(xy)), 10.0, 30.0)
        self.assertFalse(m["evaluable"])


def make_results():
    """Three sections of six overlays each. Section 2 has no flags, so only its sentinel is chosen."""
    flag_plan = {
        0: {"S0-a": ["marks_mismatch"], "S0-b": ["local_shift_gt_25um", "in_tissue_spots_off_mask"]},
        1: {"S1-a": ["background_mismatch"]},
        2: {},
    }
    results = []
    for k in range(3):
        ov_map = {}
        for j in range(6):
            code = f"S{k}-{'abcdef'[j]}"
            flags = flag_plan[k].get(code, [])
            ov_map[code] = dict(flags=list(flags), local=dict(evaluable=(j % 2 == 0)))
        results.append(dict(ordinal=k, overlays=ov_map, passed=True, other=1))
    return results


class ReviewSubsetTests(unittest.TestCase):
    def test_selection_properties(self):
        results = make_results()
        pick, reasons = rc.review_subset(results, seed=6)
        flagged = {c for r in results for c, o in r["overlays"].items() if o["flags"]}
        self.assertTrue(flagged <= set(pick))
        self.assertEqual(len(pick), len(set(pick)))
        self.assertEqual(set(reasons), set(pick))
        for k in range(3):
            sec_codes = [c for c in pick if c.startswith(f"S{k}-")]
            unflagged = [c for c in sec_codes if c not in flagged]
            self.assertEqual(len(unflagged), 1, msg=f"section {k}")
            self.assertTrue(reasons[unflagged[0]][0].startswith("sentinel_"))

    def test_deterministic_for_seed(self):
        results = make_results()
        a = rc.review_subset(results, seed=6)
        b = rc.review_subset(results, seed=6)
        self.assertEqual(a[0], b[0])
        self.assertEqual(a[1], b[1])

    def test_public_section_strips_overlays(self):
        r = make_results()[0]
        p = rc.public_section(r)
        self.assertNotIn("overlays", p)
        self.assertEqual(p["other"], 1)
        self.assertEqual(p["overlay_counts"], dict(n=6, flagged=2, evaluable=3))


if __name__ == "__main__":
    unittest.main()
