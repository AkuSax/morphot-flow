"""Tests for the s06 synthetic challenge (no private data needed except where skipped)."""
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2.s06.challenge import build, cases as C, panels, qc, run, score

OUT = Path("local/phase2/s06/challenge")


def _figure(pts, centre=(115.0, 115.0), crop=None):
    crop = np.full((143, 143, 3), 230, np.uint8) if crop is None else crop
    return panels.interiors(panels.figure(crop, pts, centre, 0.2125))


class Renderer(unittest.TestCase):
    def test_matches_b1_renderer_pixel_for_pixel(self):
        from PIL import Image
        from phase2.b1 import overlays
        rng = np.random.default_rng(0)
        crop = rng.integers(0, 255, (143, 143, 3), dtype=np.uint8)
        pts = rng.uniform(100, 130, (150, 2))
        a = panels.figure(crop, pts, (115.0, 115.0), 0.2125)
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.png")
            overlays.render(p, crop, pts, (115.0, 115.0), 0.2125)
            b = np.asarray(Image.open(p).convert("RGB"))
        self.assertTrue(np.array_equal(a, b))

    def test_interiors_equal_square_and_scale(self):
        L, R, upp = _figure(np.array([[115.0, 115.0]]))
        self.assertEqual(L.shape, R.shape)
        self.assertEqual(L.shape[0], L.shape[1])
        self.assertAlmostEqual(upp * (panels.geometry()["boxes"][0][1] - panels.geometry()["boxes"][0][0]), 30.0)

    def test_dot_lands_at_its_um_position(self):
        # one dot at window µm (20, 8) -> right-panel dark pixel centroid at the same µm
        L, R, upp = _figure(np.array([[115.0 + 5, 115.0 - 7]]))
        rr, cc = np.nonzero(R.min(2) < 100)
        x, y = panels.pixel_to_um(cc.mean(), rr.mean(), panel=1)
        self.assertAlmostEqual(x, 20.0, delta=0.1)
        self.assertAlmostEqual(y, 8.0, delta=0.1)

    def test_shift_sign_and_scale(self):
        rng = np.random.default_rng(1)
        pts = rng.uniform(100, 130, (300, 2))
        _, R0, upp = _figure(pts)
        d = np.array([3.0, -2.0])
        q = pts + d
        q = q[(np.abs(q - 115) <= 15).all(1)]
        _, R1, _ = _figure(q)
        dx, dy = qc.shift_um(R0, R1, upp)
        self.assertAlmostEqual(dx, 3.0, delta=0.3)
        self.assertAlmostEqual(dy, -2.0, delta=0.3)


class Transforms(unittest.TestCase):
    w = np.array([100.0, 200.0])

    def test_translate_truth(self):
        d_c, dm = C.truth("translate", dict(d=[3, -4]), [101, 199], self.w)
        np.testing.assert_allclose(d_c, [3, -4])
        self.assertAlmostEqual(dm, 5.0)

    def test_rotation_scale_flip_transpose(self):
        self.assertAlmostEqual(np.hypot(*C.truth("rotate", dict(deg=90), self.w, self.w)[0]), 0, places=9)
        self.assertAlmostEqual(C.truth("rotate", dict(deg=180), self.w, self.w)[1], 2 * 15 * np.sqrt(2), places=6)
        self.assertAlmostEqual(C.truth("scale", dict(s=1.5), self.w, self.w)[1], 0.5 * 15 * np.sqrt(2), places=6)
        self.assertAlmostEqual(C.truth("flip_x", {}, self.w, self.w)[1], 30, places=6)
        np.testing.assert_allclose(C.truth("flip_x", {}, self.w + [2, 1], self.w)[0], [-4, 0])
        np.testing.assert_allclose(C.apply("transpose", {}, [[103, 201]], self.w), [[101, 203]])

    def test_warp_bounded(self):
        p = dict(amp=2.0, wavelength=25.0, phase=[0.3, 1.1])
        self.assertLessEqual(C.truth("warp", p, self.w, self.w)[1], 2 * np.sqrt(2) + 1e-9)

    def test_vectors(self):
        for m in C.MAGNITUDES:
            for dname in C.DIRECTIONS:
                self.assertAlmostEqual(np.hypot(*C.vector(m, dname)), m)

    def test_render_offset_range(self):
        r = np.array([C.render_offset(w, 0.2125) for w in np.random.default_rng(2).uniform(100, 5000, (500, 2))])
        self.assertTrue((r <= -0.0874).all() and (r >= -0.3001).all())

    def test_degradations_keep_shape(self):
        img = np.random.default_rng(3).integers(0, 255, (143, 143, 3), dtype=np.uint8)
        for name in C.STAINS + tuple(a for a in C.ARTIFACTS if a != "spatial_noise"):
            out = C.degrade(img, name, np.random.default_rng(0))
            self.assertEqual(out.shape, img.shape, name)
            self.assertEqual(out.dtype, np.uint8, name)


class Classes(unittest.TestCase):
    def test_classify(self):
        base = dict(category="translation", truth_max_um=2.0)
        self.assertEqual(build.classify(base), "acceptable_clean")
        self.assertEqual(build.classify(dict(base, degrade=dict(name="blur"))), "acceptable_degraded")
        self.assertEqual(build.classify(dict(base, truth_max_um=5.0)), "borderline")
        self.assertEqual(build.classify(dict(base, truth_max_um=8.0)), "incorrect_clear")
        self.assertEqual(build.classify(dict(category="mismatch_cross_aligned", truth_max_um=np.nan)), "incorrect_clear")
        self.assertEqual(build.classify(dict(category="empty_window", truth_max_um=0.0)), "no_signal")


def _toy_key():
    cs = []
    for smp, sl in (("s1", "A"), ("s2", "B")):
        for k in range(4):
            z = f"{smp}z{k}"
            cs.append(dict(code=z, sample=smp, slide=sl, category="zero", kind="identity", params={}, ref=None,
                           truth_dxdy_um=[0, 0], render_offset_um=[0, 0], truth_max_um=0, **{"class": "acceptable_clean"}))
            for m, cat in ((2, "translation"), (10, "translation"), (3, "legacy_translation"), (8, "legacy_translation"),
                           (15, "translation"), (3, "translation"), (8, "translation")):
                d = [m, 0.0]
                cls = "acceptable_clean" if m <= 3 else ("incorrect_clear" if m >= 8 else "borderline")
                cs.append(dict(code=f"{smp}{k}{cat}{m}", sample=smp, slide=sl, category=cat, kind="translate",
                               params=dict(d=d, magnitude=m, direction="+x"), ref=z, truth_dxdy_um=d,
                               render_offset_um=[0, 0], truth_max_um=m, **{"class": cls}))
            cs.append(dict(code=f"{smp}e{k}", sample=smp, slide=sl, category="empty_window", kind="identity", params={},
                           ref=None, truth_dxdy_um=[0, 0], render_offset_um=[0, 0], truth_max_um=0, **{"class": "no_signal"}))
    return dict(cases=cs)


class Scoring(unittest.TestCase):
    def test_oracle_passes_and_center_fails(self):
        key = _toy_key()
        oracle = {}
        for c in key["cases"]:
            if c["class"] == "no_signal":
                oracle[c["code"]] = [0, 0, 0.0]
            else:
                oracle[c["code"]] = [c["truth_dxdy_um"][0], c["truth_dxdy_um"][1], 0.9]
        r = score.score("oracle", key, oracle)
        self.assertEqual(r["verdict"], "PASS", r["failed"])
        self.assertEqual(r["stats"]["p1_median"], 0.0)
        center = {c["code"]: [0, 0, 1.0] for c in key["cases"]}
        r = score.score("center", key, center)
        self.assertIn("P2", r["failed"])
        self.assertEqual(r["stats"]["far"], 1.0)

    def test_abstention_rules(self):
        self.assertEqual(score.decide([1, 1, 0.19])[0], "abstain")
        self.assertEqual(score.decide([1, 1, 0.2])[0], "accept")
        self.assertEqual(score.decide([4, 4, 0.9])[0], "reject")
        self.assertEqual(score.decide([float("nan"), 0, 0.9])[0], "abstain")
        self.assertEqual(score.decide([None, None, None, "ValueError"])[0], "abstain")

    def test_criteria_frozen(self):
        self.assertTrue(score.frozen_hash())


class Baselines(unittest.TestCase):
    def test_centroid_leak_reads_the_dot(self):
        L, R, upp = _figure(np.array([[115.0 + 4, 115.0 + 3]] * 20) + np.random.default_rng(0).normal(0, 0.5, (20, 2)))
        dx, dy, cf = run.centroid_leak(L, R, upp)
        self.assertAlmostEqual(dx, 4.0, delta=0.6)
        self.assertAlmostEqual(dy, 3.0, delta=0.6)


@unittest.skipUnless((OUT / "blinded" / "manifest.json").exists(), "challenge not built")
class Blinding(unittest.TestCase):
    def test_blinded_files_carry_no_truth(self):
        man = json.loads((OUT / "blinded" / "manifest.json").read_text())
        self.assertEqual(set(man), {"um_per_pixel", "n_cases", "panel_shape", "shards", "note"})
        with np.load(OUT / "blinded" / man["shards"][0]["file"]) as d:
            self.assertEqual(set(d.files), {"codes", "left", "right"})
            self.assertEqual(d["left"].shape, d["right"].shape)
            self.assertEqual(d["left"].dtype, np.uint8)


if __name__ == "__main__":
    unittest.main()
