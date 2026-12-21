"""Synthetic tests for s07 geometry (protocol checks C1-C4 plus conventions). No real data."""
import math
import unittest

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s07.geometry import sens


def synthetic(seed=0, ncols=12, nrows=10, origin=(100.0, 200.0), holes=True):
    rng = np.random.default_rng(seed)
    w, h = ncols * sens.TILE_PX + 37, nrows * sens.TILE_PX + 11
    frac = np.ones(ncols * nrows)
    if holes:
        frac[[0, 5, 17, 60]] = 0.2
    lat = sens.Lattice(origin, w, h, frac)
    ext = np.array([w, h]) * sens.PX_UM
    pooled = np.asarray(origin) + rng.random((200_000, 2)) * ext
    nuclei = np.asarray(origin) + rng.random((8_000, 2)) * ext
    bx = (np.arange(math.ceil(w / sens.BIN_PX)) + 0.5) * sens.BIN_PX * sens.PX_UM
    by = (np.arange(math.ceil(h / sens.BIN_PX)) + 0.5) * sens.BIN_PX * sens.PX_UM
    gx, gy = np.meshgrid(bx, by)
    bins = np.asarray(origin) + np.stack([gx.ravel(), gy.ravel()], axis=1)
    pix = np.full(len(bins), 256.0)
    tissue = pix * (lat.tile(bins) >= 0) * np.where(lat.keep[np.maximum(lat.tile(bins), 0)], 1.0, 0.2)
    s = sens.Sample(lat, pooled, nuclei, bins, tissue, pix, nucpool=pooled[::2], density=0.5,
                    bin_shape=(len(by), len(bx)), img_px=(w, h))
    lo, hi = s.extent()
    shapes = {}
    for seed_ in (1, 2, 3, 4):
        shapes[f"grf100_{seed_}"] = sens.grf_shape(lo, hi, 100, np.random.default_rng(seed_))
        shapes[f"grf400_{seed_}"] = sens.grf_shape(lo, hi, 400, np.random.default_rng(seed_ + 10))
    C = lat.centres()
    tx = np.floor(C[:, 0] / 100).astype(int); ty = np.floor(C[:, 1] / 100).astype(int)
    shapes["s06vote"] = sens.s06_shape(tx, ty, np.sin(tx) * 3, np.cos(ty) * 2, lo, hi)
    shapes["s06nn"] = shapes["s06vote"]
    return s, shapes


class TestGeometry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s, cls.shapes = synthetic()
        cls.perts = sens.perturbations()

    def test_tile_matches_production_lattice(self):
        lat = sens.Lattice((0.0, 0.0), 1000, 700)
        origins = ss.full_tiles(1000, 700, sens.TILE_PX) * sens.PX_UM
        q = origins + 1e-6
        self.assertTrue(np.array_equal(lat.tile(q), np.arange(len(origins))))
        self.assertEqual(lat.tile(np.array([[3 * sens.TILE_UM + 1, 1.0]]))[0], -1)  # partial column

    def test_sign_convention(self):
        lat = sens.Lattice((0.0, 0.0), 1024, 256)
        x = np.array([[sens.TILE_UM - 0.5, 10.0]])
        self.assertEqual(lat.tile(x)[0], 0)
        self.assertEqual(lat.tile(x + np.array([1.0, 0.0]))[0], 1)

    def test_C1_identity(self):
        for p in self.perts:
            if p["m"] == 0:
                out, flip, _, _ = self.s.evaluate(p, self.shapes)
                ones = [i for i, n in enumerate(sens.METRICS) if n not in ("new", "pert_frac", "pert_frac_lat", "pert_frac_latc")]
                self.assertTrue(np.allclose(out[:, ones], 1.0), p)
                self.assertTrue(np.allclose(out[:, sens.METRICS.index("new")], 0.0), p)
                self.assertTrue(np.allclose(out[:, 8], self.s.frac0[self.s.lat.kept]))
                self.assertEqual(flip[1], 0)
                self.assertTrue(np.allclose(out[:, 11], self.s.lat.frac[self.s.lat.kept]))

    def test_C2_axis_analytic(self):
        for p in self.perts:
            if p["family"] in ("axis", "diagonal") and 0 < p["m"] <= 30:
                out, _, _, _ = self.s.evaluate(p, self.shapes)
                ideal = sens.analytic_iou(*p["d"])
                self.assertLess(abs(np.nanmedian(out[:, 0]) - ideal), 0.01, p)
                # uniform pooled points: Jaccard approximates the same ideal
                self.assertLess(abs(np.nanmedian(out[:, 3]) - ideal), 0.02, p)

    def test_C3_calibration(self):
        for p in self.perts:
            if p["kind"] in ("rotation", "scale", "shape") and p["m"] in (2, 10, 30):
                _, _, ach, _ = self.s.evaluate(p, self.shapes)
                self.assertLess(abs(ach - p["m"]) / p["m"], 0.01, p)

    def test_C4_permutation(self):
        p = [q for q in self.perts if q.get("variant") == "permute"][0]
        out, _, _, _ = self.s.evaluate(p, self.shapes)
        self.assertLessEqual(np.nanmean(out[:, 3]), 0.05)

    def test_full_tile_shift_zero(self):
        p = [q for q in self.perts if q.get("variant") == "fulltile"][0]
        out, _, _, _ = self.s.evaluate(p, self.shapes)
        self.assertLess(np.nanmax(out[:, 0]), 0.01)
        self.assertAlmostEqual(sens.analytic_iou(sens.TILE_UM, 0), 0.0)

    def test_monotone_loss(self):
        js = []
        for m in (1, 5, 10, 25):
            p = [q for q in self.perts if q["family"] == "axis" and q["m"] == m and q["variant"] == 0][0]
            js.append(np.nanmean(self.s.evaluate(p, self.shapes)[0][:, 3]))
        self.assertTrue(all(a > b for a, b in zip(js, js[1:])))

    def test_eligibility_flip_out(self):
        # a full-tile shift moves kept tiles onto the low-tissue holes -> some pert_frac < 0.5
        p = [q for q in self.perts if q.get("variant") == "fulltile"][0]
        out, flip_in, _, _ = self.s.evaluate(p, self.shapes)
        self.assertGreater(np.sum(out[:, 8] < 0.5), 0)
        self.assertGreater(flip_in[0], 0)
        self.assertGreater(flip_in[1], 0)
        self.assertGreater(np.sum(out[:, 11] < 0.5), 0)

    def test_A1_exact_affine_inverse(self):
        # large rotation: exact inverse gives mask coverage equal (within sampling) to area IoU-consistent
        # overlap; the inverse maps back exactly
        p = [q for q in self.perts if q.get("variant") == "rot90"][0]
        u = self.s.u_func(p, self.shapes); inv = self.s.inv_func(p, u)
        x = inv(self.s.bins[:1000])
        self.assertTrue(np.allclose(x + u(x), self.s.bins[:1000]))

    def test_A1_fixed_point_residual_small(self):
        p = [q for q in self.perts if q["family"] == "smooth" and q["m"] == 10][0]
        _, _, _, resid = self.s.evaluate(p, self.shapes)
        self.assertLess(resid[0], sens.INV_VALID_UM)

    def test_A2_aliasing_lattice_vs_analytic(self):
        # uniform full-tissue interior tiles: unaliased mask coverage tracks the analytic area overlap
        interior = ~self.s.lat.edge_flags()
        for m in (1, 2, 3, 5):
            p = [q for q in self.perts if q["family"] == "axis" and q["m"] == m and q["variant"] == 0][0]
            out, _, _, _ = self.s.evaluate(p, self.shapes)
            ideal = (sens.TILE_UM - m) / sens.TILE_UM
            self.assertLess(abs(np.nanmedian(out[interior, 9]) - ideal), 0.01, m)

    def test_perturbation_list_frozen(self):
        fam = {}
        for p in self.perts:
            fam[p["family"]] = fam.get(p["family"], 0) + 1
        n = len(sens.MAGS)
        self.assertEqual(fam["axis"], 4 * n)
        self.assertEqual(fam["smooth"], 4 * n)
        self.assertEqual(fam["gross"], 9)
        self.assertEqual(fam["s06_estimated"], 4)


if __name__ == "__main__":
    unittest.main()
