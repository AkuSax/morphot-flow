"""Unit tests for phase2/s06/visium/geometry.py. Synthetic data only (arrays at most 600x600)."""
import math
import unittest

import numpy as np
from scipy.ndimage import gaussian_filter

from phase2.s06.visium import geometry as g

PITCH = 20.0
W = H = 600


def _inside(xy):
    """Synthetic tissue: an off-centre ellipse (asymmetric, so flips and transposes break it)."""
    xy = np.asarray(xy, dtype=float)
    return ((xy[:, 0] - 200) / 160.0) ** 2 + ((xy[:, 1] - 250) / 110.0) ** 2 <= 1.0


def _visium_grid(rmin, rmax, cmin, cmax, pitch=PITCH, x0=0.0, y0=0.0):
    """Perfect Visium lattice: x = col * pitch / 2, y = row * pitch * sqrt(3) / 2, row + col even."""
    rc, xy = [], []
    for r in range(rmin, rmax + 1):
        for c in range(cmin, cmax + 1):
            if (r + c) % 2 == 0:
                rc.append((r, c))
                xy.append((x0 + c * pitch / 2, y0 + r * pitch * math.sqrt(3) / 2))
    return np.array(rc, dtype=int), np.array(xy, dtype=float)


def _tissue_image():
    """Dark (200) ellipse on glass (10), blurred (sigma 2) and with per-pixel noise (sd 60, seed 7).
    The noise removes the rank-AUC plateau of a perfectly separable fixture, so the best shift is
    unique and recoverable. Same ellipse as _inside()."""
    yy, xx = np.mgrid[0:H, 0:W]
    inside = ((xx - 200) / 160.0) ** 2 + ((yy - 250) / 110.0) ** 2 <= 1.0
    img = gaussian_filter(np.where(inside, 200.0, 10.0), 2.0)
    rng = np.random.default_rng(7)
    return (img + rng.normal(0.0, 60.0, img.shape)).astype(np.float32)


class AucTests(unittest.TestCase):
    def test_perfect_separation(self):
        self.assertEqual(g.auc([1, 1, 0, 0], [4, 3, 2, 1]), 1.0)

    def test_reversed(self):
        self.assertEqual(g.auc([1, 1, 0, 0], [1, 2, 3, 4]), 0.0)

    def test_ties_are_half(self):
        self.assertAlmostEqual(g.auc([1, 1, 0, 0], [5, 5, 5, 5]), 0.5)

    def test_single_class_is_nan(self):
        self.assertTrue(math.isnan(g.auc([1, 1, 1], [1.0, 2.0, 3.0])))
        self.assertTrue(math.isnan(g.auc([0, 0, 0], [1.0, 2.0, 3.0])))


class TransformTests(unittest.TestCase):
    def setUp(self):
        self.xy = np.array([[1.0, 2.0], [3.0, 5.0]])
        self.w, self.h = 10, 8

    def test_shift(self):
        np.testing.assert_allclose(g.shift(self.xy, 2, -1), [[3, 1], [5, 4]])

    def test_scale_about(self):
        np.testing.assert_allclose(g.scale_about(self.xy, 2, np.array([0.0, 0.0])), [[2, 4], [6, 10]])
        # centre (1,2) is a fixed point: (1,2) -> (1,2); (3,5) -> (1,2) + 2*(2,3) = (5,8)
        np.testing.assert_allclose(g.scale_about(self.xy, 2, np.array([1.0, 2.0])), [[1, 2], [5, 8]])

    def test_flip_h(self):
        np.testing.assert_allclose(g.flip_h(self.xy, self.w), [[8, 2], [6, 5]])

    def test_flip_v(self):
        np.testing.assert_allclose(g.flip_v(self.xy, self.h), [[1, 5], [3, 2]])

    def test_rot180(self):
        np.testing.assert_allclose(g.rot180(self.xy, self.w, self.h), [[8, 5], [6, 2]])

    def test_rot180_is_flip_h_then_flip_v(self):
        np.testing.assert_allclose(g.rot180(self.xy, self.w, self.h),
                                   g.flip_v(g.flip_h(self.xy, self.w), self.h))

    def test_transpose(self):
        np.testing.assert_allclose(g.transpose(self.xy), [[2, 1], [5, 3]])

    def test_flips_are_involutions(self):
        np.testing.assert_allclose(g.flip_h(g.flip_h(self.xy, self.w), self.w), self.xy)
        np.testing.assert_allclose(g.flip_v(g.flip_v(self.xy, self.h), self.h), self.xy)
        np.testing.assert_allclose(g.transpose(g.transpose(self.xy)), self.xy)

    def test_input_not_mutated(self):
        before = self.xy.copy()
        g.flip_h(self.xy, self.w)
        g.flip_v(self.xy, self.h)
        np.testing.assert_array_equal(self.xy, before)


class ControlsTests(unittest.TestCase):
    def setUp(self):
        self.xy = np.array([[10.0, 20.0], [30.0, 40.0], [50.0, 10.0]])
        self.ctrl = g.controls(self.xy, 100, 80, 10.0)
        self.by_name = dict(self.ctrl)

    def test_count_and_unique_names(self):
        names = [n for n, _ in self.ctrl]
        self.assertEqual(len(names), 24)
        self.assertEqual(len(set(names)), 24)

    def test_shift_offsets_in_pitch_units(self):
        # pitch 10 px: shift_2 is 20 px, shift_0.5 is 5 px
        np.testing.assert_allclose(self.by_name["shift_2+x"], self.xy + [20, 0])
        np.testing.assert_allclose(self.by_name["shift_2-x"], self.xy + [-20, 0])
        np.testing.assert_allclose(self.by_name["shift_2+y"], self.xy + [0, 20])
        np.testing.assert_allclose(self.by_name["shift_2-y"], self.xy + [0, -20])
        np.testing.assert_allclose(self.by_name["shift_0.5-y"], self.xy + [0, -5])
        np.testing.assert_allclose(self.by_name["shift_5+x"], self.xy + [50, 0])

    def test_scales_about_centroid(self):
        centre = self.xy.mean(axis=0)
        np.testing.assert_allclose(self.by_name["scale_1.1"], g.scale_about(self.xy, 1.1, centre))
        np.testing.assert_allclose(self.by_name["scale_0.9"], g.scale_about(self.xy, 0.9, centre))

    def test_flip_and_transpose_entries(self):
        np.testing.assert_allclose(self.by_name["flip_h"], g.flip_h(self.xy, 100))
        np.testing.assert_allclose(self.by_name["flip_v"], g.flip_v(self.xy, 80))
        np.testing.assert_allclose(self.by_name["rot180"], g.rot180(self.xy, 100, 80))
        np.testing.assert_allclose(self.by_name["transpose"], g.transpose(self.xy))

    def test_is_fine_default(self):
        self.assertTrue(g.is_fine("shift_0.5+x"))
        self.assertTrue(g.is_fine("shift_0.5-y"))
        self.assertTrue(g.is_fine("scale_0.95"))
        self.assertTrue(g.is_fine("scale_1.05"))
        self.assertFalse(g.is_fine("scale_0.9"))
        self.assertFalse(g.is_fine("shift_1+x"))
        self.assertFalse(g.is_fine("shift_2+x"))
        self.assertFalse(g.is_fine("flip_h"))

    def test_is_fine_v2(self):
        self.assertIs(g.FINE_CONTROLS_V2[-1], "shift_1")
        self.assertTrue(g.is_fine("shift_1+x", g.FINE_CONTROLS_V2))
        self.assertTrue(g.is_fine("shift_1-y", g.FINE_CONTROLS_V2))
        self.assertFalse(g.is_fine("shift_2+x", g.FINE_CONTROLS_V2))
        self.assertFalse(g.is_fine("shift_10+x", g.FINE_CONTROLS_V2))
        self.assertTrue(g.is_fine("shift_0.5+x", g.FINE_CONTROLS_V2))


class MismatchTests(unittest.TestCase):
    def test_reindexes_by_rowcol(self):
        own = [(0, 2), (1, 1), (0, 0)]
        other_rc = [(1, 1), (0, 0), (0, 2)]
        other_flags = [True, True, False]
        out = g.mismatch_flags(own, other_flags, other_rc)
        np.testing.assert_array_equal(out, [False, True, True])
        self.assertEqual(out.dtype, bool)


class ControlVerdictTests(unittest.TestCase):
    def test_passes_with_margin(self):
        rows = [dict(name="shift_0.5+x", auc=0.9, kind="fine"),
                dict(name="flip_h", auc=0.5, kind="gross")]
        v = g.control_verdict(0.98, rows)
        self.assertTrue(v["beats_fine"])
        self.assertTrue(v["passed"])
        self.assertEqual(v["worst_gross"], "flip_h")
        self.assertAlmostEqual(v["gross_margin"], 0.48)

    def test_fails_when_not_beating_fine(self):
        rows = [dict(name="shift_0.5+x", auc=0.95, kind="fine"),
                dict(name="flip_h", auc=0.2, kind="gross")]
        v = g.control_verdict(0.9, rows)
        self.assertFalse(v["beats_fine"])
        self.assertFalse(v["passed"])

    def test_fails_on_small_gross_margin(self):
        rows = [dict(name="shift_1+x", auc=0.97, kind="gross")]
        self.assertFalse(g.control_verdict(0.98, rows)["passed"])

    def test_v2_reclassifies_shift_1_as_fine(self):
        rows = [dict(name="shift_1+x", auc=0.97, kind="gross"),
                dict(name="flip_h", auc=0.5, kind="gross")]
        self.assertFalse(g.control_verdict(0.98, rows)["passed"])
        v2 = g.control_verdict(0.98, rows, fine_set=g.FINE_CONTROLS_V2)
        self.assertTrue(v2["beats_fine"])
        self.assertTrue(v2["passed"])


class RegistrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.img = _tissue_image()
        cls.rc, cls.xy = _visium_grid(-8, 8, -12, 12, x0=200.0, y0=250.0)
        cls.flags = _inside(cls.xy)

    def test_fixture_has_both_classes(self):
        self.assertGreater(int(self.flags.sum()), 30)
        self.assertGreater(int((~self.flags).sum()), 30)

    def test_native_auc_beats_controls(self):
        native, rows = g.control_table(self.img, 1.0, self.xy, self.flags, W, H, PITCH)
        self.assertGreater(native, 0.9)
        by = {r["name"]: r for r in rows}
        for name in ("flip_h", "flip_v", "rot180", "transpose", "shift_5+x", "shift_5-y"):
            self.assertGreater(native, by[name]["auc"], name)
        self.assertEqual(by["shift_0.5+x"]["kind"], "fine")
        self.assertEqual(by["flip_h"]["kind"], "gross")

    def test_control_verdict_passes(self):
        native, rows = g.control_table(self.img, 1.0, self.xy, self.flags, W, H, PITCH)
        v2 = g.control_verdict(native, rows, fine_set=g.FINE_CONTROLS_V2)
        self.assertTrue(v2["beats_fine"])
        self.assertTrue(v2["passed"])
        # v1 classifies shift_1 as gross; a one-pitch shift is only ~0.04 AUC below native here,
        # so v1 fails on a correct registration. This is the reason for the v2 amendment.
        self.assertFalse(g.control_verdict(native, rows)["passed"])

    def test_mirrored_flags_fail(self):
        mirrored = _inside(g.flip_h(self.xy, W))
        native, rows = g.control_table(self.img, 1.0, self.xy, mirrored, W, H, PITCH)
        self.assertFalse(g.control_verdict(native, rows)["passed"])

    def test_other_flags_appended_as_gross(self):
        mirrored = _inside(g.flip_h(self.xy, W))
        native, rows = g.control_table(self.img, 1.0, self.xy, self.flags, W, H, PITCH,
                                       other_flags=[("other_section", mirrored)])
        row = [r for r in rows if r["name"] == "other_section"][0]
        self.assertEqual(row["kind"], "gross")
        self.assertAlmostEqual(row["auc"], g.auc(mirrored, g.sample(self.img, self.xy, 1.0)))

    def test_best_shift_recovers_translation(self):
        recorded = g.shift(self.xy, 12.0, -8.0)  # spots displaced by (+12, -8) px
        dx, dy, a, a0 = g.best_shift(self.img, 1.0, recorded, self.flags, 30.0, 2.0)
        self.assertLessEqual(abs(dx - (-12.0)), 2.0)
        self.assertLessEqual(abs(dy - 8.0), 2.0)
        self.assertGreater(a, a0)
        self.assertAlmostEqual(a0, g.auc(self.flags, g.sample(self.img, recorded, 1.0)))

    def test_local_shifts_none_for_empty_class_region(self):
        # In-tissue only at the far left and far right: the middle column of regions has no
        # in-tissue spots and must report None.
        flags = (self.xy[:, 0] < 100) | (self.xy[:, 0] > 300)
        res = g.local_shifts(self.img, 1.0, self.xy, flags, PITCH, grid=(3, 2))
        self.assertEqual(len(res), 6)
        for r in (res[1], res[4]):
            self.assertEqual(r["n_in"], 0)
            self.assertIsNone(r["dx_pitch"])
            self.assertIsNone(r["dy_pitch"])
            self.assertIsNone(r["auc"])

    def test_local_shifts_boundary_regions_near_zero(self):
        # Correct registration: every region with both classes should report ~zero shift.
        # min_class lowered to 3 because this fixture has few out-of-tissue spots per region.
        res = g.local_shifts(self.img, 1.0, self.xy, self.flags, PITCH, grid=(3, 2), min_class=3)
        self.assertEqual(len(res), 6)
        numeric = [r for r in res if r["dx_pitch"] is not None]
        for r in res:
            if r["dx_pitch"] is None:
                self.assertTrue(r["n_in"] < 3 or r["n_out"] < 3)
        self.assertGreater(len(numeric), 0)
        for r in numeric:
            self.assertLessEqual(abs(r["dx_pitch"]), 0.5, r)
            self.assertLessEqual(abs(r["dy_pitch"]), 0.5, r)


class RegionsTests(unittest.TestCase):
    def test_corners_and_range(self):
        xy = np.array([[0, 0], [30, 20], [15, 10], [0, 20], [30, 0]], dtype=float)
        reg = g.regions(xy, grid=(3, 2))
        np.testing.assert_array_equal(reg, [0, 5, 4, 3, 2])
        self.assertTrue(np.all((reg >= 0) & (reg < 6)))


class TissueMaskTests(unittest.TestCase):
    def setUp(self):
        dark = np.full((300, 300), 10.0, dtype=np.float32)
        dark[50:250, 50:250] = 200.0
        dark[130:170, 130:170] = 10.0  # interior hole (glass inside tissue)
        dark[5, 5] = 200.0            # single-pixel speck
        self.dark = dark

    def test_otsu_between_modes(self):
        rng = np.random.default_rng(1)
        vals = np.r_[rng.normal(50, 5, 1000), rng.normal(200, 5, 1000)]
        thr = g.otsu(vals)
        # any threshold in the gap between the modes (50 and 200) is optimal; the exact value
        # depends on histogram binning, so only require it to lie strictly between the modes
        self.assertGreater(thr, 60)
        self.assertLess(thr, 190)

    def test_fill_true_fills_hole(self):
        mask, thr = g.tissue_mask(self.dark, fill=True)
        self.assertTrue(mask[150, 150])
        self.assertTrue(mask[100, 100])

    def test_fill_false_keeps_hole(self):
        mask, _ = g.tissue_mask(self.dark, fill=False)
        self.assertFalse(mask[150, 150])
        self.assertTrue(mask[100, 100])

    def test_speck_removed(self):
        mask, _ = g.tissue_mask(self.dark)
        self.assertFalse(mask[5, 5])
        self.assertTrue(mask[60, 60])


class SpotCoverageTests(unittest.TestCase):
    def test_coverage_inside_outside_edge(self):
        mask = np.zeros((400, 400), dtype=bool)
        mask[:, :200] = True
        xy = np.array([[100.0, 200.0], [300.0, 200.0], [200.0, 200.0]])
        cov = g.spot_coverage(mask, xy, 1.0, 20.0)
        self.assertAlmostEqual(cov[0], 1.0, places=2)
        self.assertAlmostEqual(cov[1], 0.0, places=2)
        self.assertAlmostEqual(cov[2], 0.5, delta=0.05)

    def test_mask_agreement_counts(self):
        cov = np.array([0.05, 1.0, 0.0, 0.95, 0.2])
        flags = np.array([True, True, False, False, False])
        m = g.mask_agreement(cov, flags)
        self.assertAlmostEqual(m["in_on_mask"], 0.5)
        self.assertAlmostEqual(m["out_off_mask"], 2 / 3)
        self.assertEqual(m["in_empty"], 1)
        self.assertEqual(m["out_full"], 1)


class HexBoundaryTests(unittest.TestCase):
    def setUp(self):
        self.rc, _ = _visium_grid(0, 4, 0, 6)

    def test_interior_has_six_neighbours(self):
        nb = g.hex_neighbours(self.rc)
        i = [k for k, rc in enumerate(self.rc) if tuple(rc) == (2, 2)][0]
        got = {tuple(self.rc[j]) for j in nb[i]}
        self.assertEqual(got, {(2, 0), (2, 4), (3, 1), (3, 3), (1, 1), (1, 3)})
        self.assertEqual(len(nb[i]), 6)

    def test_corner_has_fewer(self):
        nb = g.hex_neighbours(self.rc)
        i = [k for k, rc in enumerate(self.rc) if tuple(rc) == (0, 0)][0]
        self.assertEqual({tuple(self.rc[j]) for j in nb[i]}, {(0, 2), (1, 1)})

    def test_boundary_masks(self):
        flags = self.rc[:, 0] <= 2  # rows 0-2 in tissue, rows 3-4 out
        b_in, b_out = g.boundary_masks(self.rc, flags)
        np.testing.assert_array_equal(b_in, self.rc[:, 0] == 2)
        np.testing.assert_array_equal(b_out, self.rc[:, 0] == 3)


class AffineTests(unittest.TestCase):
    def test_fit_and_apply_recover_affine(self):
        rng = np.random.default_rng(2)
        src = rng.uniform(-100, 100, size=(20, 2))
        A_true = np.array([[0.8, -0.2], [0.3, 1.1], [5.0, -3.0]])
        dst = g.apply_affine(A_true, src)
        A, resid = g.fit_affine(src, dst)
        np.testing.assert_allclose(A, A_true, atol=1e-8)
        self.assertLess(resid.max(), 1e-8)
        np.testing.assert_allclose(g.apply_affine(A, src), dst, atol=1e-8)

    def _A(self, L):
        return np.vstack([np.asarray(L, dtype=float).T, [0.0, 0.0]])

    def test_orientation_rotation(self):
        o = g.orientation_from_affine(self._A([[0, -1], [1, 0]]))  # 90 degrees
        self.assertFalse(o["mirrored"])
        self.assertAlmostEqual(o["rotation_deg"], 90.0)
        self.assertAlmostEqual(o["scale"], 1.0)

    def test_orientation_mirror(self):
        o = g.orientation_from_affine(self._A([[1, 0], [0, -1]]))
        self.assertTrue(o["mirrored"])
        self.assertLess(o["det"], 0)
        self.assertAlmostEqual(o["scale"], 1.0)

    def test_orientation_scale(self):
        o = g.orientation_from_affine(self._A([[2, 0], [0, 2]]))
        self.assertAlmostEqual(o["scale"], 2.0)
        self.assertFalse(o["mirrored"])
        self.assertAlmostEqual(o["rotation_deg"], 0.0)


class LatticeTests(unittest.TestCase):
    def setUp(self):
        self.rc, self.xy = _visium_grid(0, 12, 0, 20, pitch=PITCH)

    def test_residual_and_pitch(self):
        out = g.lattice(self.rc, self.xy, spot_dia_px=PITCH * 65 / 100, spot_um=g.SR_SPOT_DIA_UM)
        self.assertLess(out["resid_max_px"], 1e-6)
        self.assertAlmostEqual(out["pitch_px"], PITCH)
        self.assertLess(out["pitch_cv"], 1e-9)
        self.assertAlmostEqual(out["pitch_dia_rel"], 0.0, places=6)

    def test_default_55um_gives_about_018(self):
        out = g.lattice(self.rc, self.xy, spot_dia_px=PITCH * 65 / 100)
        self.assertAlmostEqual(out["pitch_dia_rel"], 0.18, delta=0.01)


class CornerTests(unittest.TestCase):
    def test_quadrant_labels(self):
        fid = np.array([[10, 10], [90, 10], [10, 90], [90, 90], [12, 12], [50, 50]], dtype=float)
        names = ["a", "b", "c", "d", "a", None]
        self.assertEqual(g.corner_quadrants(fid, names, 100, 100),
                         {"a": "TL", "b": "TR", "c": "BL", "d": "BR"})


if __name__ == "__main__":
    unittest.main()
