"""Synthetic, deterministic tests for reconstruction utilities. No network."""
import json
import unittest

import numpy as np

from phase2.data import make_batch
from phase2.feasibility import reconstruction as rc


def _rotation(deg, tx, ty, scale=1.0):
    t = np.deg2rad(deg)
    return np.array([[scale * np.cos(t), -scale * np.sin(t), tx],
                     [scale * np.sin(t), scale * np.cos(t), ty]])


class AffineTests(unittest.TestCase):
    def setUp(self):
        self.pts = np.random.default_rng(0).uniform(0, 3000, size=(50, 2))

    def test_known_transform_recovers_points(self):
        m = _rotation(12.5, 100.0, -40.0, 0.98)
        moved = rc.apply_affine(self.pts, m)
        m3 = np.vstack([m, [0, 0, 1]])
        back = rc.apply_affine(moved, np.linalg.inv(m3))
        np.testing.assert_allclose(back, self.pts, atol=1e-9)
        np.testing.assert_allclose(rc.apply_affine(self.pts, m3), moved)

    def test_pixel_scale_matrix(self):
        m = rc.pixel_to_um(rc.XENIUM_PIXEL_UM, 10.0, 20.0)
        np.testing.assert_allclose(rc.apply_affine([[0, 0], [14301, 12477]], m),
                                   [[10.0, 20.0], [10 + 14301 * 0.2125, 20 + 12477 * 0.2125]])

    def test_alignment_passes_within_tolerance(self):
        m = _rotation(3, 5, 7)
        noise = np.random.default_rng(1).normal(0, 0.5, size=self.pts.shape)
        rep = rc.check_alignment(self.pts, rc.apply_affine(self.pts, m) + noise, m, 5.0)
        self.assertTrue(rep["passed"])
        self.assertEqual(rep["n_exceeding"], 0)
        json.dumps(rep)

    def test_misregistration_beyond_tolerance_fails(self):
        m = _rotation(3, 5, 7)
        target = rc.apply_affine(self.pts, m) + [12.0, 0.0]  # 12 um shift
        rep = rc.check_alignment(self.pts, target, m, 5.0)
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["n_exceeding"], len(self.pts))
        self.assertAlmostEqual(rep["max_um"], 12.0, places=9)

    def test_rejects_bad_inputs(self):
        with self.assertRaises(ValueError):
            rc.apply_affine(self.pts, np.eye(2))
        with self.assertRaises(ValueError):
            rc.apply_affine(self.pts, [[1, 0, 0], [0, 1, 0], [0.1, 0, 1]])  # projective
        with self.assertRaises(ValueError):
            rc.apply_affine([[np.nan, 0]], np.eye(3))
        with self.assertRaises(ValueError):
            rc.check_alignment(self.pts, self.pts[:-1], np.eye(3), 1.0)
        with self.assertRaises(ValueError):
            rc.check_alignment(self.pts, self.pts, np.eye(3), 0)


class PatchTests(unittest.TestCase):
    size = 50.0

    def grid(self, nx=3, ny=2, x0=10.0, y0=-20.0):
        return np.array([[x0 + i * self.size, y0 + j * self.size]
                         for j in range(ny) for i in range(nx)])

    def test_boundary_cells_assigned_once(self):
        o = self.grid()
        xy = np.array([[10.0, -20.0],    # patch 0 origin corner
                       [60.0, -20.0],    # shared x edge -> right patch (1)
                       [60.0, 30.0],     # shared corner -> lower-right (4)
                       [160.0, 0.0],     # right outer edge -> outside
                       [9.999, 0.0],     # left of grid -> outside
                       [159.999, 79.999]])  # inside last patch (5)
        rep = rc.aggregate_patches(xy, np.ones((len(xy), 1), int), o, self.size)
        np.testing.assert_array_equal(rep["assignment"], [0, 1, 4, -1, -1, 5])
        self.assertEqual(rep["n_unassigned"], 2)
        self.assertIn("half-open", rep["boundary_rule"])

    def test_patch_sums_equal_cell_sums(self):
        rng = np.random.default_rng(2)
        o = self.grid(4, 4)
        xy = rng.uniform(10, 10 + 4 * self.size, size=(500, 2)) - [0, 30]
        xy[:40] = o[rng.integers(0, len(o), 40)]  # many exactly on edges
        counts = rng.integers(0, 20, size=(500, 7))
        rep = rc.aggregate_patches(xy, counts, o, self.size)
        inside = rep["assignment"] >= 0
        self.assertEqual(rep["counts"].dtype, np.int64)
        np.testing.assert_array_equal(rep["counts"].sum(0), counts[inside].sum(0))
        self.assertEqual(int(inside.sum()) + rep["n_unassigned"], 500)
        again = rc.aggregate_patches(xy, counts, o, self.size)
        np.testing.assert_array_equal(again["counts"], rep["counts"])

    def test_sparse_and_shuffled_patch_order_preserved(self):
        o = self.grid(3, 3)[[8, 0, 4]]  # drop background tiles, shuffled order
        rep = rc.aggregate_patches([[11, -19], [150, 81], [61, 31]], [[1], [2], [3]], o, self.size)
        np.testing.assert_array_equal(rep["assignment"], [1, 0, 2])
        np.testing.assert_array_equal(rep["counts"][:, 0], [2, 1, 3])

    def test_transcripts_match_one_hot_cells(self):
        rng = np.random.default_rng(3)
        o = self.grid(3, 3)
        xy = rng.uniform(0, 170, size=(300, 2)) - [0, 20]
        gene = rng.integers(0, 5, 300)
        a = rc.aggregate_transcripts(xy, gene, 5, o, self.size)
        b = rc.aggregate_patches(xy, np.eye(5, dtype=int)[gene], o, self.size)
        np.testing.assert_array_equal(a["counts"], b["counts"])
        with self.assertRaises(ValueError):
            rc.aggregate_transcripts(xy, gene, 4, o, self.size)

    def test_rejects_overlap_duplicates_and_bad_counts(self):
        with self.assertRaises(ValueError):  # stride 25 < size 50 overlaps
            rc.assign_patches([[0, 0]], [[0, 0], [25, 0]], self.size)
        with self.assertRaises(ValueError):
            rc.assign_patches([[0, 0]], [[0, 0], [0, 0]], self.size)
        with self.assertRaises(ValueError):
            rc.aggregate_patches([[0, 0]], [[1.5]], [[0, 0]], self.size)
        with self.assertRaises(ValueError):
            rc.aggregate_patches([[0, 0]], [[-1]], [[0, 0]], self.size)
        with self.assertRaises(ValueError):
            rc.aggregate_patches([[0, 0], [1, 1]], [[1]], [[0, 0]], self.size)


class IdentifierTests(unittest.TestCase):
    panel = ["GENE_C", "GENE_A", "GENE_B"]

    def test_panel_order_preserved_and_hashed(self):
        rep = rc.check_features(self.panel, 3, sorted(self.panel))
        self.assertTrue(rep["passed"])
        self.assertEqual((rep["first"], rep["last"]), ("GENE_C", "GENE_B"))
        self.assertFalse(rep["same_order_as_reference"])
        self.assertNotEqual(rep["sha256"], rc.check_features(sorted(self.panel), 3)["sha256"])
        self.assertEqual(rep["sha256_sorted"], rc.check_features(sorted(self.panel), 3)["sha256_sorted"])
        json.dumps(rep)

    def test_panel_problems(self):
        self.assertFalse(rc.check_features(self.panel, 4)["passed"])
        self.assertFalse(rc.check_features(self.panel + ["GENE_A"], 4)["passed"])
        self.assertFalse(rc.check_features(self.panel + ["gene_a"], 4)["passed"])
        self.assertFalse(rc.check_features(self.panel + ["NegControlProbe_1"], 4)["passed"])
        self.assertFalse(rc.check_features(self.panel, 3, ["GENE_A", "GENE_B", "GENE_D"])["passed"])
        for bad in (["GENE_A "], [], "GENE_A", [1]):
            with self.assertRaises(ValueError):
                rc.check_features(bad, 1)

    def test_samples_complete(self):
        m = {"S1": "D1", "S2": "D1", "S3": "D2"}
        rep = rc.check_samples(m, ["S1", "S2", "S3"])
        self.assertTrue(rep["passed"])
        self.assertEqual(rep["n_donors"], 2)
        self.assertEqual(rep["samples_per_donor"], {"1": 1, "2": 1})

    def test_missing_or_duplicate_samples_rejected(self):
        self.assertFalse(rc.check_samples({"S1": "D1"}, ["S1", "S2"])["passed"])
        self.assertFalse(rc.check_samples({"S1": "D1", "S9": "D9"}, ["S1"])["passed"])
        self.assertFalse(rc.check_samples([("S1", "D1"), ("S1", "D1")], ["S1"])["passed"])
        rep = rc.check_samples([("S1", "D1"), ("S1", "D2")], ["S1"])
        self.assertEqual(rep["conflicting"], ["S1"])
        self.assertFalse(rc.check_samples({"S1": "D1"}, ["S1", "S1"])["passed"])
        self.assertFalse(rc.check_samples({"S1": "NA"}, ["S1"])["passed"])
        with self.assertRaises(ValueError):
            rc.check_samples({" S1": "D1"}, ["S1"])


class RowTests(unittest.TestCase):
    def test_round_trip_through_make_batch(self):
        rng = np.random.default_rng(4)
        genes = ["GENE_C", "GENE_A", "GENE_B"]
        origins_px = np.array([[0, 0], [256, 0], [0, 256]])
        ids = rc.patch_row_ids("SYN1", origins_px, 256)
        emb = rng.normal(size=(3, 8))
        counts = rc.aggregate_patches(rng.uniform(0, 108.8, (40, 2)), rng.integers(0, 5, (40, 3)),
                                      origins_px * rc.XENIUM_PIXEL_UM, 256 * rc.XENIUM_PIXEL_UM)["counts"]
        rows = rc.to_rows("SYN1", ids, emb, counts)
        batch = make_batch(rows, {"SYN1": "DONOR_A"}, genes)
        self.assertEqual(batch["row_id"].tolist(), ids)
        self.assertEqual(batch["genes"].tolist(), genes)
        self.assertEqual(set(batch["patient"].tolist()), {"DONOR_A"})
        np.testing.assert_array_equal(batch["Y"], counts.astype(np.float32))
        np.testing.assert_allclose(batch["X"], emb.astype(np.float32))

    def test_to_rows_rejects(self):
        e, c = np.zeros((2, 4)), np.zeros((2, 3), int)
        for args in (("S", ["a", "a"], e, c), ("S", ["a"], e, c), ("S", ["a", "b"], e, c - 1),
                     ("S ", ["a", "b"], e, c), ("S", ["a", "b"], e + np.inf, c),
                     ("S", ["a", "b"], e, c + 0.5)):
            with self.assertRaises(ValueError):
                rc.to_rows(*args)
        with self.assertRaises(ValueError):
            rc.patch_row_ids("S", np.array([[0, 0], [0, 0]]), 10)


if __name__ == "__main__":
    unittest.main()
