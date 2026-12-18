"""Synthetic tests for streaming panel detection (reference-s02). No network, no real data."""
import gzip
import hashlib
import tempfile
import unittest
from pathlib import Path

import numpy as np

from phase2.feasibility.reference import (allocate_quota, group_detection, low_detection,
                                          mixture_summary, mtx_header, mtx_orientation,
                                          panel_share, parse_sha256sums, sample_mixtures,
                                          sha256_file, stream_mtx)

# 4 genes x 5 cells, dense truth.
DENSE = np.array([[1, 0, 0, 2, 0],
                  [0, 0, 3, 0, 0],
                  [5, 1, 0, 0, 1],
                  [0, 0, 0, 0, 4]], dtype=float)


def write_mtx(path, dense, cells_x_genes=False, gz=False, nnz=None, extra=None, field="integer"):
    m = dense.T if cells_x_genes else dense
    entries = [(i + 1, j + 1, int(v)) for i, j in zip(*np.nonzero(m)) for v in [m[i, j]]]
    entries = entries[::-1]  # file order need not be sorted
    lines = [f"%%MatrixMarket matrix coordinate {field} general", "% synthetic fixture",
             f"{m.shape[0]} {m.shape[1]} {len(entries) if nnz is None else nnz}"]
    lines += [f"{a} {b} {v}" for a, b, v in entries] + (extra or [])
    data = ("\n".join(lines) + "\n").encode()
    if gz:
        with gzip.open(path, "wb") as fh:
            fh.write(data)
    else:
        Path(path).write_bytes(data)


class MtxTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def test_header_and_orientation(self):
        p = self.dir / "m.mtx.gz"
        write_mtx(p, DENSE, gz=True)
        h = mtx_header(p)
        self.assertEqual((h["rows"], h["cols"], h["nnz"], h["field"]), (4, 5, 7, "integer"))
        self.assertEqual(mtx_orientation(h, 4, 5), "genes_x_cells")
        self.assertEqual(mtx_orientation(h, 5, 4), "cells_x_genes")
        with self.assertRaises(ValueError):
            mtx_orientation(h, 4, 4)
        with self.assertRaises(ValueError):
            mtx_orientation(dict(rows=3, cols=3), 3, 3)

    def test_stream_matches_dense_both_orientations(self):
        for cxg in (False, True):
            p = self.dir / f"m{cxg}.mtx.gz"
            write_mtx(p, DENSE, cells_x_genes=cxg, gz=True)
            orient = "cells_x_genes" if cxg else "genes_x_cells"
            res = stream_mtx(p, orient, [3, 0], chunk_rows=3)
            np.testing.assert_array_equal(res["cell_total"], DENSE.sum(axis=0))
            np.testing.assert_array_equal(res["cell_nnz"], (DENSE > 0).sum(axis=0))
            np.testing.assert_array_equal(res["gene_total"], DENSE.sum(axis=1))
            kept = np.zeros((5, 2))
            np.add.at(kept, (res["kept_rows"], res["kept_cols"]), res["kept_vals"])
            np.testing.assert_array_equal(kept, DENSE[[3, 0]].T)  # keep order preserved
            self.assertEqual(res["entries"], 7)
            self.assertEqual(res["noninteger_values"], 0)

    def test_stream_rejects_bad_input(self):
        p = self.dir / "short.mtx"
        write_mtx(p, DENSE, nnz=9)
        with self.assertRaises(ValueError):
            stream_mtx(p, "genes_x_cells", [0])
        p = self.dir / "oob.mtx"
        write_mtx(p, DENSE, nnz=8, extra=["5 1 1"])
        with self.assertRaises(ValueError):
            stream_mtx(p, "genes_x_cells", [0])
        p = self.dir / "neg.mtx"
        write_mtx(p, DENSE, nnz=8, extra=["1 2 -1"])
        with self.assertRaises(ValueError):
            stream_mtx(p, "genes_x_cells", [0])
        p = self.dir / "ok.mtx"
        write_mtx(p, DENSE)
        for keep in ([], [0, 0], [4], ["0"]):
            with self.assertRaises(ValueError):
                stream_mtx(p, "genes_x_cells", keep)
        with self.assertRaises(ValueError):
            stream_mtx(p, "rows", [0])
        bad = self.dir / "bad.mtx"
        bad.write_text("%%MatrixMarket matrix array real general\n2 2\n1\n2\n3\n4\n")
        with self.assertRaises(ValueError):
            mtx_header(bad)

    def test_sha256sums(self):
        p = self.dir / "f.bin"
        p.write_bytes(b"abc")
        digest = hashlib.sha256(b"abc").hexdigest()
        self.assertEqual(sha256_file(p), digest)
        parsed = parse_sha256sums(f"{digest}  dir/f.bin\n{'0' * 64} *g.bin\n")
        self.assertEqual(parsed, {"f.bin": digest, "g.bin": "0" * 64})
        for bad in ("xyz  f.bin", f"{digest}", f"{digest}  f\n{digest}  f"):
            with self.assertRaises(ValueError):
                parse_sha256sums(bad)


class StatsTests(unittest.TestCase):
    def setUp(self):
        self.counts = DENSE.T  # cells x genes
        self.groups = ["A", "A", "B", "B", "A"]
        self.donors = ["d1", "d2", "d3", "d3", "d1"]

    def test_group_detection_and_multiplet_exclusion(self):
        include = [True, True, True, True, False]
        out = group_detection(self.counts, self.groups, self.donors, include)
        a = out["A"]
        self.assertEqual((a["cells"], a["donors"]), (2, 2))
        np.testing.assert_allclose(a["detection"], [0.5, 0.0, 1.0, 0.0])
        np.testing.assert_allclose(a["mean"], [0.5, 0.0, 3.0, 0.0])
        self.assertEqual(a["donor_names"], ["d1", "d2"])
        np.testing.assert_allclose(a["donor_detection"], [[1, 0, 1, 0], [0, 0, 1, 0]])
        np.testing.assert_allclose(out["B"]["detection"], [0.5, 0.5, 0, 0])
        with self.assertRaises(ValueError):
            group_detection(self.counts, self.groups[:4], self.donors, include)
        with self.assertRaises(ValueError):
            group_detection(self.counts, self.groups, self.donors, [1, 1, 1, 1, 0])
        with self.assertRaises(ValueError):
            group_detection(-self.counts, self.groups, self.donors, include)

    def test_panel_share(self):
        out = panel_share([1, 0, 2, 0], [2, 0, 4, 5], ["x", "x", "y", "y"],
                          np.array([True, True, True, False]))
        self.assertEqual(out["x"]["zero_total_cells"], 1)
        self.assertAlmostEqual(out["x"]["pooled_share"], 0.5)
        self.assertEqual(out["x"]["share"]["n"], 1)
        self.assertEqual(out["y"]["cells"], 1)
        with self.assertRaises(ValueError):
            panel_share([3], [2], ["x"], np.array([True]))
        with self.assertRaises(ValueError):
            panel_share([float("nan")], [2], ["x"], np.array([True]))

    def test_low_detection(self):
        self.assertEqual(low_detection(["g1", "g2", "g3"], [0.0, 0.5, 0.009], [0.001, 0.0, 0.0]),
                         ["g1", "g3"])
        with self.assertRaises(ValueError):
            low_detection(["g1"], [0.1, 0.2], [0.1])


class MixtureTests(unittest.TestCase):
    def test_quota(self):
        q = allocate_quota({"a": 0.2668, "b": 0.208, "c": 0.0607, "d": 0.2563, "e": 0.2082}, 100)
        self.assertEqual(sum(q.values()), 100)
        self.assertEqual(q, {"a": 27, "b": 21, "c": 6, "d": 25, "e": 21})
        self.assertEqual(allocate_quota({"b": 1, "a": 1}, 3), {"a": 2, "b": 1})  # tie by name
        for bad in ({}, {"a": -1, "b": 2}, {"a": 0}):
            with self.assertRaises(ValueError):
                allocate_quota(bad, 10)

    def test_random_mixtures_donor_balanced_and_deterministic(self):
        donor_cells = [("dA", np.arange(0, 12)), ("dB", np.arange(12, 20)), ("dC", np.arange(20, 23))]
        m1 = sample_mixtures(donor_cells, 3, 5, seed=0)
        m2 = sample_mixtures(donor_cells, 3, 5, seed=0)
        np.testing.assert_array_equal(m1["members"], m2["members"])
        self.assertEqual(m1["skipped"], [2])  # dC has fewer than 5 cells
        self.assertEqual(np.bincount(m1["donor"]).tolist(), [3, 3])
        for row, d in zip(m1["members"], m1["donor"]):
            self.assertEqual(len(set(row.tolist())), 5)  # no replacement
            self.assertTrue(set(row.tolist()) <= set(donor_cells[d][1].tolist()))
        self.assertFalse(np.array_equal(m1["members"], sample_mixtures(donor_cells, 3, 5, 1)["members"]))
        with self.assertRaises(ValueError):
            sample_mixtures([("d", [0, 0, 1])], 1, 2, 0)
        with self.assertRaises(ValueError):
            sample_mixtures([("d", [0, 1]), ("d", [2, 3])], 1, 2, 0)

    def test_stratified_mixtures(self):
        strata = np.array(["M"] * 6 + ["S"] * 1 + ["M"] * 4)  # donor 1: 6 M + 1 S; donor 2: 4 M
        donor_cells = [("d1", np.arange(0, 7)), ("d2", np.arange(7, 11))]
        out = sample_mixtures(donor_cells, 2, 4, 0, strata=strata, quota={"M": 2, "S": 2})
        self.assertEqual(out["skipped"], [1])  # d2 has no S cells
        self.assertEqual(out["short_strata"], {"M": 0, "S": 1})
        self.assertTrue(out["replaced"].all())
        for row in out["members"]:
            self.assertEqual(sorted(strata[row].tolist()), ["M", "M", "S", "S"])
        with self.assertRaises(ValueError):
            sample_mixtures(donor_cells, 1, 4, 0, strata=strata, quota={"M": 1, "S": 1})

    def test_mixture_summary(self):
        counts = DENSE.T
        members = np.array([[0, 1], [1, 1], [3, 4]])
        lineage = np.array(["L1", "L2", "L1", "L1", "L2"], dtype=object)
        out = mixture_summary(members, counts, lineage)
        np.testing.assert_allclose(out["sums"], [[1, 0, 6, 0], [0, 0, 2, 0], [2, 0, 1, 4]])
        self.assertEqual(out["zero_total"], 0)
        self.assertAlmostEqual(out["lineage_mean"]["L2"], (0.5 + 1.0 + 0.5) / 3)
        self.assertEqual(out["zero_genes"]["max"], 3.0)
        with self.assertRaises(ValueError):
            mixture_summary(np.array([[0, 9]]), counts, lineage)


if __name__ == "__main__":
    unittest.main()
