import unittest

import numpy as np
from numpy.testing import assert_array_equal

from phase2.data import make_batch


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.rows = [
            dict(name="b", row_id="shard:7", img_embed=[-1, 2, 3], spot_gexp=[[5., 0.]]),
            dict(name="a", row_id="shard:0", img_embed=[0, 4, 1], spot_gexp=[2, 1]),
        ]
        self.genes = np.array(["Z", "A"])
        self.donors = {"a": "p", "b": "p"}

    def test_aligned_arrays(self):
        batch = make_batch(self.rows, self.donors, self.genes)
        self.assertEqual(set(batch), {"sample", "patient", "row_id", "genes", "X", "Y"})
        for field, values in dict(sample=["b", "a"], patient=["p", "p"],
                                  row_id=["shard:7", "shard:0"], genes=["Z", "A"]).items():
            self.assertEqual(batch[field].dtype.kind, "U")
            assert_array_equal(batch[field], values)
        for field in ("X", "Y"):
            self.assertEqual(batch[field].dtype, np.float32)
        assert_array_equal(batch["X"], [[-1, 2, 3], [0, 4, 1]])
        assert_array_equal(batch["Y"], [[5, 0], [2, 1]])

    def test_labels_do_not_change_features_or_keys(self):
        base = make_batch(self.rows, self.donors, self.genes)
        changed = [dict(r, spot_gexp=[0, 9], mask=False, gexp=[42], cell_coords=[[0, 0]],
                        gexp_embed=[3], annotation=2, cell_type_ratio=[1]) for r in self.rows]
        other = make_batch(changed, self.donors, self.genes)
        self.assertFalse(np.array_equal(base["Y"], other["Y"]))
        for field in set(base) - {"Y"}:
            assert_array_equal(base[field], other[field])

    def test_keys_survive_reordering_and_duplicate_features(self):
        self.rows[1]["img_embed"] = self.rows[0]["img_embed"]
        batch = make_batch(self.rows[::-1], self.donors, ("Z", "A"))
        assert_array_equal(batch["row_id"], ["shard:0", "shard:7"])
        assert_array_equal(batch["Y"], [[2, 1], [5, 0]])

    def test_missing_fields(self):
        for field in self.rows[0]:
            row = self.rows[0].copy()
            del row[field]
            with self.subTest(field=field), self.assertRaises(ValueError):
                make_batch([row], self.donors, self.genes)
        with self.assertRaises(ValueError):
            make_batch([], self.donors, self.genes)

    def test_donors(self):
        for value in ("", " ", None, np.nan, "Unknown", "NA", " p", 3):
            with self.subTest(value=value), self.assertRaises(ValueError):
                make_batch(self.rows, dict(self.donors, a=value), self.genes)
        with self.assertRaises(ValueError):
            make_batch(self.rows, {"a": "p"}, self.genes)

    def test_panel(self):
        for panel in ("ZA", {"A", "Z"}, [], ["Z"], ["Z", "Z"], ["", "A"],
                      ["Z", 1], self.genes[None, :]):
            with self.subTest(panel=panel), self.assertRaises(ValueError):
                make_batch(self.rows, self.donors, panel)

    def reject(self, field, values):
        for value in values:
            rows = [self.rows[0], dict(self.rows[1], **{field: value})]
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                make_batch(rows, self.donors, self.genes)

    def test_row_keys(self):
        self.reject("row_id", ["shard:7", "x ", "", None, 2, "x\x00"])
        self.reject("name", ["", None, " a", "unmapped"])

    def test_embeddings(self):
        self.reject("img_embed", [[], [1, 2], [[1, 2, 3]], [np.nan, 0, 1], [1, 2, -np.inf],
                                  [1e100, 0, 0], [1j, 2, 0], ["1", "2", "3"]])

    def test_counts(self):
        self.reject("spot_gexp", [[], [[1], [2]], [[[1, 2]]], [[1, 2], [3, 4]], [1],
                                  [-1, 0], [.5, 2], [np.nan, 0], [0, np.inf],
                                  [2**24 + 1, 0], ["0", "1"], [False, True]])
