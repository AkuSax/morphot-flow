"""Deterministic synthetic fixtures for patient selection and evaluation."""

import unittest

import numpy as np

from phase2.design import draw, score


class DrawTests(unittest.TestCase):
    def setUp(self):
        self.ids = np.array(list("abcdefghijkl"))
        self.groups = dict(zip(self.ids, "HHHHHHFFFFFF"))
        self.heldout = ["b", "k"]

    def pick(self, k, seed=3):
        return draw(self.ids, self.groups, self.heldout, k, seed)

    def test_nested_budgets(self):
        eligible = set(self.ids) - set(self.heldout)
        for seed in range(20):
            prev = set()
            for k in [0, 1, 2, 4, 8, "all"]:
                selected = self.pick(k, seed)
                self.assertEqual(selected, tuple(sorted(set(selected))))
                self.assertEqual(len(selected), len(eligible) if k == "all" else k)
                self.assertTrue(prev <= set(selected) <= eligible)
                if len(selected) >= 2:
                    self.assertEqual({self.groups[x] for x in selected}, {"H", "F"})
                prev = set(selected)

    def test_method_reuse_and_input_order(self):
        for k in [0, 1, 2, 4, 8, "all"]:
            expected = self.pick(k)
            self.assertEqual(expected, self.pick(k))
            self.assertEqual(expected, draw(self.ids[::-1], self.groups,
                                            self.heldout[::-1], k, 3))

    def test_distinct_draws_and_both_single_patient_groups(self):
        for k in [1, 2, 4, 8]:
            masks = {self.pick(k, seed) for seed in range(100)}
            self.assertGreaterEqual(len(masks), 5)
        self.assertEqual({self.groups[self.pick(1, seed)[0]] for seed in range(100)},
                         {"H", "F"})

    def test_unbalanced_and_exhausted_pools(self):
        ids = list("abcde")
        groups = dict(zip(ids, "HHHHF"))
        for k in [2, 3, 4, 5]:
            self.assertIn("e", draw(ids, groups, [], k, 2))
        self.assertEqual(draw(ids, groups, ["e"], np.int64(4), 2), tuple("abcd"))
        self.assertEqual(draw(ids, groups, ids, "all", 2), ())
        self.assertEqual(draw(ids, groups, ids, 0, 2), ())

    def test_invalid_budget_or_seed(self):
        for k in [-1, 11, True, 1.0, "2", None, [1], np.nan, np.inf]:
            with self.subTest(k=k), self.assertRaises(ValueError):
                self.pick(k)
        for seed in [-1, None, True, 1.0, np.inf]:
            with self.subTest(seed=seed), self.assertRaises(ValueError):
                self.pick(2, seed)

    def test_invalid_patient_data(self):
        for ids, groups, excluded in [
            (["a", "a"], self.groups, []),
            (self.ids, self.groups, ["b", "b"]),
            (self.ids, self.groups, ["z"]),
            (self.ids, {}, []),
            (["a"], {}, ["a"]),
            (["a"], {"a": np.nan}, []),
            (["a"], {"a": " "}, []),
            (["a", None], self.groups, []),
            ([["a"]], self.groups, []),
            (self.ids, self.groups, "b"),
        ]:
            with self.subTest(ids=ids, excluded=excluded), self.assertRaises(ValueError):
                draw(ids, groups, excluded, 0, 1)


class ScoreTests(unittest.TestCase):
    def test_exact_prediction(self):
        y = np.array([[1, 4], [2, 8], [3, 3]], dtype=np.float32)
        result = score(["p"] * 3, ["s"] * 3, y, y)["p"]
        self.assertAlmostEqual(result["pcc"], 1)
        self.assertEqual(result["mse"], 0)
        self.assertEqual(result["n_degenerate"], 0)

    def test_unequal_samples_interleaved_patients_and_row_permutation(self):
        patients = np.array(list("ppppppqq"))
        samples = np.array(list("aabbbbcc"))
        y = np.array([[0, 0], [2, 0], [0, 0], [1, 1], [2, 2], [3, 3], [0, 1], [1, 0]])
        p = y.copy()
        p[:2] = [[2, 2], [0, 2]]
        p[-2:] = 0
        for idx in [np.arange(8), np.array([1, 4, 6, 3, 7, 5, 0, 2])]:
            result = score(patients[idx], samples[idx], y[idx], p[idx])
            self.assertEqual(set(result), {"p", "q"})
            # Sample a has one defined PCC of -1. Sample b has two of +1.
            self.assertAlmostEqual(result["p"]["pcc"], 0)
            self.assertEqual(result["p"]["mse"], 2)
            self.assertEqual(result["p"]["n_degenerate"], 1)
            self.assertEqual(result["q"], {"pcc": 0.0, "mse": 0.5, "n_degenerate": 2})

    def test_between_sample_offsets_hide_reversal(self):
        y = np.array([0, 1, 2, 100, 101, 102])
        p = np.array([2, 1, 0, 102, 101, 100])
        self.assertGreater(np.corrcoef(y, p)[0, 1], 0.99)
        result = score(["p"] * 6, list("aaabbb"), y[:, None], p[:, None])
        self.assertAlmostEqual(result["p"]["pcc"], -1)

    def test_pcc_preserves_small_differences_on_large_offset(self):
        p = np.arange(3, dtype=np.float64)[:, None]
        result = score(["p"] * 3, ["a"] * 3, p + 5e15, p)
        self.assertAlmostEqual(result["p"]["pcc"], 1)

    def test_constant_truth_and_predictions_count_once(self):
        y = [[1, 1, 2, 3], [2, 2, 2, 3], [3, 3, 2, 3]]
        p = [[1, 0, 2, 4], [2, 0, 2, 5], [3, 0, 2, 6]]
        result = score(["p"] * 3, ["s"] * 3, y, p)["p"]
        self.assertAlmostEqual(result["pcc"], 0.5)
        self.assertEqual(result["n_degenerate"], 3)
        self.assertAlmostEqual(result["mse"], 28 / 12)

    def test_undefined_samples_retain_mse(self):
        result = score(list("pppqq"), list("aabcc"),
                       [[0], [1], [3], [1], [1]], [[0], [1], [1], [1], [3]])
        self.assertAlmostEqual(result["p"]["pcc"], 1)
        self.assertEqual(result["p"]["mse"], 2)
        self.assertEqual(result["p"]["n_degenerate"], 1)
        self.assertEqual(result["q"], {"pcc": None, "mse": 2.0, "n_degenerate": 1})

    def test_missing_observations(self):
        for missing in [np.nan, np.inf, -np.inf, None]:
            for y, p in [([[missing]], [[1]]), ([[1]], [[missing]])]:
                with self.subTest(y=y, p=p), self.assertRaises(ValueError):
                    score(["p"], ["s"], y, p)
        with self.assertRaises(ValueError):
            score([], [], np.empty((0, 1)), np.empty((0, 1)))

    def test_invalid_shapes_and_ids(self):
        for args in [
            (["p"], [], [[1]], [[1]]),
            (["p"], ["s"], [[1], [2]], [[1]]),
            (["p"], ["s"], [[1, 2]], [[1]]),
            (["p"], ["s"], [1], [1]),
            (["p"], ["s"], [[]], [[]]),
            ([["p"]], ["s"], [[1]], [[1]]),
            (["p"], [None], [[1]], [[1]]),
            (["p"], [""], [[1]], [[1]]),
            (["p", "q"], ["s", "s"], [[1], [2]], [[1], [2]]),
        ]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                score(*args)


if __name__ == "__main__":
    unittest.main()
