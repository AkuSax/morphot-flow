"""Unit tests for the independent review checks. Synthetic inputs only; no local data needed.

Run:  .\\run.ps1 python -m unittest streams.review.tests.test_review
"""
import csv
import hashlib
import tempfile
import unittest
from pathlib import Path

import numpy as np

from streams.review import recompute as R


class Primitives(unittest.TestCase):
    def test_ordered_sha256_matches_manual_utf8_newline_rule(self):
        items = ["GENE1", "GENE2", "ÄLPHA"]
        manual = hashlib.sha256("".join(x + "\n" for x in items).encode("utf-8")).hexdigest()
        self.assertEqual(R.ordered_sha256(items), manual)

    def test_constant_gene_scores_zero(self):
        rng = np.random.default_rng(0)
        Y = rng.standard_normal((50, 3))
        P = np.column_stack([Y[:, 0], np.ones(50), Y[:, 2]])
        self.assertAlmostEqual(R.pcc_mean(Y, P), (1.0 + 0.0 + 1.0) / 3, places=10)

    def test_signflip_minimum_p_with_four_groups(self):
        s = R.signflip([0.1, 0.2, 0.3, 0.4])
        self.assertAlmostEqual(s["min_possible_one_sided"], 1 / 16)
        self.assertGreaterEqual(s["p_one_sided"], 1 / 16 - 1e-12)

    def test_bootstrap_is_seeded_and_group_level(self):
        d = [0.01, -0.02, 0.03, 0.0]
        self.assertEqual(R.group_bootstrap(d, seed=5, n=500), R.group_bootstrap(d, seed=5, n=500))
        lo, hi = R.group_bootstrap(d, seed=5, n=500)
        self.assertLessEqual(lo, hi)


class PairedDeltas(unittest.TestCase):
    def test_recomputed_deltas_from_small_score_file(self):
        rows = []
        spec = {"A": ("g1", 0.20, 0.25), "B": ("g1", 0.30, 0.35), "C": ("g2", 0.10, 0.10)}
        for sid, (study, c, e) in spec.items():
            rows.append({"slide_id": sid, "study_id": study, "method": "C", "pcc": c})
            rows.append({"slide_id": sid, "study_id": study, "method": "E", "pcc": e})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "s.csv"
            with path.open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=["slide_id", "study_id", "method", "pcc"])
                w.writeheader()
                w.writerows(rows)
            by, study = R.read_scores(path)
        self.assertEqual(sorted(by), ["C", "E"])
        self.assertEqual(study["C"], "g2")


class AlignmentAdversary(unittest.TestCase):
    """A row-rolled composition block must destroy a real within-slide signal (the check can detect it)."""

    def test_rolled_composition_loses_signal(self):
        rng = np.random.default_rng(3)
        n, p, g = 600, 6, 40
        C = rng.standard_normal((n, p))
        W = rng.standard_normal((p, g))
        Y = C @ W + 0.5 * rng.standard_normal((n, g))
        Ctr = rng.standard_normal((n, p))
        Ytr = Ctr @ W + 0.5 * rng.standard_normal((n, g))
        Cz, Ctrz = R.zscore(C), R.zscore(Ctr)
        beta = np.linalg.solve(Ctrz.T @ Ctrz + 50 * np.eye(p), Ctrz.T @ R.zscore(Ytr))
        good = R.pcc_mean(Y, Cz @ beta)
        rolled = R.pcc_mean(Y, np.roll(Cz, 1, axis=0) @ beta)
        self.assertGreater(good, 0.5)
        self.assertLess(abs(rolled), 0.15)


class PowerArithmetic(unittest.TestCase):
    def test_mde_decreases_with_groups(self):
        from scipy import stats

        def mde(sd, k):
            return (stats.t.ppf(0.975, k - 1) + stats.t.ppf(0.8, k - 1)) * sd / np.sqrt(k)
        self.assertGreater(mde(0.037, 4), mde(0.037, 8))
        self.assertAlmostEqual(mde(0.037, 8), 0.0430, places=3)


if __name__ == "__main__":
    unittest.main()
