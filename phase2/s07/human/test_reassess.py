"""Tests for the s07 human-audit reassessment.

    python -B -m unittest phase2.s07.human.test_reassess
"""
from __future__ import annotations

import json
import unittest

import numpy as np
from scipy import stats as st

from phase2.s07.human import reassess as R
from phase2.s07.human import stats as S


class StatsTest(unittest.TestCase):
    def test_clopper_pearson_edges_and_known(self):
        self.assertEqual(S.clopper_pearson(0, 60)[0], 0.0)
        self.assertAlmostEqual(S.clopper_pearson(0, 60)[1], 0.0596, places=3)   # rule of three ~0.05
        lo, hi = S.clopper_pearson(6, 60)
        self.assertAlmostEqual(lo, 0.0376, places=3)
        self.assertAlmostEqual(hi, 0.2051, places=3)

    def test_wilson_contains_point(self):
        lo, hi = S.wilson(14, 60)
        self.assertTrue(lo < 14 / 60 < hi)

    def test_hypergeom_total(self):
        lo, hi = S.hypergeom_total(0, 60, 360)
        self.assertEqual(lo, 0)
        # Two-sided 2.5% tail: K with P(X=0) > 0.025.
        self.assertGreater(st.hypergeom.pmf(0, 360, hi, 60), 0.025)
        self.assertLessEqual(st.hypergeom.pmf(0, 360, hi + 1, 60), 0.025)
        lo, hi = S.hypergeom_total(6, 60, 360)
        self.assertTrue(lo <= 36 <= hi)

    def test_stratified_mean(self):
        out = S.stratified_mean([[1, 0], [0, 0], [1, 1]], 12)
        self.assertAlmostEqual(out["est"], 0.5)
        # Only the first stratum varies: var = (1 - 2/12) * 0.5 / 2 / 9.
        self.assertAlmostEqual(out["se"] ** 2, (1 - 2 / 12) * 0.5 / 2 / 9)

    def test_unknown_bounds(self):
        b = S.unknown_bounds(6, 13, 60)
        self.assertAlmostEqual(b["point_low"], 0.1)
        self.assertAlmostEqual(b["point_high"], 19 / 60)
        self.assertLess(b["ci_low"], b["point_low"])
        self.assertGreater(b["ci_high"], b["point_high"])

    def test_poisson_binomial_equals_binomial(self):
        self.assertAlmostEqual(S.poisson_binomial_tail([0.2] * 10, 3), float(st.binom.sf(2, 10, 0.2)))

    def test_cluster_bootstrap_constant(self):
        lo, hi = S.cluster_bootstrap(np.ones(10), np.arange(10) // 2)
        self.assertEqual((lo, hi), (1.0, 1.0))


def _geo():
    # Two confident tiles: (0,0) with d=(6,0) and (3,0) with d=(1,0); pairs around (50,50).
    return dict(tile_ix=np.array([[0, 0], [3, 0]]), tile_centres=np.array([[50.0, 50.0], [350.0, 50.0]]),
                tile_d=np.array([[6.0, 0.0], [1.0, 0.0]]), tile_mag=np.array([6.0, 1.0]),
                tile_n=np.array([20.0, 30.0]),
                pair_xe=np.array([[50.0, 50.0], [60.0, 50.0], [140.0, 50.0]]),
                pair_d=np.array([[6.0, 0.0], [5.0, 0.0], [1.0, 0.0]]))


class LinkTest(unittest.TestCase):
    def test_own_tile(self):
        f = R.local_fields(_geo(), np.array([20.0, 30.0]))
        self.assertEqual(f["field_source"], "own_tile")
        self.assertEqual(f["field_mag_um"], 6.0)
        self.assertEqual(f["pairs_within_50um"], 2)

    def test_nearest_tile(self):
        f = R.local_fields(_geo(), np.array([250.0, 50.0]))
        self.assertEqual(f["field_source"], "nearest_tile")
        self.assertEqual(f["field_mag_um"], 1.0)
        self.assertAlmostEqual(f["field_tile_dist_um"], 100.0)

    def test_field_block(self):
        rows = [dict(cls="fail", field_mag_um=8.0), dict(cls="pass", field_mag_um=1.0),
                dict(cls="pass", field_mag_um=6.0, human_minus_field_um=1.0, displacement_um=3.0),
                dict(cls="unusable", field_mag_um=7.0), dict(cls="unresolved", field_mag_um=None)]
        b = R.field_gt5_block(rows)
        self.assertEqual(b["fail_pass_table"], dict(fail_field_gt5=1, pass_field_gt5=1,
                                                    fail_field_le5=0, pass_field_le5=1))
        self.assertEqual(b["unusable_table"]["unusable_field_gt5"], 1)
        self.assertEqual(b["unusable_table"]["n_field_le5"], 2)

    def test_leak_detector(self):
        ids = {"ab12cd34", "GSM7990555", "VUILD78"}
        self.assertEqual(R.leaks('{"x": "ok"}', ids), [])
        self.assertEqual(R.leaks('{"x": "VUILD78"}', ids), ["VUILD78"])
        self.assertEqual(R.leaks('{"x": "GSM8505451"}', set()), ["GSM8505451"])

    def test_dx_group(self):
        self.assertEqual(R.dx_group("IPAF"), "other ILD")
        self.assertEqual(R.dx_group("IPF"), "IPF")


@unittest.skipUnless(R.EVENTS.exists() and R.KEY.exists(), "private audit inputs absent")
class RealDataTest(unittest.TestCase):
    """Recomputes in memory; writes nothing."""

    @classmethod
    def setUpClass(cls):
        cls.frame = R.fr.load_frame()
        cls.key = R.s06_score.load_key(R.fr.AUDIT_ROOT, "reduced")
        cls.s06 = R.s06_score.aggregate(R.s06_score.score())
        answers, subs = R.collect_items()
        cls.sel = R.selection_checks(cls.frame, cls.key, list(subs))
        cls.items, geo = R.link_items(cls.frame, cls.key, answers)
        cls.agg = R.aggregate(cls.items, geo, cls.sel, cls.s06)

    def test_selection_integrity(self):
        self.assertTrue(all(self.sel.values()), self.sel)

    def test_classes_match_s06_scorer(self):
        for role in ("random", "repeat", "sentinel"):
            for c in R.CLASSES:
                self.assertEqual(self.agg["classes"][role][c], self.s06["strata"][role]["classes"][c])

    def test_every_random_item_linked(self):
        rnd = [r for r in self.items if r["role"] == "random"]
        self.assertEqual(len(rnd), 60)
        self.assertTrue(all(r["field_source"] != "none" for r in rnd))
        self.assertTrue(all(r["machine"] is not None for r in rnd))

    def test_aggregate_has_no_identifiers(self):
        text = json.dumps(self.agg, default=R.default)
        self.assertEqual(R.leaks(text, R.identifiers(self.items, self.frame)), [])

    def test_saved_aggregate_matches_recompute(self):
        saved = R.RESULTS / "aggregate.json"
        if not saved.exists():
            self.skipTest("run reassess first")
        a = json.loads(saved.read_text(encoding="utf-8"))
        self.assertEqual(a["classes"], json.loads(json.dumps(self.agg["classes"])))
        self.assertEqual(a["links"]["local_field_gt5"]["fail_pass_table"],
                         self.agg["links"]["local_field_gt5"]["fail_pass_table"])


if __name__ == "__main__":
    unittest.main()
