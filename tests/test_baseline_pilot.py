"""Regression: reproduce the exploratory pilot (fractions, alpha 100) from local/data to 2e-5."""
import unittest

from streams.baseline.config import PILOT_ALPHA
from streams.baseline.data import development_slides
from streams.baseline.pilot_check import pilot_reference, run_pilot
from streams.baseline.store import build_store

TOL = 2e-5


class PilotRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.refs = development_slides()
        cls.store = build_store(cls.refs)

    def test_cohort_is_twelve_slides_in_eight_groups(self):
        self.assertEqual(len(self.refs), 12)
        self.assertEqual(len({r.study_id for r in self.refs}), 8)

    def test_pilot_per_slide_values(self):
        res = run_pilot(self.store)
        ref = pilot_reference()
        self.assertEqual(len(ref), 12)
        self.assertEqual(PILOT_ALPHA, 100.0)
        for sid, val in ref.items():
            self.assertLess(abs(res["per_slide"][sid] - val), TOL, sid)

    def test_pilot_headline_numbers(self):
        res = run_pilot(self.store)
        self.assertEqual(res["n_groups"], 7)
        self.assertLess(abs(res["seven_group_mean"] - 0.21862), TOL)
        self.assertLess(abs(res["extra"] - 0.41027), TOL)


if __name__ == "__main__":
    unittest.main()
