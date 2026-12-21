import json, unittest
from pathlib import Path
import numpy as np
from .burden import loss, TILE

class TestBurden(unittest.TestCase):
    def test_loss_geometry(self):
        self.assertAlmostEqual(float(loss(0, 0, TILE)), 0.0)
        self.assertAlmostEqual(float(loss(5, 0, TILE)), 5/54.4)
        self.assertAlmostEqual(float(loss(-5, 5, TILE)), 1-(1-5/54.4)**2)
        self.assertAlmostEqual(float(loss(60, 0, TILE)), 1.0)
        self.assertLess(float(loss(5, 5, 2*TILE)), float(loss(5, 5, TILE)))

    def test_output_has_no_donor_ids(self):
        out = json.loads(Path(__file__).with_name("burden.json").read_text())
        self.assertEqual(len(out["samples"]), 30)
        self.assertTrue(all("donor" not in r for r in out["samples"]))
        self.assertEqual(out["eligibility_donor_counts"]["all_candidates"], {"Control": 8, "IPF": 11})

if __name__ == "__main__":
    unittest.main()
