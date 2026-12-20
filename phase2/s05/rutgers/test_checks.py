"""Regression tests for the Rutgers GSE248082 record-level checks (s05).

Needs the local GEO cache and the scratch barcode lists written by
checks.py --fetch. Asserts only aggregate or ordinal-level facts.
"""
import unittest

from phase2.s05.rutgers.checks import build


class RutgersRecordChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        (cls.rows, cls.decisions, cls.same_capture, cls.same_data,
         cls.retained, cls.groups, _, _) = build(fetch=False)

    def test_batches_and_release(self):
        batches = {o: r["batch"] for o, r in self.rows.items()}
        self.assertEqual(sum(b == "A" for b in batches.values()), 9)
        self.assertEqual(sum(b == "B" for b in batches.values()), 8)
        self.assertEqual({r["released"] for r in self.rows.values()}, {"Public on Nov 22 2024"})

    def test_same_capture_groups(self):
        self.assertEqual(self.same_capture, [[5, 15], [7, 16]])
        self.assertTrue(self.same_data[(7, 16)]["barcodes_identical"])
        self.assertTrue(self.same_data[(7, 16)]["matrix_bytes_identical"])
        self.assertFalse(self.same_data[(5, 15)]["barcodes_identical"])
        self.assertFalse(self.same_data[(5, 15)]["features_identical"])

    def test_tissue_calls(self):
        mismatched = [o for o, r in self.rows.items() if r["barcodes_match_tissue"] is False]
        self.assertEqual(mismatched, [15])
        self.assertEqual(self.rows[15]["barcodes"], 4992)
        self.assertEqual(self.rows[15]["in_tissue"], 4076)
        self.assertEqual(sum(r["oob_positions"] for r in self.rows.values()), 329)
        self.assertEqual(sorted(o for o, r in self.rows.items() if r["oob_positions"]), [11, 12])

    def test_retention(self):
        self.assertEqual(sorted(self.retained), [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 17])
        self.assertFalse(self.decisions[15]["retained"])
        self.assertFalse(self.decisions[16]["retained"])
        self.assertTrue(self.decisions[5]["retained"])
        self.assertTrue(self.decisions[7]["retained"])

    def test_retained_counts(self):
        counts = {}
        for o in self.retained:
            d = self.rows[o]["diagnosis"]
            counts[d] = counts.get(d, 0) + 1
        self.assertEqual(counts, {"IPF": 10, "control": 5})
        self.assertEqual(len({self.rows[o]["positions_sha"] for o in self.rows
                              if self.rows[o]["diagnosis"] == "IPF"}), 10)

    def test_matched_cytassist_band(self):
        # Only CytAssist records with the same rounded full-resolution spot scale.
        ipf = sorted(o for o in self.retained if self.rows[o]["diagnosis"] == "IPF"
                     and self.rows[o]["platform"] == "CytAssist" and self.rows[o]["spot_px"] == 92)
        ctl = sorted(o for o in self.retained if self.rows[o]["diagnosis"] == "control"
                     and self.rows[o]["platform"] == "CytAssist" and self.rows[o]["spot_px"] == 92)
        self.assertEqual((ipf, ctl), ([2, 3], [10, 11, 12]))


if __name__ == "__main__":
    unittest.main()
