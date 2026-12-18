import json
import unittest

from phase2.integration.linkage import audit, read_object
from phase2.integration.records import digest, encode


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.meta = {
            "spatial": dict(revision="v1", genes=["C", "A", "B"], samples=["x", "y", "z"],
                            sample_to_donor={"x": "u", "y": "u", "z": "v"}),
            "atlas": dict(revision="v2", genes=["A", "C"], samples=["s"],
                          sample_to_donor={"s": "u"}),
        }
        self.link = dict(evidence="fixture", spatial={"u": "a", "v": "b"}, atlas={"u": "c"})

    def test_order_and_unlinked_donors(self):
        report = audit(self.meta)
        self.assertEqual(report["shared_genes"], 2)
        self.assertEqual(report["spatial_donors"], 2)
        self.assertEqual(report["panel_sha256"], digest(encode(["C", "A"])))
        self.assertIsNone(report["overlapping_donors"])

    def test_donor_crosswalk(self):
        self.meta["linkage"] = self.link
        self.assertEqual(audit(self.meta)["overlapping_donors"], 0)
        self.link["atlas"]["u"] = "b"
        self.assertEqual(audit(self.meta)["overlapping_donors"], 1)
        self.link["atlas"]["u"] = "unknown"
        with self.assertRaises(ValueError):
            audit(self.meta)
        self.link["atlas"].clear()
        with self.assertRaises(ValueError):
            audit(self.meta)

    def test_missing_and_duplicate_metadata(self):
        with self.assertRaises(ValueError):
            json.loads('{"a":1,"a":2}', object_pairs_hook=read_object)
        self.meta["atlas"]["genes"].append("A")
        with self.assertRaises(ValueError):
            audit(self.meta)
        self.meta["atlas"]["genes"].pop()
        self.meta["spatial"]["samples"].append("w")
        with self.assertRaises(ValueError):
            audit(self.meta)
