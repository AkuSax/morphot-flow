"""Offline tests for the current GEO sample naming rules."""
import unittest
from .release_map import parse, donor


class ReleaseTests(unittest.TestCase):
    def test_suffixes(self):
        for name in ("TILD117MA1", "TILD117MA2", "TILD117LA"):
            self.assertEqual(donor(name), "TILD117")
        self.assertEqual(donor("VUHD116A"), donor("VUHD116B"))
        self.assertNotEqual(donor("TILD117LA"), donor("VUILD117LA"))
        for name in ("TILD117MF", "TILD117MA3", "VUHD116MA", "TILD117MA1extra"):
            with self.assertRaises(ValueError):
                donor(name)

    def test_release(self):
        rows = parse()
        fifth = [r for r in rows if r["array"] == "5"]
        earlier = {r["donor"] for r in rows if r["array"] != "5"}
        self.assertEqual(len(fifth), 17)
        self.assertEqual(len(earlier.intersection(r["donor"] for r in fifth)), 1)
        candidates = [r for r in fifth if r["image"] and r["diagnosis"] in ("IPF", "Control")]
        self.assertEqual(len({r["donor"] for r in candidates} - earlier), 6)
        self.assertEqual(sum(r["title_run"] != r["metadata_run"] for r in rows), 7)
        self.assertEqual(sum(r["legacy_name"] != r["sample"] for r in fifth), 14)
        pair = [r for r in rows if r["accession"] in ("GSM7990534", "GSM8505453")]
        self.assertEqual({r["sample"] for r in pair}, {"TILD117MA1", "TILD117MA2"})
        self.assertEqual(len({r["donor"] for r in pair}), 1)
        self.assertEqual(len({r["image"] for r in pair}), 2)
