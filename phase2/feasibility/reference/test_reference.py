"""Synthetic tests for reference utilities. No network, no real identifiers."""
import math
import unittest

from phase2.feasibility.reference import (donor_groups, intersect_features, missing_metadata,
                                          normalize_ids, participant_overlap)

ALIASES = {"version": "synthetic-alias-v1", "table": {"OLDB": ["GENEB"], "MULTI": ["GENEX", "GENEY"]}}


class NormalizeTests(unittest.TestCase):
    def test_version_stripping(self):
        out = normalize_ids(["ENSG00000141510.17", "ENSG00000000003"], "ensembl")
        self.assertEqual(out["normalized"], ["ENSG00000141510", "ENSG00000000003"])
        self.assertEqual(out["rules"], [["ensembl_version"], []])
        self.assertEqual(out["changed"], 1)

    def test_nonconforming_ensembl_kept_and_flagged(self):
        out = normalize_ids(["ENSG00000000003", "TP53"], "ensembl")
        self.assertEqual(out["normalized"][1], "TP53")
        self.assertEqual(out["nonconforming"], [1])

    def test_symbol_casefold_and_collision_reported(self):
        out = normalize_ids(["Abc1", "ABC1", "XYZ"], "symbol")
        self.assertEqual(out["normalized"], ["abc1", "abc1", "xyz"])
        self.assertEqual(out["collisions"], {"abc1": [0, 1]})

    def test_invalid_inputs(self):
        for bad in ([], [""], [" A"], ["A "], [1], "ABC"):
            with self.assertRaises(ValueError):
                normalize_ids(bad, "symbol")
        with self.assertRaises(ValueError):
            normalize_ids(["A"], "other")


class IntersectTests(unittest.TestCase):
    def test_panel_order_preserved_with_reference_indices(self):
        panel = ("GENEC", "GENEA", "GENEB")
        reference = ["GENEA", "GENEZ", "GENEB", "GENEC"]
        out = intersect_features(panel, reference, None)
        self.assertEqual(out["shared"], ["GENEC", "GENEA", "GENEB"])
        self.assertEqual(out["reference_indices"], [3, 0, 2])
        self.assertEqual([reference[j] for j in out["reference_indices"]], out["shared"])
        self.assertEqual(out["mapping_status"], "verified")
        self.assertTrue(out["complete"])

    def test_version_case_and_alias_reported_separately(self):
        panel = ["ENSG00000000001", "GENEA", "GENEB", "GENEC"]
        reference = ["ENSG00000000001.4", "genea", "OLDB", "GENEC"]
        out = intersect_features(panel, reference, ALIASES)
        rules = {m["panel"]: m["rule"] for m in out["matches"]}
        self.assertEqual(rules, {"ENSG00000000001": "ensembl_version", "GENEA": "casefold",
                                 "GENEB": "alias", "GENEC": "exact"})
        self.assertEqual(out["counts"]["exact"], 1)
        self.assertEqual(out["counts"]["alias"], 1)
        self.assertEqual(out["matches"][2]["alias_version"], "synthetic-alias-v1")
        self.assertEqual(out["mapping_status"], "inferred")

    def test_alias_not_used_without_table(self):
        out = intersect_features(["GENEB"], ["OLDB"], None)
        self.assertEqual(out["missing"], ["GENEB"])
        self.assertEqual(out["mapping_status"], "unresolved")

    def test_alias_requires_version(self):
        with self.assertRaises(ValueError):
            intersect_features(["GENEB"], ["OLDB"], {"table": {"OLDB": ["GENEB"]}})

    def test_ambiguous_alias_and_case_not_resolved(self):
        out = intersect_features(["MULTI", "GENEQ"], ["GENEX", "GENEY", "geneq", "GeneQ"], ALIASES)
        self.assertEqual(out["shared"], [])
        self.assertEqual(sorted(a["rule"] for a in out["ambiguous"]), ["alias", "casefold"])
        casefold = [a for a in out["ambiguous"] if a["rule"] == "casefold"][0]
        self.assertEqual(casefold["candidates"], [2, 3])

    def test_duplicate_panel_and_reference_ids(self):
        out = intersect_features(["GENEA", "GENEB", "GENEA"], ["GENEA", "GENEB", "GENEB"], None)
        self.assertEqual(out["duplicates"]["panel"], {"GENEA": [0, 2]})
        self.assertEqual(out["duplicates"]["reference"], {"GENEB": [1, 2]})
        self.assertEqual(out["shared"], [])
        self.assertEqual(out["ambiguous"][0]["panel"], "GENEB")
        self.assertEqual(out["missing"], [])

    def test_collision_excludes_all_claimants(self):
        out = intersect_features(["GENEA", "genea", "GENEC"], ["GENEA", "GENEC"], None)
        self.assertEqual(out["shared"], ["GENEC"])
        self.assertEqual(out["collisions"][0]["panel_indices"], [0, 1])

    def test_empty_intersection(self):
        out = intersect_features(["GENEA", "GENEB"], ["GENEX"], None)
        self.assertEqual(out["shared"], [])
        self.assertEqual(out["reference_indices"], [])
        self.assertEqual(out["missing"], ["GENEA", "GENEB"])
        self.assertEqual(out["counts"]["shared"], 0)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            intersect_features([], ["A"], None)
        with self.assertRaises(ValueError):
            intersect_features(["A "], ["A"], None)


class OverlapTests(unittest.TestCase):
    spatial = ["S-001", "S-002", "S-003"]
    reference = ["R-101", "R-102"]

    def test_unknown_without_crosswalk_even_with_disjoint_labels(self):
        out = participant_overlap(self.spatial, self.reference, None)
        self.assertEqual(out["status"], "unknown")
        self.assertIsNone(out["overlapping"])
        self.assertFalse(out["implies_independence"])

    def test_identical_labels_are_not_overlap_evidence(self):
        out = participant_overlap(["D-001"], ["D-001"], None)
        self.assertEqual(out["status"], "unknown")
        self.assertEqual(out["identical_labels"], 1)

    def test_overlap_detected(self):
        crosswalk = {"evidence": "synthetic", "spatial": {"S-001": "P1", "S-002": "P2", "S-003": "P3"},
                     "reference": {"R-101": "P9", "R-102": "P2"}}
        out = participant_overlap(self.spatial, self.reference, crosswalk)
        self.assertEqual(out["status"], "overlap_observed")
        self.assertEqual(out["overlapping"], 1)
        self.assertEqual(out["overlap_pairs"], [["S-002", "R-102"]])

    def test_no_observed_overlap_does_not_imply_independence(self):
        crosswalk = {"evidence": "synthetic", "spatial": {"S-001": "P1", "S-002": "P2", "S-003": "P3"},
                     "reference": {"R-101": "P8", "R-102": "P9"}}
        out = participant_overlap(self.spatial, self.reference, crosswalk)
        self.assertEqual(out["status"], "no_observed_overlap")
        self.assertEqual(out["overlapping"], 0)
        self.assertFalse(out["implies_independence"])
        documented = dict(crosswalk, documented_disjoint=True)
        out = participant_overlap(self.spatial, self.reference, documented)
        self.assertEqual(out["status"], "independence_documented")
        self.assertTrue(out["implies_independence"])

    def test_partial_crosswalk_without_overlap_stays_unknown(self):
        crosswalk = {"evidence": "synthetic", "spatial": {"S-001": "P1"}, "reference": {"R-101": "P8"}}
        out = participant_overlap(self.spatial, self.reference, crosswalk)
        self.assertEqual(out["status"], "unknown")
        self.assertEqual(out["covered"], {"spatial": 1, "reference": 1})

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            participant_overlap(["S-001", "S-001"], self.reference, None)
        with self.assertRaises(ValueError):
            participant_overlap(["unknown"], self.reference, None)
        with self.assertRaises(ValueError):
            participant_overlap(self.spatial, self.reference, {"spatial": {}, "reference": {}})
        with self.assertRaises(ValueError):
            participant_overlap(self.spatial, self.reference,
                                {"evidence": "x", "spatial": {"S-999": "P"}, "reference": {}})


class MetadataTests(unittest.TestCase):
    def test_missing_fields_counted_by_kind(self):
        records = [{"donor": "D1", "disease": "IPF", "age": 60},
                   {"donor": "D2", "disease": "NA", "age": None},
                   {"donor": " ", "age": math.nan},
                   {"donor": "D4", "disease": "Unknown", "age": 50}]
        out = missing_metadata(records, ["donor", "disease", "age"])
        self.assertEqual(out["records"], 4)
        self.assertEqual(out["complete_records"], 1)
        self.assertEqual(out["fields"]["donor"], dict(missing=1, absent=0, null=0, blank=1, token=0))
        self.assertEqual(out["fields"]["disease"], dict(missing=3, absent=1, null=0, blank=0, token=2))
        self.assertEqual(out["fields"]["age"], dict(missing=2, absent=0, null=2, blank=0, token=0))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            missing_metadata([{"a": 1}], ["a", "a"])
        with self.assertRaises(ValueError):
            missing_metadata(["not a dict"], ["a"])

    def test_donor_groups_counts_and_conflicts(self):
        out = donor_groups(["D1", "D1", "D2", "D3", "D3"], ["IPF", "IPF", "Control", "COPD", "IPF"])
        self.assertEqual(out["donors"], 3)
        self.assertEqual(out["donors_per_group"], {"COPD": 1, "Control": 1, "IPF": 2})
        self.assertEqual(out["conflicting_donors"], 1)


if __name__ == "__main__":
    unittest.main()
