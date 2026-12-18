"""Unit tests for provenance-s01 helpers. Synthetic fixtures only, no network."""
import importlib.util
from pathlib import Path
import unittest

_SPEC = importlib.util.spec_from_file_location(
    "provenance_s01",
    Path(__file__).resolve().parent / "__init__.py",
)
_MOD = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_MOD)


class TestProvenanceHelpers(unittest.TestCase):
    def test_panel_digest_trailing_newline_difference(self):
        genes = ["G2", "G1", "G3"]
        d_no_nl = _MOD.panel_digest(genes, trailing_newline=False)
        d_nl = _MOD.panel_digest(genes, trailing_newline=True)
        self.assertNotEqual(d_no_nl, d_nl)
        self.assertEqual(d_no_nl, _MOD.panel_digest(["G3", "G2", "G1"], trailing_newline=False))

    def test_panel_digest_rejects_duplicates(self):
        with self.assertRaises(ValueError):
            _MOD.panel_digest(["G1", "G1"])

    def test_panel_digest_rejects_empty(self):
        with self.assertRaises(ValueError):
            _MOD.panel_digest([])

    def test_classify_overlap_exact_alias_missing(self):
        res = _MOD.classify_overlap(
            ["GENE_A", "CCN2", "CD68"],
            ["GENE_A", "CTGF"],
            aliases={"CCN2": "CTGF"},
        )
        self.assertEqual(res["exact"], ["GENE_A"])
        self.assertEqual(res["alias_candidate"], [("CCN2", "CTGF")])
        self.assertEqual(res["missing"], ["CD68"])

    def test_classify_overlap_rejects_duplicates(self):
        with self.assertRaises(ValueError):
            _MOD.classify_overlap(["GENE_A", "GENE_A"], ["GENE_A"])

    def test_low_detection_both(self):
        genes = ["VPREB3", "LOW_BOTH", "HIGH_BOTH", "CTRL_LOW"]
        det_ipf = [0.0124, 0.004, 0.25, 0.05]
        det_ctrl = [0.0041, 0.002, 0.20, 0.005]
        self.assertEqual(_MOD.low_detection_both(genes, det_ipf, det_ctrl, 0.01), ["LOW_BOTH"])

    def test_low_detection_both_validates_inputs(self):
        with self.assertRaises(ValueError):
            _MOD.low_detection_both(["G1"], [0.1], [0.2, 0.3])
        with self.assertRaises(ValueError):
            _MOD.low_detection_both(["G1"], [1.2], [0.1])
        with self.assertRaises(ValueError):
            _MOD.low_detection_both(["G1"], [0.1], [0.1], threshold=1.5)

    def test_evaluate_independence_never_upgrades_unknown(self):
        self.assertEqual(
            _MOD.evaluate_independence("unknown", institutions_differ=True, identical_labels=0),
            "unknown",
        )
        self.assertEqual(
            _MOD.evaluate_independence("no_observed_overlap", institutions_differ=True, identical_labels=0),
            "no_observed_overlap",
        )
        self.assertEqual(
            _MOD.evaluate_independence("independence_documented", institutions_differ=True, identical_labels=0),
            "independence_documented",
        )

    def test_evaluate_independence_rejects_bad_status(self):
        with self.assertRaises(ValueError):
            _MOD.evaluate_independence("independent")
        with self.assertRaises(ValueError):
            _MOD.evaluate_independence("unknown", identical_labels=-1)

    def test_permissible_claims_separates_paired_from_atlas(self):
        unk = _MOD.permissible_claims("unknown")
        self.assertTrue(unk["paired_only_feasibility"])
        self.assertTrue(unk["atlas_panel_descriptives"])
        self.assertTrue(unk["exploratory_atlas_comparison_labeled"])
        self.assertFalse(unk["independent_external_reference_claim"])
        self.assertFalse(unk["confirmatory_donor_disjoint_atlas_claim"])
        doc = _MOD.permissible_claims("independence_documented")
        self.assertTrue(doc["independent_external_reference_claim"])
        self.assertTrue(doc["confirmatory_donor_disjoint_atlas_claim"])

    def test_shuffled_gene_permutation_holds_fixed_genes(self):
        genes = [f"G{i}" for i in range(10)]
        fixed = ["G1", "G4", "G9"]
        p1 = _MOD.shuffled_gene_permutation(genes, fixed_genes=fixed, seed=0)
        p2 = _MOD.shuffled_gene_permutation(genes, fixed_genes=fixed, seed=0)
        self.assertEqual(p1, p2)
        self.assertEqual(set(p1), set(genes))
        for g in fixed:
            self.assertEqual(p1.index(g), genes.index(g))

    def test_shuffled_gene_permutation_rejects_unknown_fixed(self):
        with self.assertRaises(ValueError):
            _MOD.shuffled_gene_permutation(["G1", "G2"], fixed_genes=["G3"], seed=0)


if __name__ == "__main__":
    unittest.main()
