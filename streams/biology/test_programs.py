import copy
import json
import unittest
from pathlib import Path

from streams.biology.validate_programs import validate, ROOT
from streams.biology.scoring import covered_genes, program_score, pearson_or_zero

PROGRAMS = ROOT / "results" / "biology" / "programs.json"


def _base():
    return json.loads(PROGRAMS.read_text(encoding="utf-8"))


class ValidatorTests(unittest.TestCase):
    def test_shipped_programs_valid(self):
        self.assertEqual(validate(_base()), [])

    def test_duplicate_gene_rejected(self):
        doc = _base()
        p = doc["programs"][0]
        p["gene_symbols"].append(p["gene_symbols"][0])
        p["n_genes"] = len(p["gene_symbols"])
        p["directions"][p["gene_symbols"][0]] = 1
        self.assertTrue(any("duplicate" in e for e in validate(doc)))

    def test_primary_control_overlap_rejected(self):
        doc = _base()
        prim = next(p for p in doc["programs"] if p["id"] == "KID_PRIMARY_HYPOXIA")
        ctrl = next(p for p in doc["programs"] if p["organ"] == "Kidney" and p["role"] == "negative_control")
        ctrl["status"] = "candidate"
        ctrl["gene_symbols"] = [prim["gene_symbols"][0]]
        ctrl["n_genes"] = 1
        ctrl["directions"] = {prim["gene_symbols"][0]: 1}
        ctrl["source"] = {"name": "x", "url": "https://example.org/x"}
        ctrl["coverage_threshold"] = {"min_fraction": 0.8, "min_genes": 1}
        for k in ("missing_gene_rule", "scoring", "decision"):
            ctrl[k] = "text"
        errs = validate(doc)
        self.assertTrue(any("overlap" in e for e in errs), errs)

    def test_bad_direction_rejected(self):
        doc = _base()
        p = doc["programs"][0]
        p["directions"][p["gene_symbols"][1]] = 0
        self.assertTrue(any("+1 or -1" in e for e in validate(doc)))

    def test_missing_organ_control_rejected(self):
        doc = _base()
        doc["programs"] = [p for p in doc["programs"] if not (p["organ"] == "Brain" and p["role"] == "negative_control")]
        self.assertTrue(any("Brain: exactly one negative control" in e for e in validate(doc)))

    def test_procedural_control_cannot_ship_symbols(self):
        doc = _base()
        ctrl = next(p for p in doc["programs"] if p["status"] == "procedural")
        ctrl["gene_symbols"] = ["ACTB"]
        self.assertTrue(any("must not ship symbols" in e for e in validate(doc)))

    def test_no_endpoint_needs_reason(self):
        doc = _base()
        brain = next(p for p in doc["programs"] if p["id"] == "BRN_PRIMARY")
        brain["reason"] = "short"
        self.assertTrue(any("substantive reason" in e for e in validate(doc)))

    def test_bad_symbol_and_https(self):
        doc = _base()
        p = doc["programs"][0]
        old = p["gene_symbols"][0]
        p["gene_symbols"][0] = "hif 1a"
        p["directions"]["hif 1a"] = p["directions"].pop(old)
        p["source"]["url"] = "http://insecure.example"
        errs = validate(doc)
        self.assertTrue(any("malformed" in e for e in errs))
        self.assertTrue(any("https" in e for e in errs))

    def test_bowel_exercise_present(self):
        self.assertTrue(any(p["id"] == "BOW_DEV_WNT" and p["role"] == "development_exercise" for p in _base()["programs"]))


class ScoringTests(unittest.TestCase):
    def test_coverage_and_missing_rule(self):
        symbols = [f"G{i}" for i in range(10)]
        assay = symbols[:9]
        thr = {"min_fraction": 0.8, "min_genes": 5}
        covered, dropped = covered_genes(symbols, assay, thr)
        self.assertEqual(dropped, ["G9"])
        self.assertEqual(len(covered), 9)
        covered2, _ = covered_genes(symbols, symbols[:5], thr)
        self.assertIsNone(covered2)

    def test_score_and_degenerate_zero(self):
        idx = {"A": 0, "B": 1}
        rows = [[1.0, 2.0], [2.0, 1.0], [3.0, 0.0]]
        dirs = {"A": 1, "B": -1}
        s = program_score(rows, idx, ["A", "B"], dirs)
        self.assertEqual(s, [-0.5, 0.5, 1.5])
        self.assertEqual(pearson_or_zero([1, 1, 1], [1, 2, 3]), 0.0)
        self.assertAlmostEqual(pearson_or_zero([1, 2, 3], [2, 4, 6]), 1.0)


if __name__ == "__main__":
    unittest.main()
