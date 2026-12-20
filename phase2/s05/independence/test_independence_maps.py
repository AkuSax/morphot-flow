"""Checks for the s05 independence eligibility maps. Uses cached public metadata only.

Run from the repository root:
    python -B -W error -m unittest phase2.s05.independence.test_independence_maps -v
"""
import json
import re
import unittest
from pathlib import Path

from phase2.s05.independence import build_maps as bm

HERE = Path(__file__).resolve().parent


class EligibilityCounts(unittest.TestCase):
    def test_adams_gse136831_diagnosis_counts(self):
        rows = bm.gse136831()
        groups = {}
        for r in rows:
            groups[r["group"]] = groups.get(r["group"], 0) + 1
        self.assertEqual(groups, {"IPF": 32, "Control": 28, "COPD": 18})
        self.assertEqual(sum(r["eligible"] for r in rows), 60)

    def test_morse_gse128033_lung_and_lobes(self):
        rows = bm.gse128033()
        self.assertEqual(len(rows), 18)
        self.assertEqual(sum(r["group"] == "BAL" for r in rows), 2)
        lung = [r for r in rows if r["eligible"]]
        self.assertEqual(sum(r["group"] == "IPF_lung" for r in lung), 6)
        self.assertEqual(sum(r["group"] == "control_lung" for r in lung), 4)
        ipf = [r for r in lung if r["group"] == "IPF_lung"]
        self.assertEqual(sorted(r["lobe"] for r in ipf).count("upper"), 3)
        self.assertEqual(sorted(r["lobe"] for r in ipf).count("lower"), 3)
        self.assertEqual(len({r["donor_key"] for r in lung}), 6)
        for key in {r["donor_key"] for r in ipf}:
            self.assertEqual(sorted(r["lobe"] for r in ipf if r["donor_key"] == key), ["lower", "upper"])

    def test_tsukui_gse132771_human_only(self):
        rows = bm.gse132771()
        self.assertEqual(len(rows), 16)
        self.assertTrue(all(r["raw"]["Sample_organism_ch1"] == ["Homo sapiens"] for r in rows))
        eligible = [r for r in rows if r["eligible"]]
        self.assertEqual(len(eligible), 6)
        self.assertEqual(len({r["donor_key"] for r in eligible}), 6)

    def test_reyfman_gse122960(self):
        rows = bm.gse122960()
        self.assertEqual(len(rows), 17)
        groups = {}
        for r in rows:
            groups[r["group"]] = groups.get(r["group"], 0) + 1
        self.assertEqual(groups, {"control_donor": 8, "IPF_explant": 4,
                                  "IPF_cryobiopsy": 1, "other_ILD": 4})

    def test_vannan_gse250346(self):
        rows = bm.gse250346()
        self.assertEqual(len(rows), 45)
        self.assertEqual(len({r["donor_key"] for r in rows}), 35)
        self.assertEqual(len({r["donor_key"] for r in rows if r["eligible"]}), 21)
        groups = {}
        for r in rows:
            groups[r["group"]] = groups.get(r["group"], 0) + 1
        self.assertEqual(groups, {"IPF": 16, "control": 10, "other_ILD": 19})


class SummaryIsDeidentified(unittest.TestCase):
    def setUp(self):
        self.text = (HERE / "eligibility_summary.json").read_text(encoding="utf8")
        self.summary = json.loads(self.text)

    def test_no_accessions_or_sample_titles(self):
        forbidden = [r"GSM\d", r"VU(HD|ILD)", r"\bTILD\d", r"\bTHD\d",
                     r"\bSC\d", r"\bNML\d", r"\bIPF\d", r"\bNOR\b", r"\bUT\d", r"\bHP_\d",
                     r"[Dd]onor_\d", r"\bSSc"]
        for pattern in forbidden:
            self.assertIsNone(re.search(pattern, self.text), pattern)

    def test_summary_counts_match_builder(self):
        self.assertEqual(self.summary["GSE136831"]["groups"], {"COPD": 18, "Control": 28, "IPF": 32})
        self.assertEqual(self.summary["GSE250346"]["groups"], {"IPF": 16, "control": 10, "other_ILD": 19})
        self.assertEqual(self.summary["GSE132771"]["eligible_samples"], 6)

    def test_gse135893_sources_are_named_sites_shared_with_vannan(self):
        sources = set(self.summary["GSE135893_sources_context"]["sample_names_by_source"])
        self.assertTrue({"Vanderbilt", "NTI"} <= sources)


if __name__ == "__main__":
    unittest.main()
