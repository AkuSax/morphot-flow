"""Unit tests for external-s01 candidate validation and ranking utilities."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

MODULE_PATH = Path(__file__).with_name("candidates.py")
SPEC = importlib.util.spec_from_file_location("external_s01_candidates", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
candidates = importlib.util.module_from_spec(SPEC)
import sys
sys.modules[SPEC.name] = candidates
SPEC.loader.exec_module(candidates)


def _make_record(**overrides) -> candidates.CandidateRecord:
    base = dict(
        accession="SYNTH-001",
        organism="Homo sapiens",
        has_paired_histology=True,
        has_spatial_rna=True,
        has_ipf=True,
        has_controls=True,
        access="public_ungated",
        independence="unknown",
        evidence_class="documented",
        has_fullres_he=True,
        documented_donor_counts=True,
        assay="Visium",
    )
    base.update(overrides)
    return candidates.CandidateRecord(**base)


class ExternalCandidatesTest(unittest.TestCase):
    def test_valid_independent_candidate_qualifies(self) -> None:
        rec = _make_record()
        self.assertEqual(candidates.classify_external_role(rec), "external_validation")

    def test_cameo_is_same_cohort_cross_check(self) -> None:
        rec = _make_record(accession="CAMEO-Lung", access="gated")
        self.assertEqual(candidates.classify_external_role(rec), "same_cohort_cross_check")

    def test_gse276934_is_same_cohort_cross_check(self) -> None:
        rec = _make_record(accession="GSE276934")
        self.assertEqual(candidates.classify_external_role(rec), "same_cohort_cross_check")

    def test_gse250346_expansion_is_not_external(self) -> None:
        rec = _make_record(accession="GSE250346-TMA5", is_cohort_expansion=True)
        self.assertEqual(candidates.classify_external_role(rec), "cohort_expansion")

    def test_mouse_cohort_is_excluded(self) -> None:
        rec = _make_record(accession="SYNTH-MOUSE", organism="Mus musculus")
        self.assertEqual(candidates.classify_external_role(rec), "excluded")

    def test_scrna_only_is_excluded(self) -> None:
        rec = _make_record(accession="SYNTH-SCRNA", has_paired_histology=False)
        self.assertEqual(candidates.classify_external_role(rec), "excluded")

    def test_overlap_observed_is_excluded(self) -> None:
        rec = _make_record(accession="SYNTH-OVERLAP", independence="overlap_observed")
        self.assertEqual(candidates.classify_external_role(rec), "excluded")

    def test_invalid_vocabulary_raises(self) -> None:
        with self.assertRaises(ValueError):
            candidates.validate_candidate(_make_record(independence="probably_fine"))
        with self.assertRaises(ValueError):
            candidates.validate_candidate(_make_record(evidence_class="guessed"))
        with self.assertRaises(ValueError):
            candidates.validate_candidate(_make_record(access="email_me"))

    def test_same_cohort_cannot_claim_independence_documented(self) -> None:
        with self.assertRaises(ValueError):
            candidates.validate_candidate(
                _make_record(
                    accession="SYNTH-SAME",
                    same_cohort_as_b1=True,
                    independence="independence_documented",
                )
            )

    def test_rank_orders_by_controls_fullres_and_donors(self) -> None:
        best = _make_record(accession="A-BEST", has_fullres_he=True, documented_donor_counts=True)
        no_fullres = _make_record(accession="B-HIRES", has_fullres_he=False, documented_donor_counts=False)
        no_ctrl = _make_record(accession="C-NOCTRL", has_controls=False)
        same = _make_record(accession="GSE250346")
        ranked = candidates.rank_candidates([no_ctrl, same, no_fullres, best], limit=3)
        self.assertEqual([r.accession for r in ranked], ["A-BEST", "B-HIRES", "C-NOCTRL"])

    def test_rank_limit_validation(self) -> None:
        with self.assertRaises(ValueError):
            candidates.rank_candidates([], limit=0)

    def test_summarize_search_log_and_validation(self) -> None:
        summary = candidates.summarize_search_log(
            [
                {"repository": "GEO", "query": "q1", "date": "2026-12-18", "screened": 5, "excluded": 3},
                {"repository": "BioStudies", "query": "q2", "date": "2026-12-18", "screened": 2, "excluded": 1},
            ]
        )
        self.assertEqual(summary, {"queries": 2, "screened": 7, "excluded": 4, "retained": 3})
        with self.assertRaises(ValueError):
            candidates.summarize_search_log(
                [{"repository": "GEO", "query": "q", "date": "2026-12-18", "screened": 1, "excluded": 2}]
            )


if __name__ == "__main__":
    unittest.main()
