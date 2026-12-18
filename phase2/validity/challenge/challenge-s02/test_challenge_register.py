"""Deterministic offline tests for the challenge-s02 adversarial register."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import unittest

try:
    from . import challenge_register as cr
except ImportError:
    _HERE = Path(__file__).resolve().parent
    if str(_HERE) not in sys.path:
        sys.path.insert(0, str(_HERE))
    import challenge_register as cr

from phase2.validity import handoff, handoff_s02

ROOT = Path(__file__).resolve().parents[4]
BASE = Path(__file__).resolve().parent


class ChallengeRegisterTests(unittest.TestCase):
    def test_exact_twelve_concerns_numbered_1_to_12(self):
        result = cr.validate_register()
        self.assertTrue(result["valid"])
        self.assertEqual(result["count"], 12)
        nums = [entry["number"] for entry in cr.CHALLENGE_REGISTER]
        self.assertEqual(nums, list(range(1, 13)))

    def test_all_tiers_strictly_in_five_allowed_values(self):
        allowed = set(cr.SEVERITY_TIERS)
        self.assertEqual(len(allowed), 5)
        for entry in cr.CHALLENGE_REGISTER:
            self.assertIn(entry["tier"], allowed, f"{entry['id']} has invalid tier")

    def test_expected_tier_counts_sum_to_12(self):
        counts = cr.tier_counts()
        self.assertEqual(sum(counts.values()), 12)
        self.assertEqual(
            counts,
            {
                "Fatal to the current scientific question": 1,
                "Blocking before outcome modelling": 4,
                "Required sensitivity analysis": 4,
                "Limitation on interpretation": 3,
                "Optional improvement": 0,
            },
        )

    def test_every_concern_has_nonempty_falsification_criterion(self):
        for entry in cr.CHALLENGE_REGISTER:
            crit = entry["falsification_or_reversal_criterion"]
            self.assertIsInstance(crit, str)
            self.assertGreaterEqual(len(crit.strip()), 40, entry["id"])

    def test_blocking_or_fatal_returns_c11_c05_c06_c09_c12(self):
        ids = {entry["id"] for entry in cr.blocking_or_fatal()}
        self.assertEqual(ids, {"C05", "C06", "C09", "C11", "C12"})

    def test_get_concern_by_id_and_number(self):
        by_id = cr.get_concern("C11")
        by_num = cr.get_concern(11)
        self.assertEqual(by_id, by_num)
        self.assertEqual(by_id["tier"], "Fatal to the current scientific question")
        with self.assertRaises(KeyError):
            cr.get_concern("C99")

    def test_validate_register_rejects_defects(self):
        bad_count = list(cr.CHALLENGE_REGISTER[:11])
        with self.assertRaises(ValueError):
            cr.validate_register(bad_count)

        bad_tier = copy.deepcopy(list(cr.CHALLENGE_REGISTER))
        bad_tier[0]["tier"] = "Minor issue"
        with self.assertRaises(ValueError):
            cr.validate_register(bad_tier)

        missing_crit = copy.deepcopy(list(cr.CHALLENGE_REGISTER))
        missing_crit[2]["falsification_or_reversal_criterion"] = "   "
        with self.assertRaises(ValueError):
            cr.validate_register(missing_crit)

        dup_id = copy.deepcopy(list(cr.CHALLENGE_REGISTER))
        dup_id[1]["id"] = dup_id[0]["id"]
        with self.assertRaises(ValueError):
            cr.validate_register(dup_id)

    def test_findings_json_matches_register_module(self):
        findings_path = BASE / "findings.json"
        data = json.loads(findings_path.read_text(encoding="utf-8"))
        self.assertIn("challenge_register", data)
        self.assertEqual(data["challenge_register"], list(cr.CHALLENGE_REGISTER))
        self.assertEqual(data["tier_counts"], cr.tier_counts())

    def test_handoff_s02_check_passes(self):
        summary = handoff_s02.check("challenge-s02", root=ROOT)
        self.assertEqual(summary["run"], "challenge-s02")
        self.assertEqual(summary["status"], "complete")
        self.assertGreaterEqual(summary["findings"], 12)

    def test_no_private_identifier_leaks(self):
        ids = handoff.private_ids(ROOT / "local" / "phase2")
        self.assertEqual(handoff.leaks(BASE, ids), 0)


if __name__ == "__main__":
    unittest.main()
