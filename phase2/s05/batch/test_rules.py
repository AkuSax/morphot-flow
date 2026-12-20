"""Offline tests for batch grouping rules. Uses only the cached GEO metadata."""
import unittest

from phase2.s05.batch.rules import batch_label, flags_for, group, reruns, summarize
from phase2.s05.release_map import parse


def row(**kw):
    base = dict(accession="GSM1", sample="VUHD001A", donor="VUHD001", array="1",
                title_run="1", metadata_run="1", filename_date="20230308", legacy_name="VUHD001A")
    base.update(kw)
    return base


class RuleTests(unittest.TestCase):
    def test_agreeing_fields_give_clean_label(self):
        self.assertEqual(batch_label(row()), "TMA1|20230308|Run1")
        self.assertEqual(flags_for(row()), [])

    def test_run_conflict_is_not_resolved(self):
        r = row(title_run="2", metadata_run="1")
        self.assertEqual(batch_label(r), "TMA1|20230308|RunConflict")
        self.assertIn("run_title_vs_characteristics", flags_for(r))

    def test_tma5_is_undated_and_not_inferred(self):
        r = row(array="5", filename_date="", sample="VUILD001MA1", legacy_name="VUILD001MA1")
        self.assertEqual(batch_label(r), "TMA5|undated|Run1")
        self.assertEqual(flags_for(r), [])
        self.assertIn("tma5_has_timestamp", flags_for(row(array="5")))

    def test_missing_or_unexpected_date_flagged(self):
        self.assertIn("missing_filename_date", flags_for(row(filename_date="")))
        self.assertIn("date_outside_documented_array_date", flags_for(row(filename_date="20230313")))

    def test_legacy_name_difference_is_flag_not_identity_change(self):
        r = row(legacy_name="TILD117MA")
        self.assertIn("legacy_name_differs", flags_for(r))
        self.assertEqual(batch_label(r), "TMA1|20230308|Run1")

    def test_rerun_requires_same_sample_and_array(self):
        a = row(accession="GSM1")
        b = row(accession="GSM2")
        c = row(accession="GSM3", array="2", sample="VUHD001B")
        self.assertEqual(reruns([a, b]), [("VUHD001A", "1")])
        self.assertEqual(reruns([a, c]), [])

    def test_summary_counts_only(self):
        grouped = group([row(), row(accession="GSM9", title_run="2", metadata_run="1")])
        s = summarize(grouped)
        self.assertEqual(s["flags"]["run_title_vs_characteristics"], 1)
        self.assertEqual(s["batches"]["TMA1|20230308|RunConflict"], 1)

    def test_release_rows_match_documented_batch_structure(self):
        grouped = group(parse())
        self.assertEqual(len(grouped), 45)
        t5 = [g for g in grouped if g["array"] == "5"]
        self.assertEqual(len(t5), 17)
        self.assertTrue(all(g["batch"] == "TMA5|undated|Run1" for g in t5))
        t4 = [g for g in grouped if g["array"] == "4"]
        self.assertTrue(all(g["batch"] == "TMA4|20230313|Run2" for g in t4))
        self.assertEqual(sum(g["batch"].endswith("RunConflict") for g in grouped), 7)
        self.assertEqual(sum(g["rerun"] for g in grouped), 0)


if __name__ == "__main__":
    unittest.main()
