"""Deterministic unit tests for alignment-s02 corrected review workflow (stdlib unittest)."""
import csv
import importlib.util
from pathlib import Path
import tempfile
import unittest

_HERE = Path(__file__).resolve().parent


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


rw = _load("alignment_s02_review_workflow", _HERE / "review_workflow.py")
_S01_PATH = _HERE.parent / "alignment-s01" / "review_workflow.py"


def _make_key(sample_counts):
    key = {}
    for sample, count in sample_counts.items():
        for i in range(count):
            code = f"{sample}_{i:02d}"
            key[code] = {"sample": sample, "landmark_row": i}
    return key


def _pass_row(code, dx=1.0, dy=0.0):
    return {
        "code": code,
        "he_x_um": "10.0",
        "he_y_um": "10.0",
        "tx_x_um": str(10.0 + dx),
        "tx_y_um": str(10.0 + dy),
        "usable(y/n)": "y",
        "note": "",
    }


def _fail_row(code, dx=6.0, dy=0.0):
    return _pass_row(code, dx=dx, dy=dy)


def _unusable_row(code):
    return {
        "code": code,
        "he_x_um": "",
        "he_y_um": "",
        "tx_x_um": "",
        "tx_y_um": "",
        "usable(y/n)": "n",
        "note": "",
    }


def _blank_row(code):
    return {
        "code": code,
        "he_x_um": "",
        "he_y_um": "",
        "tx_x_um": "",
        "tx_y_um": "",
        "usable(y/n)": "",
        "note": "",
    }


def _invalid_row(code):
    return {
        "code": code,
        "he_x_um": "not_a_number",
        "he_y_um": "10.0",
        "tx_x_um": "10.0",
        "tx_y_um": "10.0",
        "usable(y/n)": "y",
        "note": "",
    }


class TestS01DefectReproductionAndFixes(unittest.TestCase):
    def test_defect_1_and_2_reproduced_in_s01_and_fixed_in_s02(self):
        s01 = _load("alignment_s01_rw_readonly", _S01_PATH)
        key = _make_key({"S1": 12})

        # Defect 1 (blank rows): 9 pass, 1 fail, 2 blank -> s01 wrongly says fail.
        rows_blank = [_pass_row(f"S1_{i:02d}") for i in range(9)]
        rows_blank.append(_fail_row("S1_09"))
        rows_blank.extend([_blank_row("S1_10"), _blank_row("S1_11")])

        s01_res1 = s01.score_review_marks(rows_blank, key, ["S1"])
        self.assertEqual(s01_res1["S1"]["status"], "fail")

        s02_res1 = rw.score_review_marks(rows_blank, key, ["S1"])
        self.assertEqual(s02_res1["per_sample"]["S1"]["status"], "incomplete")
        self.assertEqual(s02_res1["per_sample"]["S1"]["n_expected"], 12)
        self.assertEqual(s02_res1["per_sample"]["S1"]["n_blank"], 2)
        self.assertEqual(s02_res1["per_sample"]["S1"]["n_missing"], 0)
        self.assertFalse(s02_res1["per_sample"]["S1"]["review_complete"])

        # Defect 1 (absent rows): 9 pass, 1 fail, 2 absent -> s01 miscounts n_expected=10 and says fail.
        rows_absent = rows_blank[:10]
        s01_res1b = s01.score_review_marks(rows_absent, key, ["S1"])
        self.assertEqual(s01_res1b["S1"]["n_expected"], 10)
        self.assertEqual(s01_res1b["S1"]["status"], "fail")

        s02_res1b = rw.score_review_marks(rows_absent, key, ["S1"])
        self.assertEqual(s02_res1b["per_sample"]["S1"]["n_expected"], 12)
        self.assertEqual(s02_res1b["per_sample"]["S1"]["n_missing"], 2)
        self.assertEqual(s02_res1b["per_sample"]["S1"]["n_blank"], 0)
        self.assertEqual(s02_res1b["per_sample"]["S1"]["status"], "incomplete")
        self.assertFalse(s02_res1b["per_sample"]["S1"]["review_complete"])

        # Defect 2: 12 expected, 0 submitted rows -> s01 wrongly says n_expected=0, fail.
        s01_res2 = s01.score_review_marks([], key, ["S1"])
        self.assertEqual(s01_res2["S1"]["n_expected"], 0)
        self.assertEqual(s01_res2["S1"]["status"], "fail")

        s02_res2 = rw.score_review_marks([], key, ["S1"])
        self.assertEqual(s02_res2["per_sample"]["S1"]["n_expected"], 12)
        self.assertEqual(s02_res2["per_sample"]["S1"]["n_missing"], 12)
        self.assertEqual(s02_res2["per_sample"]["S1"]["n_blank"], 0)
        self.assertEqual(s02_res2["per_sample"]["S1"]["status"], "pending")
        self.assertFalse(s02_res2["per_sample"]["S1"]["review_complete"])


class TestExhaustiveScoringCombinations(unittest.TestCase):
    def test_all_1820_combinations_across_12_expected_landmarks(self):
        total = 12
        key = _make_key({"S1": total})
        codes = [f"S1_{i:02d}" for i in range(total)]
        checked = 0

        for n_pass in range(total + 1):
            for n_fail in range(total - n_pass + 1):
                for n_unusable in range(total - n_pass - n_fail + 1):
                    for n_missing in range(total - n_pass - n_fail - n_unusable + 1):
                        n_invalid = total - n_pass - n_fail - n_unusable - n_missing
                        rows = []
                        idx = 0
                        for _ in range(n_pass):
                            rows.append(_pass_row(codes[idx]))
                            idx += 1
                        for _ in range(n_fail):
                            rows.append(_fail_row(codes[idx]))
                            idx += 1
                        for _ in range(n_unusable):
                            rows.append(_unusable_row(codes[idx]))
                            idx += 1
                        for _ in range(n_invalid):
                            rows.append(_invalid_row(codes[idx]))
                            idx += 1
                        # Remaining n_missing codes are intentionally omitted from rows.

                        res = rw.score_review_marks(rows, key, ["S1"])["per_sample"]["S1"]
                        checked += 1

                        if n_invalid > 0:
                            expected_status = "invalid"
                        elif n_missing == total:
                            expected_status = "pending"
                        elif n_pass >= 10:
                            expected_status = "pass"
                        elif n_pass + n_missing >= 10:
                            expected_status = "incomplete"
                        else:
                            expected_status = "fail"

                        expected_complete = (n_missing == 0 and n_invalid == 0)

                        self.assertEqual(res["n_expected"], total)
                        self.assertEqual(res["n_pass"], n_pass)
                        self.assertEqual(res["n_within_tol"], n_pass)
                        self.assertEqual(res["n_fail"], n_fail)
                        self.assertEqual(res["n_unusable"], n_unusable)
                        self.assertEqual(res["n_missing"], n_missing)
                        self.assertEqual(res["n_blank"], 0)
                        self.assertEqual(res["n_invalid"], n_invalid)
                        self.assertEqual(res["status"], expected_status)
                        self.assertEqual(res["review_complete"], expected_complete)

        self.assertEqual(checked, 1820)


class TestBoundariesAndValidation(unittest.TestCase):
    def test_exact_5um_tolerance_boundary(self):
        key = _make_key({"S_EQ": 10, "S_OVER": 10})
        # Exact 3-4-5 right triangle -> error == 5.0 um (must pass).
        eq_rows = [_pass_row(f"S_EQ_{i:02d}", dx=3.0, dy=4.0) for i in range(10)]
        # Strictly above 5.0 um -> must fail.
        over_rows = [_pass_row(f"S_OVER_{i:02d}", dx=3.0, dy=4.0001) for i in range(10)]

        res = rw.score_review_marks(eq_rows + over_rows, key, ["S_EQ", "S_OVER"])
        self.assertEqual(res["per_sample"]["S_EQ"]["status"], "pass")
        self.assertEqual(res["per_sample"]["S_EQ"]["max_error_um"], 5.0)
        self.assertEqual(res["per_sample"]["S_OVER"]["status"], "fail")
        self.assertEqual(res["per_sample"]["S_OVER"]["n_within_tol"], 0)

    def test_exact_10_landmark_threshold_and_completion_separation(self):
        key = _make_key({"S1": 12})
        # 10 pass + 2 blank -> threshold attained (pass) yet review_complete is False.
        rows = [_pass_row(f"S1_{i:02d}") for i in range(10)] + [
            _blank_row("S1_10"),
            _blank_row("S1_11"),
        ]
        res = rw.score_review_marks(rows, key, ["S1"])["per_sample"]["S1"]
        self.assertEqual(res["status"], "pass")
        self.assertFalse(res["review_complete"])
        self.assertEqual(res["n_blank"], 2)

        # 10 pass + 2 fail -> pass and review_complete is True.
        rows_done = [_pass_row(f"S1_{i:02d}") for i in range(10)] + [
            _fail_row("S1_10"),
            _fail_row("S1_11"),
        ]
        res_done = rw.score_review_marks(rows_done, key, ["S1"])["per_sample"]["S1"]
        self.assertEqual(res_done["status"], "pass")
        self.assertTrue(res_done["review_complete"])

    def test_cohort_288_overlay_accounting(self):
        counts = {f"S{i:02d}": 12 for i in range(24)}
        key = _make_key(counts)
        # Add per-sample summary dicts mimicking overlay_key.json.
        for s in counts:
            key[s] = {"status": "prepared", "n": 12, "n_candidates": 50}

        all_codes = sorted(c for c, v in key.items() if "sample" in v)
        self.assertEqual(len(all_codes), 288)

        # All blank -> pending, incomplete.
        blank_res = rw.score_review_marks(
            [_blank_row(c) for c in all_codes],
            key,
            expected_total_overlays=288,
        )
        self.assertEqual(blank_res["cohort"]["total_expected"], 288)
        self.assertEqual(blank_res["cohort"]["total_blank"], 288)
        self.assertEqual(blank_res["cohort"]["total_missing"], 0)
        self.assertEqual(blank_res["cohort"]["status"], "pending")
        self.assertFalse(blank_res["cohort"]["review_complete"])
        self.assertTrue(blank_res["cohort"]["expected_count_match"])

        # 287 pass + 1 missing -> pass not finished (review_complete=False).
        partial_res = rw.score_review_marks(
            [_pass_row(c) for c in all_codes[:-1]],
            key,
            expected_total_overlays=288,
        )
        self.assertEqual(partial_res["cohort"]["total_missing"], 1)
        self.assertEqual(partial_res["cohort"]["status"], "pass")
        self.assertFalse(partial_res["cohort"]["review_complete"])

        # 288 pass -> pass and complete.
        full_res = rw.score_review_marks(
            [_pass_row(c) for c in all_codes],
            key,
            expected_total_overlays=288,
        )
        self.assertEqual(full_res["cohort"]["status"], "pass")
        self.assertTrue(full_res["cohort"]["review_complete"])

        # Wrong expected_total_overlays blocks completion and marks cohort invalid.
        mismatch_res = rw.score_review_marks(
            [_pass_row(c) for c in all_codes],
            key,
            expected_total_overlays=289,
        )
        self.assertFalse(mismatch_res["cohort"]["expected_count_match"])
        self.assertFalse(mismatch_res["cohort"]["review_complete"])
        self.assertEqual(mismatch_res["cohort"]["status"], "invalid")

    def test_unknown_and_duplicate_codes_rejected(self):
        key = _make_key({"S1": 2})
        with self.assertRaises(ValueError):
            rw.score_review_marks([_pass_row("UNKNOWN")], key)
        with self.assertRaises(ValueError):
            rw.score_review_marks([_pass_row("S1_00"), _pass_row("S1_00")], key)
        with self.assertRaises(ValueError):
            rw.score_review_marks([_pass_row("")], key)

    def test_malformed_nonfinite_out_of_window_and_invalid_values(self):
        key = _make_key({"S1": 1})
        bad_rows = [
            {**_pass_row("S1_00"), "he_x_um": "abc"},
            {**_pass_row("S1_00"), "he_x_um": "nan"},
            {**_pass_row("S1_00"), "tx_y_um": "inf"},
            {**_pass_row("S1_00"), "tx_x_um": "-inf"},
            {**_pass_row("S1_00"), "he_y_um": "-0.01"},
            {**_pass_row("S1_00"), "tx_x_um": "30.01"},
            {**_pass_row("S1_00"), "usable(y/n)": "maybe"},
            {**_pass_row("S1_00"), "tx_y_um": ""},
            {**_blank_row("S1_00"), "note": "ambiguous comment without decision"},
        ]
        for row in bad_rows:
            res = rw.score_review_marks([row], key)["per_sample"]["S1"]
            self.assertEqual(res["n_invalid"], 1, row)
            self.assertEqual(res["status"], "invalid", row)
            self.assertFalse(res["review_complete"], row)
            with self.assertRaises(ValueError):
                rw.score_review_marks([row], key, strict=True)


class TestBlindingAndFraming(unittest.TestCase):
    def test_blinded_queue_hides_batch_by_default(self):
        codes = [f"c{i:02d}" for i in range(10)]
        prio = ["c02", "c05", "c09"]
        q = rw.build_blinded_queue(codes, priority_codes=prio, seed=42)
        self.assertEqual(len(q), 10)
        self.assertEqual({e["code"] for e in q}, set(codes))
        self.assertTrue(all(set(e.keys()) == {"code"} for e in q))
        self.assertEqual({e["code"] for e in q[:3]}, set(prio))

        q_labeled = rw.build_blinded_queue(
            codes, priority_codes=prio, seed=42, include_priority_batch=True
        )
        self.assertEqual([e["batch"] for e in q_labeled[:3]], ["priority"] * 3)
        self.assertEqual([e["batch"] for e in q_labeled[3:]], ["standard"] * 7)

        with self.assertRaises(ValueError):
            rw.build_blinded_queue(codes + ["c00"])
        with self.assertRaises(ValueError):
            rw.build_blinded_queue(codes, priority_codes=["missing"])

    def test_write_blinded_review_csv_matches_original_schema(self):
        q = rw.build_blinded_queue(["a1", "b2", "c3"], seed=1)
        with tempfile.TemporaryDirectory() as tmp:
            out = rw.write_blinded_review_csv(Path(tmp) / "review.csv", q)
            with out.open(encoding="utf-8") as fh:
                rows = list(csv.reader(fh))
            self.assertEqual(tuple(rows[0]), rw.REVIEW_COLUMNS)
            self.assertEqual(len(rows), 4)
            for row in rows[1:]:
                self.assertEqual(row[1:], ["", "", "", "", "", ""])

    def test_verify_overlay_framing_analytical_bounds(self):
        res = rw.verify_overlay_framing(
            [[100.0, 200.0], [100.1, 200.15], [150.2125, 250.3]],
            pixel_um=0.2125,
            window_um=30.0,
        )
        self.assertEqual(res["crop_px"], 143)
        self.assertEqual(res["analytical_axis_min_um"], 0.0875)
        self.assertEqual(res["analytical_axis_max_um"], 0.3)
        self.assertGreaterEqual(res["dx_min_um"], res["analytical_axis_min_um"])
        self.assertLessEqual(res["dx_max_um"], res["analytical_axis_max_um"])
        self.assertLess(res["radial_max_um"], 0.43)


if __name__ == "__main__":
    unittest.main()
