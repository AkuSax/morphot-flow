"""Synthetic-fixture tests for TMA5 candidate gating. No real donor, sample or mark is used."""
import csv
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from phase2.production.s05.tma5_extension import (
    eligible_donors,
    expansion_preview,
    load_candidates,
    review_status,
)

BASE_IPF = [f"SYN-IPF-{i:02d}" for i in range(7)]
BASE_CTRL = [f"SYN-CTRL-{i:02d}" for i in range(6)]
RELEASE_HEADER = ["accession", "sample", "donor", "diagnosis", "array", "title_run",
                  "metadata_run", "filename_date", "image", "legacy_name", "source"]
REVIEW_HEADER = ["code", "he_x_um", "he_y_um", "tx_x_um", "tx_y_um", "usable(y/n)", "note"]
# Candidate order in the release map: IPF, IPF, Control, IPF, IPF, Control.
CAND_DX = ["IPF", "IPF", "Control", "IPF", "IPF", "Control"]
KINDS = ["pass", "fail", "pending", "incomplete", "invalid", "pass_incomplete"]


def _release_rows():
    rows = []
    for i, dx in enumerate(CAND_DX):
        rows.append(dict(accession=f"GSM{i}", sample=f"syn{i}", donor=f"SYN-CAND-{i}",
                         diagnosis=dx, array="5", title_run="1", metadata_run="1",
                         filename_date="", image=f"img{i}.tif.gz", legacy_name="", source="synthetic"))
    # Non-candidates that must be filtered out: no image, and a non-IPF/control diagnosis.
    rows.append(dict(accession="GSMX", sample="synx", donor="SYN-X", diagnosis="IPF",
                     array="5", title_run="1", metadata_run="1", filename_date="",
                     image="", legacy_name="", source="synthetic"))
    rows.append(dict(accession="GSMY", sample="syny", donor="SYN-Y", diagnosis="ILD",
                     array="5", title_run="1", metadata_run="1", filename_date="",
                     image="img9.tif.gz", legacy_name="", source="synthetic"))
    return rows


def _rows_for(kind, i):
    """Return 12 (code, he, tx, usable) tuples for one sample of the given kind."""
    far, near = ("0", "0", "10", "10"), ("0", "0", "1", "1")
    blank = ("", "", "", "")
    specs = {
        "pass": [near] * 10 + [far] * 2,
        "fail": [near] * 3 + [far] * 9,
        "pending": [blank] * 12,
        "incomplete": [near] * 5 + [blank] * 7,
        "invalid": [("abc", "0", "1", "1")] + [near] * 11,
        "pass_incomplete": [near] * 10 + [blank] * 2,
    }[kind]
    out = []
    for j, cells in enumerate(specs):
        code = f"c{i}-{j:02d}"
        if cells == blank:
            out.append((code, "", "", "", "", "", ""))
        else:
            x0, y0, x1, y1 = cells
            out.append((code, x0, y0, x1, y1, "y", ""))
    return out


class Fixture:
    def __init__(self, root, kinds):
        self.root = Path(root)
        self.release = self.root / "release.csv"
        self.sheet = self.root / "review.csv"
        self.key = self.root / "overlay_key.json"
        with self.release.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=RELEASE_HEADER)
            w.writeheader()
            w.writerows(_release_rows())
        key, lines = {}, []
        for i, kind in enumerate(kinds):
            rows = _rows_for(kind, i)
            for j, (code, *_rest) in enumerate(rows):
                key[code] = dict(sample=f"extra{i}", landmark_row=j, centre_um=[0.0, 0.0])
            key[f"extra{i}"] = dict(status="prepared", n=12, n_candidates=20)
            lines.extend(rows)
        self.key.write_text(json.dumps(key), encoding="utf-8")
        with self.sheet.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(REVIEW_HEADER)
            for code, x0, y0, x1, y1, usable, note in lines:
                w.writerow([code, x0, y0, x1, y1, usable, note])


def _statuses_all(kind):
    return {f"TMA5-{i + 1:02d}": kind for i in range(6)}


class LoadCandidatesTest(unittest.TestCase):
    def test_selects_six_registered_ipf_and_control_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = Fixture(tmp, ["pending"] * 6)
            cands = load_candidates(fx.release)
            self.assertEqual([c.diagnosis for c in cands], CAND_DX)
            self.assertEqual([c.review_key for c in cands], [f"extra{i}" for i in range(6)])
            self.assertEqual([c.label for c in cands], [f"TMA5-{i:02d}" for i in range(1, 7)])
            self.assertNotIn("SYN-X", repr(cands))

    def test_rejects_wrong_candidate_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = Fixture(tmp, ["pending"] * 6)
            rows = [r for r in _release_rows() if r["donor"] != "SYN-CAND-5"]
            with fx.release.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=RELEASE_HEADER)
                w.writeheader()
                w.writerows(rows)
            with self.assertRaises(ValueError):
                load_candidates(fx.release)


class ReviewStatusTest(unittest.TestCase):
    KINDS = ["pass", "fail", "pending", "incomplete", "invalid", "pass_incomplete"]

    def test_rules_map_to_three_states(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = Fixture(tmp, self.KINDS)
            cands = load_candidates(fx.release)
            st = review_status(cands, fx.sheet, fx.key)
            self.assertEqual(st, {
                "TMA5-01": "pass",
                "TMA5-02": "fail",
                "TMA5-03": "pending",
                "TMA5-04": "pending",   # 5 within, 7 blank: still reachable, not passed
                "TMA5-05": "fail",      # malformed value
                "TMA5-06": "pending",   # threshold met but review incomplete
            })

    def test_read_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            fx = Fixture(tmp, self.KINDS)
            digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
            before = digest(fx.sheet)
            review_status(load_candidates(fx.release), fx.sheet, fx.key)
            self.assertEqual(digest(fx.sheet), before)


class EligibilityTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        fx = Fixture(self.tmp.name, KINDS)
        self.cands = load_candidates(fx.release)
        self.statuses = review_status(self.cands, fx.sheet, fx.key)

    def tearDown(self):
        self.tmp.cleanup()

    def test_default_excludes_everything(self):
        all_pass = _statuses_all("pass")
        got = eligible_donors(BASE_IPF, BASE_CTRL, self.cands, all_pass)
        self.assertEqual(got.ipf, tuple(BASE_IPF))
        self.assertEqual(got.controls, tuple(BASE_CTRL))
        self.assertEqual(got.added, ())

    def test_pending_and_failed_excluded_even_with_flag(self):
        pending = _statuses_all("pending")
        failed = _statuses_all("fail")
        for st in (pending, failed):
            got = eligible_donors(BASE_IPF, BASE_CTRL, self.cands, st, include_tma5=True)
            self.assertEqual(got.ipf, tuple(BASE_IPF))
            self.assertEqual(got.controls, tuple(BASE_CTRL))
            self.assertEqual(got.added, ())

    def test_only_passed_candidates_added(self):
        got = eligible_donors(BASE_IPF, BASE_CTRL, self.cands, self.statuses, include_tma5=True)
        self.assertEqual(got.added, ("TMA5-01",))
        self.assertEqual(got.ipf, tuple(BASE_IPF) + ("SYN-CAND-0",))
        self.assertEqual(got.controls, tuple(BASE_CTRL))

    def test_rejects_candidate_overlapping_base(self):
        base = BASE_IPF + ["SYN-CAND-0"]
        with self.assertRaises(ValueError):
            eligible_donors(base, BASE_CTRL, self.cands, self.statuses, include_tma5=True)


class ExpansionPreviewTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        fx = Fixture(self.tmp.name, ["pass"] * 6)
        self.cands = load_candidates(fx.release)

    def tearDown(self):
        self.tmp.cleanup()

    def _counts(self, passed_labels):
        st = {c.label: ("pass" if c.label in passed_labels else "pending") for c in self.cands}
        p = expansion_preview(BASE_IPF, BASE_CTRL, self.cands, st, include_tma5=True)
        return p["four_donor_sets"], p["eight_donor_sets"], p["nested_pairs"], p

    def test_default_preview_is_base_13(self):
        st = _statuses_all("pass")
        p = expansion_preview(BASE_IPF, BASE_CTRL, self.cands, st)
        self.assertEqual((p["n_ipf"], p["n_control"], p["n_donors"]), (7, 6, 13))
        self.assertEqual(p["added"], ())
        self.assertFalse(p["feasible"])

    def test_counts_match_report_table(self):
        # 13: base only. 16: one IPF + both controls. 17: two IPF + both controls. 19: all six.
        cases = {
            13: (),
            16: ("TMA5-01", "TMA5-03", "TMA5-06"),
            17: ("TMA5-01", "TMA5-02", "TMA5-03", "TMA5-06"),
            19: tuple(c.label for c in self.cands),
        }
        expected = {13: (3, 0, 0), 16: (36, 1, 36), 17: (60, 5, 180), 19: (126, 35, 1260)}
        for n, labels in cases.items():
            four, eight, nested, p = self._counts(set(labels))
            self.assertEqual(p["n_donors"], n)
            self.assertEqual((four, eight, nested), expected[n], msg=f"{n} donors")
            self.assertEqual(p["feasible"], expected[n][1] > 0)

    def test_all_six_gives_11_ipf_and_8_control(self):
        st = _statuses_all("pass")
        p = expansion_preview(BASE_IPF, BASE_CTRL, self.cands, st, include_tma5=True)
        self.assertEqual((p["n_ipf"], p["n_control"]), (11, 8))
        self.assertEqual(p["eight_donor_sets"], 35)


if __name__ == "__main__":
    unittest.main()
