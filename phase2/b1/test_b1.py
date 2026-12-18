"""Regression tests for the B1 build helpers. Synthetic fixtures only; no network."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np

from phase2.b1 import build, fetch, overlays, receipt_audit, splits


class FetchTests(unittest.TestCase):
    def test_select_files(self):
        files = ["S_x_embeddings.npy.gz", "S_x_registered_HE.tif.gz", "S_out.tar.gz",
                 "S_out_transcripts.csv.gz"]
        self.assertEqual(fetch.select_files(files),
                         {"transcripts": "S_out_transcripts.csv.gz", "he": "S_x_registered_HE.tif.gz"})
        self.assertEqual(fetch.select_files(["a_registered_HE.tiff.gz", "b_transcripts.csv.gz"])["he"],
                         "a_registered_HE.tiff.gz")

    def test_select_files_rejects_ambiguity(self):
        with self.assertRaises(ValueError):
            fetch.select_files(["a_registered_HE.tif.gz", "b_registered_HE.tif.gz", "t_transcripts.csv.gz"])
        with self.assertRaises(ValueError):
            fetch.select_files(["a_registered_HE.tif.gz"])

    def test_url(self):
        self.assertEqual(fetch.url_for("GSMTEST001", "f.gz"),
                         "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSMTESTnnn/GSMTEST001/suppl/f.gz")

    def test_sha256_is_raw_bytes(self):
        import hashlib
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "f"
            p.write_bytes(b"a\r\nb")
            self.assertEqual(fetch.sha256_file(p), hashlib.sha256(b"a\r\nb").hexdigest())


class HeaderTests(unittest.TestCase):
    def test_length_from_final_response(self):
        h = "HTTP/1.1 301 Moved\r\nContent-Length: 0\r\n\r\nHTTP/1.1 200 OK\r\nContent-Length: 42\r\n\r\n"
        self.assertEqual(fetch.parse_length(h), 42)

    def test_missing_or_error_gives_none(self):
        self.assertIsNone(fetch.parse_length(""))
        self.assertIsNone(fetch.parse_length("HTTP/1.1 200 OK\r\n\r\n"))
        self.assertIsNone(fetch.parse_length("HTTP/1.1 503 Busy\r\nContent-Length: 10\r\n\r\n"))


class ScheduleTests(unittest.TestCase):
    def test_peak_model_covers_pilots(self):
        measured = [(116_449_531, 0.93), (185_050_503, 1.14), (230_808_486, 1.12), (592_273_160, 2.80)]
        for size, gb in measured:
            self.assertGreaterEqual(build.predicted_peak_gb(size), gb * 0.99)

    def test_heavy_job_runs_alone(self):
        self.assertTrue(build.admissible(5.0, [], 10, 3))
        self.assertFalse(build.admissible(5.0, [1.0], 10, 3))
        self.assertFalse(build.admissible(1.0, [5.0], 10, 3))

    def test_light_jobs_respect_budget_and_count(self):
        self.assertTrue(build.admissible(2.0, [2.0, 2.0], 10, 3))
        self.assertFalse(build.admissible(2.0, [2.0, 2.0, 2.0], 10, 3))
        self.assertFalse(build.admissible(2.9, [2.9, 2.9, 2.9], 10, 4))

    def test_ready_writes_checksums(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "inputs" / "S").mkdir(parents=True)
            recs = [dict(sample="S", kind="he", name="h", local_sha256="aa"),
                    dict(sample="S", kind="transcripts", name="t", local_sha256="bb"),
                    dict(sample="T", kind="he", name="h2", local_sha256="cc")]
            (Path(d) / "fetch.jsonl").write_text("\n".join(map(json.dumps, recs)))
            self.assertEqual(set(build.ready(d)), {"S"})
            self.assertEqual((Path(d) / "inputs/S/SHA256SUMS").read_text(), "aa *h\nbb *t\n")

    def test_compare_requires_all_hashes(self):
        with tempfile.TemporaryDirectory() as d:
            h = dict(X="x", Y="y", row_id="r", genes="g", shape_X=[2, 6], shape_Y=[2, 3])
            for name, hashes in (("a", h), ("b", dict(h)), ("c", dict(h, X="other")), ("d", {})):
                (Path(d) / name).mkdir()
                (Path(d) / name / "result.json").write_text(json.dumps(dict(hashes=hashes)))
            self.assertTrue(build.compare_dirs(Path(d) / "a", Path(d) / "b")["passed"])
            self.assertFalse(build.compare_dirs(Path(d) / "a", Path(d) / "c")["passed"])
            self.assertFalse(build.compare_dirs(Path(d) / "d", Path(d) / "d")["passed"])


class SplitTests(unittest.TestCase):
    def setUp(self):
        self.ipf = [f"I{i}" for i in range(7)]
        self.ctrl = [f"C{i}" for i in range(6)]

    def test_documented_counts(self):
        r = splits.compare(7, 6)
        self.assertEqual((r["reserve22"]["sets4"], r["reserve22"]["sets8"]), (3, 0))
        self.assertEqual((r["reserve11"]["sets4"], r["reserve11"]["sets8"]), (60, 5))
        self.assertEqual(r["reserve11"]["matched_pairs"], 180)
        cv = r["nested_cv_inner_dev"]
        self.assertEqual((cv["folds"], cv["tested_donors"]), (7, 13))
        self.assertTrue(cv["equal_weights"] and cv["uniform"])
        self.assertEqual((cv["per_fold"]["sets4"], cv["per_fold"]["sets8"]), (60, 5))

    def test_sets_are_balanced_and_disjoint_groups(self):
        for s in splits.balanced_sets(self.ipf, self.ctrl, 4):
            self.assertEqual(sum(d.startswith("I") for d in s), 2)
            self.assertEqual(len(set(s)), 4)

    def test_nested_pairs_are_subsets(self):
        s4 = splits.balanced_sets(self.ipf[:5], self.ctrl[:4], 4)
        s8 = splits.balanced_sets(self.ipf[:5], self.ctrl[:4], 8)
        for i, j in splits.nested_pairs(s4, s8):
            self.assertTrue(set(s4[i]) <= set(s8[j]))
        # Each 4-set sits in the 8-sets that omit one of the three other IPF donors.
        self.assertEqual(len(splits.nested_pairs(s4, s8)), 60 * 3)

    def test_folds_cover_every_donor_once_by_weight(self):
        folds = splits.outer_folds(self.ipf, self.ctrl)
        total = {}
        for w in splits.donor_weights(folds):
            for d, v in w.items():
                total[d] = total.get(d, 0) + v
        self.assertEqual(set(total), set(self.ipf) | set(self.ctrl))
        self.assertTrue(all(abs(v - 1) < 1e-12 for v in total.values()))

    def test_assemble_keeps_test_rna_out(self):
        donors = ["a", "a", "b", "c"]
        r = splits.assemble(["a", "b"], ["c"], donors)
        self.assertEqual(r["model_inputs"], dict(X_train=[0, 1, 2], Y_train=[0, 1, 2], X_query=[3]))
        self.assertNotIn("Y_test", r["model_inputs"])
        with self.assertRaises(ValueError):
            splits.assemble(["a"], ["a"], donors)
        with self.assertRaises(ValueError):
            splits.assemble(["z"], ["c"], donors)


class OverlayTests(unittest.TestCase):
    def test_pick_is_even_and_bounded(self):
        self.assertEqual(list(overlays.pick(np.zeros((5, 4)), 12)), [0, 1, 2, 3, 4])
        idx = overlays.pick(np.zeros((60, 4)), 12)
        self.assertEqual((len(idx), idx[0], idx[-1]), (12, 0, 59))

    def test_window_is_centred(self):
        c0, c1, r0, r1 = overlays.window_px((21.25, 42.5), 0.2125)
        self.assertEqual(((c0 + c1 - 1) / 2, (r0 + r1 - 1) / 2), (100, 200))


class ReceiptAuditTests(unittest.TestCase):
    def test_tree_files_matches_handoff_hashing(self):
        with tempfile.TemporaryDirectory() as d:
            run = lambda *a: subprocess.run(["git", *a], cwd=d, check=True, capture_output=True)
            run("init", "-q")
            base = Path(d) / "phase2/feasibility/recovery"
            base.mkdir(parents=True)
            (base / "a.md").write_bytes(b"x\r\ny\n")
            (base / "b.py").write_bytes(b"pass\n")
            run("add", ".")
            run("-c", "user.email=t@t", "-c", "user.name=t", "commit", "-qm", "t")
            got = receipt_audit.tree_files("HEAD", "phase2/feasibility/recovery", Path(d))
            self.assertEqual(got["a.md"], receipt_audit.digest(b"x\ny\n"))
            self.assertEqual(set(got), {"a.md", "b.py"})


if __name__ == "__main__":
    unittest.main()
