"""Unit tests for candidate protocol v2 (panel-s01). Synthetic fixtures only; no network."""
import gzip
import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

from phase2 import design

_MOD_PATH = Path(__file__).with_name("protocol_v2.py")
_SPEC = importlib.util.spec_from_file_location("panel_s01_protocol_v2", _MOD_PATH)
pv2 = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(pv2)


def _write_tx_gz(path, rows):
    """Write synthetic Xenium-like transcripts.csv.gz from (cell_id, nuc, gene, x, y, qv) tuples."""
    header = "cell_id,overlaps_nucleus,feature_name,x_location,y_location,qv\n"
    lines = [header]
    for cell_id, nuc, gene, x, y, qv in rows:
        lines.append(f"{cell_id},{nuc},{gene},{x},{y},{qv}\n")
    with gzip.open(path, "wt", encoding="utf-8") as f:
        f.writelines(lines)


class LockedPanelTests(unittest.TestCase):
    def test_valid_sorted_panel(self):
        panel = ["A1", "B2", "C3"]
        sha = pv2.panel_sha256(panel)
        got = pv2.verify_locked_panel(panel, expected_len=3, expected_sha256=sha)
        self.assertEqual(got, tuple(panel))

    def test_rejects_duplicate_names(self):
        with self.assertRaises(ValueError):
            pv2.verify_locked_panel(["A1", "A1", "B2"], expected_len=3, expected_sha256=None)

    def test_rejects_casefold_collision(self):
        with self.assertRaises(ValueError):
            pv2.verify_locked_panel(["A1", "a1", "B2"], expected_len=3, expected_sha256=None)

    def test_rejects_unsorted_panel(self):
        with self.assertRaises(ValueError):
            pv2.verify_locked_panel(["B2", "A1", "C3"], expected_len=3, expected_sha256=None)

    def test_rejects_sha_mismatch(self):
        with self.assertRaises(ValueError):
            pv2.verify_locked_panel(["A1", "B2"], expected_len=2, expected_sha256="0" * 64)

    def test_rejects_control_prefix_in_panel(self):
        with self.assertRaises(ValueError):
            pv2.verify_locked_panel(["A1", "NegControlProbe_1"], expected_len=2, expected_sha256=None)


class PreQVTargetVerificationTests(unittest.TestCase):
    def test_all_low_qv_distinguished_from_missing(self):
        panel = ["A1", "B2", "VPREB3"]
        rep = pv2.verify_raw_targets(
            raw_non_control_counts={"A1": 5, "B2": 3, "VPREB3": 2},
            kept_non_control_counts={"A1": 4, "B2": 3},
            panel=panel,
        )
        self.assertTrue(rep["passed"])
        self.assertEqual(rep["missing_raw_targets"], [])
        self.assertEqual(rep["measured_zero_retained"], {"VPREB3": 2})

    def test_missing_raw_target_fails_no_silent_zero_fill(self):
        panel = ["A1", "B2", "VPREB3"]
        rep = pv2.verify_raw_targets(
            raw_non_control_counts={"A1": 5, "B2": 3},
            kept_non_control_counts={"A1": 5, "B2": 3},
            panel=panel,
        )
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["missing_raw_targets"], ["VPREB3"])
        self.assertEqual(rep["measured_zero_retained"], {})

    def test_unexpected_non_control_target_fails(self):
        panel = ["A1", "B2"]
        rep = pv2.verify_raw_targets(
            raw_non_control_counts={"A1": 1, "B2": 1, "EXTRA": 1},
            kept_non_control_counts={"A1": 1, "B2": 1, "EXTRA": 1},
            panel=panel,
        )
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["unexpected_raw_targets"], ["EXTRA"])

    def test_ambiguous_casefold_target_flagged(self):
        panel = ["A1", "B2"]
        rep = pv2.verify_raw_targets(
            raw_non_control_counts={"A1": 1, "a1": 1, "B2": 1},
            kept_non_control_counts={"A1": 1, "B2": 1},
            panel=panel,
        )
        self.assertFalse(rep["passed"])
        self.assertEqual(rep["ambiguous_casefold_targets"], ["a1"])

    def test_qv_threshold_exact_20_kept_below_dropped(self):
        panel = ["A1", "B2", "C3"]
        rows = [
            ("c1", 1, "A1", 1.0, 2.0, 20.0),      # exact boundary -> KEEP
            ("c1", 1, "B2", 1.0, 2.0, 19.9999),   # below -> DROP
            ("c1", 1, "C3", 1.0, 2.0, 25.0),      # above -> KEEP
            ("c1", 0, "NegControl_1", 1.0, 2.0, 40.0),  # control -> DROP
            ("c1", 0, "Blank_1", 1.0, 2.0, 5.0),        # control + low QV -> DROP
        ]
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "tx.csv.gz"
            _write_tx_gz(p, rows)
            out = pv2.read_transcripts_v2(p, panel, qv_min=20.0)
        self.assertTrue(out["target_report"]["passed"])
        self.assertEqual(out["tally"]["n_raw"], 5)
        self.assertEqual(out["tally"]["n_control"], 2)
        self.assertEqual(out["tally"]["n_control_low_qv"], 1)
        self.assertEqual(out["tally"]["n_low_qv"], 2)
        self.assertEqual(out["tally"]["n_qv_eq_threshold"], 1)
        self.assertEqual(out["tally"]["n_kept"], 2)
        self.assertEqual(sorted(out["feature"].tolist()), ["A1", "C3"])
        self.assertEqual(out["target_report"]["measured_zero_retained"], {"B2": 1})

    def test_reordered_inputs_preserve_locked_panel_order(self):
        panel = ["A1", "B2", "C3"]
        rows_a = [
            ("c1", 1, "C3", 1.0, 1.0, 30.0),
            ("c1", 1, "A1", 2.0, 2.0, 30.0),
            ("c1", 1, "B2", 3.0, 3.0, 30.0),
        ]
        rows_b = list(reversed(rows_a))
        with tempfile.TemporaryDirectory() as d:
            pa, pb = Path(d) / "a.csv.gz", Path(d) / "b.csv.gz"
            _write_tx_gz(pa, rows_a)
            _write_tx_gz(pb, rows_b)
            ra = pv2.read_transcripts_v2(pa, panel, qv_min=20.0)
            rb = pv2.read_transcripts_v2(pb, panel, qv_min=20.0)
        self.assertEqual(ra["target_report"]["panel_sha256"], rb["target_report"]["panel_sha256"])
        self.assertEqual(ra["target_report"]["panel_sha256"], pv2.panel_sha256(panel))
        self.assertEqual(ra["tally"], rb["tally"])


class DownstreamPanelChecksTests(unittest.TestCase):
    def test_insert_zero_column_exact(self):
        full = ["A1", "B2", "VPREB3", "Z9"]
        without = ["A1", "B2", "Z9"]
        mat = np.array([[1, 2, 3], [4, 5, 6]], dtype=np.float32)
        got = pv2.insert_zero_column(mat, without, "VPREB3", full)
        exp = np.array([[1, 2, 0, 3], [4, 5, 0, 6]], dtype=np.float32)
        np.testing.assert_array_equal(got, exp)
        with self.assertRaises(ValueError):
            pv2.insert_zero_column(mat, ["B2", "A1", "Z9"], "VPREB3", full)

    def test_project_genes_subset_and_missing(self):
        panel = [f"G{i:03d}" for i in range(343)]
        counts = np.arange(2 * 343, dtype=np.int64).reshape(2, 343)
        subset = panel[:336]
        proj = pv2.project_genes(counts, panel, subset)
        self.assertEqual(proj.shape, (2, 336))
        np.testing.assert_array_equal(proj, counts[:, :336])
        with self.assertRaises(ValueError):
            pv2.project_genes(counts, panel, ["NOT_IN_PANEL"])

    def test_normalize_counts_and_zero_total_tiles(self):
        counts = np.array([
            [10, 30, 0],
            [0, 0, 0],
            [1, 1, 2],
        ], dtype=np.int64)
        norm, zero_mask = pv2.normalize_counts(counts, scale=10_000.0)
        np.testing.assert_array_equal(zero_mask, np.array([False, True, False]))
        self.assertTrue(np.isfinite(norm).all())
        np.testing.assert_array_equal(norm[1], np.zeros(3))
        expected_row0 = np.log1p(np.array([2500.0, 7500.0, 0.0]))
        np.testing.assert_allclose(norm[0], expected_row0, rtol=1e-12, atol=1e-12)

    def test_constant_truth_gene_excluded_from_pcc(self):
        # Gene 1 is constant zero in truth (mimicking VPREB3 in B19).
        patients = ["P1", "P1", "P1"]
        samples = ["S1", "S1", "S1"]
        truth = np.array([
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
        ])
        pred_a = np.array([
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
        ])
        pred_b = np.array([
            [0.0, 0.5],
            [1.0, 0.5],
            [2.0, 0.5],
        ])
        sa = design.score(patients, samples, truth, pred_a)["P1"]
        sb = design.score(patients, samples, truth, pred_b)["P1"]
        # Constant-truth gene excluded from PCC in both cases (PCC stays 1.0),
        # while MSE reflects nonzero prediction error on that gene.
        self.assertAlmostEqual(sa["pcc"], 1.0, places=12)
        self.assertAlmostEqual(sb["pcc"], 1.0, places=12)
        self.assertEqual(sa["n_degenerate"], 1)
        self.assertEqual(sa["mse"], 0.0)
        self.assertGreater(sb["mse"], 0.0)


if __name__ == "__main__":
    unittest.main()
