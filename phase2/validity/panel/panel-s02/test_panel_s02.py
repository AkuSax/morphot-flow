"""Offline unit tests for panel-s02 verification utilities."""
from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

try:
    from . import verify_panel_s02 as vp2
except ImportError:
    _MOD_PATH = Path(__file__).with_name("verify_panel_s02.py")
    _SPEC = importlib.util.spec_from_file_location("panel_s02_verify", _MOD_PATH)
    vp2 = importlib.util.module_from_spec(_SPEC)
    _SPEC.loader.exec_module(vp2)


def _panel_sha(names):
    return hashlib.sha256("\n".join(names).encode("utf-8")).hexdigest()


def _write_fixture(
    base: Path,
    panel: list[str],
    row_ids: list[str],
    X: np.ndarray,
    Y: np.ndarray,
    measured_zero: dict[str, int] | None = None,
    unexpected: list[str] | None = None,
    missing: list[str] | None = None,
    reg_peak: dict | None = None,
    n_unassigned: int = 2,
    n_raw: int = 100,
    n_control: int = 5,
    n_low_qv: int = 10,
    panel_passed: bool = True,
):
    base.mkdir(parents=True, exist_ok=True)
    np.save(base / "X.npy", X)
    np.save(base / "Y.npy", Y)
    (base / "row_ids.txt").write_text("\n".join(row_ids), encoding="utf-8")
    patch_sum = int(Y.sum())
    filtered = patch_sum + n_unassigned
    mz = measured_zero or {}
    unexp = unexpected or []
    miss = missing or []
    n_raw_u = len(panel) - len(miss) + len(unexp)
    n_kept_u = len(panel) - len(miss) - len(mz)
    reg = reg_peak or dict(
        dx_um=0.0,
        dy_um=0.0,
        r_peak=0.55,
        r_zero=0.55,
        r_median=0.18,
        peak_on_grid_edge=False,
        n_nuclear=50,
        passed=True,
    )
    res = dict(
        steps=dict(
            hashes=dict(match=True, source="SHA256SUMS", sha256=["a", "b"]),
            transcripts=dict(n_raw=n_raw, n_low_qv=n_low_qv, n_control=n_control, n_kept=filtered),
        ),
        criteria=dict(
            panel=dict(
                passed=panel_passed,
                panel_sha256=_panel_sha(panel),
                n_raw_non_control_unique=n_raw_u,
                n_kept_non_control_unique=n_kept_u,
                missing_raw_targets=miss,
                unexpected_raw_targets=unexp,
                ambiguous_casefold_targets=[],
                inconsistent_kept_targets=[],
                measured_zero_retained=mz,
            ),
            counts=dict(patch_sum=patch_sum, unassigned=n_unassigned, filtered=filtered, passed=True),
            registration_peak=reg,
            batch=dict(check_samples=True, passed=True, error=None),
        ),
        hashes=dict(genes=_panel_sha(panel), shape_X=list(X.shape), shape_Y=list(Y.shape)),
        wall_s=1.23,
    )
    (base / "result.json").write_text(json.dumps(res), encoding="utf-8")


class RowIdAndInputDiscoveryTests(unittest.TestCase):
    def test_parse_tile_coords_valid(self):
        coords = vp2._parse_tile_coords_from_row_ids(["S1:x256:y512:s256", "S1:x512:y768:s256"])
        self.assertEqual(coords, [(256, 512, 256), (512, 768, 256)])

    def test_parse_tile_coords_rejects_malformed(self):
        self.assertIsNone(vp2._parse_tile_coords_from_row_ids(["S1:bad"]))

    def test_find_input_files_accepts_tiff_gz(self):
        with tempfile.TemporaryDirectory() as tmp:
            sdir = Path(tmp) / "S01"
            sdir.mkdir()
            (sdir / "S01_transcripts.csv.gz").write_bytes(b"tx")
            (sdir / "S01_registered_HE.tiff.gz").write_bytes(b"he")
            (sdir / "SHA256SUMS").write_text("", encoding="utf-8")
            tx, he, sums, tx_src, he_src = vp2._find_input_files(sdir, None, "S01")
            self.assertIsNotNone(tx)
            self.assertIsNotNone(he)
            self.assertIsNotNone(sums)
            self.assertEqual((tx_src, he_src), ("inputs", "inputs"))

    def test_verify_input_hashes_v1_fallback(self):
        with tempfile.TemporaryDirectory() as tmp:
            t = Path(tmp) / "a.gz"
            h = Path(tmp) / "b.gz"
            t.write_bytes(b"hello")
            h.write_bytes(b"world")
            pair = sorted([
                hashlib.sha256(b"hello").hexdigest(),
                hashlib.sha256(b"world").hexdigest(),
            ])
            ok = vp2.verify_input_hashes(t, h, None, pair)
            self.assertTrue(ok["match"])
            self.assertEqual(ok["source"], "v1_result_hashes")
            bad = vp2.verify_input_hashes(t, h, None, ["0" * 64, "1" * 64])
            self.assertFalse(bad["match"])


class CompareV2ToV1Tests(unittest.TestCase):
    def setUp(self):
        self.panel = ["G1", "G2", "VPREB3"]
        self.rids = ["S1:x0:y0:s256", "S1:x256:y0:s256"]
        self.X = np.array([[1.0, 2.0], [3.0, 4.0]], dtype=np.float32)
        self.Y = np.array([[10, 5, 0], [3, 7, 2]], dtype=np.int64)

    def test_exact_match_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y)
            _write_fixture(v2, self.panel, self.rids, self.X, self.Y)
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertTrue(res["all_checks_pass"])
            self.assertTrue(res["reg_bitwise_exact"])
            self.assertTrue(res["tile_coords_exact"])
            self.assertEqual(res["Y_mode"], "exact_v1")

    def test_v1_plus_zero_column_passes_for_measured_zero(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            Y_v1 = np.array([[10, 5], [3, 7]], dtype=np.int64)
            Y_v2 = np.array([[10, 5, 0], [3, 7, 0]], dtype=np.int64)
            _write_fixture(v1, ["G1", "G2"], self.rids, self.X, Y_v1)
            _write_fixture(
                v2, self.panel, self.rids, self.X, Y_v2, measured_zero={"VPREB3": 82}
            )
            res = vp2.compare_v2_to_v1(v2, v1, self.panel, expected_zero_gene="VPREB3")
            self.assertTrue(res["all_checks_pass"])
            self.assertTrue(res["zero_gene_info"]["col_all_zero"])
            self.assertEqual(res["zero_gene_info"]["index"], 2)

    def test_tiny_float_reg_diff_within_tol_passes_and_records_diff(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            r1 = dict(dx_um=0.0, dy_um=0.0, r_peak=0.550000001, r_zero=0.55, r_median=0.18,
                      peak_on_grid_edge=False, n_nuclear=50, passed=True)
            r2 = dict(dx_um=0.0, dy_um=0.0, r_peak=0.550000000, r_zero=0.55, r_median=0.18,
                      peak_on_grid_edge=False, n_nuclear=50, passed=True)
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y, reg_peak=r1)
            _write_fixture(v2, self.panel, self.rids, self.X, self.Y, reg_peak=r2)
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertTrue(res["all_checks_pass"])
            self.assertFalse(res["reg_bitwise_exact"])
            self.assertAlmostEqual(res["reg_max_abs_diff"], 1e-9, places=12)

    def test_unexpected_raw_target_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y)
            _write_fixture(
                v2, self.panel, self.rids, self.X, self.Y,
                unexpected=["BAD_GENE"], panel_passed=False,
            )
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertFalse(res["all_checks_pass"])
            self.assertFalse(res["panel_pre_qv_ok"])

    def test_missing_raw_target_fails_no_silent_zero_fill(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y)
            _write_fixture(
                v2, self.panel, self.rids, self.X, self.Y,
                missing=["VPREB3"], panel_passed=False,
            )
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertFalse(res["all_checks_pass"])
            self.assertFalse(res["panel_pre_qv_ok"])

    def test_count_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            Y_bad = self.Y.copy()
            Y_bad[0, 0] += 1
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y)
            _write_fixture(v2, self.panel, self.rids, self.X, Y_bad)
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertFalse(res["all_checks_pass"])
            self.assertFalse(res["Y_exact"])
            self.assertFalse(res["tile_totals_exact"])

    def test_row_order_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            v1 = Path(tmp) / "v1"
            v2 = Path(tmp) / "v2"
            _write_fixture(v1, self.panel, self.rids, self.X, self.Y)
            _write_fixture(v2, self.panel, list(reversed(self.rids)), self.X, self.Y)
            res = vp2.compare_v2_to_v1(v2, v1, self.panel)
            self.assertFalse(res["all_checks_pass"])
            self.assertFalse(res["row_ids_exact"])
            self.assertFalse(res["tile_coords_exact"])


if __name__ == "__main__":
    unittest.main()
