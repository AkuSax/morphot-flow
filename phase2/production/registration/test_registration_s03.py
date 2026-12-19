"""Offline unit tests for phase2.production.registration (registration-s03).

Covers all 17 requirements in phase2/s03/briefs/registration-s03.md using synthetic
288-overlay fixtures so tests pass 100% offline in any clean clone without touching
read-only local/phase2/b1-s01/vm/overlays/.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
import struct
import tempfile
import unittest
import zlib

import numpy as np

from phase2.production.registration import (
    DEFAULT_EXPECTED_OVERLAYS,
    DEFAULT_EXPECTED_PER_SAMPLE,
    DEFAULT_EXPECTED_SAMPLES,
    REVIEW_COLUMNS,
    assert_no_metadata_leak,
    assign_transcripts_to_tiles,
    build_deterministic_priority_queue,
    build_mixed_early_queue,
    build_randomized_blinded_queue,
    compute_spatial_sensitivity,
    evaluate_queue_blinding_leakage,
    guard_offset_selection_source,
    import_review_csv,
    next_unreviewed,
    offset_grid_points,
    read_review_csv,
    record_review_mark,
    review_status,
    score_review_marks,
    select_offset_from_rna,
    verify_overlay_framing,
    verify_overlay_package,
    write_blinded_review_csv,
)
from phase2.production.registration.cli import main as cli_main


def _make_minimal_png(width: int = 880, height: int = 440) -> bytes:
    """Create a minimal valid PNG byte string with exact dimensions."""
    def _chunk(tag: bytes, data: bytes) -> bytes:
        crc = zlib.crc32(tag + data) & 0xFFFFFFFF
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", crc)

    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    # 1 scanline is fine only if height == 1; for test header validation create valid minimal zlib stream
    raw_bytes = b"\x00" + b"\x00\x00\x00" * 1  # tiny payload; IHDR check verifies signature+dimensions
    idat = zlib.compress(raw_bytes)
    return b"\x89PNG\r\n\x1a\n" + _chunk(b"IHDR", ihdr) + _chunk(b"IDAT", idat) + _chunk(b"IEND", b"")


def _build_synthetic_288_fixture(
    root: Path,
    *,
    n_samples: int = DEFAULT_EXPECTED_SAMPLES,
    per_sample: int = DEFAULT_EXPECTED_PER_SAMPLE,
) -> tuple[Path, Path, dict[str, dict], list[str], list[str]]:
    """Create a synthetic 288-overlay directory, overlay_key.json, and blank review.csv."""
    ov_dir = root / "overlays"
    ov_dir.mkdir(parents=True, exist_ok=True)
    png_bytes = _make_minimal_png(880, 440)

    key: dict[str, dict] = {}
    all_codes: list[str] = []
    tma1_codes: list[str] = []
    rng = np.random.default_rng(12345)

    for s_idx in range(n_samples):
        sname = f"syn_samp_{s_idx:02d}"
        for l_idx in range(per_sample):
            code = f"c{s_idx:02d}{l_idx:02d}a1b2"
            (ov_dir / f"{code}.png").write_bytes(png_bytes)
            cx = float(rng.uniform(100.0, 2000.0))
            cy = float(rng.uniform(100.0, 2000.0))
            key[code] = {
                "sample": sname,
                "landmark_row": l_idx,
                "centre_um": [cx, cy],
            }
            all_codes.append(code)
            if s_idx < 6:  # 6 samples * 12 = 72 simulated TMA1 overlays
                tma1_codes.append(code)
        key[sname] = {"status": "prepared", "n": per_sample, "n_candidates": 200}

    key_path = root / "overlay_key.json"
    key_path.write_text(json.dumps(key, indent=1), encoding="utf-8")
    write_blinded_review_csv(ov_dir / "review.csv", all_codes)
    return ov_dir, key_path, key, all_codes, tma1_codes


def _passing_row(code: str, err_um: float = 1.0) -> dict[str, str]:
    return {
        "code": code,
        "he_x_um": "10.0000",
        "he_y_um": "10.0000",
        "tx_x_um": f"{10.0 + err_um:.6f}",
        "tx_y_um": "10.0000",
        "usable(y/n)": "y",
        "note": "",
    }


def _blank_row(code: str) -> dict[str, str]:
    return {col: (code if col == "code" else "") for col in REVIEW_COLUMNS}


class TestQueueBlindingAndLeakage(unittest.TestCase):
    def setUp(self) -> None:
        self.all_codes = [f"code_{i:03d}" for i in range(DEFAULT_EXPECTED_OVERLAYS)]
        self.prio_codes = self.all_codes[:72]  # simulated TMA1

    def test_randomized_queue_is_uniform_deterministic_and_unlabeled(self) -> None:
        q1 = build_randomized_blinded_queue(self.all_codes, seed=42)
        q2 = build_randomized_blinded_queue(list(reversed(self.all_codes)), seed=42)
        self.assertEqual(q1, q2)
        self.assertEqual(len(q1), 288)
        self.assertEqual({e["code"] for e in q1}, set(self.all_codes))
        for e in q1:
            self.assertEqual(tuple(e.keys()), ("code",))
        assert_no_metadata_leak(q1, allowed_keys=("code",), forbidden_tokens=("TMA1", "donor", "syn_"))

        # Confirm positions 1..72 are NOT all priority codes.
        first_72 = {e["code"] for e in q1[:72]}
        prio_in_first_72 = len(first_72 & set(self.prio_codes))
        self.assertLess(prio_in_first_72, 72)
        self.assertGreater(prio_in_first_72, 0)

    def test_mixed_early_queue_bounds_posterior_and_hides_metadata(self) -> None:
        q = build_mixed_early_queue(self.all_codes, self.prio_codes, seed=7, early_weight=1.6, window_size=48)
        self.assertEqual(len(q), 288)
        self.assertEqual({e["code"] for e in q}, set(self.all_codes))
        for e in q:
            self.assertEqual(tuple(e.keys()), ("code",))

        legacy = build_deterministic_priority_queue(self.all_codes, self.prio_codes, seed=0)
        self.assertTrue(all(e["code"] in set(self.prio_codes) for e in legacy[:72]))

    def test_quantitative_leakage_comparison(self) -> None:
        det = evaluate_queue_blinding_leakage(
            self.all_codes, self.prio_codes, strategy="deterministic_block", n_trials=200, seed=0
        )
        uni = evaluate_queue_blinding_leakage(
            self.all_codes, self.prio_codes, strategy="uniform", n_trials=800, seed=0
        )
        mix = evaluate_queue_blinding_leakage(
            self.all_codes, self.prio_codes, strategy="mixed_early", n_trials=800, seed=0, early_weight=1.6
        )

        # Deterministic block has P(TMA1 | pos 1..72) == 1.0 and maximum MI.
        self.assertEqual(det["max_position_posterior"], 1.0)
        self.assertTrue(det["deterministic_leak"])
        self.assertAlmostEqual(det["normalized_mutual_information"], 1.0, places=3)

        # Uniform randomization keeps posteriors near base rate 0.25 with near-zero MI.
        self.assertFalse(uni["deterministic_leak"])
        self.assertLess(uni["max_position_posterior"], 0.35)
        self.assertLess(uni["mutual_information_bits"], 0.05)

        # Mixed-early modestly enriches early quarter while remaining well below 0.45 and never 1.0.
        self.assertFalse(mix["deterministic_leak"])
        self.assertLess(mix["max_position_posterior"], 0.45)
        self.assertGreater(mix["first_quarter_mean_posterior"], uni["first_quarter_mean_posterior"])
        self.assertLess(mix["mutual_information_bits"], det["mutual_information_bits"] * 0.2)

    def test_metadata_leak_guard_rejects_forbidden_keys_and_tokens(self) -> None:
        with self.assertRaises(ValueError):
            assert_no_metadata_leak([{"code": "a1", "slide": "TMA1"}], allowed_keys=("code", "slide"))
        with self.assertRaises(ValueError):
            assert_no_metadata_leak([{"code": "a1", "batch": "priority"}], allowed_keys=("code", "batch"))
        with self.assertRaises(ValueError):
            assert_no_metadata_leak(
                [{"code": "a1", "note": "looks like syn_samp_01"}],
                allowed_keys=("code", "note"),
                forbidden_tokens=("syn_samp_01",),
            )


class TestOverlayVerificationAndFraming(unittest.TestCase):
    def test_verify_synthetic_288_overlay_package(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ov_dir, key_path, _, _, _ = _build_synthetic_288_fixture(Path(tmp))
            res = verify_overlay_package(ov_dir, key_path, include_sha256_by_code=True)
            self.assertTrue(res["verified"])
            self.assertEqual(res["n_codes"], 288)
            self.assertEqual(res["n_samples"], 24)
            self.assertEqual(res["min_per_sample"], 12)
            self.assertEqual(res["max_per_sample"], 12)
            self.assertEqual(res["n_pngs"], 288)
            self.assertEqual(res["n_invalid_pngs"], 0)
            self.assertEqual(res["png_dimensions"], {"880x440": 288})
            self.assertEqual(res["original_review_csv_nonblank"], 0)
            self.assertTrue(res["framing"]["within_0_43_um_bound"])
            self.assertEqual(len(res["sha256_by_code"]), 288)

            # Verify no private sample IDs appear in the public verification JSON.
            as_json = json.dumps(res)
            self.assertNotIn("syn_samp_00", as_json)

    def test_verify_framing_analytical_bounds(self) -> None:
        rng = np.random.default_rng(99)
        centres = rng.uniform(50.0, 5000.0, size=(288, 2)).tolist()
        framing = verify_overlay_framing(centres, pixel_um=0.2125, window_um=30.0)
        self.assertEqual(framing["n"], 288)
        self.assertEqual(framing["crop_px"], 143)
        self.assertTrue(framing["within_0_43_um_bound"])
        self.assertLess(framing["radial_max_um"], 0.43)


class TestResumableNonOverwritingCLI(unittest.TestCase):
    def test_prepare_status_next_record_amend_import_validate_score(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ov_dir, key_path, key, all_codes, _ = _build_synthetic_288_fixture(root)
            out_dir = root / "pkg"

            rc = cli_main([
                "prepare",
                "--overlays-dir", str(ov_dir),
                "--key-path", str(key_path),
                "--out-dir", str(out_dir),
                "--strategy", "uniform",
                "--seed", "20261219",
            ])
            self.assertEqual(rc, 0)

            csv_path = out_dir / "blinded_review_sheet.csv"
            manifest_path = out_dir / "review_manifest_public.json"
            self.assertTrue(csv_path.is_file())
            self.assertTrue(manifest_path.is_file())

            # Public manifest must not contain any private sample IDs.
            manifest_text = manifest_path.read_text(encoding="utf-8")
            self.assertNotIn("syn_samp_", manifest_text)

            st0 = review_status(csv_path)
            self.assertEqual(st0["n_rows"], 288)
            self.assertEqual(st0["n_blank"], 288)
            self.assertFalse(st0["review_complete"])

            nxt = next_unreviewed(csv_path, limit=5)
            self.assertEqual(len(nxt), 5)
            first_code = nxt[0]["code"]
            second_code = nxt[1]["code"]

            # Record first mark.
            rec = record_review_mark(
                csv_path,
                code=first_code,
                usable="y",
                he_x_um=14.5,
                he_y_um=15.0,
                tx_x_um=15.2,
                tx_y_um=15.1,
            )
            self.assertEqual(rec["action"], "record")
            self.assertTrue(Path(rec["backup"]).is_file())
            self.assertTrue(Path(rec["history"]).is_file())

            # Accidental overwrite without allow_amend_reason MUST raise PermissionError.
            with self.assertRaises(PermissionError):
                record_review_mark(
                    csv_path,
                    code=first_code,
                    usable="y",
                    he_x_um=10.0,
                    he_y_um=10.0,
                    tx_x_um=10.0,
                    tx_y_um=10.0,
                )

            # Explicit amend succeeds and appends to JSONL history.
            amd = record_review_mark(
                csv_path,
                code=first_code,
                usable="y",
                he_x_um=14.6,
                he_y_um=15.0,
                tx_x_um=15.2,
                tx_y_um=15.1,
                allow_amend_reason="minor re-centering",
            )
            self.assertEqual(amd["action"], "amend")
            hist_lines = Path(amd["history"]).read_text(encoding="utf-8").strip().splitlines()
            self.assertEqual(len(hist_lines), 2)
            self.assertEqual(json.loads(hist_lines[1])["reason"], "minor re-centering")

            # Import CSV rejects overwriting first_code without amend reason, succeeds for second_code.
            inc_conflict = root / "incoming_conflict.csv"
            with inc_conflict.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(REVIEW_COLUMNS))
                w.writeheader()
                w.writerow(_passing_row(first_code, err_um=2.0))
            with self.assertRaises(PermissionError):
                import_review_csv(csv_path, inc_conflict)

            inc_ok = root / "incoming_ok.csv"
            with inc_ok.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(REVIEW_COLUMNS))
                w.writeheader()
                w.writerow(_passing_row(second_code, err_um=1.0))
            imp = import_review_csv(csv_path, inc_ok)
            self.assertEqual(imp["recorded"], 1)
            self.assertEqual(imp["amended"], 0)

            st1 = review_status(csv_path)
            self.assertEqual(st1["n_completed"], 2)
            self.assertEqual(st1["n_blank"], 286)

            # CLI score prints cohort summary with zero private IDs.
            self.assertEqual(cli_main(["validate", "--csv", str(csv_path)]), 0)
            self.assertEqual(cli_main(["score", "--csv", str(csv_path), "--key-path", str(key_path)]), 0)

            # Original overlays/review.csv remains completely untouched (288 blank rows).
            orig_rows = read_review_csv(ov_dir / "review.csv")
            self.assertEqual(len(orig_rows), 288)
            self.assertEqual(review_status(ov_dir / "review.csv")["n_blank"], 288)


class TestScoringExactBoundaries(unittest.TestCase):
    def setUp(self) -> None:
        self.key = {f"k{i:02d}": {"sample": "S1"} for i in range(12)}
        self.codes = [f"k{i:02d}" for i in range(12)]

    def test_zero_submitted_is_pending_not_fail(self) -> None:
        res = score_review_marks([], self.key, expected_total_overlays=12)
        s = res["per_sample"]["S1"]
        self.assertEqual(s["status"], "pending")
        self.assertFalse(s["threshold_attained"])
        self.assertFalse(s["review_complete"])
        self.assertEqual(s["n_missing"], 12)
        self.assertEqual(s["n_blank"], 0)

    def test_exact_5_0_vs_5_000001_um_boundary(self) -> None:
        rows_pass = [_passing_row(c, err_um=5.0) for c in self.codes]
        r_pass = score_review_marks(rows_pass, self.key, expected_total_overlays=12)
        self.assertEqual(r_pass["per_sample"]["S1"]["n_within_tol"], 12)
        self.assertEqual(r_pass["per_sample"]["S1"]["status"], "pass")
        self.assertTrue(r_pass["per_sample"]["S1"]["threshold_attained"])
        self.assertTrue(r_pass["per_sample"]["S1"]["review_complete"])

        rows_fail = [_passing_row(c, err_um=5.000001) for c in self.codes]
        r_fail = score_review_marks(rows_fail, self.key, expected_total_overlays=12)
        self.assertEqual(r_fail["per_sample"]["S1"]["n_within_tol"], 0)
        self.assertEqual(r_fail["per_sample"]["S1"]["n_fail"], 12)
        self.assertEqual(r_fail["per_sample"]["S1"]["status"], "fail")
        self.assertFalse(r_fail["per_sample"]["S1"]["threshold_attained"])
        self.assertTrue(r_fail["per_sample"]["S1"]["review_complete"])

    def test_9_vs_10_passing_and_threshold_separate_from_completion(self) -> None:
        # 10 pass + 2 blank: threshold attained (pass), but review NOT complete!
        rows_10_2blank = [_passing_row(c, err_um=1.0) for c in self.codes[:10]] + [
            _blank_row(c) for c in self.codes[10:]
        ]
        r1 = score_review_marks(rows_10_2blank, self.key, expected_total_overlays=12)
        s1 = r1["per_sample"]["S1"]
        self.assertEqual(s1["status"], "pass")
        self.assertTrue(s1["threshold_attained"])
        self.assertFalse(s1["review_complete"])
        self.assertEqual(s1["n_blank"], 2)

        # 9 pass + 1 fail + 2 blank == incomplete (never premature fail!)
        rows_9_1_2 = (
            [_passing_row(c, err_um=1.0) for c in self.codes[:9]]
            + [_passing_row(self.codes[9], err_um=6.0)]
            + [_blank_row(c) for c in self.codes[10:]]
        )
        r2 = score_review_marks(rows_9_1_2, self.key, expected_total_overlays=12)
        s2 = r2["per_sample"]["S1"]
        self.assertEqual(s2["status"], "incomplete")
        self.assertFalse(s2["threshold_attained"])
        self.assertFalse(s2["review_complete"])

        # 9 pass + 3 fail == fail, review complete.
        rows_9_3 = [_passing_row(c, err_um=1.0) for c in self.codes[:9]] + [
            _passing_row(c, err_um=6.0) for c in self.codes[9:]
        ]
        r3 = score_review_marks(rows_9_3, self.key, expected_total_overlays=12)
        s3 = r3["per_sample"]["S1"]
        self.assertEqual(s3["status"], "fail")
        self.assertFalse(s3["threshold_attained"])
        self.assertTrue(s3["review_complete"])

    def test_288_cohort_accounting_mismatch_is_invalid(self) -> None:
        res = score_review_marks([], self.key, expected_total_overlays=288)
        self.assertEqual(res["cohort"]["status"], "invalid")
        self.assertFalse(res["cohort"]["expected_count_match"])
        self.assertFalse(res["cohort"]["review_complete"])


class TestSpatialSensitivityAndRnaGuard(unittest.TestCase):
    def test_grid_has_24_nonzero_offsets_covering_2um_and_4um(self) -> None:
        pts = offset_grid_points()
        self.assertEqual(len(pts), 24)
        self.assertNotIn((0.0, 0.0), pts)
        self.assertEqual(sum(1 for dx, dy in pts if max(abs(dx), abs(dy)) == 2.0), 8)
        self.assertEqual(sum(1 for dx, dy in pts if max(abs(dx), abs(dy)) == 4.0), 16)

    def test_spatial_sensitivity_detects_boundary_transcript_reassignment(self) -> None:
        origins = np.array([[0.0, 0.0], [54.4, 0.0], [0.0, 54.4], [54.4, 54.4]], dtype=np.float64)
        rng = np.random.default_rng(7)
        # Mix interior transcripts and boundary transcripts within 3 um of tile edge 54.4 um.
        interior = rng.uniform(10.0, 44.0, size=(200, 2))
        near_edge = np.column_stack([
            rng.uniform(51.5, 54.35, size=(100,)),
            rng.uniform(10.0, 90.0, size=(100,)),
        ])
        tx_xy = np.vstack([interior, near_edge])
        tx_genes = rng.integers(0, 12, size=(len(tx_xy),))

        base = assign_transcripts_to_tiles(tx_xy, origins, 54.4)
        self.assertEqual(base.shape, (300,))

        diag = compute_spatial_sensitivity(tx_xy, tx_genes, 12, origins, tile_size_um=54.4)
        self.assertTrue(diag["diagnostic_only"])
        self.assertFalse(diag["offset_selection_from_rna_allowed"])
        self.assertEqual(diag["n_offsets"], 24)
        self.assertEqual(diag["ring_2um"]["n_offsets"], 8)
        self.assertEqual(diag["ring_4um"]["n_offsets"], 16)
        self.assertGreater(diag["ring_4um"]["max_reassigned_fraction"], diag["ring_2um"]["max_reassigned_fraction"])
        self.assertGreater(diag["ring_2um"]["max_reassigned_fraction"], 0.0)

    def test_hard_guard_blocks_rna_offset_selection(self) -> None:
        with self.assertRaises(PermissionError):
            select_offset_from_rna(tile_counts=np.ones((4, 10)), eval_rna=np.ones((4, 10)))
        with self.assertRaises(PermissionError):
            guard_offset_selection_source("evaluation_rna_correlation")
        with self.assertRaises(PermissionError):
            guard_offset_selection_source("rna_optimization")
        with self.assertRaises(ValueError):
            guard_offset_selection_source("mystery_source")
        self.assertEqual(guard_offset_selection_source("morphology_only"), "morphology_only")
        self.assertEqual(guard_offset_selection_source("human_landmarks"), "human_landmarks")
        self.assertEqual(guard_offset_selection_source("zero_baseline"), "zero_baseline")


if __name__ == "__main__":
    unittest.main()
