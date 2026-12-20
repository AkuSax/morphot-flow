"""Unit tests for Phase 2 s04 real B1 and GSE136831 data adapters (test_adapters_s04.py)."""
from __future__ import annotations

import json
from pathlib import Path
import shutil
import tempfile
import unittest
import zipfile

import numpy as np

from phase2.production.adapters import (
    AdapterValidationError,
    AtlasIndependenceError,
    EXPECTED_B19_TILES,
    EXPECTED_PRIMARY_TILES_EXCLUDE_B19,
    EXPECTED_PRIMARY_TILES_RETAIN_B19,
    GSE136831AtlasAdapter,
    MockFeatureRejectedError,
    OutcomeClosedError,
    RealB1CohortAdapter,
    inventory_b1_artifacts,
    read_npy_header,
    read_npz_headers,
    run_metadata_only_preflight,
    run_real_metadata_synthetic_outcome_dry_run,
)
from phase2.production.adapters.entry import evaluate_real_run_gates, main as entry_main
from phase2.production.types import ROOT, load_reference_panels


def _has_local_real_artifacts() -> bool:
    p = ROOT / "local" / "phase2"
    return (
        (p / "b1-s01" / "manifest.json").is_file()
        and (p / "b1-s01" / "evidence_codes_private.json").is_file()
        and (p / "b1-s01" / "pseudonym_donor_map.json").is_file()
        and (p / "b1-s01" / "vm" / "run1").is_dir()
        and (p / "panel-s02" / "rebuild").is_dir()
        and (p / "reference-s02" / "panel_counts.npz").is_file()
    )


def _write_synthetic_b1_tree(base: Path, *, duplicate_row_id: bool = False, reorder_v2: bool = False, inconsistent_donor: bool = False, drop_b19_vpreb3_flag: bool = False) -> Path:
    """Create a minimal synthetic B1-like directory tree using the real committed reference panel CSV."""
    # Copy committed feasibility reference metadata so load_reference_panels(base) works offline
    ref_dst = base / "phase2" / "feasibility" / "reference"
    ref_dst.mkdir(parents=True, exist_ok=True)
    for name in ("s02_panel_detection.csv", "s02_aggregate.json"):
        shutil.copy2(ROOT / "phase2" / "feasibility" / "reference" / name, ref_dst / name)

    lp2 = base / "local" / "phase2"
    b1_dir = lp2 / "b1-s01"
    v1_run1 = b1_dir / "vm" / "run1"
    p2_dir = lp2 / "panel-s02"
    p2_rb = p2_dir / "rebuild"
    p1_rb = lp2 / "panel-s01" / "rebuild"
    b1_dir.mkdir(parents=True, exist_ok=True)
    v1_run1.mkdir(parents=True, exist_ok=True)
    p2_rb.mkdir(parents=True, exist_ok=True)
    p1_rb.mkdir(parents=True, exist_ok=True)

    # Exact 24 samples: 8 IPF (7 donors), 7 Control (6 donors), 9 Other ILD (6 donors)
    # Give B19 2042 rows? Too big for temp files -> just test synthetic validation helper via monkeypatch
    # Instead, build real-count-shaped dummy headers using exact B19=2042 and sum=28517 for primary!
    # Zero arrays written quickly with sparse-like small dtype? Even uint8 (2042, 343) is only 700 KB!
    # 28517 * 343 uint8 = 9.7 MB, fast enough OR just allocate per-sample with exact row counts.
    specs: list[tuple[str, str, str, int, int]] = []
    # 7 IPF donors across 8 samples (B18 & B19 share D06? Wait: B19 & B20 share donor in B1)
    ipf_rows = [1872, 3616, 1818, 1715, 8005, 1985, 2042, 875]  # sum = 21928
    ipf_codes = ["B03", "B04", "B10", "B11", "B14", "B18", "B19", "B20"]
    ipf_donors = ["D00", "D01", "D02", "D03", "D04", "D05", "D06", "D06"]
    ctrl_rows = [346, 1169, 807, 341, 167, 2773, 986]  # sum = 6589 -> 21928 + 6589 = 28517!
    ctrl_codes = ["B01", "B02", "B07", "B08", "B09", "B13", "B17"]
    ctrl_donors = ["D07", "D08", "D09", "D10", "D11", "D12", "D12"]
    other_codes = ["B05", "B06", "B12", "B15", "B16", "B21", "B22", "B23", "B24"]
    other_donors = ["D13", "D14", "D15", "D16", "D17", "D18", "D18", "D17", "D16"]
    for c, d, n in zip(ipf_codes, ipf_donors, ipf_rows):
        specs.append((c, d, "IPF", 1, n))
    for c, d, n in zip(ctrl_codes, ctrl_donors, ctrl_rows):
        specs.append((c, d, "Control", 2, n))
    for i, (c, d) in enumerate(zip(other_codes, other_donors)):
        grp = "ILD"
        if inconsistent_donor and i == 0:
            d = "D00"  # IPF donor also mapped to ILD -> inconsistent!
        specs.append((c, d, grp, 3 if i < 4 else 4, 10))

    manifest_samples = []
    code_map = {}
    pseudo_map = {}
    all24_samples = []
    missing_v2 = {"B06", "B12", "B23", "B24"}

    for idx, (code, donor_code, diag, tma, n_rows) in enumerate(specs):
        raw_s = f"SYN_SAMPLE_{idx:02d}"
        manifest_samples.append({"sample": raw_s, "donor": f"SYN_DONOR_{donor_code}", "diagnosis": diag, "tma": tma, "files": {}})
        code_map[raw_s] = code
        pseudo_map[raw_s] = donor_code

        # Minimal valid .npy files using uint8 to keep fixture fast and tiny
        # Wait: write tiny row count for non-primary, exact for primary
        x = np.zeros((n_rows, 6), dtype=np.float32)
        y_v1_cols = 342 if code == "B19" else 343
        y_v1 = np.zeros((n_rows, y_v1_cols), dtype=np.uint8)
        y_v2 = np.zeros((n_rows, 343), dtype=np.uint8)
        rids = [f"{raw_s}:x{t}:y0:s256" for t in range(n_rows)]
        if duplicate_row_id and code == "B01":
            rids[1] = rids[0]

        d1 = v1_run1 / raw_s
        d1.mkdir(parents=True, exist_ok=True)
        np.save(d1 / "X.npy", x)
        np.save(d1 / "Y.npy", y_v1)
        (d1 / "row_ids.txt").write_text("\n".join(rids) + "\n", encoding="utf-8")
        (d1 / "result.json").write_text(json.dumps({"hashes": {"genes": "abc"}}), encoding="utf-8")

        if code not in missing_v2:
            d2 = (p1_rb if code in ("B08", "B19", "B20") else p2_rb) / code
            d2.mkdir(parents=True, exist_ok=True)
            np.save(d2 / "X.npy", x)
            np.save(d2 / "Y.npy", y_v2)
            rids2 = list(reversed(rids)) if (reorder_v2 and code == "B02") else rids
            (d2 / "row_ids.txt").write_text("\n".join(rids2) + "\n", encoding="utf-8")
            (d2 / "result.json").write_text(json.dumps({"hashes": {"genes": "abc"}}), encoding="utf-8")

        measured_zero = {"VPREB3": 82} if (code == "B19" and not drop_b19_vpreb3_flag) else {}
        all24_samples.append({"code": code, "status": "v2_pass" if code not in missing_v2 else "unresolved_missing_both", "measured_zero": measured_zero})

    (b1_dir / "manifest.json").write_text(json.dumps({"samples": manifest_samples}), encoding="utf-8")
    (b1_dir / "evidence_codes_private.json").write_text(json.dumps(code_map), encoding="utf-8")
    (b1_dir / "pseudonym_donor_map.json").write_text(json.dumps(pseudo_map), encoding="utf-8")
    (p2_dir / "all24_summary.json").write_text(json.dumps({"samples": all24_samples}), encoding="utf-8")
    (p2_dir / "comparisons.json").write_text(json.dumps({}), encoding="utf-8")
    return base


class TestAdaptersS04(unittest.TestCase):
    def test_synthetic_b1_inventory_and_b19_counts(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = _write_synthetic_b1_tree(Path(td))
            inv = inventory_b1_artifacts(root, verify_file_hashes=True)
            self.assertFalse(inv["outcomes_loaded"])
            self.assertFalse(inv["real_rna_fitted"])
            self.assertEqual(inv["n_primary_samples"], 15)
            self.assertEqual(inv["n_ipf_donors"], 7)
            self.assertEqual(inv["n_ctrl_donors"], 6)
            self.assertEqual(inv["primary_tiles_v2_retain_b19"], EXPECTED_PRIMARY_TILES_RETAIN_B19)
            self.assertEqual(inv["b19_tiles"], EXPECTED_B19_TILES)
            self.assertEqual(inv["primary_tiles_v1_exclude_b19"], EXPECTED_PRIMARY_TILES_EXCLUDE_B19)
            self.assertIn("VPREB3", inv["b19_zero_retained_genes"])
            self.assertEqual(inv["missing_v2_other_ild_codes"], ["B06", "B12", "B23", "B24"])

    def test_rejects_duplicate_row_ids(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = _write_synthetic_b1_tree(Path(td), duplicate_row_id=True)
            with self.assertRaises(AdapterValidationError):
                inventory_b1_artifacts(root, verify_file_hashes=False)

    def test_rejects_reordered_v2_tile_ids(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = _write_synthetic_b1_tree(Path(td), reorder_v2=True)
            with self.assertRaises(AdapterValidationError):
                inventory_b1_artifacts(root, verify_file_hashes=False)

    def test_rejects_inconsistent_donor_group(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = _write_synthetic_b1_tree(Path(td), inconsistent_donor=True)
            with self.assertRaises(AdapterValidationError):
                inventory_b1_artifacts(root, verify_file_hashes=False)

    def test_rejects_mock_features_in_real_mode(self) -> None:
        for bad_src in ("mock", "synthetic-mock-256to224", "placeholder_rgb_stats"):
            with self.assertRaises(MockFeatureRejectedError):
                RealB1CohortAdapter(allow_mock_features=False, feature_source=bad_src)
        adapter = RealB1CohortAdapter(allow_mock_features=False, feature_source="b1_verified_frozen_encoder")
        with self.assertRaises(MockFeatureRejectedError):
            adapter.load_features(["B01"])

    def test_outcomes_closed_by_default(self) -> None:
        adapter = RealB1CohortAdapter(allow_outcomes=False)
        with self.assertRaises(OutcomeClosedError):
            adapter.load_outcomes(["B01"])
        # Even if allow_outcomes=True, missing guard is blocked
        adapter2 = RealB1CohortAdapter(allow_outcomes=True)
        with self.assertRaises(OutcomeClosedError):
            adapter2.load_outcomes(["B01"], guard=None)

    def test_atlas_rejects_independence_upgrade_without_crosswalk(self) -> None:
        with self.assertRaises(AtlasIndependenceError):
            GSE136831AtlasAdapter(independence_status="documented_disjoint")
        with self.assertRaises(AtlasIndependenceError):
            GSE136831AtlasAdapter(independence_status="documented_overlap_excluded", crosswalk_evidence="   ")
        ok = GSE136831AtlasAdapter(independence_status="unknown")
        self.assertEqual(ok.independence_status, "unknown")

    def test_npy_and_npz_header_only_readers(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)
            npy_p = p / "a.npy"
            np.save(npy_p, np.arange(12, dtype=np.float32).reshape(3, 4))
            hdr = read_npy_header(npy_p)
            self.assertEqual(hdr["shape"], (3, 4))
            self.assertEqual(hdr["dtype"], "float32")
            npz_p = p / "b.npz"
            np.savez(npz_p, x=np.zeros((2, 5), dtype=np.int32))
            zhdr = read_npz_headers(npz_p)
            self.assertEqual(zhdr["x"]["shape"], (2, 5))
            self.assertEqual(zhdr["x"]["dtype"], "int32")

    def test_entry_run_hard_blocks_without_gates(self) -> None:
        gates = evaluate_real_run_gates()
        self.assertFalse(gates["ready"])
        self.assertEqual(len(gates["missing_gates"]), 4)
        rc = entry_main(["run"])
        self.assertEqual(rc, 2)

    @unittest.skipUnless(_has_local_real_artifacts(), "local real B1/GSE136831 artifacts not present")
    def test_real_metadata_preflight_and_privacy(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            out_p = Path(td) / "preflight.json"
            report = run_metadata_only_preflight(ROOT, output_path=out_p, verify_file_hashes=True)
            self.assertEqual(report["status"], "pass_metadata_only")
            self.assertFalse(report["outcomes_loaded"])
            self.assertFalse(report["real_rna_fitted"])
            self.assertEqual(report["atlas_independence_status"], "unknown")
            self.assertFalse(report["biological_independence_proven"])
            self.assertEqual(report["b1"]["primary_tiles_v2_retain_b19"], 28517)
            self.assertEqual(report["b1"]["primary_tiles_v1_exclude_b19"], 26475)
            self.assertIn("VPREB3", report["b1"]["b19_zero_retained_genes"])
            self.assertEqual(report["atlas"]["n_cells_total"], 312928)
            self.assertEqual(report["atlas"]["n_genes_total"], 45947)
            self.assertEqual(report["atlas"]["n_exact_shared_genes"], 336)

            # Verify zero private sample/GSM IDs appear in redacted preflight output
            raw_text = out_p.read_text(encoding="utf-8")
            ec = json.loads((ROOT / "local/phase2/b1-s01/evidence_codes_private.json").read_text(encoding="utf-8"))
            for priv_gsm in ec.keys():
                self.assertNotIn(priv_gsm, raw_text)

    @unittest.skipUnless(_has_local_real_artifacts(), "local real B1/GSE136831 artifacts not present")
    def test_real_metadata_synthetic_outcome_dry_run(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            res = run_real_metadata_synthetic_outcome_dry_run(
                repo_root=ROOT,
                output_dir=Path(td) / "dry_run",
                protocol_rule="v2_retain_b19",
                tiles_per_sample=16,
            )
            self.assertEqual(res["status"], "pass_dry_run")
            self.assertFalse(res["real_outcomes_loaded"])
            self.assertFalse(res["real_rna_fitted"])
            self.assertFalse(res["real_scientific_claim_eligible"])
            self.assertEqual(res["atlas_independence_status"], "unknown")
            self.assertTrue(res["sealed_boundary_blocked_training"])
            self.assertTrue(res["guarded_loader_blocked_training"])
            self.assertEqual(res["n_primary_samples"], 15)
            self.assertEqual(res["n_ipf_donors"], 7)
            self.assertEqual(res["n_ctrl_donors"], 6)


if __name__ == "__main__":
    unittest.main()
