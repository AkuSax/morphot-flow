"""Unit and integration tests for unified receipt verifier and reconstruction addendum (s03)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from phase2.production.integrity.reconstruction_addendum import (
    DEFAULT_FLOAT_ATOL,
    classify_array_comparison,
    summarize_reconstruction_discrepancy,
)
from phase2.production.integrity.unified_verifier import (
    ATTESTATION_REL,
    ROOT,
    digest_bytes,
    parse_json_no_duplicates,
    verify_all_receipts,
    verify_single_receipt,
)


def _git(args: list[str], cwd: Path) -> str:
    return subprocess.check_output(["git", *args], cwd=cwd, text=True).strip()


def _init_temp_repo(base: Path) -> Path:
    repo = base / "repo"
    repo.mkdir(parents=True, exist_ok=True)
    _git(["init"], repo)
    _git(["config", "user.email", "test@example.com"], repo)
    _git(["config", "user.name", "Test User"], repo)
    return repo


def _write_text(path: Path, text: str) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return digest_bytes(raw)


def _make_findings(run: str, status: str = "complete") -> str:
    return json.dumps(
        {
            "version": 1,
            "run": run,
            "status": status,
            "question": "Synthetic check",
            "recommendation": "Keep verified",
            "next": "Proceed",
            "findings": [],
            "unresolved": [],
            "tests": {"count": 1, "failures": 0, "command": "unittest"},
        },
        indent=2,
    ) + "\n"


def _make_attestation(base_commit: str, seal_commit: str) -> str:
    return json.dumps(
        {
            "version": 1,
            "run": "provenance-s02",
            "subject_run": "panel-s01",
            "original_receipt_modified": False,
            "git_history_rewritten": False,
            "status": "artifact_intact_provenance_gap",
            "discrepancy": {
                "recorded_base_commit": base_commit,
                "replacing_seal_commit": seal_commit,
            },
        },
        indent=2,
    ) + "\n"


def _seal_synthetic_run(
    repo: Path,
    *,
    run: str,
    receipt_rel: str,
    contract_rel: str,
    file_map: dict[str, str],
    status: str = "complete",
    base_commit: str | None = None,
    schema: str | None = None,
) -> dict:
    contract_hash = digest_bytes((repo / contract_rel).read_bytes())
    bc = base_commit or _git(["rev-parse", "HEAD"], repo)
    record: dict = {
        "version": 1,
        "run": run,
        "status": status,
        "utc": "2026-12-19T00:00:00+00:00",
        "python": "3.11.0",
        "base_commit": bc,
        "contract": contract_hash,
        "files": dict(sorted(file_map.items())),
    }
    if schema is not None:
        record["schema"] = schema
        record["contract_path"] = contract_rel
    _write_text(repo / receipt_rel, json.dumps(record, indent=2) + "\n")
    return record


class TestUnifiedVerifierOnLiveRepo(unittest.TestCase):
    def test_live_repo_verifies_all_18_historical_receipts(self) -> None:
        report = verify_all_receipts(root=ROOT)
        self.assertEqual(report["schema"], "s03.unified_receipt_verification.v1")
        self.assertEqual(report["generations"]["feasibility"]["total"], 6)
        self.assertEqual(report["generations"]["feasibility"]["artifact_integrity_passed"], 6)
        self.assertEqual(report["generations"]["feasibility"]["git_provenance_passed"], 6)
        self.assertEqual(report["generations"]["feasibility"]["superseded_live_tree"], 3)
        self.assertEqual(report["generations"]["validity_s01"]["total"], 6)
        self.assertEqual(report["generations"]["validity_s01"]["artifact_integrity_passed"], 6)
        self.assertEqual(report["generations"]["validity_s01"]["git_provenance_passed"], 5)
        self.assertEqual(report["generations"]["validity_s02"]["total"], 6)
        self.assertEqual(report["generations"]["validity_s02"]["artifact_integrity_passed"], 6)
        self.assertEqual(report["generations"]["validity_s02"]["git_provenance_passed"], 6)
        self.assertEqual(report["summary"]["provenance_gaps"], ["panel-s01"])
        self.assertEqual(report["summary"]["integrity_failures"], [])
        self.assertEqual(report["summary"]["errors"], [])
        self.assertTrue(report["summary"]["overall_pass"])
        self.assertTrue(report["attestations"]["panel_s01"]["valid"])

    def test_strict_provenance_flags_panel_s01(self) -> None:
        report = verify_all_receipts(root=ROOT, strict_provenance=True)
        self.assertFalse(report["summary"]["overall_pass"])
        self.assertEqual(report["summary"]["provenance_gaps"], ["panel-s01"])

    def test_require_s03_count_gate(self) -> None:
        report = verify_all_receipts(root=ROOT, require_s03_count=99)
        self.assertFalse(report["summary"]["s03_count_ok"])
        self.assertFalse(report["summary"]["overall_pass"])


class TestUnifiedVerifierAdversarial(unittest.TestCase):
    def test_duplicate_json_key_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
            parse_json_no_duplicates('{"a": 1, "a": 2}')

    def test_superseded_feasibility_s01_auto_resolves_seal_commit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = _init_temp_repo(Path(tmp))
            _write_text(repo / "phase2/feasibility/CONTRACT.md", "# Contract\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "contract"], repo)

            f_dir = repo / "phase2/feasibility/recovery"
            files_s01 = {
                "__init__.py": _write_text(f_dir / "__init__.py", ""),
                "SUMMARY.md": _write_text(f_dir / "SUMMARY.md", "s01 summary\n"),
                "REPORT.md": _write_text(f_dir / "REPORT.md", "s01 report\n"),
                "findings.json": _write_text(f_dir / "findings.json", _make_findings("recovery-s01")),
            }
            _seal_synthetic_run(
                repo,
                run="recovery-s01",
                receipt_rel="phase2/feasibility/receipts/recovery-s01.json",
                contract_rel="phase2/feasibility/CONTRACT.md",
                file_map=files_s01,
            )
            _git(["add", "."], repo)
            _git(["commit", "-m", "seal recovery-s01"], repo)
            seal_s01 = _git(["rev-parse", "HEAD"], repo)

            # Overwrite shared dir with recovery-s02
            files_s02 = {
                "__init__.py": _write_text(f_dir / "__init__.py", ""),
                "SUMMARY.md": _write_text(f_dir / "SUMMARY.md", "s02 summary\n"),
                "REPORT.md": _write_text(f_dir / "REPORT.md", "s02 report\n"),
                "findings.json": _write_text(f_dir / "findings.json", _make_findings("recovery-s02")),
            }
            _seal_synthetic_run(
                repo,
                run="recovery-s02",
                receipt_rel="phase2/feasibility/receipts/recovery-s02.json",
                contract_rel="phase2/feasibility/CONTRACT.md",
                file_map=files_s02,
            )
            _git(["add", "."], repo)
            _git(["commit", "-m", "seal recovery-s02"], repo)

            r1 = verify_single_receipt("recovery-s01", repo, generation="feasibility")
            self.assertTrue(r1["live_tree_superseded"])
            self.assertEqual(r1["verified_against"], "git_commit")
            self.assertEqual(r1["verified_commit"], seal_s01)
            self.assertTrue(r1["artifact_integrity_pass"])
            self.assertTrue(r1["git_provenance_pass"])
            self.assertEqual(r1["classification"], "full_pass")

            r2 = verify_single_receipt("recovery-s02", repo, generation="feasibility")
            self.assertFalse(r2["live_tree_superseded"])
            self.assertEqual(r2["verified_against"], "live_tree")
            self.assertEqual(r2["classification"], "full_pass")

    def test_tampering_extra_file_contract_and_subsequent_receipt_edit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            repo = _init_temp_repo(Path(tmp))
            _write_text(repo / "phase2/validity/CONTRACT_S02.md", "# Contract S02\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "contract"], repo)

            d = repo / "phase2/validity/design/design-s02"
            files = {
                "__init__.py": _write_text(d / "__init__.py", ""),
                "SUMMARY.md": _write_text(d / "SUMMARY.md", "summary\n"),
                "REPORT.md": _write_text(d / "REPORT.md", "report\n"),
                "findings.json": _write_text(d / "findings.json", _make_findings("design-s02")),
            }
            rec_rel = "phase2/validity/receipts/design-s02.json"
            rec = _seal_synthetic_run(
                repo,
                run="design-s02",
                receipt_rel=rec_rel,
                contract_rel="phase2/validity/CONTRACT_S02.md",
                file_map=files,
            )
            _git(["add", "."], repo)
            _git(["commit", "-m", "seal design-s02"], repo)

            # 1. Baseline pass
            ok = verify_single_receipt("design-s02", repo, generation="validity_s02")
            self.assertEqual(ok["classification"], "full_pass")

            # 2. Extra file detected
            (d / "extra.txt").write_text("sneaky\n", encoding="utf-8")
            extra_res = verify_single_receipt("design-s02", repo, generation="validity_s02")
            self.assertFalse(extra_res["artifact_integrity_pass"])
            self.assertEqual(extra_res["extra"], ["extra.txt"])
            (d / "extra.txt").unlink()

            # 3. Artifact tampering detected
            orig_summary = (d / "SUMMARY.md").read_text(encoding="utf-8")
            (d / "SUMMARY.md").write_text("tampered\n", encoding="utf-8")
            tamp_res = verify_single_receipt("design-s02", repo, generation="validity_s02")
            self.assertFalse(tamp_res["artifact_integrity_pass"])
            self.assertEqual(tamp_res["mismatched"], ["SUMMARY.md"])
            (d / "SUMMARY.md").write_text(orig_summary, encoding="utf-8")

            # 4. Contract hash change detected
            orig_contract = (repo / "phase2/validity/CONTRACT_S02.md").read_text(encoding="utf-8")
            (repo / "phase2/validity/CONTRACT_S02.md").write_text("# Modified\n", encoding="utf-8")
            c_res = verify_single_receipt("design-s02", repo, generation="validity_s02")
            self.assertFalse(c_res["integrity_checks"]["contract_hash_matches"])
            self.assertFalse(c_res["artifact_integrity_pass"])
            (repo / "phase2/validity/CONTRACT_S02.md").write_text(orig_contract, encoding="utf-8")

            # 5. Subsequent committed receipt modification detected
            modified_rec = dict(rec)
            modified_rec["utc"] = "2026-12-20T00:00:00+00:00"
            (repo / rec_rel).write_text(json.dumps(modified_rec, indent=2) + "\n", encoding="utf-8")
            _git(["add", rec_rel], repo)
            _git(["commit", "-m", "modify sealed receipt"], repo)
            sub_res = verify_single_receipt("design-s02", repo, generation="validity_s02")
            self.assertTrue(sub_res["artifact_integrity_pass"])
            self.assertFalse(sub_res["git_provenance_pass"])
            self.assertFalse(sub_res["provenance_checks"]["no_subsequent_receipt_modifications"])
            self.assertEqual(sub_res["classification"], "artifact_intact_provenance_gap")

    def test_s03_dual_directory_and_clean_clone_with_unreachable_commit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            repo = _init_temp_repo(tmp_path)
            _write_text(repo / "phase2/s03/CONTRACT_S03.md", "# S03 Contract\n")
            _git(["add", "."], repo)
            _git(["commit", "-m", "s03 contract"], repo)

            fake_unreachable = "deadbeef" * 5
            _write_text(repo / ATTESTATION_REL, _make_attestation(fake_unreachable, "12345678" * 5))

            prod = repo / "phase2/production/integrity"
            rep = repo / "phase2/s03/reports/integrity-s03"
            file_map = {
                "phase2/production/integrity/__init__.py": _write_text(prod / "__init__.py", ""),
                "phase2/production/integrity/mod.py": _write_text(prod / "mod.py", "X = 1\n"),
                "phase2/production/integrity/test_mod.py": _write_text(prod / "test_mod.py", "# test\n"),
                "phase2/s03/reports/integrity-s03/__init__.py": _write_text(rep / "__init__.py", ""),
                "phase2/s03/reports/integrity-s03/SUMMARY.md": _write_text(rep / "SUMMARY.md", "ok\n"),
                "phase2/s03/reports/integrity-s03/REPORT.md": _write_text(rep / "REPORT.md", "ok\n"),
                "phase2/s03/reports/integrity-s03/findings.json": _write_text(
                    rep / "findings.json", _make_findings("integrity-s03")
                ),
            }
            _seal_synthetic_run(
                repo,
                run="integrity-s03",
                receipt_rel="phase2/s03/receipts/integrity-s03.json",
                contract_rel="phase2/s03/CONTRACT_S03.md",
                file_map=file_map,
                base_commit=fake_unreachable,
                schema="s03.receipt.v1",
            )
            _git(["add", "."], repo)
            _git(["commit", "-m", "seal integrity-s03"], repo)

            # Verify inside a real --no-local clone where fake_unreachable cannot exist
            clone_dir = tmp_path / "clean_clone"
            subprocess.check_call(
                ["git", "clone", "--no-local", str(repo), str(clone_dir)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            res = verify_single_receipt("integrity-s03", clone_dir, generation="s03")
            self.assertTrue(res["artifact_integrity_pass"])
            self.assertFalse(res["git_provenance_pass"])
            self.assertFalse(res["git_provenance"]["base_commit_exists"])
            self.assertEqual(res["classification"], "artifact_intact_provenance_gap")

            # Also verify duplicate-key receipt JSON fails cleanly
            rec_path = clone_dir / "phase2/s03/receipts/integrity-s03.json"
            rec_path.write_text('{"version": 1, "version": 1}\n', encoding="utf-8")
            dup_res = verify_single_receipt("integrity-s03", clone_dir, generation="s03")
            self.assertEqual(dup_res["classification"], "error")
            self.assertFalse(dup_res["artifact_integrity_pass"])


class TestReconstructionAddendum(unittest.TestCase):
    def test_classify_array_comparison_four_tiers(self) -> None:
        a = np.array([1.0, 2.0, 3.0], dtype=np.float64)
        self.assertEqual(classify_array_comparison(a, a.copy())["classification"], "bitwise_identical")

        # Same exact values, different float dtype or signed zero
        b_f32 = a.astype(np.float32)
        c_dtype = classify_array_comparison(a, b_f32)
        self.assertEqual(c_dtype["classification"], "exact_value_equal")
        self.assertFalse(c_dtype["bitwise_identical"])
        self.assertTrue(c_dtype["exact_value_equal"])

        pos_zero = np.array([0.0], dtype=np.float64)
        neg_zero = np.array([-0.0], dtype=np.float64)
        self.assertEqual(classify_array_comparison(pos_zero, neg_zero)["classification"], "exact_value_equal")

        # Within tolerance (mirrors ~3.391e-9 registration diagnostic drift)
        c_tol = classify_array_comparison(a, a + 3.391e-9, atol=DEFAULT_FLOAT_ATOL)
        self.assertEqual(c_tol["classification"], "within_float_tolerance")
        self.assertFalse(c_tol["exact_value_equal"])
        self.assertTrue(c_tol["within_tolerance"])
        self.assertAlmostEqual(c_tol["max_abs_diff"], 3.391e-9, places=12)

        # Exceeds tolerance
        c_bad = classify_array_comparison(a, a + 1e-3, atol=DEFAULT_FLOAT_ATOL)
        self.assertEqual(c_bad["classification"], "exceeds_tolerance")
        self.assertFalse(c_bad["within_tolerance"])

        # Shape mismatch
        c_shape = classify_array_comparison(a, a[:2])
        self.assertEqual(c_shape["classification"], "exceeds_tolerance")
        self.assertFalse(c_shape["shape_match"])

    def test_summarize_reconstruction_discrepancy_synthetic_fixture(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            pdir = Path(tmp)
            ex = {
                "S1": {
                    "Y_exact": True,
                    "Y_mode": "v1_plus_zero_VPREB3",
                    "X_exact": True,
                    "row_ids_exact": True,
                    "tile_coords_exact": True,
                    "reg_discrete_exact": True,
                    "reg_exact": True,
                    "reg_bitwise_exact": False,
                    "reg_max_abs_diff": 3.391e-9,
                }
            }
            co = {
                "S2": {
                    "Y_exact": True,
                    "Y_mode": "exact_v1",
                    "X_exact": True,
                    "row_ids_exact": True,
                    "tile_coords_exact": True,
                    "reg_discrete_exact": True,
                    "reg_exact": True,
                    "reg_bitwise_exact": False,
                    "reg_max_abs_diff": 1.0e-9,
                }
            }
            (pdir / "existing_s01_verification.json").write_text(json.dumps(ex), encoding="utf-8")
            (pdir / "comparisons.json").write_text(json.dumps(co), encoding="utf-8")
            summary = summarize_reconstruction_discrepancy(pdir, atol=1e-6)
            self.assertEqual(summary["n_reconstructed"], 2)
            self.assertEqual(summary["exact_counts"]["Y_exact"], 2)
            self.assertEqual(summary["exact_counts"]["Y_exact_v1"], 1)
            self.assertEqual(summary["exact_counts"]["Y_v1_plus_zero_VPREB3"], 1)
            self.assertEqual(summary["registration_float_diagnostics"]["reg_bitwise_exact_true"], 0)
            self.assertEqual(summary["registration_float_diagnostics"]["reg_exact_flag_true"], 2)
            self.assertTrue(summary["registration_float_diagnostics"]["all_within_tolerance"])
            self.assertTrue(summary["reporting_discrepancy_detected"])
            self.assertEqual(summary["accurate_classification"], "within_float_tolerance")


if __name__ == "__main__":
    unittest.main()
