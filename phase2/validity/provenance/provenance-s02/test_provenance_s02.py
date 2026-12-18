"""Regression tests for provenance-s02 backward-compatible receipt verifier.

Offline, deterministic, stdlib unittest only.
"""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest

try:
    from . import verifier
except ImportError:
    import verifier


def _sha256_lf(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8").replace(b"\r\n", b"\n")).hexdigest()


def _git(cwd: Path, *args: str) -> str:
    proc = subprocess.run(
        ["git", *args],
        cwd=cwd,
        check=True,
        capture_output=True,
        text=True,
    )
    return proc.stdout.strip()


def _init_repo_fixture(root: Path, run: str = "panel-s01", role: str = "panel", status: str = "partial") -> dict:
    """Create a minimal synthetic validity repository with a base commit and a sealed receipt."""
    _git(root, "init", "-b", "main")
    _git(root, "config", "user.email", "test@example.invalid")
    _git(root, "config", "user.name", "Test User")

    contract_rel = "phase2/validity/CONTRACT.md"
    contract_text = "# Synthetic Contract v1\n"
    contract_path = root / contract_rel
    contract_path.parent.mkdir(parents=True, exist_ok=True)
    contract_path.write_bytes(contract_text.encode("utf-8"))

    _git(root, "add", ".")
    _git(root, "commit", "-m", "Add contract")
    base_commit = _git(root, "rev-parse", "HEAD")

    artifact_dir = root / "phase2" / "validity" / role / run
    artifact_dir.mkdir(parents=True, exist_ok=True)
    init_text = '"""Synthetic package."""\n'
    summary_text = "# Summary\nAll synthetic checks pass.\n"
    report_text = "# Report\nSynthetic content.\n"
    findings_obj = {
        "version": 1,
        "run": run,
        "status": status,
        "question": "Q",
        "recommendation": "R",
        "next": "N",
        "findings": [],
        "unresolved": [],
        "tests": {"count": 1, "failures": 0, "command": "unittest"},
    }
    findings_text = json.dumps(findings_obj, indent=2) + "\n"

    (artifact_dir / "__init__.py").write_bytes(init_text.encode("utf-8"))
    (artifact_dir / "SUMMARY.md").write_bytes(summary_text.encode("utf-8"))
    (artifact_dir / "REPORT.md").write_bytes(report_text.encode("utf-8"))
    (artifact_dir / "findings.json").write_bytes(findings_text.encode("utf-8"))

    receipt_obj = {
        "version": 1,
        "run": run,
        "status": status,
        "utc": "2026-12-18T12:00:00+00:00",
        "python": "3.12.15",
        "base_commit": base_commit,
        "contract": _sha256_lf(contract_text),
        "files": {
            "__init__.py": _sha256_lf(init_text),
            "SUMMARY.md": _sha256_lf(summary_text),
            "REPORT.md": _sha256_lf(report_text),
            "findings.json": _sha256_lf(findings_text),
        },
    }
    receipt_path = root / "phase2" / "validity" / "receipts" / f"{run}.json"
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    receipt_path.write_text(json.dumps(receipt_obj, indent=2) + "\n", encoding="utf-8")

    _git(root, "add", ".")
    _git(root, "commit", "-m", "Seal synthetic run")
    seal_commit = _git(root, "rev-parse", "HEAD")

    return {
        "base_commit": base_commit,
        "seal_commit": seal_commit,
        "artifact_dir": artifact_dir,
        "contract_path": contract_path,
        "receipt_path": receipt_path,
        "receipt_obj": receipt_obj,
        "run": run,
    }


class ProvenanceVerifierTests(unittest.TestCase):
    def test_valid_sealed_fixture_full_pass(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertTrue(res["artifact_integrity_pass"])
            self.assertTrue(res["historical_provenance_pass"])
            self.assertTrue(res["pass"])
            self.assertEqual(res["classification"], "full_pass")
            self.assertEqual(res["seal_commit"], fx["seal_commit"])

    def test_crlf_normalization_matches_lf_hash(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            summary_path = fx["artifact_dir"] / "SUMMARY.md"
            lf_bytes = summary_path.read_bytes()
            summary_path.write_bytes(lf_bytes.replace(b"\n", b"\r\n"))
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertTrue(res["artifact_integrity_pass"])
            self.assertEqual(res["mismatched"], [])

    def test_modified_evidence_file_fails_integrity(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            (fx["artifact_dir"] / "REPORT.md").write_text("# Tampered\n", encoding="utf-8")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertFalse(res["artifact_integrity_pass"])
            self.assertEqual(res["mismatched"], ["REPORT.md"])
            self.assertEqual(res["classification"], "integrity_failure")

    def test_missing_and_unexpected_files_detected(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            (fx["artifact_dir"] / "SUMMARY.md").unlink()
            (fx["artifact_dir"] / "EXTRA.md").write_text("unexpected\n", encoding="utf-8")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertFalse(res["artifact_integrity_pass"])
            self.assertEqual(res["missing"], ["SUMMARY.md"])
            self.assertEqual(res["extra"], ["EXTRA.md"])

    def test_altered_contract_fails_integrity(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            fx["contract_path"].write_text("# Modified Contract\n", encoding="utf-8")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertFalse(res["artifact_integrity_pass"])
            self.assertFalse(res["integrity_checks"]["contract_hash_matches"])

    def test_invalid_status_and_findings_mismatch_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root, status="partial")
            receipt = dict(fx["receipt_obj"])
            receipt["status"] = "complete"
            fx["receipt_path"].write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertFalse(res["artifact_integrity_pass"])
            self.assertFalse(res["integrity_checks"]["status_matches_findings"])
            self.assertFalse(res["provenance_checks"]["receipt_unchanged_since_seal"])

            receipt["status"] = "bogus"
            fx["receipt_path"].write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
            res2 = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertFalse(res2["integrity_checks"]["schema_valid"])

    def test_tampered_receipt_after_seal_fails_provenance(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            receipt = dict(fx["receipt_obj"])
            receipt["python"] = "3.13.0"
            fx["receipt_path"].write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertTrue(res["artifact_integrity_pass"])
            self.assertFalse(res["historical_provenance_pass"])
            self.assertFalse(res["provenance_checks"]["receipt_unchanged_since_seal"])
            self.assertEqual(res["classification"], "artifact_intact_provenance_gap")

    def test_subsequent_receipt_commit_detected(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fx = _init_repo_fixture(root)
            receipt = dict(fx["receipt_obj"])
            receipt["python"] = "3.13.0"
            fx["receipt_path"].write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
            _git(root, "add", str(fx["receipt_path"].relative_to(root)))
            _git(root, "commit", "-m", "Rewrite receipt metadata")
            res = verifier.verify_receipt(fx["run"], root=root, suite="validity")
            self.assertTrue(res["artifact_integrity_pass"])
            self.assertFalse(res["historical_provenance_pass"])
            self.assertFalse(res["provenance_checks"]["no_subsequent_receipt_modifications"])

    def test_amended_away_commit_local_and_clean_clone(self):
        # Create a fresh repo where the receipt is added once with a dangling base_commit
        with tempfile.TemporaryDirectory() as td2:
            r2 = Path(td2)
            _git(r2, "init", "-b", "main")
            _git(r2, "config", "user.email", "test@example.invalid")
            _git(r2, "config", "user.name", "Test User")
            contract_path = r2 / "phase2/validity/CONTRACT.md"
            contract_path.parent.mkdir(parents=True, exist_ok=True)
            contract_text = "# Contract\n"
            contract_path.write_text(contract_text, encoding="utf-8")
            _git(r2, "add", ".")
            _git(r2, "commit", "-m", "Contract commit")

            # Create an intermediate commit that we will amend away
            art = r2 / "phase2/validity/panel/panel-s01"
            art.mkdir(parents=True, exist_ok=True)
            (art / "__init__.py").write_text("", encoding="utf-8")
            (art / "SUMMARY.md").write_text("ok\n", encoding="utf-8")
            (art / "REPORT.md").write_text("ok\n", encoding="utf-8")
            ftxt = json.dumps({
                "version": 1, "run": "panel-s01", "status": "partial",
                "question": "q", "recommendation": "r", "next": "n",
                "findings": [], "unresolved": [],
                "tests": {"count": 1, "failures": 0, "command": "unittest"},
            }) + "\n"
            (art / "findings.json").write_text(ftxt, encoding="utf-8")
            _git(r2, "add", ".")
            _git(r2, "commit", "-m", "Audit commit v1")
            old_sha = _git(r2, "rev-parse", "HEAD")

            rcp = {
                "version": 1,
                "run": "panel-s01",
                "status": "partial",
                "utc": "2026-12-18T12:00:00+00:00",
                "python": "3.12.15",
                "base_commit": old_sha,
                "contract": _sha256_lf(contract_text),
                "files": {
                    "__init__.py": _sha256_lf(""),
                    "SUMMARY.md": _sha256_lf("ok\n"),
                    "REPORT.md": _sha256_lf("ok\n"),
                    "findings.json": _sha256_lf(ftxt),
                },
            }
            rp = r2 / "phase2/validity/receipts/panel-s01.json"
            rp.parent.mkdir(parents=True, exist_ok=True)
            rp.write_text(json.dumps(rcp, indent=2) + "\n", encoding="utf-8")
            _git(r2, "add", "phase2/validity/receipts/panel-s01.json")
            _git(r2, "commit", "--amend", "-m", "Audit commit v1 amended")

            local_res = verifier.verify_receipt("panel-s01", root=r2, suite="validity")
            self.assertTrue(local_res["artifact_integrity_pass"])
            self.assertFalse(local_res["historical_provenance_pass"])
            self.assertTrue(local_res["git_provenance"]["base_commit_exists"])
            self.assertFalse(local_res["git_provenance"]["base_commit_reachable_from_ref"])
            self.assertEqual(local_res["classification"], "artifact_intact_provenance_gap")

            with tempfile.TemporaryDirectory() as td3:
                clone_dir = Path(td3) / "clone"
                subprocess.run(
                    ["git", "clone", "--no-local", str(r2), str(clone_dir)],
                    check=True,
                    capture_output=True,
                )
                clone_res = verifier.verify_receipt("panel-s01", root=clone_dir, suite="validity")
                self.assertTrue(clone_res["artifact_integrity_pass"])
                self.assertFalse(clone_res["historical_provenance_pass"])
                self.assertFalse(clone_res["git_provenance"]["base_commit_exists"])
                self.assertFalse(clone_res["git_provenance"]["base_commit_reachable_from_ref"])
                self.assertEqual(clone_res["classification"], "artifact_intact_provenance_gap")

    def test_duplicate_json_keys_and_invalid_paths_rejected(self):
        raw_dup = '{"version": 1, "files": {"a.md": "' + ("0" * 64) + '", "a.md": "' + ("1" * 64) + '"}}'
        with self.assertRaisesRegex(ValueError, "duplicate JSON key"):
            verifier.parse_json_no_duplicates(raw_dup)

        self.assertIsNotNone(verifier.validate_rel_path("../escape.md"))
        self.assertIsNotNone(verifier.validate_rel_path("/abs/path.md"))
        self.assertIsNotNone(verifier.validate_rel_path("dir\\file.md"))
        self.assertIsNotNone(verifier.validate_rel_path("receipt.json"))
        self.assertIsNotNone(verifier.validate_rel_path("bad.exe"))
        self.assertIsNone(verifier.validate_rel_path("sub/REPORT.md"))

    def test_schema_rejects_wrong_version_and_case_colliding_files(self):
        rec = {
            "version": 2,
            "run": "panel-s01",
            "status": "partial",
            "utc": "not-a-date",
            "python": "3.12.15",
            "base_commit": "short",
            "contract": "bad",
            "files": {
                "REPORT.md": "0" * 64,
                "report.md": "0" * 64,
            },
        }
        errs = verifier.validate_schema(rec, "panel-s01")
        self.assertTrue(any("unsupported version" in e for e in errs))
        self.assertTrue(any("unparseable utc" in e for e in errs))
        self.assertTrue(any("invalid base_commit" in e for e in errs))
        self.assertTrue(any("invalid contract" in e for e in errs))
        self.assertTrue(any("case-colliding duplicate" in e for e in errs))


if __name__ == "__main__":
    unittest.main()
