"""Backward-compatible receipt verification separating artifact integrity from Git provenance.

Offline, read-only. Never modifies receipts, Git history, or evidence files.
Never prints private donor/sample identifiers.
"""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[4]
SUFFIXES = {".py", ".md", ".json", ".csv", ".txt"}
STATES = ("complete", "partial", "blocked")
REQUIRED_FIELDS = ("version", "run", "status", "utc", "python", "base_commit", "contract", "files")
HEX40_RE = re.compile(r"^[0-9a-f]{40}$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
MAX_BYTES = 250_000

VALIDITY_S01_RUNS = (
    "alignment-s01",
    "design-s01",
    "encoder-s01",
    "external-s01",
    "panel-s01",
    "provenance-s01",
)
FEASIBILITY_RUNS = (
    "recovery-s01",
    "reconstruction-s01",
    "reference-s01",
    "recovery-s02",
    "reconstruction-s02",
    "reference-s02",
)
VALIDITY_S02_ROLES = ("panel", "alignment", "leakage", "design", "provenance", "challenge")


def digest_bytes(data: bytes) -> str:
    """SHA-256 of bytes with CRLF normalized to LF (matches handoff.py)."""
    return hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def parse_json_no_duplicates(raw: bytes | str) -> dict:
    """Parse JSON while rejecting duplicate keys at any nesting level."""
    text = raw.decode("utf-8") if isinstance(raw, (bytes, bytearray)) else raw

    def _hook(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key: {key!r}")
            obj[key] = value
        return obj

    data = json.loads(text, object_pairs_hook=_hook)
    if not isinstance(data, dict):
        raise ValueError("JSON root must be an object")
    return data


def infer_run_layout(run: str, root: Path = ROOT, suite: str | None = None) -> dict:
    """Resolve receipt path, artifact directory, and contract path for a run ID."""
    m = re.fullmatch(r"([a-z]+)-(s[0-9]{2})", run)
    if not m:
        raise ValueError(f"invalid run id format: {run!r}")
    role, series = m.group(1), m.group(2)

    if suite is None:
        if role in ("recovery", "reconstruction", "reference"):
            suite = "feasibility"
        elif (root / "phase2" / "validity" / "receipts" / f"{run}.json").is_file() or role in (
            "panel", "design", "provenance", "alignment", "encoder", "external", "leakage", "challenge"
        ):
            suite = "validity"
        else:
            raise ValueError(f"cannot infer suite for run {run!r}")

    if suite == "feasibility":
        return {
            "suite": "feasibility",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/feasibility/receipts/{run}.json",
            "artifact_rel": f"phase2/feasibility/{role}",
            "contract_rel": "phase2/feasibility/CONTRACT.md",
        }
    if suite == "validity":
        contract_rel = (
            "phase2/validity/CONTRACT.md" if series == "s01" else "phase2/validity/CONTRACT_S02.md"
        )
        return {
            "suite": "validity",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/validity/receipts/{run}.json",
            "artifact_rel": f"phase2/validity/{role}/{run}",
            "contract_rel": contract_rel,
        }
    raise ValueError(f"unknown suite: {suite!r}")


def validate_rel_path(path_str: str) -> str | None:
    """Return error reason if path_str is not a safe eligible POSIX relative path."""
    if not isinstance(path_str, str) or not path_str:
        return "empty or non-string path"
    if "\\" in path_str:
        return "backslash not allowed"
    if path_str.startswith("/") or path_str.endswith("/"):
        return "leading or trailing slash not allowed"
    if re.match(r"^[A-Za-z]:", path_str):
        return "drive prefix not allowed"
    parts = path_str.split("/")
    if any(p in ("", ".", "..") for p in parts):
        return "empty, dot, or parent-traversal segment"
    if "__pycache__" in parts:
        return "__pycache__ path disallowed"
    if parts[-1] == "receipt.json":
        return "receipt.json must not appear in sealed files"
    if Path(parts[-1]).suffix not in SUFFIXES:
        return f"disallowed suffix: {Path(parts[-1]).suffix!r}"
    return None


def validate_schema(record: dict, expected_run: str) -> list[str]:
    """Validate receipt schema v1 fields and return a list of error strings."""
    errors = []
    for field in REQUIRED_FIELDS:
        if field not in record:
            errors.append(f"missing required field: {field}")
    if record.get("version") != 1 or isinstance(record.get("version"), bool):
        errors.append(f"unsupported version: {record.get('version')!r}")
    if record.get("run") != expected_run:
        errors.append(f"run mismatch: expected {expected_run!r}, got {record.get('run')!r}")
    if record.get("status") not in STATES:
        errors.append(f"invalid status: {record.get('status')!r}")
    utc = record.get("utc")
    if not isinstance(utc, str) or not utc.strip():
        errors.append("invalid utc timestamp")
    else:
        try:
            datetime.fromisoformat(utc.replace("Z", "+00:00"))
        except ValueError:
            errors.append(f"unparseable utc timestamp: {utc!r}")
    if not isinstance(record.get("python"), str) or not record["python"].strip():
        errors.append("invalid python version field")
    bc = record.get("base_commit")
    if not isinstance(bc, str) or not HEX40_RE.match(bc):
        errors.append(f"invalid base_commit hex40: {bc!r}")
    contract = record.get("contract")
    if not isinstance(contract, str) or not HEX64_RE.match(contract):
        errors.append(f"invalid contract sha256: {contract!r}")
    files = record.get("files")
    if not isinstance(files, dict) or not files:
        errors.append("files must be a non-empty object")
    else:
        seen_lower = {}
        for rel, h in files.items():
            reason = validate_rel_path(rel)
            if reason:
                errors.append(f"invalid path {rel!r}: {reason}")
            key = rel.lower() if isinstance(rel, str) else str(rel)
            if key in seen_lower:
                errors.append(f"case-colliding duplicate path: {rel!r} vs {seen_lower[key]!r}")
            else:
                seen_lower[key] = rel
            if not isinstance(h, str) or not HEX64_RE.match(h):
                errors.append(f"invalid sha256 for {rel!r}: {h!r}")
    return errors


def collect_disk_files(base: Path) -> tuple[dict[str, str], list[str]]:
    """Collect CRLF-normalized SHA-256 digests for eligible files under base."""
    result = {}
    errors = []
    if not base.is_dir():
        return result, [f"artifact directory missing: {base}"]
    for p in sorted(base.rglob("*")):
        if "__pycache__" in p.parts or p.is_dir() or p.name == "receipt.json":
            continue
        rel = p.relative_to(base).as_posix()
        if p.is_symlink():
            errors.append(f"symlink disallowed: {rel}")
            continue
        if p.suffix not in SUFFIXES:
            errors.append(f"disallowed file suffix: {rel}")
            continue
        if p.stat().st_size > MAX_BYTES:
            errors.append(f"file exceeds max bytes ({MAX_BYTES}): {rel}")
            continue
        result[rel] = digest_bytes(p.read_bytes())
    return result, errors


def _git_run(args: list[str], root: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", *args],
        cwd=root,
        capture_output=True,
        check=False,
    )


def _validate_findings_status(findings_path: Path, run: str, receipt_status: str) -> dict:
    """Validate findings.json minimally and compare status against receipt."""
    if not findings_path.is_file():
        return {"findings_present": False, "findings_status_matches": False, "findings_error": "missing findings.json"}
    try:
        data = parse_json_no_duplicates(findings_path.read_bytes())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {"findings_present": True, "findings_status_matches": False, "findings_error": str(exc)}
    status = data.get("status")
    run_ok = data.get("run") == run
    ver_ok = data.get("version") == 1
    match = run_ok and ver_ok and status == receipt_status and status in STATES
    err = None
    if not ver_ok:
        err = f"findings version != 1 ({data.get('version')!r})"
    elif not run_ok:
        err = f"findings run mismatch ({data.get('run')!r} != {run!r})"
    elif status not in STATES:
        err = f"findings status invalid ({status!r})"
    elif status != receipt_status:
        err = f"status mismatch: receipt={receipt_status!r} vs findings={status!r}"
    return {
        "findings_present": True,
        "findings_status": status,
        "findings_status_matches": match,
        "findings_error": err,
    }


def _check_git_provenance(
    receipt_rel: str,
    live_record: dict,
    base_commit: str,
    root: Path,
    target_ref: str = "HEAD",
) -> dict:
    """Check base_commit existence, ancestry, receipt add commit, and subsequent modifications."""
    exists_proc = _git_run(["cat-file", "-t", base_commit], root) if HEX40_RE.match(base_commit or "") else None
    base_exists = bool(
        exists_proc is not None
        and exists_proc.returncode == 0
        and exists_proc.stdout.decode("utf-8", errors="replace").strip() == "commit"
    )

    anc_proc = _git_run(["merge-base", "--is-ancestor", base_commit, target_ref], root) if base_exists else None
    base_reachable = bool(anc_proc is not None and anc_proc.returncode == 0)

    added_proc = _git_run(["log", "--diff-filter=A", "--format=%H", "--", receipt_rel], root)
    added_commits = (
        [c for c in added_proc.stdout.decode("utf-8", errors="replace").splitlines() if c.strip()]
        if added_proc.returncode == 0
        else []
    )
    seal_commit = added_commits[0] if len(added_commits) == 1 else None
    receipt_added_once = len(added_commits) == 1

    receipt_unchanged_since_seal = False
    subsequent_commits = []
    if seal_commit is not None:
        show_proc = _git_run(["show", f"{seal_commit}:{receipt_rel}"], root)
        if show_proc.returncode == 0:
            try:
                committed_record = parse_json_no_duplicates(show_proc.stdout)
                receipt_unchanged_since_seal = committed_record == live_record
            except (ValueError, json.JSONDecodeError):
                receipt_unchanged_since_seal = False
        mod_proc = _git_run(["log", "--format=%H", f"{seal_commit}..{target_ref}", "--", receipt_rel], root)
        if mod_proc.returncode == 0:
            subsequent_commits = [
                c for c in mod_proc.stdout.decode("utf-8", errors="replace").splitlines() if c.strip()
            ]

    no_subsequent_mods = receipt_added_once and len(subsequent_commits) == 0

    return {
        "target_ref": target_ref,
        "base_commit_exists": base_exists,
        "base_commit_reachable_from_ref": base_reachable,
        "receipt_added_commits": added_commits,
        "seal_commit": seal_commit,
        "receipt_added_once": receipt_added_once,
        "receipt_unchanged_since_seal": receipt_unchanged_since_seal,
        "subsequent_receipt_commits": subsequent_commits,
        "no_subsequent_receipt_modifications": no_subsequent_mods,
    }


def verify_receipt(
    run: str,
    root: Path = ROOT,
    suite: str | None = None,
    target_ref: str = "HEAD",
    contract_override_rel: str | None = None,
) -> dict:
    """Verify a single run receipt, separating artifact integrity from historical provenance."""
    root = Path(root)
    layout = infer_run_layout(run, root=root, suite=suite)
    receipt_path = root / layout["receipt_rel"]
    artifact_dir = root / layout["artifact_rel"]
    contract_rel = contract_override_rel or layout["contract_rel"]
    contract_path = root / contract_rel

    if not receipt_path.is_file():
        return {
            "run": run,
            "suite": layout["suite"],
            "classification": "error",
            "artifact_integrity_pass": False,
            "historical_provenance_pass": False,
            "pass": False,
            "errors": [f"receipt missing: {layout['receipt_rel']}"],
        }

    try:
        live_record = parse_json_no_duplicates(receipt_path.read_bytes())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {
            "run": run,
            "suite": layout["suite"],
            "classification": "error",
            "artifact_integrity_pass": False,
            "historical_provenance_pass": False,
            "pass": False,
            "errors": [f"invalid receipt JSON: {exc}"],
        }

    schema_errors = validate_schema(live_record, run)
    disk_files, disk_errors = collect_disk_files(artifact_dir)

    receipt_files = live_record.get("files") if isinstance(live_record.get("files"), dict) else {}
    missing = sorted(set(receipt_files) - set(disk_files))
    extra = sorted(set(disk_files) - set(receipt_files))
    mismatched = sorted(
        k for k in set(receipt_files) & set(disk_files) if receipt_files[k] != disk_files[k]
    )

    if contract_path.is_file():
        actual_contract = digest_bytes(contract_path.read_bytes())
        contract_matches = actual_contract == live_record.get("contract")
    else:
        actual_contract = None
        contract_matches = False

    findings_check = _validate_findings_status(
        artifact_dir / "findings.json", run, str(live_record.get("status", ""))
    )

    integrity_checks = {
        "schema_valid": len(schema_errors) == 0,
        "disk_eligible_clean": len(disk_errors) == 0,
        "run_identity_match": live_record.get("run") == run,
        "status_matches_findings": findings_check["findings_status_matches"],
        "file_set_complete": len(missing) == 0 and len(extra) == 0,
        "file_hashes_equal": len(mismatched) == 0 and len(missing) == 0 and len(extra) == 0,
        "contract_hash_matches": contract_matches,
    }
    artifact_integrity_pass = all(integrity_checks.values())

    git_info = _check_git_provenance(
        layout["receipt_rel"], live_record, str(live_record.get("base_commit", "")), root, target_ref=target_ref
    )
    provenance_checks = {
        "base_commit_exists": git_info["base_commit_exists"],
        "base_commit_reachable_from_ref": git_info["base_commit_reachable_from_ref"],
        "receipt_added_once": git_info["receipt_added_once"],
        "receipt_unchanged_since_seal": git_info["receipt_unchanged_since_seal"],
        "no_subsequent_receipt_modifications": git_info["no_subsequent_receipt_modifications"],
    }
    historical_provenance_pass = all(provenance_checks.values())
    overall_pass = artifact_integrity_pass and historical_provenance_pass

    if overall_pass:
        classification = "full_pass"
    elif artifact_integrity_pass and not historical_provenance_pass:
        classification = "artifact_intact_provenance_gap"
    else:
        classification = "integrity_failure"

    return {
        "run": run,
        "suite": layout["suite"],
        "status": live_record.get("status"),
        "base_commit": live_record.get("base_commit"),
        "seal_commit": git_info["seal_commit"],
        "contract_rel": contract_rel,
        "contract_actual": actual_contract,
        "files_count": len(disk_files),
        "missing": missing,
        "extra": extra,
        "mismatched": mismatched,
        "schema_errors": schema_errors,
        "disk_errors": disk_errors,
        "findings_check": findings_check,
        "integrity_checks": integrity_checks,
        "provenance_checks": provenance_checks,
        "git_provenance": git_info,
        "artifact_integrity_pass": artifact_integrity_pass,
        "historical_provenance_pass": historical_provenance_pass,
        "pass": overall_pass,
        "classification": classification,
    }


def verify_receipt_at_commit(
    run: str,
    commit: str,
    root: Path = ROOT,
    suite: str | None = None,
    target_ref: str = "HEAD",
) -> dict:
    """Verify a receipt against the git tree at `commit` (for superseded shared-dir runs like feasibility s01)."""
    root = Path(root)
    layout = infer_run_layout(run, root=root, suite=suite)
    receipt_rel = layout["receipt_rel"]
    artifact_rel = layout["artifact_rel"]
    contract_rel = layout["contract_rel"]

    receipt_path = root / receipt_rel
    if not receipt_path.is_file():
        return {
            "run": run,
            "suite": layout["suite"],
            "at_commit": commit,
            "classification": "error",
            "artifact_integrity_pass": False,
            "historical_provenance_pass": False,
            "pass": False,
            "errors": [f"receipt missing: {receipt_rel}"],
        }
    try:
        live_record = parse_json_no_duplicates(receipt_path.read_bytes())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {
            "run": run,
            "suite": layout["suite"],
            "at_commit": commit,
            "classification": "error",
            "artifact_integrity_pass": False,
            "historical_provenance_pass": False,
            "pass": False,
            "errors": [f"invalid receipt JSON: {exc}"],
        }

    schema_errors = validate_schema(live_record, run)

    tree_proc = _git_run(["ls-tree", "-r", "--name-only", commit, "--", artifact_rel], root)
    tree_files = {}
    tree_errors = []
    if tree_proc.returncode != 0:
        tree_errors.append(f"git ls-tree failed for {commit}:{artifact_rel}")
    else:
        for line in tree_proc.stdout.decode("utf-8", errors="replace").splitlines():
            if not line.strip():
                continue
            rel = line[len(artifact_rel) + 1:]
            if "__pycache__" in rel.split("/") or Path(rel).name == "receipt.json":
                continue
            if Path(rel).suffix not in SUFFIXES:
                tree_errors.append(f"disallowed committed file: {line}")
                continue
            show = _git_run(["show", f"{commit}:{line}"], root)
            if show.returncode != 0:
                tree_errors.append(f"git show failed for {commit}:{line}")
                continue
            tree_files[rel] = digest_bytes(show.stdout)

    receipt_files = live_record.get("files") if isinstance(live_record.get("files"), dict) else {}
    missing = sorted(set(receipt_files) - set(tree_files))
    extra = sorted(set(tree_files) - set(receipt_files))
    mismatched = sorted(
        k for k in set(receipt_files) & set(tree_files) if receipt_files[k] != tree_files[k]
    )

    c_show = _git_run(["show", f"{commit}:{contract_rel}"], root)
    if c_show.returncode == 0:
        actual_contract = digest_bytes(c_show.stdout)
        contract_matches = actual_contract == live_record.get("contract")
    else:
        actual_contract = None
        contract_matches = False

    f_show = _git_run(["show", f"{commit}:{artifact_rel}/findings.json"], root)
    if f_show.returncode == 0:
        try:
            fdata = parse_json_no_duplicates(f_show.stdout)
            findings_check = {
                "findings_present": True,
                "findings_status": fdata.get("status"),
                "findings_status_matches": (
                    fdata.get("version") == 1
                    and fdata.get("run") == run
                    and fdata.get("status") == live_record.get("status")
                    and fdata.get("status") in STATES
                ),
                "findings_error": None,
            }
        except (ValueError, json.JSONDecodeError) as exc:
            findings_check = {"findings_present": True, "findings_status_matches": False, "findings_error": str(exc)}
    else:
        findings_check = {"findings_present": False, "findings_status_matches": False, "findings_error": "missing findings.json at commit"}

    integrity_checks = {
        "schema_valid": len(schema_errors) == 0,
        "tree_eligible_clean": len(tree_errors) == 0,
        "run_identity_match": live_record.get("run") == run,
        "status_matches_findings": findings_check["findings_status_matches"],
        "file_set_complete": len(missing) == 0 and len(extra) == 0,
        "file_hashes_equal": len(mismatched) == 0 and len(missing) == 0 and len(extra) == 0,
        "contract_hash_matches": contract_matches,
    }
    artifact_integrity_pass = all(integrity_checks.values())

    git_info = _check_git_provenance(
        receipt_rel, live_record, str(live_record.get("base_commit", "")), root, target_ref=target_ref
    )
    provenance_checks = {
        "base_commit_exists": git_info["base_commit_exists"],
        "base_commit_reachable_from_ref": git_info["base_commit_reachable_from_ref"],
        "receipt_added_once": git_info["receipt_added_once"],
        "receipt_unchanged_since_seal": git_info["receipt_unchanged_since_seal"],
        "no_subsequent_receipt_modifications": git_info["no_subsequent_receipt_modifications"],
    }
    historical_provenance_pass = all(provenance_checks.values())
    overall_pass = artifact_integrity_pass and historical_provenance_pass

    if overall_pass:
        classification = "full_pass"
    elif artifact_integrity_pass and not historical_provenance_pass:
        classification = "artifact_intact_provenance_gap"
    else:
        classification = "integrity_failure"

    return {
        "run": run,
        "suite": layout["suite"],
        "at_commit": commit,
        "status": live_record.get("status"),
        "base_commit": live_record.get("base_commit"),
        "seal_commit": git_info["seal_commit"],
        "contract_rel": contract_rel,
        "contract_actual": actual_contract,
        "files_count": len(tree_files),
        "missing": missing,
        "extra": extra,
        "mismatched": mismatched,
        "schema_errors": schema_errors,
        "tree_errors": tree_errors,
        "findings_check": findings_check,
        "integrity_checks": integrity_checks,
        "provenance_checks": provenance_checks,
        "git_provenance": git_info,
        "artifact_integrity_pass": artifact_integrity_pass,
        "historical_provenance_pass": historical_provenance_pass,
        "pass": overall_pass,
        "classification": classification,
    }


def audit_all(root: Path = ROOT, target_ref: str = "HEAD") -> list[dict]:
    """Audit all 6 validity s01 receipts and all 6 feasibility receipts."""
    results = []
    for run in VALIDITY_S01_RUNS:
        results.append(verify_receipt(run, root=root, suite="validity", target_ref=target_ref))
    for run in FEASIBILITY_RUNS:
        results.append(verify_receipt(run, root=root, suite="feasibility", target_ref=target_ref))
    return results


def main(argv: list[str] | None = None) -> int:
    results = audit_all(root=ROOT)
    print(json.dumps(results, indent=2))
    return 0 if all(r["artifact_integrity_pass"] for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
