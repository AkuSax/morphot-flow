"""Unified receipt integrity and Git provenance verifier across all Phase 2 generations.

Offline, read-only stdlib module. Never modifies receipts, reports, attestations, or Git history.
Never prints private donor or sample identifiers.

CLI:
    python -m phase2.production.integrity.unified_verifier [--json-out PATH] [--strict-provenance]
        [--require-s03-count N] [--root PATH] [--target-ref REF]
"""
from __future__ import annotations

import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
SUFFIXES = frozenset({".py", ".md", ".json", ".csv", ".txt"})
STATES = ("complete", "partial", "blocked")
REQUIRED_FIELDS = ("version", "run", "status", "utc", "python", "base_commit", "contract", "files")
HEX40_RE = re.compile(r"^[0-9a-f]{40}$")
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
MAX_BYTES = 250_000

FEASIBILITY_RUNS = (
    "recovery-s01",
    "reconstruction-s01",
    "reference-s01",
    "recovery-s02",
    "reconstruction-s02",
    "reference-s02",
)
VALIDITY_S01_RUNS = (
    "alignment-s01",
    "design-s01",
    "encoder-s01",
    "external-s01",
    "panel-s01",
    "provenance-s01",
)
VALIDITY_S02_RUNS = (
    "alignment-s02",
    "challenge-s02",
    "design-s02",
    "leakage-s02",
    "panel-s02",
    "provenance-s02",
)
S03_ROLES = (
    "schedule",
    "draws",
    "transforms",
    "atlas",
    "isolation",
    "controls",
    "registration",
    "integrity",
    "features",
    "challenge",
)
S04_RUN_PRODUCTION_DIRS: dict[str, tuple[str, ...]] = {
    "schedule-s04": ("phase2/production/schedule",),
    "evidence-s04": ("phase2/production/evidence",),
    "qualification-s04": ("phase2/production/controls", "phase2/production/qualification"),
    "adapters-s04": ("phase2/production/adapters",),
    "review-ui-s04": ("phase2/production/registration",),
    "encoder-pilot-s04": ("phase2/production/features",),
    "composition-s04": ("phase2/production/composition",),
    "challenge-s04": ("phase2/production/challenge",),
}
S04_SUPERSEDED_S03_ROLES = frozenset(
    {"schedule", "controls", "registration", "features", "integrity", "challenge"}
)
ATTESTATION_REL = "phase2/validity/provenance/provenance-s02/PROVENANCE_ATTESTATION.json"


def digest_bytes(data: bytes) -> str:
    """SHA-256 hex digest with CRLF normalized to LF."""
    return hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def parse_json_no_duplicates(raw: bytes | str) -> dict[str, Any]:
    """Parse a JSON object while rejecting duplicate keys at any nesting level."""
    text = raw.decode("utf-8") if isinstance(raw, (bytes, bytearray)) else raw

    def _hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for key, value in pairs:
            if key in obj:
                raise ValueError(f"duplicate JSON key: {key!r}")
            obj[key] = value
        return obj

    parsed = json.loads(text, object_pairs_hook=_hook)
    if not isinstance(parsed, dict):
        raise ValueError("JSON root must be an object")
    return parsed


def _git_run(args: list[str], root: Path) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        ["git", *args],
        cwd=root,
        capture_output=True,
        check=False,
    )


def infer_layout(run: str, generation: str | None = None) -> dict[str, Any]:
    """Return paths and metadata for a run in feasibility, validity_s01, validity_s02, s03, or s04."""
    if generation == "s04" or run in S04_RUN_PRODUCTION_DIRS:
        if run not in S04_RUN_PRODUCTION_DIRS:
            raise ValueError(f"unknown s04 run id: {run!r}")
        role = run.rsplit("-", 1)[0]
        return {
            "generation": "s04",
            "role": role,
            "series": "s04",
            "receipt_rel": f"phase2/s04/receipts/{run}.json",
            "artifact_rels": (
                *S04_RUN_PRODUCTION_DIRS[run],
                f"phase2/s04/reports/{run}",
            ),
            "findings_rel": f"phase2/s04/reports/{run}/findings.json",
            "contract_rel": "phase2/s04/CONTRACT_S04.md",
            "dual_dir": True,
        }
    match = re.fullmatch(r"([a-z]+)-(s[0-9]{2})", run)
    if not match:
        raise ValueError(f"invalid run id format: {run!r}")
    role, series = match.group(1), match.group(2)

    if generation is None:
        if run in FEASIBILITY_RUNS or role in ("recovery", "reconstruction", "reference"):
            generation = "feasibility"
        elif series == "s03" or role in S03_ROLES:
            if series == "s03":
                generation = "s03"
            elif series == "s01":
                generation = "validity_s01"
            elif series == "s02":
                generation = "validity_s02"
            else:
                raise ValueError(f"cannot infer generation for run {run!r}")
        elif series == "s01":
            generation = "validity_s01"
        elif series == "s02":
            generation = "validity_s02"
        else:
            raise ValueError(f"cannot infer generation for run {run!r}")

    if generation == "feasibility":
        return {
            "generation": "feasibility",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/feasibility/receipts/{run}.json",
            "artifact_rels": (f"phase2/feasibility/{role}",),
            "findings_rel": f"phase2/feasibility/{role}/findings.json",
            "contract_rel": "phase2/feasibility/CONTRACT.md",
            "dual_dir": False,
        }
    if generation == "validity_s01":
        return {
            "generation": "validity_s01",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/validity/receipts/{run}.json",
            "artifact_rels": (f"phase2/validity/{role}/{run}",),
            "findings_rel": f"phase2/validity/{role}/{run}/findings.json",
            "contract_rel": "phase2/validity/CONTRACT.md",
            "dual_dir": False,
        }
    if generation == "validity_s02":
        return {
            "generation": "validity_s02",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/validity/receipts/{run}.json",
            "artifact_rels": (f"phase2/validity/{role}/{run}",),
            "findings_rel": f"phase2/validity/{role}/{run}/findings.json",
            "contract_rel": "phase2/validity/CONTRACT_S02.md",
            "dual_dir": False,
        }
    if generation == "s03":
        if role not in S03_ROLES:
            raise ValueError(f"unknown s03 role {role!r} in {run!r}")
        return {
            "generation": "s03",
            "role": role,
            "series": series,
            "receipt_rel": f"phase2/s03/receipts/{run}.json",
            "artifact_rels": (
                f"phase2/production/{role}",
                f"phase2/s03/reports/{run}",
            ),
            "findings_rel": f"phase2/s03/reports/{run}/findings.json",
            "contract_rel": "phase2/s03/CONTRACT_S03.md",
            "dual_dir": True,
        }
    raise ValueError(f"unknown generation: {generation!r}")


def validate_rel_path(path_str: str) -> str | None:
    """Validate that a receipt file entry is a safe eligible POSIX relative path."""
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


def validate_schema(
    record: dict[str, Any],
    expected_run: str,
    layout: dict[str, Any],
) -> list[str]:
    """Validate receipt schema and return a list of error strings."""
    errors: list[str] = []
    for field in REQUIRED_FIELDS:
        if field not in record:
            errors.append(f"missing required field: {field}")
    version = record.get("version")
    if version != 1 or isinstance(version, bool):
        errors.append(f"unsupported version: {version!r}")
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
    py_ver = record.get("python")
    if not isinstance(py_ver, str) or not py_ver.strip():
        errors.append("invalid python version field")
    bc = record.get("base_commit")
    if not isinstance(bc, str) or not HEX40_RE.match(bc):
        errors.append(f"invalid base_commit hex40: {bc!r}")
    contract = record.get("contract")
    if not isinstance(contract, str) or not HEX64_RE.match(contract):
        errors.append(f"invalid contract sha256: {contract!r}")

    if layout["generation"] == "s03":
        schema = record.get("schema")
        if schema is not None and schema != "s03.receipt.v1":
            errors.append(f"unexpected s03 schema: {schema!r}")
        cpath = record.get("contract_path")
        if cpath is not None and cpath != layout["contract_rel"]:
            errors.append(f"contract_path mismatch: expected {layout['contract_rel']!r}, got {cpath!r}")
    elif layout["generation"] == "s04":
        schema = record.get("schema")
        if schema is not None and schema != "s04.receipt.v1":
            errors.append(f"unexpected s04 schema: {schema!r}")
        cpath = record.get("contract_path")
        if cpath is not None and cpath != layout["contract_rel"]:
            errors.append(f"contract_path mismatch: expected {layout['contract_rel']!r}, got {cpath!r}")

    files = record.get("files")
    if not isinstance(files, dict) or not files:
        errors.append("files must be a non-empty object")
    else:
        seen_lower: dict[str, str] = {}
        allowed_prefixes = tuple(f"{p}/" for p in layout["artifact_rels"])
        for rel, digest in files.items():
            reason = validate_rel_path(rel)
            if reason:
                errors.append(f"invalid path {rel!r}: {reason}")
            elif layout["dual_dir"] and not rel.startswith(allowed_prefixes):
                errors.append(f"s03 path outside allowed directories: {rel!r}")
            key = rel.lower() if isinstance(rel, str) else str(rel)
            if key in seen_lower:
                errors.append(f"case-colliding duplicate path: {rel!r} vs {seen_lower[key]!r}")
            else:
                seen_lower[key] = rel
            if not isinstance(digest, str) or not HEX64_RE.match(digest):
                errors.append(f"invalid sha256 for {rel!r}: {digest!r}")
    return errors


def _collect_disk_inventory(
    root: Path,
    artifact_rels: tuple[str, ...],
    *,
    dual_dir: bool,
) -> tuple[dict[str, str], list[str]]:
    """Collect CRLF-normalized SHA-256 digests from the live working tree."""
    result: dict[str, str] = {}
    errors: list[str] = []
    for base_rel in artifact_rels:
        base = root / base_rel
        if not base.is_dir():
            errors.append(f"artifact directory missing: {base_rel}")
            continue
        for p in sorted(base.rglob("*")):
            if "__pycache__" in p.parts or p.is_dir() or p.name == "receipt.json":
                continue
            inner_rel = p.relative_to(base).as_posix()
            key = f"{base_rel}/{inner_rel}" if dual_dir else inner_rel
            if p.is_symlink():
                errors.append(f"symlink disallowed: {key}")
                continue
            if p.suffix not in SUFFIXES:
                errors.append(f"disallowed file suffix: {key}")
                continue
            if p.stat().st_size > MAX_BYTES:
                errors.append(f"file exceeds max bytes ({MAX_BYTES}): {key}")
                continue
            result[key] = digest_bytes(p.read_bytes())
    return dict(sorted(result.items())), errors


def _collect_tree_inventory(
    root: Path,
    commit: str,
    artifact_rels: tuple[str, ...],
    *,
    dual_dir: bool,
) -> tuple[dict[str, str], list[str]]:
    """Collect CRLF-normalized SHA-256 digests from a Git commit tree."""
    result: dict[str, str] = {}
    errors: list[str] = []
    for base_rel in artifact_rels:
        proc = _git_run(["ls-tree", "-r", "--name-only", commit, "--", base_rel], root)
        if proc.returncode != 0:
            errors.append(f"git ls-tree failed for {commit}:{base_rel}")
            continue
        names = [line.strip() for line in proc.stdout.decode("utf-8", errors="replace").splitlines() if line.strip()]
        if not names:
            errors.append(f"artifact directory missing at commit {commit[:7]}: {base_rel}")
            continue
        for full_rel in names:
            inner_rel = full_rel[len(base_rel) + 1:]
            if "__pycache__" in inner_rel.split("/") or Path(inner_rel).name == "receipt.json":
                continue
            key = f"{base_rel}/{inner_rel}" if dual_dir else inner_rel
            if Path(inner_rel).suffix not in SUFFIXES:
                errors.append(f"disallowed committed file: {full_rel}")
                continue
            show = _git_run(["show", f"{commit}:{full_rel}"], root)
            if show.returncode != 0:
                errors.append(f"git show failed for {commit}:{full_rel}")
                continue
            if len(show.stdout) > MAX_BYTES:
                errors.append(f"committed file exceeds max bytes ({MAX_BYTES}): {key}")
                continue
            result[key] = digest_bytes(show.stdout)
    return dict(sorted(result.items())), errors


def _check_findings_bytes(raw: bytes | None, run: str, receipt_status: str) -> dict[str, Any]:
    if raw is None:
        return {
            "findings_present": False,
            "findings_run": None,
            "findings_status": None,
            "findings_status_matches": False,
            "findings_error": "missing findings.json",
        }
    try:
        data = parse_json_no_duplicates(raw)
    except (ValueError, json.JSONDecodeError) as exc:
        return {
            "findings_present": True,
            "findings_run": None,
            "findings_status": None,
            "findings_status_matches": False,
            "findings_error": str(exc),
        }
    version_ok = data.get("version") == 1 and not isinstance(data.get("version"), bool)
    run_val = data.get("run")
    status_val = data.get("status")
    run_ok = run_val == run
    status_ok = status_val in STATES and status_val == receipt_status
    err = None
    if not version_ok:
        err = f"findings version != 1 ({data.get('version')!r})"
    elif not run_ok:
        err = f"findings run mismatch ({run_val!r} != {run!r})"
    elif status_val not in STATES:
        err = f"findings status invalid ({status_val!r})"
    elif status_val != receipt_status:
        err = f"status mismatch: receipt={receipt_status!r} vs findings={status_val!r}"
    return {
        "findings_present": True,
        "findings_run": run_val,
        "findings_status": status_val,
        "findings_status_matches": version_ok and run_ok and status_ok,
        "findings_error": err,
    }


def resolve_seal_commit(receipt_rel: str, root: Path) -> tuple[str | None, list[str]]:
    """Return (unique_seal_commit_or_None, all_added_commits) via git log --diff-filter=A."""
    proc = _git_run(["log", "--diff-filter=A", "--format=%H", "--", receipt_rel], root)
    if proc.returncode != 0:
        return None, []
    added = [c.strip() for c in proc.stdout.decode("utf-8", errors="replace").splitlines() if c.strip()]
    return (added[0] if len(added) == 1 else None), added


def _check_git_provenance(
    receipt_rel: str,
    live_record: dict[str, Any],
    base_commit: str,
    root: Path,
    *,
    target_ref: str = "HEAD",
) -> dict[str, Any]:
    exists_proc = _git_run(["cat-file", "-t", base_commit], root) if HEX40_RE.match(base_commit or "") else None
    base_exists = bool(
        exists_proc is not None
        and exists_proc.returncode == 0
        and exists_proc.stdout.decode("utf-8", errors="replace").strip() == "commit"
    )
    anc_proc = _git_run(["merge-base", "--is-ancestor", base_commit, target_ref], root) if base_exists else None
    base_reachable = bool(anc_proc is not None and anc_proc.returncode == 0)

    seal_commit, added_commits = resolve_seal_commit(receipt_rel, root)
    receipt_added_once = len(added_commits) == 1

    receipt_unchanged_since_seal = False
    subsequent_commits: list[str] = []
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
                c.strip() for c in mod_proc.stdout.decode("utf-8", errors="replace").splitlines() if c.strip()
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


def _live_tree_is_superseded(layout: dict[str, Any], run: str, root: Path, seal_commit: str | None) -> bool:
    """Detect shared-directory runs superseded by a later series (feasibility s01->s02, or s03->s04 production)."""
    if seal_commit is None:
        return False
    if layout["generation"] == "feasibility":
        findings_path = root / layout["findings_rel"]
        if not findings_path.is_file():
            return False
        try:
            live_findings = parse_json_no_duplicates(findings_path.read_bytes())
        except (OSError, ValueError, json.JSONDecodeError):
            return False
        live_run = live_findings.get("run")
        if isinstance(live_run, str) and live_run != run:
            return True
        return False
    if layout["generation"] == "s03":
        if layout["role"] not in S04_SUPERSEDED_S03_ROLES:
            return False
        if not (root / "phase2" / "s04" / "CONTRACT_S04.md").is_file():
            return False
        # Only allow s03->s04 supersession if the live s03 report dir & contract remain 100% untouched.
        rep_rel = f"phase2/s03/reports/{run}"
        live_rep, live_err = _collect_disk_inventory(root, (rep_rel,), dual_dir=True)
        tree_rep, tree_err = _collect_tree_inventory(root, seal_commit, (rep_rel,), dual_dir=True)
        if live_err or tree_err or live_rep != tree_rep:
            return False
        live_contract_path = root / layout["contract_rel"]
        c_proc = _git_run(["show", f"{seal_commit}:{layout['contract_rel']}"], root)
        if not live_contract_path.is_file() or c_proc.returncode != 0:
            return False
        if digest_bytes(live_contract_path.read_bytes()) != digest_bytes(c_proc.stdout):
            return False
        # Check whether the live production dir actually changed since seal_commit
        prod_rel = f"phase2/production/{layout['role']}"
        live_prod, _ = _collect_disk_inventory(root, (prod_rel,), dual_dir=True)
        tree_prod, _ = _collect_tree_inventory(root, seal_commit, (prod_rel,), dual_dir=True)
        return live_prod != tree_prod
    return False


def verify_single_receipt(
    run: str,
    root: Path = ROOT,
    *,
    generation: str | None = None,
    target_ref: str = "HEAD",
) -> dict[str, Any]:
    """Verify one receipt deeply, resolving historical seal commits for superseded shared dirs."""
    root = Path(root)
    layout = infer_layout(run, generation=generation)
    receipt_rel = layout["receipt_rel"]
    receipt_path = root / receipt_rel

    if not receipt_path.is_file():
        return {
            "run": run,
            "generation": layout["generation"],
            "receipt_rel": receipt_rel,
            "classification": "error",
            "live_tree_superseded": False,
            "verified_against": "missing",
            "verified_commit": None,
            "artifact_integrity_pass": False,
            "git_provenance_pass": False,
            "pass": False,
            "errors": [f"receipt missing: {receipt_rel}"],
        }

    try:
        live_record = parse_json_no_duplicates(receipt_path.read_bytes())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {
            "run": run,
            "generation": layout["generation"],
            "receipt_rel": receipt_rel,
            "classification": "error",
            "live_tree_superseded": False,
            "verified_against": "unparseable",
            "verified_commit": None,
            "artifact_integrity_pass": False,
            "git_provenance_pass": False,
            "pass": False,
            "errors": [f"invalid receipt JSON: {exc}"],
        }

    schema_errors = validate_schema(live_record, run, layout)
    git_info = _check_git_provenance(
        receipt_rel,
        live_record,
        str(live_record.get("base_commit", "")),
        root,
        target_ref=target_ref,
    )

    superseded = _live_tree_is_superseded(layout, run, root, git_info["seal_commit"])
    if superseded and git_info["seal_commit"] is not None:
        verified_against = "git_commit"
        verified_commit = git_info["seal_commit"]
        actual_files, inv_errors = _collect_tree_inventory(
            root, verified_commit, layout["artifact_rels"], dual_dir=layout["dual_dir"]
        )
        c_proc = _git_run(["show", f"{verified_commit}:{layout['contract_rel']}"], root)
        if c_proc.returncode == 0:
            actual_contract = digest_bytes(c_proc.stdout)
            contract_matches = actual_contract == live_record.get("contract")
        else:
            actual_contract = None
            contract_matches = False
        f_proc = _git_run(["show", f"{verified_commit}:{layout['findings_rel']}"], root)
        findings_raw = f_proc.stdout if f_proc.returncode == 0 else None
    else:
        verified_against = "live_tree"
        verified_commit = None
        actual_files, inv_errors = _collect_disk_inventory(
            root, layout["artifact_rels"], dual_dir=layout["dual_dir"]
        )
        contract_path = root / layout["contract_rel"]
        if contract_path.is_file():
            actual_contract = digest_bytes(contract_path.read_bytes())
            contract_matches = actual_contract == live_record.get("contract")
        else:
            actual_contract = None
            contract_matches = False
        findings_path = root / layout["findings_rel"]
        findings_raw = findings_path.read_bytes() if findings_path.is_file() else None

    receipt_files = live_record.get("files") if isinstance(live_record.get("files"), dict) else {}
    missing = sorted(set(receipt_files) - set(actual_files))
    extra = sorted(set(actual_files) - set(receipt_files))
    mismatched = sorted(
        k for k in set(receipt_files) & set(actual_files) if receipt_files[k] != actual_files[k]
    )

    findings_check = _check_findings_bytes(findings_raw, run, str(live_record.get("status", "")))

    integrity_checks = {
        "schema_valid": len(schema_errors) == 0,
        "inventory_eligible_clean": len(inv_errors) == 0,
        "run_identity_match": live_record.get("run") == run,
        "status_matches_findings": findings_check["findings_status_matches"],
        "file_set_complete": len(missing) == 0 and len(extra) == 0,
        "file_hashes_equal": len(mismatched) == 0 and len(missing) == 0 and len(extra) == 0,
        "contract_hash_matches": contract_matches,
    }
    artifact_integrity_pass = all(integrity_checks.values())

    provenance_checks = {
        "base_commit_exists": git_info["base_commit_exists"],
        "base_commit_reachable_from_ref": git_info["base_commit_reachable_from_ref"],
        "receipt_added_once": git_info["receipt_added_once"],
        "receipt_unchanged_since_seal": git_info["receipt_unchanged_since_seal"],
        "no_subsequent_receipt_modifications": git_info["no_subsequent_receipt_modifications"],
    }
    git_provenance_pass = all(provenance_checks.values())
    full_pass = artifact_integrity_pass and git_provenance_pass

    if full_pass:
        classification = "full_pass"
    elif artifact_integrity_pass and not git_provenance_pass:
        classification = "artifact_intact_provenance_gap"
    else:
        classification = "integrity_failure"

    return {
        "run": run,
        "generation": layout["generation"],
        "receipt_rel": receipt_rel,
        "status": live_record.get("status"),
        "base_commit": live_record.get("base_commit"),
        "seal_commit": git_info["seal_commit"],
        "live_tree_superseded": superseded,
        "verified_against": verified_against,
        "verified_commit": verified_commit,
        "contract_rel": layout["contract_rel"],
        "contract_actual": actual_contract,
        "files_count": len(actual_files),
        "missing": missing,
        "extra": extra,
        "mismatched": mismatched,
        "schema_errors": schema_errors,
        "inventory_errors": inv_errors,
        "findings_check": findings_check,
        "integrity_checks": integrity_checks,
        "provenance_checks": provenance_checks,
        "git_provenance": git_info,
        "artifact_integrity_pass": artifact_integrity_pass,
        "git_provenance_pass": git_provenance_pass,
        "pass": full_pass,
        "classification": classification,
    }


def discover_s03_runs(root: Path = ROOT) -> list[str]:
    """Return sorted run IDs for all sealed s03 receipts currently present."""
    receipts_dir = Path(root) / "phase2" / "s03" / "receipts"
    if not receipts_dir.is_dir():
        return []
    runs: list[str] = []
    for p in sorted(receipts_dir.glob("*-s03.json")):
        runs.append(p.stem)
    return runs


def discover_s04_runs(root: Path = ROOT) -> list[str]:
    """Return sorted run IDs for all sealed s04 receipts currently present."""
    receipts_dir = Path(root) / "phase2" / "s04" / "receipts"
    if not receipts_dir.is_dir():
        return []
    runs: list[str] = []
    for p in sorted(receipts_dir.glob("*-s04.json")):
        runs.append(p.stem)
    return runs


def check_panel_s01_attestation(root: Path = ROOT) -> dict[str, Any]:
    """Verify presence and consistency of the preserved panel-s01 provenance attestation."""
    att_path = Path(root) / ATTESTATION_REL
    if not att_path.is_file():
        return {"present": False, "valid": False, "path": ATTESTATION_REL, "error": "missing attestation file"}
    try:
        data = parse_json_no_duplicates(att_path.read_bytes())
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        return {"present": True, "valid": False, "path": ATTESTATION_REL, "error": str(exc)}
    discrepancy = data.get("discrepancy") if isinstance(data.get("discrepancy"), dict) else {}
    valid = (
        data.get("version") == 1
        and data.get("subject_run") == "panel-s01"
        and data.get("status") == "artifact_intact_provenance_gap"
        and data.get("original_receipt_modified") is False
        and isinstance(discrepancy.get("recorded_base_commit"), str)
        and bool(HEX40_RE.match(discrepancy.get("recorded_base_commit", "")))
    )
    return {
        "present": True,
        "valid": valid,
        "path": ATTESTATION_REL,
        "subject_run": data.get("subject_run"),
        "status": data.get("status"),
        "recorded_base_commit": discrepancy.get("recorded_base_commit"),
        "replacing_seal_commit": discrepancy.get("replacing_seal_commit"),
        "error": None if valid else "attestation fields invalid",
    }


def verify_all_receipts(
    root: Path = ROOT,
    *,
    target_ref: str = "HEAD",
    strict_provenance: bool = False,
    require_s03_count: int | None = None,
    require_s04_count: int | None = None,
) -> dict[str, Any]:
    """Verify all feasibility, validity s01, validity s02, s03, and present s04 receipts."""
    root = Path(root)
    s03_runs = discover_s03_runs(root)
    s04_runs = discover_s04_runs(root)
    receipts: list[dict[str, Any]] = []

    for run in FEASIBILITY_RUNS:
        receipts.append(verify_single_receipt(run, root, generation="feasibility", target_ref=target_ref))
    for run in VALIDITY_S01_RUNS:
        receipts.append(verify_single_receipt(run, root, generation="validity_s01", target_ref=target_ref))
    for run in VALIDITY_S02_RUNS:
        receipts.append(verify_single_receipt(run, root, generation="validity_s02", target_ref=target_ref))
    for run in s03_runs:
        receipts.append(verify_single_receipt(run, root, generation="s03", target_ref=target_ref))
    for run in s04_runs:
        receipts.append(verify_single_receipt(run, root, generation="s04", target_ref=target_ref))

    generations: dict[str, dict[str, int]] = {}
    for gen in ("feasibility", "validity_s01", "validity_s02", "s03", "s04"):
        subset = [r for r in receipts if r["generation"] == gen]
        generations[gen] = {
            "total": len(subset),
            "artifact_integrity_passed": sum(1 for r in subset if r["artifact_integrity_pass"]),
            "git_provenance_passed": sum(1 for r in subset if r["git_provenance_pass"]),
            "full_pass": sum(1 for r in subset if r["classification"] == "full_pass"),
            "provenance_gap": sum(1 for r in subset if r["classification"] == "artifact_intact_provenance_gap"),
            "integrity_failure": sum(1 for r in subset if r["classification"] == "integrity_failure"),
            "error": sum(1 for r in subset if r["classification"] == "error"),
            "superseded_live_tree": sum(1 for r in subset if r.get("live_tree_superseded")),
        }

    attestation = check_panel_s01_attestation(root)
    s03_count_ok = True if require_s03_count is None else len(s03_runs) == require_s03_count
    s04_count_ok = True if require_s04_count is None else len(s04_runs) == require_s04_count

    artifact_integrity_passed = sum(1 for r in receipts if r["artifact_integrity_pass"])
    git_provenance_passed = sum(1 for r in receipts if r["git_provenance_pass"])
    all_artifacts_ok = artifact_integrity_passed == len(receipts)
    all_provenance_ok = git_provenance_passed == len(receipts)
    overall_pass = (
        all_artifacts_ok
        and s03_count_ok
        and s04_count_ok
        and attestation["valid"]
        and (all_provenance_ok if strict_provenance else True)
    )

    return {
        "schema": "s03.unified_receipt_verification.v1",
        "target_ref": target_ref,
        "strict_provenance": strict_provenance,
        "require_s03_count": require_s03_count,
        "require_s04_count": require_s04_count,
        "generations": generations,
        "summary": {
            "total_receipts": len(receipts),
            "artifact_integrity_passed": artifact_integrity_passed,
            "git_provenance_passed": git_provenance_passed,
            "full_pass_count": sum(1 for r in receipts if r["classification"] == "full_pass"),
            "provenance_gap_count": sum(1 for r in receipts if r["classification"] == "artifact_intact_provenance_gap"),
            "integrity_failure_count": sum(1 for r in receipts if r["classification"] == "integrity_failure"),
            "error_count": sum(1 for r in receipts if r["classification"] == "error"),
            "provenance_gaps": [r["run"] for r in receipts if r["classification"] == "artifact_intact_provenance_gap"],
            "integrity_failures": [r["run"] for r in receipts if r["classification"] == "integrity_failure"],
            "errors": [r["run"] for r in receipts if r["classification"] == "error"],
            "superseded_live_trees": [r["run"] for r in receipts if r.get("live_tree_superseded")],
            "s03_runs_discovered": s03_runs,
            "s03_count_ok": s03_count_ok,
            "s04_runs_discovered": s04_runs,
            "s04_count_ok": s04_count_ok,
            "overall_pass": overall_pass,
        },
        "attestations": {
            "panel_s01": attestation,
        },
        "receipts": receipts,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json-out", type=Path, default=None, help="Write consolidated JSON report to PATH.")
    parser.add_argument(
        "--strict-provenance",
        action="store_true",
        help="Fail (exit 1) if any receipt has a Git provenance gap (e.g. unreachable base_commit).",
    )
    parser.add_argument(
        "--require-s03-count",
        type=int,
        default=None,
        help="Require an exact number of sealed s03 receipts (e.g. 10).",
    )
    parser.add_argument(
        "--require-s04-count",
        type=int,
        default=None,
        help="Require an exact number of sealed s04 receipts (e.g. 8).",
    )
    parser.add_argument("--root", type=Path, default=ROOT, help="Repository root path.")
    parser.add_argument("--target-ref", default="HEAD", help="Git ref for ancestry checks.")
    args = parser.parse_args(argv)

    report = verify_all_receipts(
        root=args.root,
        target_ref=args.target_ref,
        strict_provenance=args.strict_provenance,
        require_s03_count=args.require_s03_count,
        require_s04_count=args.require_s04_count,
    )
    rendered = json.dumps(report, indent=2) + "\n"
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(rendered, encoding="utf-8")
    else:
        sys.stdout.write(rendered)
    return 0 if report["summary"]["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
