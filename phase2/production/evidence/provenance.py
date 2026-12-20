"""Live execution provenance capture and strict real-mode validation (s04)."""
from __future__ import annotations

from collections.abc import Mapping
import hashlib
import importlib.metadata
import os
from pathlib import Path
import platform
import subprocess
from typing import Any

from phase2.production.evidence.accounting import is_valid_sha256_hex
from phase2.production.types import ExperimentConfig

_HEX_LOWER = frozenset("0123456789abcdef")

PLACEHOLDER_TOKENS: tuple[str, ...] = (
    "64d9a2c",
    "synthetic-manifest-v1",
    "synthetic-mock-sha256-v1",
    "placeholder",
    "mock",
    "dummy",
    "tbd",
    "unknown",
)

_TRACKED_PACKAGES: tuple[tuple[str, str], ...] = (
    ("numpy", "numpy"),
    ("scipy", "scipy"),
    ("sklearn", "scikit-learn"),
    ("torch", "torch"),
    ("pandas", "pandas"),
)

_REQUIRED_PROVENANCE_KEYS: tuple[str, ...] = (
    "execution_context",
    "git_commit",
    "git_status_porcelain",
    "working_tree_dirty",
    "production_source_sha256",
    "data_manifest_sha256",
    "gene_panel_sha256",
    "encoder_name",
    "encoder_digest",
    "config_digest",
    "dependency_versions",
    "fitted_transform_digests",
    "environment",
)


class ProvenanceValidationError(ValueError):
    """Raised when execution or config provenance fails strict validation."""


def _is_valid_git_commit_40hex(value: Any) -> bool:
    return (
        isinstance(value, str)
        and len(value) == 40
        and all(ch in _HEX_LOWER for ch in value)
    )


def _contains_placeholder(value: Any) -> str | None:
    if not isinstance(value, str):
        return None
    low = value.casefold()
    for tok in PLACEHOLDER_TOKENS:
        if tok == low or (len(tok) >= 7 and tok in low):
            return tok
    return None


def _file_sha256_normalized(path: Path) -> str:
    data = path.read_bytes().replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def _git_output(repo_root: Path, args: list[str]) -> str:
    return subprocess.check_output(
        ["git", *args],
        cwd=repo_root,
        text=True,
        stderr=subprocess.DEVNULL,
    ).strip()


def compute_production_source_digest(repo_root: str | Path) -> str:
    """Compute a deterministic SHA-256 digest over all ``*.py`` files in ``phase2/production/``."""
    prod_dir = Path(repo_root) / "phase2" / "production"
    if not prod_dir.is_dir():
        raise FileNotFoundError(f"missing production directory: {prod_dir}")
    h = hashlib.sha256()
    for p in sorted(prod_dir.rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        rel = p.relative_to(prod_dir).as_posix()
        digest = _file_sha256_normalized(p)
        h.update(f"{rel}:{digest}\n".encode("utf-8"))
    return h.hexdigest()


def _collect_dependency_versions() -> dict[str, str]:
    versions: dict[str, str] = {"python": platform.python_version()}
    for key, dist_name in _TRACKED_PACKAGES:
        try:
            versions[key] = importlib.metadata.version(dist_name)
        except importlib.metadata.PackageNotFoundError:
            versions[key] = "not_installed"
    return versions


def _dirty_production_file_digests(repo_root: Path, porcelain_lines: list[str]) -> dict[str, str]:
    digests: dict[str, str] = {}
    for line in porcelain_lines:
        if len(line) < 4:
            continue
        rel = line[3:].strip().replace("\\", "/")
        if " -> " in rel:
            rel = rel.split(" -> ", 1)[1].strip()
        if not rel.startswith("phase2/production/"):
            continue
        fp = repo_root / rel
        if fp.is_file():
            digests[rel] = _file_sha256_normalized(fp)
    return dict(sorted(digests.items()))


def capture_execution_provenance(
    repo_root: str | Path,
    *,
    execution_context: str = "synthetic",
    data_manifest_sha256: str,
    gene_panel_sha256: str,
    encoder_name: str,
    encoder_digest: str,
    config_digest: str,
    fitted_transform_digests: Mapping[str, str] | None = None,
    extra_metadata: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Capture live Git, source-tree, dependency, digest, and hardware execution provenance."""
    if execution_context not in ("synthetic", "real"):
        raise ValueError(f"execution_context must be 'synthetic' or 'real', got {execution_context!r}")

    root = Path(repo_root)
    git_commit = _git_output(root, ["rev-parse", "HEAD"])
    porcelain_raw = _git_output(root, ["status", "--porcelain"])
    porcelain_lines = [ln for ln in porcelain_raw.splitlines() if ln.strip()]
    working_tree_dirty = bool(porcelain_lines)
    uncommitted_digests = _dirty_production_file_digests(root, porcelain_lines)
    source_digest = compute_production_source_digest(root)

    device = "cpu"
    env = {
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count() or 1,
        "device": device,
    }

    provenance: dict[str, Any] = {
        "execution_context": execution_context,
        "git_commit": git_commit,
        "git_status_porcelain": porcelain_lines,
        "working_tree_dirty": working_tree_dirty,
        "uncommitted_production_file_digests": uncommitted_digests,
        "production_source_sha256": source_digest,
        "data_manifest_sha256": data_manifest_sha256,
        "gene_panel_sha256": gene_panel_sha256,
        "encoder_name": encoder_name,
        "encoder_digest": encoder_digest,
        "config_digest": config_digest,
        "dependency_versions": _collect_dependency_versions(),
        "fitted_transform_digests": dict(sorted((fitted_transform_digests or {}).items())),
        "environment": env,
    }
    if extra_metadata is not None:
        provenance["extra_metadata"] = dict(extra_metadata)
    return provenance


def validate_execution_provenance(
    provenance: Mapping[str, Any],
    *,
    repo_root: str | Path | None = None,
    execution_context: str = "real",
    expected_config_digest: str | None = None,
    strict: bool = True,
) -> dict[str, Any]:
    """Validate an execution provenance record against schema, placeholder, and Git invariants."""
    if execution_context not in ("synthetic", "real"):
        raise ValueError(f"execution_context must be 'synthetic' or 'real', got {execution_context!r}")

    errors: list[str] = []
    warnings: list[str] = []

    if not isinstance(provenance, Mapping):
        errors.append("provenance must be a mapping")
        result = {"valid": False, "errors": errors, "warnings": warnings, "execution_context": execution_context}
        if strict:
            raise ProvenanceValidationError("; ".join(errors))
        return result

    for key in _REQUIRED_PROVENANCE_KEYS:
        if key not in provenance:
            errors.append(f"missing required provenance field: {key}")

    prov_ctx = provenance.get("execution_context")
    if prov_ctx not in ("synthetic", "real"):
        errors.append(f"invalid execution_context: {prov_ctx!r}")
    elif execution_context == "real" and prov_ctx != "real":
        errors.append(f"expected real execution_context, got {prov_ctx!r}")

    # Check placeholder tokens in real mode
    if execution_context == "real":
        for field_name in (
            "git_commit",
            "production_source_sha256",
            "data_manifest_sha256",
            "gene_panel_sha256",
            "encoder_name",
            "encoder_digest",
            "config_digest",
        ):
            val = provenance.get(field_name)
            tok = _contains_placeholder(val)
            if tok is not None:
                errors.append(f"placeholder token {tok!r} rejected in {field_name} for real mode")

    git_commit = provenance.get("git_commit")
    if execution_context == "real":
        if not _is_valid_git_commit_40hex(git_commit):
            errors.append(f"git_commit must be a 40-hex SHA-1 in real mode, got {git_commit!r}")
    elif not isinstance(git_commit, str) or not git_commit.strip():
        errors.append("git_commit must be a non-empty string")

    if repo_root is not None and isinstance(git_commit, str) and git_commit:
        try:
            live_head = _git_output(Path(repo_root), ["rev-parse", "HEAD"])
            if git_commit != live_head:
                errors.append(f"stale git_commit {git_commit!r} does not match live HEAD {live_head!r}")
        except (OSError, subprocess.CalledProcessError) as exc:
            errors.append(f"unable to read live git HEAD: {exc}")

    # Validate SHA-256 digest formats in real mode
    for digest_field in (
        "production_source_sha256",
        "data_manifest_sha256",
        "gene_panel_sha256",
        "encoder_digest",
        "config_digest",
    ):
        val = provenance.get(digest_field)
        if execution_context == "real":
            if not is_valid_sha256_hex(val):
                errors.append(f"{digest_field} must be a 64-lowercase-hex SHA-256 in real mode, got {val!r}")
        elif not isinstance(val, str) or not val.strip():
            errors.append(f"{digest_field} must be a non-empty string")

    if expected_config_digest is not None:
        if provenance.get("config_digest") != expected_config_digest:
            errors.append(
                f"config_digest {provenance.get('config_digest')!r} != expected {expected_config_digest!r}"
            )

    dep_versions = provenance.get("dependency_versions")
    if not isinstance(dep_versions, Mapping) or not dep_versions:
        errors.append("dependency_versions must be a non-empty mapping")
    else:
        py_ver = dep_versions.get("python")
        if not isinstance(py_ver, str) or not py_ver.strip():
            errors.append("dependency_versions.python must be non-empty")

    ft_digests = provenance.get("fitted_transform_digests")
    if not isinstance(ft_digests, Mapping):
        errors.append("fitted_transform_digests must be a mapping")
    elif execution_context == "real":
        for k, v in ft_digests.items():
            if not is_valid_sha256_hex(v):
                errors.append(f"fitted_transform_digests[{k!r}] must be 64-hex SHA-256, got {v!r}")

    env = provenance.get("environment")
    if not isinstance(env, Mapping) or not env:
        errors.append("environment must be a non-empty mapping")

    if provenance.get("working_tree_dirty") is True:
        warnings.append("working_tree_dirty=True")

    result = {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "execution_context": execution_context,
    }
    if strict and errors:
        raise ProvenanceValidationError("; ".join(errors))
    return result


def validate_config_provenance(
    config: ExperimentConfig,
    *,
    repo_root: str | Path | None = None,
    execution_context: str = "real",
    strict: bool = True,
) -> dict[str, Any]:
    """Validate provenance fields attached to an ``ExperimentConfig`` instance."""
    if execution_context not in ("synthetic", "real"):
        raise ValueError(f"execution_context must be 'synthetic' or 'real', got {execution_context!r}")

    errors: list[str] = []
    warnings: list[str] = []

    if execution_context == "real":
        for field_name in (
            "code_commit",
            "data_manifest_sha256",
            "gene_panel_sha256",
            "encoder_name",
            "encoder_digest",
        ):
            val = getattr(config, field_name)
            tok = _contains_placeholder(val)
            if tok is not None:
                errors.append(f"placeholder token {tok!r} rejected in config.{field_name} for real mode")

        if not _is_valid_git_commit_40hex(config.code_commit):
            errors.append(
                f"config.code_commit must be a 40-hex SHA-1 in real mode, got {config.code_commit!r}"
            )
        for digest_field in ("data_manifest_sha256", "gene_panel_sha256", "encoder_digest"):
            val = getattr(config, digest_field)
            if not is_valid_sha256_hex(val):
                errors.append(
                    f"config.{digest_field} must be a 64-lowercase-hex SHA-256 in real mode, got {val!r}"
                )

    if repo_root is not None and config.code_commit:
        try:
            live_head = _git_output(Path(repo_root), ["rev-parse", "HEAD"])
            if config.code_commit != live_head:
                errors.append(
                    f"config.code_commit {config.code_commit!r} does not match live HEAD {live_head!r}"
                )
        except (OSError, subprocess.CalledProcessError) as exc:
            errors.append(f"unable to read live git HEAD: {exc}")

    result = {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "execution_context": execution_context,
    }
    if strict and errors:
        raise ProvenanceValidationError("; ".join(errors))
    return result
