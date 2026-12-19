"""Persistent evaluation integrity controller with hash-chained audit logs,
atomic write/recovery, concurrency locking, manifest completeness gates,
and execution-provenance Stage 4 sealing (Phase 2 s03).
"""
from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import secrets
import tempfile
from typing import Any

import numpy as np

from phase2.production.types import (
    EXPOSURE_OPERATIONS,
    ExperimentConfig,
    OutcomeAccessGuardProtocol,
    PairedCohortData,
    SEALED_EVALUATION_CLASSIFICATION,
    SPLIT_SCHEMES,
    canonical_json,
    sha256_hex,
    sha256_json,
    validate_nonempty_token,
)

STAGES = (
    "stage_0_uninitialized",
    "stage_1_sealed_pair_selected",
    "stage_2_development",
    "stage_3_spec_frozen",
    "stage_4_in_progress",
    "stage_4_sealed_evaluated_once",
    "stage_5_option_b_sensitivity",
)

STATE_FILENAME = "state.json"
BACKUP_FILENAME = "state.json.bak"
JOURNAL_FILENAME = "state.json.journal"
AUDIT_LOG_FILENAME = "audit_log.jsonl"
LOCK_FILENAME = "controller.lock"
GENESIS_HASH = "0" * 64
SCHEMA_VERSION = "schedule.s03.v1"

DEV_PURPOSES = frozenset(
    {
        "development",
        "training",
        "evaluation",
        "preprocessing",
        "option_b_execution",
        *EXPOSURE_OPERATIONS,
    }
)
SEALED_PURPOSE = "stage_4_sealed_final_check"
POST_STAGE4_INVALIDATION_LABEL = "post_sealed_exploratory_invalidates_holdout"


class EvaluationIntegrityError(ValueError):
    """Raised when an evaluation schedule, manifest, provenance, or persistence invariant fails."""


class ConcurrencyLockError(EvaluationIntegrityError):
    """Raised when another active lock holder prevents safe evaluation state mutation."""


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def file_sha256(path: str | Path) -> str:
    """Compute SHA-256 hex digest of an on-disk file in streaming chunks."""
    p = Path(path)
    if not p.is_file():
        raise EvaluationIntegrityError(f"artifact file does not exist: {p}")
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _atomic_write_bytes(target: Path, data: bytes) -> None:
    """Write bytes atomically to target via temp file in same directory + fsync + os.replace."""
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=target.parent, prefix=f".{target.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, target)
    except Exception:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def _atomic_write_json(target: Path, payload: Mapping[str, Any]) -> None:
    raw = (canonical_json(dict(payload)) + "\n").encode("utf-8")
    _atomic_write_bytes(target, raw)


def _pid_is_alive(pid: int) -> bool:
    """Best-effort check whether a PID appears alive without sending terminating signals."""
    if not isinstance(pid, int) or pid <= 0:
        return False
    if os.name == "nt":
        try:
            import ctypes

            kernel32 = ctypes.windll.kernel32  # type: ignore[attr-defined]
            # PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
            handle = kernel32.OpenProcess(0x1000, False, pid)
            if not handle:
                return False
            try:
                exit_code = ctypes.c_ulong()
                # STILL_ACTIVE = 259
                ok = kernel32.GetExitCodeProcess(handle, ctypes.byref(exit_code))
                if not ok:
                    return True
                return exit_code.value == 259
            finally:
                kernel32.CloseHandle(handle)
        except Exception:
            return True
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def _array_sha256(arr: np.ndarray) -> str:
    """Compute a deterministic SHA-256 digest over array dtype, shape, and C-order bytes."""
    c_arr = np.ascontiguousarray(arr)
    h = hashlib.sha256()
    h.update(str(c_arr.dtype).encode("utf-8"))
    h.update(b"|")
    h.update(str(c_arr.shape).encode("utf-8"))
    h.update(b"|")
    h.update(c_arr.tobytes())
    return h.hexdigest()


@dataclass(frozen=True)
class EvaluationManifest:
    """Declared completeness contract for all required development runs."""

    split_scheme: str
    fold_ids: tuple[str, ...]
    budgets: tuple[int, ...]
    draw_indices: tuple[int, ...]
    methods: tuple[str, ...]
    seeds: tuple[int, ...]
    expected_dev_donors: tuple[str, ...]
    manifest_version: str = "s03.manifest.v1"

    def __post_init__(self) -> None:
        if self.split_scheme not in SPLIT_SCHEMES:
            raise EvaluationIntegrityError(f"split_scheme must be one of {SPLIT_SCHEMES}")
        for name, seq in (
            ("fold_ids", self.fold_ids),
            ("methods", self.methods),
            ("expected_dev_donors", self.expected_dev_donors),
        ):
            if not seq:
                raise EvaluationIntegrityError(f"{name} must be non-empty")
            cleaned = tuple(validate_nonempty_token(v, name) for v in seq)
            if len(set(cleaned)) != len(cleaned):
                raise EvaluationIntegrityError(f"{name} contains duplicates")
            object.__setattr__(self, name, tuple(sorted(cleaned)))
        for name, seq in (
            ("budgets", self.budgets),
            ("draw_indices", self.draw_indices),
            ("seeds", self.seeds),
        ):
            if not seq:
                raise EvaluationIntegrityError(f"{name} must be non-empty")
            vals = tuple(int(v) for v in seq)
            if any(isinstance(v, bool) or not isinstance(v, int) for v in seq):
                raise EvaluationIntegrityError(f"{name} must contain integers")
            if len(set(vals)) != len(vals):
                raise EvaluationIntegrityError(f"{name} contains duplicates")
            object.__setattr__(self, name, tuple(sorted(vals)))

    @staticmethod
    def make_run_key(fold_id: str, budget: int, draw_index: int, method: str, seed: int) -> str:
        return f"{fold_id}|b{budget}|d{draw_index}|{method}|s{seed}"

    def expected_run_keys(self) -> tuple[str, ...]:
        keys: list[str] = []
        for fold_id in self.fold_ids:
            for budget in self.budgets:
                for draw_index in self.draw_indices:
                    for method in self.methods:
                        for seed in self.seeds:
                            keys.append(self.make_run_key(fold_id, budget, draw_index, method, seed))
        return tuple(sorted(keys))

    def to_dict(self) -> dict[str, Any]:
        return {
            "manifest_version": self.manifest_version,
            "split_scheme": self.split_scheme,
            "fold_ids": list(self.fold_ids),
            "budgets": list(self.budgets),
            "draw_indices": list(self.draw_indices),
            "methods": list(self.methods),
            "seeds": list(self.seeds),
            "expected_dev_donors": list(self.expected_dev_donors),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> EvaluationManifest:
        return cls(
            split_scheme=str(data["split_scheme"]),
            fold_ids=tuple(data["fold_ids"]),
            budgets=tuple(int(x) for x in data["budgets"]),
            draw_indices=tuple(int(x) for x in data["draw_indices"]),
            methods=tuple(data["methods"]),
            seeds=tuple(int(x) for x in data["seeds"]),
            expected_dev_donors=tuple(data["expected_dev_donors"]),
            manifest_version=str(data.get("manifest_version", "s03.manifest.v1")),
        )

    def digest(self) -> str:
        return sha256_json(self.to_dict())


@dataclass(frozen=True)
class CompletedRunArtifact:
    """Verified completed development run artifact with on-disk SHA-256 provenance."""

    run_key: str
    fold_id: str
    budget: int
    draw_index: int
    method: str
    seed: int
    train_donors: tuple[str, ...]
    eval_donors: tuple[str, ...]
    artifact_path: str
    artifact_sha256: str
    config_digest: str

    def __post_init__(self) -> None:
        validate_nonempty_token(self.run_key, "run_key")
        validate_nonempty_token(self.fold_id, "fold_id")
        validate_nonempty_token(self.method, "method")
        validate_nonempty_token(self.artifact_path, "artifact_path")
        validate_nonempty_token(self.artifact_sha256, "artifact_sha256")
        validate_nonempty_token(self.config_digest, "config_digest")
        if isinstance(self.budget, bool) or not isinstance(self.budget, int) or self.budget <= 0:
            raise EvaluationIntegrityError("budget must be a positive integer")
        if isinstance(self.draw_index, bool) or not isinstance(self.draw_index, int) or self.draw_index < 0:
            raise EvaluationIntegrityError("draw_index must be a nonnegative integer")
        if isinstance(self.seed, bool) or not isinstance(self.seed, int) or self.seed < 0:
            raise EvaluationIntegrityError("seed must be a nonnegative integer")
        train = tuple(sorted(validate_nonempty_token(d, "train_donor") for d in self.train_donors))
        ev = tuple(sorted(validate_nonempty_token(d, "eval_donor") for d in self.eval_donors))
        if not train or not ev:
            raise EvaluationIntegrityError("train_donors and eval_donors must be non-empty")
        if set(train) & set(ev):
            raise EvaluationIntegrityError(
                f"train_donors and eval_donors overlap: {sorted(set(train) & set(ev))}"
            )
        expected_key = EvaluationManifest.make_run_key(
            self.fold_id, self.budget, self.draw_index, self.method, self.seed
        )
        if self.run_key != expected_key:
            raise EvaluationIntegrityError(
                f"run_key {self.run_key!r} does not match expected canonical key {expected_key!r}"
            )
        object.__setattr__(self, "train_donors", train)
        object.__setattr__(self, "eval_donors", ev)

    def to_dict(self) -> dict[str, Any]:
        raw = asdict(self)
        raw["train_donors"] = list(self.train_donors)
        raw["eval_donors"] = list(self.eval_donors)
        return raw

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> CompletedRunArtifact:
        return cls(
            run_key=str(data["run_key"]),
            fold_id=str(data["fold_id"]),
            budget=int(data["budget"]),
            draw_index=int(data["draw_index"]),
            method=str(data["method"]),
            seed=int(data["seed"]),
            train_donors=tuple(data["train_donors"]),
            eval_donors=tuple(data["eval_donors"]),
            artifact_path=str(data["artifact_path"]),
            artifact_sha256=str(data["artifact_sha256"]),
            config_digest=str(data["config_digest"]),
        )


def _empty_state(
    *,
    split_scheme: str,
    ipf_donors: Sequence[str],
    ctrl_donors: Sequence[str],
) -> dict[str, Any]:
    return {
        "schema_version": SCHEMA_VERSION,
        "split_scheme": split_scheme,
        "ipf_donors": sorted(ipf_donors),
        "ctrl_donors": sorted(ctrl_donors),
        "stage_index": 0,
        "stage_name": STAGES[0],
        "sealed_pair": None,
        "manifest": None,
        "manifest_digest": None,
        "completed_runs": {},
        "dev_donors_used": [],
        "frozen_config": None,
        "frozen_config_digest": None,
        "sealed_consumed": False,
        "stage_4_status": "not_started",
        "stage_4_result": None,
        "stage_4_execution_provenance": None,
        "active_execution_token_hash": None,
        "option_b_runs": [],
        "post_stage4_selections": [],
        "holdout_invalidated": False,
    }


def _wrap_state(state: Mapping[str, Any]) -> dict[str, Any]:
    payload = dict(state)
    payload_digest = sha256_json(payload)
    return {"schema_version": SCHEMA_VERSION, "state_sha256": payload_digest, "state": payload}


def _unwrap_state(wrapped: Any) -> dict[str, Any]:
    if not isinstance(wrapped, dict):
        raise EvaluationIntegrityError("persisted state envelope must be a JSON object")
    if wrapped.get("schema_version") != SCHEMA_VERSION:
        raise EvaluationIntegrityError(f"unsupported state schema_version: {wrapped.get('schema_version')!r}")
    inner = wrapped.get("state")
    expected = wrapped.get("state_sha256")
    if not isinstance(inner, dict) or not isinstance(expected, str):
        raise EvaluationIntegrityError("persisted state envelope missing state or state_sha256")
    actual = sha256_json(inner)
    if actual != expected:
        raise EvaluationIntegrityError(
            f"persisted state integrity check failed: expected {expected}, got {actual}"
        )
    return inner


class PersistentEvaluationController:
    """Disk-backed evaluation lifecycle controller enforcing Option A & Option B integrity."""

    def __init__(
        self,
        state_dir: str | Path,
        *,
        ipf_donors: Sequence[str] | None = None,
        ctrl_donors: Sequence[str] | None = None,
        split_scheme: str | None = None,
    ) -> None:
        self.state_dir = Path(state_dir)
        self.state_dir.mkdir(parents=True, exist_ok=True)
        self.state_path = self.state_dir / STATE_FILENAME
        self.backup_path = self.state_dir / BACKUP_FILENAME
        self.journal_path = self.state_dir / JOURNAL_FILENAME
        self.audit_log_path = self.state_dir / AUDIT_LOG_FILENAME
        self.lock_path = self.state_dir / LOCK_FILENAME

        self._lock_token: str | None = None
        self._lock_depth = 0
        self._ephemeral_execution_token: str | None = None
        self._ephemeral_token_consumed = False
        self.recovered_from: str | None = None

        has_any_state = (
            self.state_path.exists()
            or self.backup_path.exists()
            or self.journal_path.exists()
        )
        if has_any_state:
            self._state = self._load_and_recover_state()
            if split_scheme is not None and self._state["split_scheme"] != split_scheme:
                raise EvaluationIntegrityError(
                    f"persisted split_scheme {self._state['split_scheme']!r} != requested {split_scheme!r}"
                )
            if ipf_donors is not None and sorted(ipf_donors) != self._state["ipf_donors"]:
                raise EvaluationIntegrityError("persisted ipf_donors do not match caller argument")
            if ctrl_donors is not None and sorted(ctrl_donors) != self._state["ctrl_donors"]:
                raise EvaluationIntegrityError("persisted ctrl_donors do not match caller argument")
            self.verify_audit_log()
        else:
            if ipf_donors is None or ctrl_donors is None or split_scheme is None:
                raise EvaluationIntegrityError(
                    "new PersistentEvaluationController requires ipf_donors, ctrl_donors, and split_scheme"
                )
            if split_scheme not in SPLIT_SCHEMES:
                raise EvaluationIntegrityError(f"split_scheme must be one of {SPLIT_SCHEMES}")
            ipf_s = tuple(sorted(validate_nonempty_token(d, "ipf_donor") for d in ipf_donors))
            ctrl_s = tuple(sorted(validate_nonempty_token(d, "ctrl_donor") for d in ctrl_donors))
            if len(set(ipf_s)) != len(ipf_s) or len(set(ctrl_s)) != len(ctrl_s):
                raise EvaluationIntegrityError("duplicate donors in cohort definition")
            if set(ipf_s) & set(ctrl_s):
                raise EvaluationIntegrityError(
                    f"donors appear in both groups: {sorted(set(ipf_s) & set(ctrl_s))}"
                )
            min_per_group = 5 if split_scheme == "option_a" else 4
            if len(ipf_s) < min_per_group or len(ctrl_s) < min_per_group:
                raise EvaluationIntegrityError(
                    f"{split_scheme} requires at least {min_per_group} IPF and {min_per_group} Control donors"
                )
            self._state = _empty_state(
                split_scheme=split_scheme, ipf_donors=ipf_s, ctrl_donors=ctrl_s
            )
            with self.lock():
                self._persist_state(self._state)
                self._append_audit("controller_initialized", split_scheme=split_scheme)

    # ------------------------------------------------------------------
    # Lock management
    # ------------------------------------------------------------------
    def acquire_lock(self) -> str:
        """Acquire exclusive lockfile using atomic O_CREAT | O_EXCL."""
        if self._lock_depth > 0 and self._lock_token is not None:
            self._lock_depth += 1
            return self._lock_token
        token = secrets.token_hex(16)
        payload = {
            "pid": os.getpid(),
            "token": token,
            "acquired_utc": _utc_now(),
        }
        raw = (canonical_json(payload) + "\n").encode("utf-8")
        try:
            fd = os.open(str(self.lock_path), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError as exc:
            info = self.inspect_lock()
            raise ConcurrencyLockError(
                f"controller lock already held at {self.lock_path}: {info}"
            ) from exc
        try:
            os.write(fd, raw)
            os.fsync(fd)
        finally:
            os.close(fd)
        self._lock_token = token
        self._lock_depth = 1
        return token

    def release_lock(self) -> None:
        """Release exclusive lockfile if owned by this controller instance."""
        if self._lock_depth <= 0:
            return
        self._lock_depth -= 1
        if self._lock_depth > 0:
            return
        token = self._lock_token
        self._lock_token = None
        if self.lock_path.exists():
            info = self.inspect_lock()
            if info is not None and info.get("token") == token:
                self.lock_path.unlink(missing_ok=True)

    @contextmanager
    def lock(self) -> Iterator[str]:
        token = self.acquire_lock()
        try:
            yield token
        finally:
            self.release_lock()

    def inspect_lock(self) -> dict[str, Any] | None:
        """Inspect current lockfile metadata and whether its PID appears alive."""
        if not self.lock_path.exists():
            return None
        try:
            data = json.loads(self.lock_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            return {"malformed": True, "pid": None, "pid_alive": False, "path": str(self.lock_path)}
        pid = data.get("pid")
        alive = _pid_is_alive(pid) if isinstance(pid, int) else False
        return {**data, "pid_alive": alive, "malformed": False, "path": str(self.lock_path)}

    def recover_stale_lock(self, *, force: bool = False, reason: str = "") -> dict[str, Any]:
        """Remove a lockfile only if its PID is no longer alive or force=True is passed."""
        info = self.inspect_lock()
        if info is None:
            return {"recovered": False, "reason": "no_lock_present"}
        if info.get("pid_alive") and not force:
            raise ConcurrencyLockError(
                f"cannot recover lock held by live PID {info.get('pid')} without force=True"
            )
        if not reason.strip():
            raise EvaluationIntegrityError("reason is required to recover a stale lock")
        self.lock_path.unlink(missing_ok=True)
        self._append_audit("stale_lock_recovered", lock_info=info, force=force, reason=reason)
        return {"recovered": True, "previous_lock": info, "force": force, "reason": reason}

    # ------------------------------------------------------------------
    # Persistence, recovery, and hash-chained audit log
    # ------------------------------------------------------------------
    def _try_load_wrapped(self, path: Path) -> dict[str, Any] | None:
        if not path.is_file():
            return None
        try:
            raw = path.read_text(encoding="utf-8")
            if not raw.strip():
                return None
            return _unwrap_state(json.loads(raw))
        except (OSError, json.JSONDecodeError, EvaluationIntegrityError):
            return None

    def _load_and_recover_state(self) -> dict[str, Any]:
        state = self._try_load_wrapped(self.state_path)
        if state is not None:
            return state
        # Attempt recovery from write-ahead journal first, then backup snapshot.
        for label, candidate in (("journal", self.journal_path), ("backup", self.backup_path)):
            recovered = self._try_load_wrapped(candidate)
            if recovered is not None:
                self.recovered_from = label
                wrapped = _wrap_state(recovered)
                _atomic_write_json(self.state_path, wrapped)
                return recovered
        raise EvaluationIntegrityError(
            f"unable to load or recover controller state from {self.state_dir}: "
            "state.json, journal, and backup are missing or corrupted"
        )

    def _persist_state(self, state: Mapping[str, Any]) -> None:
        wrapped = _wrap_state(state)
        # 1. Write-ahead journal of intended next state.
        _atomic_write_json(self.journal_path, wrapped)
        # 2. Preserve prior valid state.json as backup.
        if self.state_path.is_file():
            try:
                old_raw = self.state_path.read_bytes()
                _atomic_write_bytes(self.backup_path, old_raw)
            except OSError:
                pass
        # 3. Atomically replace state.json.
        _atomic_write_json(self.state_path, wrapped)
        # 4. Clear completed journal.
        self.journal_path.unlink(missing_ok=True)
        # 5. Keep backup synced with latest valid snapshot for recovery if state.json is truncated later.
        _atomic_write_json(self.backup_path, wrapped)
        self._state = dict(state)

    def _last_audit_entry(self) -> tuple[int, str]:
        if not self.audit_log_path.is_file():
            return 0, GENESIS_HASH
        lines = [ln for ln in self.audit_log_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if not lines:
            return 0, GENESIS_HASH
        last = json.loads(lines[-1])
        return int(last["seq"]), str(last["hash"])

    def _append_audit(self, event: str, **payload: Any) -> dict[str, Any]:
        seq, prev_hash = self._last_audit_entry()
        entry_body = {
            "seq": seq + 1,
            "prev_hash": prev_hash,
            "utc": _utc_now(),
            "stage": self._state["stage_name"],
            "event": event,
            "payload": payload,
        }
        entry_hash = sha256_json(entry_body)
        entry = {**entry_body, "hash": entry_hash}
        existing = self.audit_log_path.read_bytes() if self.audit_log_path.is_file() else b""
        line = (canonical_json(entry) + "\n").encode("utf-8")
        _atomic_write_bytes(self.audit_log_path, existing + line)
        return entry

    def verify_audit_log(self) -> list[dict[str, Any]]:
        """Verify integrity of the entire append-only hash-chained audit log."""
        if not self.audit_log_path.is_file():
            return []
        entries: list[dict[str, Any]] = []
        expected_prev = GENESIS_HASH
        expected_seq = 1
        for line_no, raw in enumerate(
            self.audit_log_path.read_text(encoding="utf-8").splitlines(), start=1
        ):
            if not raw.strip():
                continue
            try:
                entry = json.loads(raw)
            except json.JSONDecodeError as exc:
                raise EvaluationIntegrityError(
                    f"malformed audit log JSON on line {line_no}"
                ) from exc
            if not isinstance(entry, dict) or "hash" not in entry or "prev_hash" not in entry:
                raise EvaluationIntegrityError(f"malformed audit log entry on line {line_no}")
            if entry.get("seq") != expected_seq:
                raise EvaluationIntegrityError(
                    f"audit log sequence mismatch on line {line_no}: expected {expected_seq}, got {entry.get('seq')}"
                )
            if entry.get("prev_hash") != expected_prev:
                raise EvaluationIntegrityError(
                    f"audit log hash chain broken on line {line_no}"
                )
            claimed_hash = entry["hash"]
            body = {k: v for k, v in entry.items() if k != "hash"}
            computed = sha256_json(body)
            if claimed_hash != computed:
                raise EvaluationIntegrityError(
                    f"audit log entry tampered on line {line_no}: hash mismatch"
                )
            expected_prev = claimed_hash
            expected_seq += 1
            entries.append(entry)
        return entries

    def export_audit_log(self) -> list[dict[str, Any]]:
        return self.verify_audit_log()

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------
    @property
    def split_scheme(self) -> str:
        return str(self._state["split_scheme"])

    @property
    def ipf_donors(self) -> tuple[str, ...]:
        return tuple(self._state["ipf_donors"])

    @property
    def ctrl_donors(self) -> tuple[str, ...]:
        return tuple(self._state["ctrl_donors"])

    @property
    def all_donors(self) -> tuple[str, ...]:
        return tuple(sorted(self.ipf_donors + self.ctrl_donors))

    @property
    def stage_index(self) -> int:
        return int(self._state["stage_index"])

    @property
    def stage_name(self) -> str:
        return str(self._state["stage_name"])

    @property
    def sealed_pair(self) -> tuple[str, str] | None:
        sp = self._state.get("sealed_pair")
        return (str(sp[0]), str(sp[1])) if sp is not None else None

    @property
    def dev_pool(self) -> tuple[tuple[str, ...], tuple[str, ...]]:
        if self.split_scheme == "option_b":
            return self.ipf_donors, self.ctrl_donors
        sp = self.sealed_pair
        if sp is None:
            raise EvaluationIntegrityError("Stage 1 must seal 1 IPF + 1 Control donor first")
        return (
            tuple(d for d in self.ipf_donors if d != sp[0]),
            tuple(d for d in self.ctrl_donors if d != sp[1]),
        )

    @property
    def frozen_config_digest(self) -> str | None:
        val = self._state.get("frozen_config_digest")
        return str(val) if val is not None else None

    @property
    def sealed_consumed(self) -> bool:
        return bool(self._state.get("sealed_consumed", False))

    @property
    def stage_4_status(self) -> str:
        return str(self._state.get("stage_4_status", "not_started"))

    @property
    def stage_4_result(self) -> dict[str, Any] | None:
        res = self._state.get("stage_4_result")
        return dict(res) if res is not None else None

    @property
    def stage_4_execution_provenance(self) -> dict[str, Any] | None:
        prov = self._state.get("stage_4_execution_provenance")
        return dict(prov) if prov is not None else None

    @property
    def holdout_invalidated(self) -> bool:
        return bool(self._state.get("holdout_invalidated", False))

    @property
    def post_stage4_selections(self) -> list[dict[str, Any]]:
        return [dict(x) for x in self._state.get("post_stage4_selections", [])]

    @property
    def option_b_runs(self) -> list[dict[str, Any]]:
        return [dict(x) for x in self._state.get("option_b_runs", [])]

    def _reload_unlocked(self) -> None:
        self._state = self._load_and_recover_state()

    def _set_stage(self, state: dict[str, Any], stage_name: str) -> None:
        state["stage_name"] = stage_name
        state["stage_index"] = STAGES.index(stage_name)

    def _check_not_sealed(self, donors: Sequence[str], context: str) -> None:
        sp = self.sealed_pair
        if sp is None:
            return
        hit = sorted(set(donors) & set(sp))
        if hit:
            raise EvaluationIntegrityError(
                f"premature access to sealed donor(s) {hit} during {context}"
            )

    # ------------------------------------------------------------------
    # Stage 1: Select & Seal Pair (Option A only)
    # ------------------------------------------------------------------
    def select_and_seal_pair(
        self,
        ipf_donor: str,
        ctrl_donor: str,
        *,
        user_approved: bool,
    ) -> tuple[str, str]:
        with self.lock():
            self._reload_unlocked()
            if self.split_scheme != "option_a":
                raise EvaluationIntegrityError(
                    "select_and_seal_pair is only valid for split_scheme='option_a'"
                )
            if self.stage_name != "stage_0_uninitialized":
                raise EvaluationIntegrityError(
                    f"Stage 1 can only run once from stage_0_uninitialized (at {self.stage_name})"
                )
            if not user_approved:
                raise EvaluationIntegrityError("Stage 1 requires explicit user_approved=True")
            if ipf_donor not in self.ipf_donors:
                raise EvaluationIntegrityError("selected IPF donor not in primary IPF cohort")
            if ctrl_donor not in self.ctrl_donors:
                raise EvaluationIntegrityError("selected Control donor not in primary Control cohort")
            state = dict(self._state)
            state["sealed_pair"] = [ipf_donor, ctrl_donor]
            self._set_stage(state, "stage_1_sealed_pair_selected")
            self._persist_state(state)
            self._append_audit(
                "seal_pair",
                n_dev_ipf=len(self.ipf_donors) - 1,
                n_dev_ctrl=len(self.ctrl_donors) - 1,
                classification=SEALED_EVALUATION_CLASSIFICATION,
            )
            return (ipf_donor, ctrl_donor)

    # ------------------------------------------------------------------
    # Stage 2: Manifest & Completed Development Runs
    # ------------------------------------------------------------------
    def register_manifest(self, manifest: EvaluationManifest) -> str:
        with self.lock():
            self._reload_unlocked()
            if manifest.split_scheme != self.split_scheme:
                raise EvaluationIntegrityError(
                    f"manifest split_scheme {manifest.split_scheme!r} != controller {self.split_scheme!r}"
                )
            if self.split_scheme == "option_a" and self.stage_name != "stage_1_sealed_pair_selected":
                raise EvaluationIntegrityError(
                    f"option_a manifest must be registered at stage_1_sealed_pair_selected (at {self.stage_name})"
                )
            if self.split_scheme == "option_b" and self.stage_name != "stage_0_uninitialized":
                raise EvaluationIntegrityError(
                    f"option_b manifest must be registered at stage_0_uninitialized (at {self.stage_name})"
                )
            if self._state.get("manifest") is not None:
                raise EvaluationIntegrityError("evaluation manifest is already registered")
            dev_i, dev_c = self.dev_pool
            expected_pool = set(dev_i) | set(dev_c)
            if set(manifest.expected_dev_donors) != expected_pool:
                raise EvaluationIntegrityError(
                    "manifest expected_dev_donors must exactly match controller dev_pool"
                )
            self._check_not_sealed(manifest.expected_dev_donors, "register_manifest")
            digest = manifest.digest()
            state = dict(self._state)
            state["manifest"] = manifest.to_dict()
            state["manifest_digest"] = digest
            self._persist_state(state)
            self._append_audit(
                "register_manifest",
                manifest_digest=digest,
                expected_run_count=len(manifest.expected_run_keys()),
                expected_dev_donor_count=len(expected_pool),
            )
            return digest

    def register_completed_run(self, artifact: CompletedRunArtifact) -> dict[str, Any]:
        with self.lock():
            self._reload_unlocked()
            allowed_stages = (
                ("stage_1_sealed_pair_selected", "stage_2_development")
                if self.split_scheme == "option_a"
                else ("stage_0_uninitialized", "stage_2_development")
            )
            if self.stage_name not in allowed_stages:
                raise EvaluationIntegrityError(
                    f"cannot register development run in {self.stage_name}"
                )
            if self._state.get("manifest") is None:
                raise EvaluationIntegrityError("register_manifest must be called before registering runs")
            manifest = EvaluationManifest.from_dict(self._state["manifest"])
            expected_keys = set(manifest.expected_run_keys())
            if artifact.run_key not in expected_keys:
                raise EvaluationIntegrityError(
                    f"unknown run_key {artifact.run_key!r} not declared in manifest"
                )
            completed = dict(self._state.get("completed_runs", {}))
            if artifact.run_key in completed:
                raise EvaluationIntegrityError(f"duplicate run_key {artifact.run_key!r}")

            all_run_donors = set(artifact.train_donors) | set(artifact.eval_donors)
            self._check_not_sealed(sorted(all_run_donors), f"run {artifact.run_key}")
            unknown = sorted(all_run_donors - set(manifest.expected_dev_donors))
            if unknown:
                raise EvaluationIntegrityError(
                    f"run {artifact.run_key!r} references unexpected donor(s): {unknown}"
                )

            actual_sha = file_sha256(artifact.artifact_path)
            if actual_sha != artifact.artifact_sha256:
                raise EvaluationIntegrityError(
                    f"artifact SHA-256 mismatch for {artifact.run_key!r}: "
                    f"expected {artifact.artifact_sha256}, got {actual_sha}"
                )

            completed[artifact.run_key] = artifact.to_dict()
            used = sorted(set(self._state.get("dev_donors_used", [])) | all_run_donors)
            state = dict(self._state)
            state["completed_runs"] = completed
            state["dev_donors_used"] = used
            self._set_stage(state, "stage_2_development")
            self._persist_state(state)
            self._append_audit(
                "register_completed_run",
                run_key=artifact.run_key,
                artifact_sha256=actual_sha,
                completed_count=len(completed),
                expected_count=len(expected_keys),
            )
            return {
                "run_key": artifact.run_key,
                "completed_count": len(completed),
                "expected_count": len(expected_keys),
                "donors_used_total": len(used),
            }

    def validate_manifest_completeness(self) -> dict[str, Any]:
        """Verify all manifest runs exist, match on-disk SHA-256 digests, and cover all dev donors."""
        if self._state.get("manifest") is None:
            raise EvaluationIntegrityError("no evaluation manifest registered")
        manifest = EvaluationManifest.from_dict(self._state["manifest"])
        expected_keys = set(manifest.expected_run_keys())
        completed = self._state.get("completed_runs", {})
        completed_keys = set(completed.keys())

        missing = sorted(expected_keys - completed_keys)
        extra = sorted(completed_keys - expected_keys)
        if missing:
            raise EvaluationIntegrityError(
                f"incomplete development manifest: missing {len(missing)} run(s), e.g. {missing[:3]}"
            )
        if extra:
            raise EvaluationIntegrityError(
                f"manifest contains unexpected extra run(s): {extra[:3]}"
            )

        observed_donors: set[str] = set()
        for key in sorted(completed_keys):
            rec = CompletedRunArtifact.from_dict(completed[key])
            actual_sha = file_sha256(rec.artifact_path)
            if actual_sha != rec.artifact_sha256:
                raise EvaluationIntegrityError(
                    f"on-disk artifact tampered/mismatched for {key!r}: "
                    f"expected {rec.artifact_sha256}, got {actual_sha}"
                )
            observed_donors.update(rec.train_donors)
            observed_donors.update(rec.eval_donors)

        expected_donors = set(manifest.expected_dev_donors)
        uncovered = sorted(expected_donors - observed_donors)
        if uncovered:
            raise EvaluationIntegrityError(
                f"incomplete development donor coverage: uncovered donor(s) {uncovered}"
            )
        return {
            "manifest_digest": manifest.digest(),
            "run_count": len(completed_keys),
            "dev_donors_covered": len(observed_donors),
        }

    # ------------------------------------------------------------------
    # Stage 3: Freeze Complete ExperimentConfig
    # ------------------------------------------------------------------
    def freeze_configuration(self, config: ExperimentConfig) -> str:
        with self.lock():
            self._reload_unlocked()
            if self.stage_name != "stage_2_development":
                raise EvaluationIntegrityError(
                    f"Stage 3 freeze requires completed development (at {self.stage_name})"
                )
            if not isinstance(config, ExperimentConfig):
                raise EvaluationIntegrityError("config must be an ExperimentConfig instance")
            if config.split_scheme != self.split_scheme:
                raise EvaluationIntegrityError(
                    f"config.split_scheme {config.split_scheme!r} != controller {self.split_scheme!r}"
                )
            if config.sealed_classification != SEALED_EVALUATION_CLASSIFICATION:
                raise EvaluationIntegrityError(
                    f"sealed_classification must be {SEALED_EVALUATION_CLASSIFICATION!r}"
                )
            if self.split_scheme == "option_a":
                if config.sealed_donors != self.sealed_pair:
                    raise EvaluationIntegrityError(
                        "config.sealed_donors does not match controller sealed_pair"
                    )
            elif config.sealed_donors is not None:
                raise EvaluationIntegrityError("option_b config must not declare sealed_donors")

            completeness = self.validate_manifest_completeness()
            digest = config.digest()
            state = dict(self._state)
            state["frozen_config"] = config.to_dict()
            state["frozen_config_digest"] = digest
            self._set_stage(state, "stage_3_spec_frozen")
            self._persist_state(state)
            self._append_audit(
                "freeze_configuration",
                config_digest=digest,
                code_commit=config.code_commit,
                data_manifest_sha256=config.data_manifest_sha256,
                gene_panel_sha256=config.gene_panel_sha256,
                **completeness,
            )
            return digest

    # ------------------------------------------------------------------
    # Ephemeral one-time execution token helpers (internal to Stage 4)
    # ------------------------------------------------------------------
    def is_active_execution_token(self, token: str | None) -> bool:
        if token is None or self._ephemeral_execution_token is None:
            return False
        if self._ephemeral_token_consumed:
            return False
        return (
            secrets.compare_digest(token, self._ephemeral_execution_token)
            and self._state.get("active_execution_token_hash") == sha256_hex(token)
        )

    def _consume_ephemeral_token(self, token: str) -> None:
        if not self.is_active_execution_token(token):
            raise EvaluationIntegrityError("invalid, expired, or already-consumed Stage 4 execution token")
        self._ephemeral_token_consumed = True

    # ------------------------------------------------------------------
    # Stage 4: Sealed Final Check (Option A only, execution-provenance bound)
    # ------------------------------------------------------------------
    def execute_sealed_final_check(
        self,
        loader: GuardedCohortLoader,
        executor_fn: Callable[[PairedCohortData, np.ndarray], Mapping[str, Any]],
        *,
        config: ExperimentConfig,
        frozen_artifact_paths: Sequence[str | Path] = (),
    ) -> dict[str, Any]:
        with self.lock():
            self._reload_unlocked()
            if self.split_scheme != "option_a":
                raise EvaluationIntegrityError(
                    "execute_sealed_final_check is prohibited for split_scheme='option_b'"
                )
            if self.sealed_consumed or self.stage_name in (
                "stage_4_in_progress",
                "stage_4_sealed_evaluated_once",
                "stage_5_option_b_sensitivity",
            ):
                raise EvaluationIntegrityError(
                    f"Stage 4 sealed final check already consumed or in progress "
                    f"(stage={self.stage_name}, status={self.stage_4_status})"
                )
            if self.stage_name != "stage_3_spec_frozen":
                raise EvaluationIntegrityError(
                    f"Stage 4 requires stage_3_spec_frozen (at {self.stage_name})"
                )
            if not isinstance(loader, GuardedCohortLoader) or loader.controller is not self:
                raise EvaluationIntegrityError(
                    "loader must be a GuardedCohortLoader bound to this controller"
                )
            if not callable(executor_fn):
                raise EvaluationIntegrityError(
                    "executor_fn must be callable; direct caller-supplied sealed outcomes are rejected"
                )
            if not isinstance(config, ExperimentConfig):
                raise EvaluationIntegrityError("config must be an ExperimentConfig instance")
            if config.digest() != self.frozen_config_digest:
                raise EvaluationIntegrityError(
                    "config.digest() does not match frozen Stage 3 configuration digest"
                )

            # Re-verify all development manifest artifacts on disk before consuming Stage 4.
            completeness = self.validate_manifest_completeness()
            extra_digests = {str(p): file_sha256(p) for p in frozen_artifact_paths}

            sealed = self.sealed_pair
            assert sealed is not None
            token = secrets.token_hex(24)
            token_hash = sha256_hex(token)

            # Pre-execution consumption lock persisted atomically BEFORE accessing sealed outcomes.
            pre_state = dict(self._state)
            pre_state["sealed_consumed"] = True
            pre_state["stage_4_status"] = "in_progress"
            pre_state["active_execution_token_hash"] = token_hash
            self._set_stage(pre_state, "stage_4_in_progress")
            self._persist_state(pre_state)
            self._append_audit(
                "stage_4_execution_started",
                config_digest=config.digest(),
                token_hash=token_hash,
                n_sealed_donors=2,
            )

            self._ephemeral_execution_token = token
            self._ephemeral_token_consumed = False
            try:
                sealed_y = loader.get_outcomes(
                    sealed,
                    purpose=SEALED_PURPOSE,
                    execution_token=token,
                )
                self._consume_ephemeral_token(token)
                outcome_digest = _array_sha256(sealed_y)
                masked_cohort = loader.cohort_without_outcomes()
                raw_result = executor_fn(masked_cohort, sealed_y)
                if not isinstance(raw_result, Mapping):
                    raise EvaluationIntegrityError(
                        "executor_fn must return a JSON-serializable Mapping"
                    )
                result_dict = json.loads(canonical_json(dict(raw_result)))
            except Exception as exc:
                fail_state = dict(self._state)
                fail_state["sealed_consumed"] = True
                fail_state["stage_4_status"] = "failed_consumed"
                fail_state["active_execution_token_hash"] = None
                fail_state["stage_4_result"] = {
                    "error_type": type(exc).__name__,
                    "error_message": str(exc),
                }
                self._persist_state(fail_state)
                self._append_audit(
                    "stage_4_execution_failed",
                    error_type=type(exc).__name__,
                    error_message=str(exc),
                    token_hash=token_hash,
                )
                raise EvaluationIntegrityError(
                    f"Stage 4 execution failed and remains permanently consumed: {exc}"
                ) from exc
            finally:
                self._ephemeral_execution_token = None
                self._ephemeral_token_consumed = True

            provenance = {
                "config_digest": config.digest(),
                "manifest_digest": completeness["manifest_digest"],
                "sealed_donors": list(sealed),
                "outcome_array_sha256": outcome_digest,
                "result_sha256": sha256_json(result_dict),
                "execution_token_sha256": token_hash,
                "frozen_artifact_digests": extra_digests,
                "classification": SEALED_EVALUATION_CLASSIFICATION,
                "ci_available": False,
                "statistical_confirmation": False,
                "n_sealed_donors": 2,
                "completed_utc": _utc_now(),
            }
            provenance["provenance_digest"] = sha256_json(provenance)

            post_state = dict(self._state)
            post_state["sealed_consumed"] = True
            post_state["stage_4_status"] = "completed"
            post_state["active_execution_token_hash"] = None
            post_state["stage_4_result"] = result_dict
            post_state["stage_4_execution_provenance"] = provenance
            self._set_stage(post_state, "stage_4_sealed_evaluated_once")
            self._persist_state(post_state)
            self._append_audit(
                "stage_4_execution_completed",
                provenance_digest=provenance["provenance_digest"],
                config_digest=config.digest(),
                classification=SEALED_EVALUATION_CLASSIFICATION,
                ci_available=False,
                statistical_confirmation=False,
            )

            return {
                "stage": self.stage_name,
                "classification": SEALED_EVALUATION_CLASSIFICATION,
                "n_sealed_donors": 2,
                "ci_available": False,
                "statistical_confirmation": False,
                "sealed_consumed": True,
                "stage_4_status": "completed",
                "execution_provenance": dict(provenance),
                "metrics": dict(result_dict),
                "note": "n=2 (1 IPF + 1 Control) is descriptive only; paired bootstrap CI omitted.",
            }

    # ------------------------------------------------------------------
    # Stage 5 & Post-Stage-4 Tracking
    # ------------------------------------------------------------------
    def record_option_b_sensitivity(
        self,
        *,
        description: str = "all-13 cyclic CV sensitivity",
        artifact_path: str | Path | None = None,
    ) -> dict[str, Any]:
        with self.lock():
            self._reload_unlocked()
            if self.split_scheme != "option_a":
                raise EvaluationIntegrityError(
                    "record_option_b_sensitivity is only valid after Stage 4 in option_a"
                )
            if self.stage_4_status != "completed" or self.stage_name not in (
                "stage_4_sealed_evaluated_once",
                "stage_5_option_b_sensitivity",
            ):
                raise EvaluationIntegrityError(
                    "Stage 5 Option B sensitivity is forbidden until Stage 4 completes successfully"
                )
            art_sha = file_sha256(artifact_path) if artifact_path is not None else None
            runs = list(self._state.get("option_b_runs", []))
            entry = {
                "run_index": len(runs) + 1,
                "n_donors": len(self.all_donors),
                "role": "sensitivity_only",
                "description": description,
                "artifact_sha256": art_sha,
                "utc": _utc_now(),
            }
            runs.append(entry)
            state = dict(self._state)
            state["option_b_runs"] = runs
            self._set_stage(state, "stage_5_option_b_sensitivity")
            self._persist_state(state)
            self._append_audit("option_b_sensitivity", run_index=entry["run_index"], description=description)
            return dict(entry)

    def record_option_b_execution(
        self,
        *,
        config: ExperimentConfig,
        description: str = "option_b primary execution",
        artifact_path: str | Path | None = None,
    ) -> dict[str, Any]:
        """Record verified execution provenance in option_b mode (no sealed pair)."""
        with self.lock():
            self._reload_unlocked()
            if self.split_scheme != "option_b":
                raise EvaluationIntegrityError(
                    "record_option_b_execution is only valid for split_scheme='option_b'"
                )
            if self.stage_name != "stage_3_spec_frozen":
                raise EvaluationIntegrityError(
                    f"option_b execution requires stage_3_spec_frozen (at {self.stage_name})"
                )
            if config.digest() != self.frozen_config_digest:
                raise EvaluationIntegrityError(
                    "config.digest() does not match frozen Stage 3 configuration digest"
                )
            completeness = self.validate_manifest_completeness()
            art_sha = file_sha256(artifact_path) if artifact_path is not None else None
            runs = list(self._state.get("option_b_runs", []))
            entry = {
                "run_index": len(runs) + 1,
                "n_donors": len(self.all_donors),
                "role": "option_b_primary",
                "description": description,
                "config_digest": config.digest(),
                "manifest_digest": completeness["manifest_digest"],
                "artifact_sha256": art_sha,
                "utc": _utc_now(),
            }
            runs.append(entry)
            state = dict(self._state)
            state["option_b_runs"] = runs
            self._persist_state(state)
            self._append_audit(
                "option_b_execution",
                run_index=entry["run_index"],
                config_digest=config.digest(),
                description=description,
            )
            return dict(entry)

    def record_post_stage4_selection(
        self,
        *,
        source: str,
        rationale: str = "",
    ) -> dict[str, Any]:
        """Explicitly record post-Stage-4 selection as invalidating the holdout without mutating Stage 4."""
        with self.lock():
            self._reload_unlocked()
            if self.split_scheme != "option_a":
                raise EvaluationIntegrityError(
                    "record_post_stage4_selection is only applicable to split_scheme='option_a'"
                )
            if self.stage_4_status != "completed":
                raise EvaluationIntegrityError(
                    "post-Stage-4 selection tracking requires completed Stage 4"
                )
            if source not in ("option_a", "option_b", "external"):
                raise EvaluationIntegrityError(f"unknown selection source: {source!r}")
            sels = list(self._state.get("post_stage4_selections", []))
            record = {
                "selection_index": len(sels) + 1,
                "source": source,
                "rationale": rationale,
                "status": POST_STAGE4_INVALIDATION_LABEL,
                "holdout_invalidated": True,
                "original_stage_4_preserved": True,
                "stage_4_provenance_digest": (
                    self._state["stage_4_execution_provenance"]["provenance_digest"]
                    if self._state.get("stage_4_execution_provenance")
                    else None
                ),
                "utc": _utc_now(),
            }
            sels.append(record)
            state = dict(self._state)
            state["post_stage4_selections"] = sels
            state["holdout_invalidated"] = True
            self._persist_state(state)
            self._append_audit(
                "post_stage4_selection",
                source=source,
                status=POST_STAGE4_INVALIDATION_LABEL,
                holdout_invalidated=True,
            )
            return dict(record)


class GuardedCohortLoader(OutcomeAccessGuardProtocol):
    """Outcome access guard wrapping PairedCohortData behind PersistentEvaluationController."""

    def __init__(
        self,
        cohort: PairedCohortData,
        controller: PersistentEvaluationController,
    ) -> None:
        if not isinstance(cohort, PairedCohortData):
            raise EvaluationIntegrityError("cohort must be a PairedCohortData instance")
        if not isinstance(controller, PersistentEvaluationController):
            raise EvaluationIntegrityError("controller must be a PersistentEvaluationController instance")
        self._cohort = cohort
        self.controller = controller
        self._donor_set = frozenset(str(d) for d in cohort.donor.tolist())

    def cohort_without_outcomes(self) -> PairedCohortData:
        """Return PairedCohortData with Y_counts strictly stripped."""
        return self._cohort.without_outcomes()

    def authorize_outcome_access(
        self,
        *,
        purpose: str,
        requested_donors: Sequence[str],
        execution_token: str | None = None,
    ) -> None:
        if not isinstance(purpose, str) or not purpose.strip():
            raise EvaluationIntegrityError("purpose must be a non-empty string")
        donors = tuple(str(d) for d in requested_donors)
        if not donors:
            raise EvaluationIntegrityError("requested_donors must be non-empty")
        unknown = sorted(set(donors) - self._donor_set)
        if unknown:
            raise EvaluationIntegrityError(f"requested unknown donor(s): {unknown}")

        sealed = self.controller.sealed_pair
        hits_sealed = bool(sealed is not None and (set(donors) & set(sealed)))

        if hits_sealed:
            if purpose != SEALED_PURPOSE:
                raise EvaluationIntegrityError(
                    f"sealed donor outcome access denied for purpose {purpose!r}"
                )
            if not self.controller.is_active_execution_token(execution_token):
                raise EvaluationIntegrityError(
                    "sealed donor outcome access denied: missing, invalid, or consumed execution_token"
                )
            return

        if purpose == SEALED_PURPOSE:
            raise EvaluationIntegrityError(
                "purpose 'stage_4_sealed_final_check' requires sealed donors"
            )
        if purpose not in DEV_PURPOSES:
            raise EvaluationIntegrityError(f"unsupported outcome access purpose: {purpose!r}")

    def get_outcomes(
        self,
        donors: Sequence[str],
        *,
        purpose: str,
        execution_token: str | None = None,
    ) -> np.ndarray:
        """Return a copy of Y_counts rows for authorized donors only."""
        self.authorize_outcome_access(
            purpose=purpose,
            requested_donors=donors,
            execution_token=execution_token,
        )
        if self._cohort.Y_counts is None:
            raise EvaluationIntegrityError("underlying cohort has no Y_counts attached")
        donor_set = set(str(d) for d in donors)
        mask = np.isin(self._cohort.donor, list(donor_set))
        if not np.any(mask):
            raise EvaluationIntegrityError("no rows matched requested donors")
        return np.array(self._cohort.Y_counts[mask], copy=True)
