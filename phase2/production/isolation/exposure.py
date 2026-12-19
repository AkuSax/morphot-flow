"""Persistent tamper-evident exposure ledger enforcing 4- vs 8-donor and dev-wide budgets."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import json
from pathlib import Path
from typing import Any

from phase2.production.isolation.canonical import (
    canonicalize_donor_id,
    donor_collision_key,
)
from phase2.production.types import (
    ATLAS_INDEPENDENCE_STATES,
    EXPOSURE_OPERATIONS,
    ExposureTrackerProtocol,
    canonical_json,
    sha256_json,
)

LEDGER_SCHEMA_VERSION = "s03.exposure_ledger.v1"


class ExposureBudgetError(ValueError):
    """Raised when donor exposure exceeds budget, touches sealed donors, or fails integrity check."""


class PersistentExposureLedger(ExposureTrackerProtocol):
    """Tracks paired donor exposure within (run_key, budget), dev-wide, and atlas separately.

    Implements ``phase2.production.types.ExposureTrackerProtocol``.
    """

    def __init__(
        self,
        *,
        ledger_id: str = "s03-exposure-ledger",
        allowed_budgets: tuple[int, ...] = (4, 8),
        sealed_donors: Sequence[str] = (),
        source: str = "spatial",
        atlas_source: str = "atlas",
        atlas_independence_status: str = "unknown",
    ) -> None:
        if not isinstance(ledger_id, str) or not ledger_id.strip():
            raise ValueError("ledger_id must be a non-empty string")
        if (
            not allowed_budgets
            or any(not isinstance(b, int) or isinstance(b, bool) or b <= 0 or b % 2 != 0 for b in allowed_budgets)
        ):
            raise ValueError("allowed_budgets must be non-empty positive even integers")
        if atlas_independence_status not in ATLAS_INDEPENDENCE_STATES:
            raise ValueError(f"invalid atlas_independence_status: {atlas_independence_status!r}")

        self.ledger_id = ledger_id
        self.allowed_budgets = tuple(sorted(set(allowed_budgets)))
        self.source = source
        self.atlas_source = atlas_source
        self.atlas_independence_status = atlas_independence_status

        self._sealed_canon: tuple[str, ...] = tuple(
            sorted({canonicalize_donor_id(d, source=source) for d in sealed_donors})
        )
        self._sealed_keys: frozenset[str] = frozenset(
            donor_collision_key(d) for d in self._sealed_canon
        )

        self._events: list[dict[str, Any]] = []
        self._run_paired: dict[tuple[str, int], set[str]] = {}
        self._run_by_op: dict[tuple[str, int, str], set[str]] = {}
        self._run_atlas: dict[str, set[str]] = {}
        self._dev_paired: set[str] = set()
        self._dev_by_op: dict[str, set[str]] = {}
        self._atlas_donors: set[str] = set()

    @property
    def sealed_donors(self) -> tuple[str, ...]:
        return self._sealed_canon

    @property
    def dev_wide_paired_donors(self) -> tuple[str, ...]:
        return tuple(sorted(self._dev_paired))

    @property
    def atlas_exposed_donors(self) -> tuple[str, ...]:
        return tuple(sorted(self._atlas_donors))

    @property
    def events(self) -> tuple[dict[str, Any], ...]:
        return tuple(dict(e) for e in self._events)

    @staticmethod
    def _scope_key(run_key: str) -> str:
        return (run_key or "default").split(":", 1)[0]

    def within_run_donors(self, run_key: str, budget: int) -> tuple[str, ...]:
        return tuple(sorted(self._run_paired.get((self._scope_key(run_key), budget), set())))

    def within_run_by_operation(self, run_key: str, budget: int) -> dict[str, tuple[str, ...]]:
        rk = self._scope_key(run_key)
        return {
            op: tuple(sorted(self._run_by_op[(rk, budget, op)]))
            for op in EXPOSURE_OPERATIONS
            if (rk, budget, op) in self._run_by_op
        }

    def record_exposure(
        self,
        *,
        operation: str,
        paired_donors: Sequence[str],
        budget: int | None = None,
        atlas_donors: Sequence[str] = (),
        run_key: str = "",
    ) -> Mapping[str, Any]:
        """Record paired and/or atlas donor exposure and enforce sealed & budget guards."""
        if operation not in EXPOSURE_OPERATIONS:
            raise ValueError(
                f"undeclared exposure operation {operation!r}; expected one of {EXPOSURE_OPERATIONS}"
            )
        if isinstance(paired_donors, (str, bytes)) or not isinstance(paired_donors, Sequence):
            raise ValueError("paired_donors must be a sequence of donor IDs")
        if isinstance(atlas_donors, (str, bytes)) or not isinstance(atlas_donors, Sequence):
            raise ValueError("atlas_donors must be a sequence of donor IDs")

        canon_paired = sorted({canonicalize_donor_id(d, source=self.source) for d in paired_donors})
        canon_atlas = sorted({canonicalize_donor_id(d, source=self.atlas_source) for d in atlas_donors})

        for d in canon_paired:
            if d in self._sealed_canon or donor_collision_key(d) in self._sealed_keys:
                raise ExposureBudgetError(
                    f"sealed donor {d!r} exposed in operation {operation!r}"
                )

        rk = run_key or "default"
        sk = self._scope_key(rk)
        if budget is not None:
            if isinstance(budget, bool) or not isinstance(budget, int) or budget not in self.allowed_budgets:
                raise ExposureBudgetError(
                    f"unsupported budget {budget!r}; allowed budgets are {self.allowed_budgets}"
                )
            existing = self._run_paired.get((sk, budget), set())
            projected = existing | set(canon_paired)
            if len(projected) > budget:
                raise ExposureBudgetError(
                    f"exposure budget exceeded for run_key={rk!r} (scope={sk!r}), budget={budget}, "
                    f"operation={operation!r}: {len(projected)} > {budget}"
                )
            self._run_paired[(sk, budget)] = projected
            self._run_by_op.setdefault((sk, budget, operation), set()).update(canon_paired)
            within_run_count = len(projected)
        else:
            within_run_count = None

        self._dev_paired.update(canon_paired)
        self._dev_by_op.setdefault(operation, set()).update(canon_paired)
        self._atlas_donors.update(canon_atlas)
        if canon_atlas:
            self._run_atlas.setdefault(rk, set()).update(canon_atlas)

        event = {
            "event_index": len(self._events),
            "run_key": rk,
            "budget": budget,
            "operation": operation,
            "paired_donors": canon_paired,
            "atlas_donors": canon_atlas,
        }
        self._events.append(event)
        return {
            **event,
            "within_run_count": within_run_count,
            "dev_wide_paired_count": len(self._dev_paired),
            "atlas_exposure_count": len(self._atlas_donors),
            "atlas_independence_status": self.atlas_independence_status,
        }

    def _payload(self) -> dict[str, Any]:
        return {
            "schema_version": LEDGER_SCHEMA_VERSION,
            "ledger_id": self.ledger_id,
            "allowed_budgets": list(self.allowed_budgets),
            "source": self.source,
            "atlas_source": self.atlas_source,
            "atlas_independence_status": self.atlas_independence_status,
            "sealed_donors": list(self._sealed_canon),
            "summary": {
                "n_events": len(self._events),
                "dev_wide_paired_count": len(self._dev_paired),
                "dev_wide_paired_donors": sorted(self._dev_paired),
                "dev_wide_by_operation": {
                    op: sorted(vals) for op, vals in sorted(self._dev_by_op.items())
                },
                "atlas_exposure_count": len(self._atlas_donors),
                "atlas_exposed_donors": sorted(self._atlas_donors),
                "within_run_counts": {
                    f"{rk}|budget={b}": len(vals)
                    for (rk, b), vals in sorted(self._run_paired.items())
                },
            },
            "events": list(self._events),
        }

    def to_dict(self) -> dict[str, Any]:
        """Serialize ledger with a SHA-256 tamper-evident integrity digest."""
        payload = self._payload()
        return {**payload, "sha256": sha256_json(payload)}

    @classmethod
    def validate_payload(cls, data: Mapping[str, Any]) -> dict[str, Any]:
        """Validate integrity digest and replay all events to detect tampering or inconsistency."""
        if not isinstance(data, Mapping):
            raise ExposureBudgetError("ledger payload must be a mapping")
        expected_digest = data.get("sha256")
        if not isinstance(expected_digest, str) or len(expected_digest) != 64:
            raise ExposureBudgetError("ledger missing valid sha256 digest")

        payload = {k: v for k, v in data.items() if k != "sha256"}
        actual_digest = sha256_json(payload)
        if actual_digest != expected_digest:
            raise ExposureBudgetError("ledger sha256 integrity check failed (tampered payload)")

        if payload.get("schema_version") != LEDGER_SCHEMA_VERSION:
            raise ExposureBudgetError(f"unsupported ledger schema_version: {payload.get('schema_version')!r}")

        replay = cls(
            ledger_id=payload["ledger_id"],
            allowed_budgets=tuple(payload["allowed_budgets"]),
            sealed_donors=tuple(payload["sealed_donors"]),
            source=payload["source"],
            atlas_source=payload["atlas_source"],
            atlas_independence_status=payload["atlas_independence_status"],
        )
        events = payload.get("events")
        if not isinstance(events, list):
            raise ExposureBudgetError("ledger events must be a list")

        for idx, ev in enumerate(events):
            if not isinstance(ev, Mapping) or ev.get("event_index") != idx:
                raise ExposureBudgetError(f"malformed or reordered event at index {idx}")
            replay.record_exposure(
                operation=ev["operation"],
                paired_donors=ev["paired_donors"],
                budget=ev["budget"],
                atlas_donors=ev.get("atlas_donors", ()),
                run_key=ev.get("run_key", ""),
            )

        replayed_payload = replay._payload()
        if replayed_payload != payload:
            raise ExposureBudgetError("replayed ledger state does not match stored summary")

        return {
            "valid": True,
            "ledger_id": replay.ledger_id,
            "n_events": len(replay._events),
            "dev_wide_paired_count": len(replay._dev_paired),
            "atlas_exposure_count": len(replay._atlas_donors),
            "sha256": actual_digest,
        }

    def validate(self) -> dict[str, Any]:
        """Validate this ledger's current serialized state."""
        return self.validate_payload(self.to_dict())

    def save(self, path: str | Path) -> Path:
        """Persist canonical tamper-evident JSON ledger to disk."""
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        record = self.to_dict()
        target.write_text(canonical_json(record) + "\n", encoding="utf-8")
        return target

    @classmethod
    def load(cls, path: str | Path) -> PersistentExposureLedger:
        """Load and validate a persisted JSON exposure ledger."""
        target = Path(path)
        data = json.loads(target.read_text(encoding="utf-8"))
        cls.validate_payload(data)
        ledger = cls(
            ledger_id=data["ledger_id"],
            allowed_budgets=tuple(data["allowed_budgets"]),
            sealed_donors=tuple(data["sealed_donors"]),
            source=data["source"],
            atlas_source=data["atlas_source"],
            atlas_independence_status=data["atlas_independence_status"],
        )
        for ev in data["events"]:
            ledger.record_exposure(
                operation=ev["operation"],
                paired_donors=ev["paired_donors"],
                budget=ev["budget"],
                atlas_donors=ev.get("atlas_donors", ()),
                run_key=ev.get("run_key", ""),
            )
        return ledger
