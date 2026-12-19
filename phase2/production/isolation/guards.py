"""Sealed outcome boundary enforcing physical separation of sealed and evaluation RNA."""
from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np

from phase2.production.isolation.canonical import (
    PartitionOverlapError,
    canonicalize_donor_id,
    donor_collision_key,
)
from phase2.production.isolation.exposure import PersistentExposureLedger
from phase2.production.types import (
    EXPOSURE_OPERATIONS,
    OutcomeAccessGuardProtocol,
    PairedCohortData,
)


class UndeclaredAccessError(PermissionError):
    """Raised on undeclared outcome access or unauthorized sealed/evaluation donor access."""


class SealedOutcomeBoundary(OutcomeAccessGuardProtocol):
    """Holds ``Y_counts`` privately and gates training, query, and scoring access.

    Implements ``phase2.production.types.OutcomeAccessGuardProtocol``.
    """

    def __init__(
        self,
        cohort: PairedCohortData,
        *,
        sealed_donors: Sequence[str] = (),
        eval_donors: Sequence[str] = (),
        source: str = "spatial",
    ) -> None:
        if not isinstance(cohort, PairedCohortData):
            raise TypeError("cohort must be a PairedCohortData instance")
        if cohort.Y_counts is None:
            raise ValueError("SealedOutcomeBoundary requires cohort with Y_counts present")

        self.source = source
        self._sealed_canon: frozenset[str] = frozenset(
            canonicalize_donor_id(d, source=source) for d in sealed_donors
        )
        self._sealed_keys: frozenset[str] = frozenset(
            donor_collision_key(d) for d in self._sealed_canon
        )
        self._eval_canon: frozenset[str] = frozenset(
            canonicalize_donor_id(d, source=source) for d in eval_donors
        )
        self._eval_keys: frozenset[str] = frozenset(
            donor_collision_key(d) for d in self._eval_canon
        )

        overlap = self._sealed_keys & self._eval_keys
        if overlap:
            raise PartitionOverlapError(
                f"sealed_donors and eval_donors overlap via collision keys: {sorted(overlap)}"
            )

        # Store private read-only copies so callers cannot mutate held-back outcomes.
        self._row_id = cohort.row_id.copy()
        self._sample = cohort.sample.copy()
        self._donor = cohort.donor.copy()
        self._source_arr = cohort.source.copy()
        self._slide = cohort.slide.copy()
        self._disease_group = cohort.disease_group.copy()
        self._genes = cohort.genes.copy()
        self._X = cohort.X.copy()
        self._X.setflags(write=False)
        self.__Y_counts = cohort.Y_counts.copy()
        self.__Y_counts.setflags(write=False)
        self._tile_coords_um = None if cohort.tile_coords_um is None else cohort.tile_coords_um.copy()
        self._low_level_density = None if cohort.low_level_density is None else cohort.low_level_density.copy()
        self._image_composition = None if cohort.image_composition is None else cohort.image_composition.copy()
        self._zero_retained_genes = dict(cohort.zero_retained_genes)

        self._row_donor_canon = np.asarray(
            [canonicalize_donor_id(str(d), source=source) for d in self._donor.tolist()],
            dtype=str,
        )
        self._row_donor_keys = np.asarray(
            [donor_collision_key(str(d)) for d in self._donor.tolist()],
            dtype=str,
        )
        self._cohort_keys: frozenset[str] = frozenset(self._row_donor_keys.tolist())

    def _canonicalize_nonempty(self, donors: Sequence[str], label: str) -> tuple[list[str], set[str]]:
        if isinstance(donors, (str, bytes)) or not isinstance(donors, Sequence) or not donors:
            raise UndeclaredAccessError(f"{label} must be a non-empty sequence of donor IDs")
        canons = [canonicalize_donor_id(d, source=self.source) for d in donors]
        keys = {donor_collision_key(c) for c in canons}
        return canons, keys

    def _row_mask(self, keys: set[str]) -> np.ndarray:
        return np.isin(self._row_donor_keys, sorted(keys))

    def _meta_dict(self, mask: np.ndarray) -> dict[str, np.ndarray]:
        return {
            "row_id": self._row_id[mask].copy(),
            "sample": self._sample[mask].copy(),
            "donor": self._donor[mask].copy(),
            "source": self._source_arr[mask].copy(),
            "slide": self._slide[mask].copy(),
            "disease_group": self._disease_group[mask].copy(),
        }

    def authorize_outcome_access(
        self,
        *,
        purpose: str,
        requested_donors: Sequence[str],
        execution_token: str | None = None,
    ) -> None:
        """Authorize outcome access by declared purpose and donor partition."""
        _, req_keys = self._canonicalize_nonempty(requested_donors, "requested_donors")
        missing = req_keys - self._cohort_keys
        if missing:
            raise UndeclaredAccessError(
                f"requested donors not present in cohort: {sorted(missing)}"
            )

        if purpose in EXPOSURE_OPERATIONS:
            if req_keys & self._sealed_keys:
                raise UndeclaredAccessError(
                    f"sealed donor outcomes blocked for operation {purpose!r}"
                )
            if req_keys & self._eval_keys:
                raise UndeclaredAccessError(
                    f"evaluation donor outcomes blocked for operation {purpose!r}"
                )
            return

        if purpose == "scoring_eval":
            if req_keys & self._sealed_keys:
                raise UndeclaredAccessError(
                    "sealed donor outcomes blocked for purpose 'scoring_eval'"
                )
            return

        if purpose == "scoring_sealed_stage4":
            if not isinstance(execution_token, str) or not execution_token.strip():
                raise UndeclaredAccessError(
                    "sealed Stage 4 outcome access requires a non-empty execution_token"
                )
            return

        raise UndeclaredAccessError(f"undeclared outcome access purpose: {purpose!r}")

    def training_view(
        self,
        allowed_train_donors: Sequence[str],
        *,
        declared_operation: str,
        ledger: PersistentExposureLedger,
        budget: int,
        run_key: str = "",
    ) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
        """Return ``(X_train, Y_train, meta)`` exclusively for authorized training donors."""
        if declared_operation not in EXPOSURE_OPERATIONS:
            raise UndeclaredAccessError(
                f"undeclared operation {declared_operation!r}; expected one of {EXPOSURE_OPERATIONS}"
            )
        if not isinstance(ledger, PersistentExposureLedger):
            raise TypeError("ledger must be a PersistentExposureLedger instance")

        _, req_keys = self._canonicalize_nonempty(allowed_train_donors, "allowed_train_donors")
        self.authorize_outcome_access(
            purpose=declared_operation,
            requested_donors=allowed_train_donors,
        )
        # Record exposure BEFORE returning any outcome array.
        ledger.record_exposure(
            operation=declared_operation,
            paired_donors=allowed_train_donors,
            budget=budget,
            run_key=run_key,
        )
        mask = self._row_mask(req_keys)
        return self._X[mask].copy(), self.__Y_counts[mask].copy(), self._meta_dict(mask)

    def query_view(self, query_donors: Sequence[str]) -> PairedCohortData:
        """Return an outcome-free ``PairedCohortData`` (``Y_counts=None``) for prediction paths."""
        _, req_keys = self._canonicalize_nonempty(query_donors, "query_donors")
        missing = req_keys - self._cohort_keys
        if missing:
            raise UndeclaredAccessError(
                f"query donors not present in cohort: {sorted(missing)}"
            )
        mask = self._row_mask(req_keys)
        return PairedCohortData(
            row_id=self._row_id[mask].copy(),
            sample=self._sample[mask].copy(),
            donor=self._donor[mask].copy(),
            source=self._source_arr[mask].copy(),
            slide=self._slide[mask].copy(),
            disease_group=self._disease_group[mask].copy(),
            genes=self._genes.copy(),
            X=self._X[mask].copy(),
            Y_counts=None,
            tile_coords_um=None if self._tile_coords_um is None else self._tile_coords_um[mask].copy(),
            low_level_density=None if self._low_level_density is None else self._low_level_density[mask].copy(),
            image_composition=None if self._image_composition is None else self._image_composition[mask].copy(),
            zero_retained_genes=dict(self._zero_retained_genes),
        )

    def scoring_outcomes(
        self,
        eval_donors: Sequence[str],
        *,
        is_sealed_stage4: bool = False,
        stage4_authorized: bool = False,
        execution_token: str | None = None,
    ) -> tuple[np.ndarray, dict[str, np.ndarray]]:
        """Return held-back ``(Y_eval, meta)`` for scoring only; blocks unauthorized sealed access."""
        _, req_keys = self._canonicalize_nonempty(eval_donors, "eval_donors")
        touches_sealed = bool(req_keys & self._sealed_keys)

        if touches_sealed:
            if not (is_sealed_stage4 and stage4_authorized):
                raise UndeclaredAccessError(
                    "sealed donor outcomes blocked unless is_sealed_stage4=True and stage4_authorized=True"
                )
            if not isinstance(execution_token, str) or not execution_token.strip():
                raise UndeclaredAccessError(
                    "sealed Stage 4 outcome access requires an explicit non-empty execution_token"
                )
            self.authorize_outcome_access(
                purpose="scoring_sealed_stage4",
                requested_donors=eval_donors,
                execution_token=execution_token,
            )
        elif is_sealed_stage4:
            if not stage4_authorized:
                raise UndeclaredAccessError(
                    "is_sealed_stage4=True requires stage4_authorized=True"
                )
            if not isinstance(execution_token, str) or not execution_token.strip():
                raise UndeclaredAccessError(
                    "sealed Stage 4 outcome access requires an explicit non-empty execution_token"
                )
            self.authorize_outcome_access(
                purpose="scoring_sealed_stage4",
                requested_donors=eval_donors,
                execution_token=execution_token,
            )
        else:
            self.authorize_outcome_access(
                purpose="scoring_eval",
                requested_donors=eval_donors,
            )

        mask = self._row_mask(req_keys)
        return self.__Y_counts[mask].copy(), self._meta_dict(mask)

    def without_outcomes(self) -> PairedCohortData:
        """Return the entire cohort with ``Y_counts=None``."""
        return self.query_view(sorted(set(self._donor.tolist())))
