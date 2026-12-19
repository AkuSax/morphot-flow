"""Production leakage guards, donor canonicalization, and exposure accounting (isolation-s03)."""
from phase2.production.isolation.canonical import (
    IdentityCollisionError,
    PartitionOverlapError,
    audit_canonical_identities,
    canonicalize_donor_id,
    donor_collision_key,
    verify_disjoint_partitions,
)
from phase2.production.isolation.exposure import (
    ExposureBudgetError,
    PersistentExposureLedger,
)
from phase2.production.isolation.guards import (
    SealedOutcomeBoundary,
    UndeclaredAccessError,
)
from phase2.production.isolation.perturbation import run_perturbation_suite

__all__ = [
    "IdentityCollisionError",
    "PartitionOverlapError",
    "ExposureBudgetError",
    "UndeclaredAccessError",
    "canonicalize_donor_id",
    "donor_collision_key",
    "audit_canonical_identities",
    "verify_disjoint_partitions",
    "SealedOutcomeBoundary",
    "PersistentExposureLedger",
    "run_perturbation_suite",
]
