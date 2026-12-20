"""Real B1 (GSE250346) and atlas (GSE136831) metadata-only adapters and preflight CLI (s04)."""
from phase2.production.adapters.atlas_adapter import (
    AtlasIndependenceError,
    GSE136831AtlasAdapter,
    read_npz_headers,
)
from phase2.production.adapters.b1_adapter import (
    AdapterValidationError,
    EXPECTED_B19_TILES,
    EXPECTED_CTRL_DONORS,
    EXPECTED_IPF_DONORS,
    EXPECTED_PRIMARY_TILES_EXCLUDE_B19,
    EXPECTED_PRIMARY_TILES_RETAIN_B19,
    MockFeatureRejectedError,
    OutcomeClosedError,
    PRIMARY_SAMPLE_COUNT,
    RealB1CohortAdapter,
    TOTAL_SAMPLE_COUNT,
    file_sha256,
    inventory_b1_artifacts,
    read_npy_header,
)
from phase2.production.adapters.preflight import (
    run_metadata_only_preflight,
    run_real_metadata_synthetic_outcome_dry_run,
)

__all__ = [
    "AdapterValidationError",
    "AtlasIndependenceError",
    "EXPECTED_B19_TILES",
    "EXPECTED_CTRL_DONORS",
    "EXPECTED_IPF_DONORS",
    "EXPECTED_PRIMARY_TILES_EXCLUDE_B19",
    "EXPECTED_PRIMARY_TILES_RETAIN_B19",
    "GSE136831AtlasAdapter",
    "MockFeatureRejectedError",
    "OutcomeClosedError",
    "PRIMARY_SAMPLE_COUNT",
    "RealB1CohortAdapter",
    "TOTAL_SAMPLE_COUNT",
    "file_sha256",
    "inventory_b1_artifacts",
    "read_npy_header",
    "read_npz_headers",
    "run_metadata_only_preflight",
    "run_real_metadata_synthetic_outcome_dry_run",
]
