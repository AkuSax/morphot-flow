"""Full protocol-equivalent synthetic qualification package (Phase 2 s04)."""
from __future__ import annotations

from phase2.production.qualification.benchmark import (
    build_job_spec,
    project_full_protocol_runtimes,
    run_local_timing_benchmark,
)
from phase2.production.qualification.comparator import (
    compare_qualification_runs,
)
from phase2.production.qualification.config import (
    PROTOCOL_MLP_HYPERPARAMETERS,
    SCENARIO_EXTENSIONS_S16_S18,
    build_protocol_qualification_config,
)
from phase2.production.qualification.fixtures import (
    PROTOCOL_EQUIVALENT_SPEC,
    ProtocolEquivalentFixture,
    build_protocol_equivalent_synthetic_fixture,
)

__all__ = [
    "PROTOCOL_EQUIVALENT_SPEC",
    "PROTOCOL_MLP_HYPERPARAMETERS",
    "SCENARIO_EXTENSIONS_S16_S18",
    "ProtocolEquivalentFixture",
    "build_job_spec",
    "build_protocol_equivalent_synthetic_fixture",
    "build_protocol_qualification_config",
    "compare_qualification_runs",
    "project_full_protocol_runtimes",
    "run_local_timing_benchmark",
]
