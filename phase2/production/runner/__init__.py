"""End-to-end production synthetic experiment runner and 15-scenario validation suite (s03)."""
from phase2.production.runner.experiment_runner import (
    SCIENTIFIC_CLAIMS_SCHEMA,
    evaluate_scientific_claims,
    paired_donor_bootstrap_ci,
    run_integrated_synthetic_experiment,
)
from phase2.production.runner.scenarios import (
    SCENARIO_DEFINITIONS,
    build_scenario_fixture,
    run_all_15_synthetic_scenarios,
    run_single_scenario,
)

__all__ = [
    "SCENARIO_DEFINITIONS",
    "SCIENTIFIC_CLAIMS_SCHEMA",
    "build_scenario_fixture",
    "evaluate_scientific_claims",
    "paired_donor_bootstrap_ci",
    "run_all_15_synthetic_scenarios",
    "run_integrated_synthetic_experiment",
    "run_single_scenario",
]
