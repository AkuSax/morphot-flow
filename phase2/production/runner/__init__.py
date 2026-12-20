"""End-to-end production experiment runner, 15/18-scenario validation suite (s03/s04) and prepared-input bridge."""
from phase2.production.runner.experiment_runner import (
    SCIENTIFIC_CLAIMS_SCHEMA,
    evaluate_scientific_claims,
    paired_donor_bootstrap_ci,
    run_integrated_synthetic_experiment,
)
from phase2.production.runner.prepared_inputs import (
    PreparedInputError,
    PreparedRunnerInputs,
    RealOutcomeLockedError,
    SuppliedEmbeddings,
    SyntheticRNAFixture,
    build_prepared_inputs,
    open_real_outcome_bridge,
    run_prepared_input_experiment,
)
from phase2.production.runner.scenarios import (
    SCENARIO_DEFINITIONS,
    SCENARIO_DEFINITIONS_S04,
    build_scenario_fixture,
    run_all_15_synthetic_scenarios,
    run_all_18_synthetic_scenarios,
    run_single_scenario,
)

__all__ = [
    "PreparedInputError",
    "PreparedRunnerInputs",
    "RealOutcomeLockedError",
    "SuppliedEmbeddings",
    "SyntheticRNAFixture",
    "build_prepared_inputs",
    "open_real_outcome_bridge",
    "run_prepared_input_experiment",
    "SCENARIO_DEFINITIONS",
    "SCENARIO_DEFINITIONS_S04",
    "SCIENTIFIC_CLAIMS_SCHEMA",
    "build_scenario_fixture",
    "evaluate_scientific_claims",
    "paired_donor_bootstrap_ci",
    "run_all_15_synthetic_scenarios",
    "run_all_18_synthetic_scenarios",
    "run_integrated_synthetic_experiment",
    "run_single_scenario",
]
