"""Independent end-to-end adversarial review suite for MorphOT Phase 2 s03/s04."""
from phase2.production.challenge.adversarial import (
    CHALLENGE_TIERS,
    run_all_adversarial_attacks,
)
from phase2.production.challenge.adversarial_s04 import (
    CHALLENGE_S04_CLASSES,
    run_all_s04_challenges,
    verify_full_qualification_artifacts,
)

__all__ = [
    "CHALLENGE_S04_CLASSES",
    "CHALLENGE_TIERS",
    "run_all_adversarial_attacks",
    "run_all_s04_challenges",
    "verify_full_qualification_artifacts",
]
