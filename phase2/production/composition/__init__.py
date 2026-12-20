"""Image-only composition feasibility, claim-gating interfaces, and classical proxies (s04)."""
from __future__ import annotations

from phase2.production.composition.assessment import (
    B1_PATCH_GEOMETRY,
    RANKED_CANDIDATES,
    get_composition_feasibility_assessment,
)
from phase2.production.composition.interface import (
    ALL_COMPOSITION_CLAIMS,
    COMPOSITION_TIERS,
    TIER_RANK,
    CompositionEstimate,
    ImageOnlyCompositionEstimator,
    SyntheticCompositionAdapter,
    evaluate_composition_claim_permissions,
)
from phase2.production.composition.proxy_estimators import (
    RUIFROK_FEATURE_NAMES,
    RuifrokStainNucleiEstimator,
    inspect_local_cellvit_checkpoint,
    ruifrok_he_deconvolution,
)

__all__ = [
    "ALL_COMPOSITION_CLAIMS",
    "B1_PATCH_GEOMETRY",
    "COMPOSITION_TIERS",
    "CompositionEstimate",
    "ImageOnlyCompositionEstimator",
    "RANKED_CANDIDATES",
    "RUIFROK_FEATURE_NAMES",
    "RuifrokStainNucleiEstimator",
    "SyntheticCompositionAdapter",
    "TIER_RANK",
    "evaluate_composition_claim_permissions",
    "get_composition_feasibility_assessment",
    "inspect_local_cellvit_checkpoint",
    "ruifrok_he_deconvolution",
]
