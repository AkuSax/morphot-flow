"""Production matched-draw generator, hierarchical tile weighting, and design comparison (s03)."""
from phase2.production.draws.design_comparison import (
    analyze_coded_b1_evidence,
    compare_option_a_vs_option_b,
)
from phase2.production.draws.generator import (
    MatchedDrawPair,
    OuterFoldPlan,
    SplitManifest,
    build_split_manifest,
    generate_matched_draws_for_pool,
)
from phase2.production.draws.weighting import compute_tile_weights

__all__ = [
    "MatchedDrawPair",
    "OuterFoldPlan",
    "SplitManifest",
    "generate_matched_draws_for_pool",
    "build_split_manifest",
    "compute_tile_weights",
    "analyze_coded_b1_evidence",
    "compare_option_a_vs_option_b",
]
