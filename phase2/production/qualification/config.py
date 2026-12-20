"""Full protocol-equivalent ExperimentConfig builder and S16-S18 scenario specs (s04)."""
from __future__ import annotations

from typing import Any

from phase2.production.controls import METHOD_IDS_S04
from phase2.production.types import ExperimentConfig, validate_nonempty_token

PROTOCOL_MLP_HYPERPARAMETERS: dict[str, Any] = {
    "ridge_alpha": 1.0,
    "mlp_hidden_layer_sizes": [16],
    "mlp_activation": "tanh",
    "mlp_alpha": 1e-4,
    "mlp_max_iter": 500,
    "mlp_tol": 1e-4,
    "knn_k": 5,
    "pca_predictor": "mlp",
    "density_predictor": "ridge",
    "composition_predictor": "ridge",
    "registration_shift_um": 4.0,
    "registration_tile_pitch_um": 54.4,
    "registration_shift_axis": "x",
    "gene_shuffle_n_strata": 4,
    "gene_shuffle_low_detection_mode": "own_stratum",
    "within_slide_permute_scope": "sample",
    "tuning_mode": "fixed",
}

# Scenario extensions S16-S18 documented here for Wave 2 coordinator wiring into scenarios.py.
SCENARIO_EXTENSIONS_S16_S18: tuple[dict[str, str], ...] = (
    {
        "scenario_id": "S16_dual_gene_shuffle_distinction",
        "title": "Dual global and abundance-stratified gene-shuffle distinction",
        "signal_structure": (
            "Full 336-gene shared panel with 54 low-detection genes; both "
            "gene_shuffled_atlas_pca_global and gene_shuffled_atlas_pca_abundance_stratified "
            "run in the SAME comparison matrix call sharing identical atlas mixture memberships."
        ),
        "expected_behavior": (
            "Both controls complete separately with identical atlas_mixture_sha256, identical "
            "common effective_rank, identical PCA MLP architecture_signature, and DISTINCT "
            "shuffle_mode and gene_permutation_sha256 values."
        ),
    },
    {
        "scenario_id": "S17_lineage_stratified_vs_myeloid_skewed_atlas",
        "title": "Lineage-stratified vs myeloid-skewed atlas sensitivity",
        "signal_structure": (
            "Single-cell atlas with 70% myeloid predominance and >=200 cells/donor across "
            "4 lineages (Myeloid, Epithelial, Stromal, Lymphoid)."
        ),
        "expected_behavior": (
            "atlas_pca uses natural myeloid-skewed random mixtures while "
            "lineage_stratified_atlas_pca produces balanced multi-lineage mixtures "
            "(~0.25 each lineage) at identical common_rank and MLP architecture_signature."
        ),
    },
    {
        "scenario_id": "S18_full_protocol_343_336_rank16_mlp",
        "title": "Full 343/336 protocol-equivalent rank-16 MLP check",
        "signal_structure": (
            "Full 343 ordered spatial genes, 336 exact shared atlas genes, 15 samples across "
            "7 IPF + 6 Control donors on 4 TMAs, zero-total tiles in both groups, zero-retained "
            "VPREB3 in syn_sB19, 100-cell mixtures without replacement, rank-16 PCA with matched MLP."
        ),
        "expected_behavior": (
            "All 13 methods execute cleanly with zero warnings under -W error, identical "
            "architecture_signature across all 5 PCA arms, and bitwise reproducible "
            "predictions and PCA basis digests across independent double runs."
        ),
    },
)


def build_protocol_qualification_config(
    split_scheme: str,
    *,
    code_commit: str,
    data_manifest_sha256: str,
    gene_panel_sha256: str,
    encoder_digest: str,
    sealed_donors: tuple[str, str] | None = None,
    budgets: tuple[int, ...] = (4, 8),
    draws_per_fold: int = 5,
    pca_rank: int = 16,
    atlas_cells_per_mixture: int = 100,
    atlas_mixtures_per_group: int = 40,
    model_seed: int = 17,
    draw_seed: int = 0,
    atlas_mixture_seed: int = 29,
    control_shuffle_seed: int = 43,
) -> ExperimentConfig:
    """Build the full January 20 protocol-equivalent ``ExperimentConfig`` (all 13 methods).

    Supports both ``option_a`` (requires ``sealed_donors`` pair) and ``option_b``
    (``sealed_donors=None``).
    """
    validate_nonempty_token(code_commit, "code_commit")
    validate_nonempty_token(data_manifest_sha256, "data_manifest_sha256")
    validate_nonempty_token(gene_panel_sha256, "gene_panel_sha256")
    validate_nonempty_token(encoder_digest, "encoder_digest")

    if split_scheme == "option_a" and sealed_donors is None:
        raise ValueError("option_a requires sealed_donors=(ipf_donor, ctrl_donor)")

    return ExperimentConfig(
        split_scheme=split_scheme,
        pairing_mode="cyclic",
        protocol_rule="v2_retain_b19",
        panel_mode="shared_336",
        weighting_scheme="equal_group_donor_sample_tile",
        budgets=tuple(int(b) for b in budgets),
        draws_per_fold=int(draws_per_fold),
        draw_seed=int(draw_seed),
        model_seed=int(model_seed),
        atlas_mixture_seed=int(atlas_mixture_seed),
        control_shuffle_seed=int(control_shuffle_seed),
        norm_target_total=10_000.0,
        pca_rank=int(pca_rank),
        atlas_cells_per_mixture=int(atlas_cells_per_mixture),
        atlas_mixtures_per_group=int(atlas_mixtures_per_group),
        atlas_sampling_with_replacement=False,
        atlas_lineage_stratified=False,
        atlas_independence_status="unknown",
        encoder_name="synthetic-protocol-qualification-v1",
        encoder_digest=encoder_digest,
        hyperparameters=dict(PROTOCOL_MLP_HYPERPARAMETERS),
        methods=METHOD_IDS_S04,
        code_commit=code_commit,
        data_manifest_sha256=data_manifest_sha256,
        gene_panel_sha256=gene_panel_sha256,
        sealed_donors=sealed_donors,
    )
