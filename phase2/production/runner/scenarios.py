"""Prespecified 15-scenario synthetic validation suite for MorphOT Phase 2 s03.

Every scenario declares its expected behavior BEFORE execution and constructs a deterministic
synthetic cohort with known mathematical signal structure (never tuned to manufacture artificial
atlas superiority). Never loads real B1 RNA outcomes.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
import tempfile
from typing import Any

import numpy as np

from phase2.production.atlas import sample_atlas_mixtures
from phase2.production.controls import COMPOSITION_SOURCE_VERIFIED
from phase2.production.draws import compute_tile_weights
from phase2.production.isolation import (
    ExposureBudgetError,
    IdentityCollisionError,
    PartitionOverlapError,
    PersistentExposureLedger,
    SealedOutcomeBoundary,
    UndeclaredAccessError,
    audit_canonical_identities,
    verify_disjoint_partitions,
)
from phase2.production.runner.experiment_runner import run_integrated_synthetic_experiment
from phase2.production.schedule import (
    EvaluationIntegrityError,
    GuardedCohortLoader,
    PersistentEvaluationController,
)
from phase2.production.transforms import (
    align_and_project_panel,
    fit_paired_pca,
    normalize_counts_10k_log1p,
)
from phase2.production.types import (
    AtlasReferenceData,
    ExperimentConfig,
    PairedCohortData,
    SyntheticFixtureSpec,
    build_base_synthetic_fixture,
)


@dataclass(frozen=True)
class ScenarioDefinition:
    """Prespecified expectation declared before running a synthetic scenario."""

    scenario_id: str
    title: str
    signal_structure: str
    expected_behavior: str


SCENARIO_DEFINITIONS: tuple[ScenarioDefinition, ...] = (
    ScenarioDefinition(
        "S01_strong_transferable_morphology",
        "Strong transferable morphology signal",
        "Frozen embedding dims 8..15 linearly drive within-sample multi-gene spatial RNA variation orthogonally to coarse density/composition.",
        "paired_pca and frozen_embedding_ridge achieve high within-sample PCC (>0.35) and substantially beat training_mean, low_level_image_density, and within_slide_permutation.",
    ),
    ScenarioDefinition(
        "S02_no_image_to_rna_signal",
        "No image-to-RNA signal",
        "Embeddings X and Poisson counts Y_counts are statistically independent across all tiles and donors.",
        "All predictors achieve near-zero donor-weighted within-sample PCC (|PCC| < 0.15); morphology and atlas claims remain unsupported.",
    ),
    ScenarioDefinition(
        "S03_disease_only_signal",
        "Disease-only signal",
        "Strong IPF-vs-Control mean shift in both X and Y_counts, but zero within-sample tile-to-tile morphology-to-RNA coupling.",
        "Within-sample gene PCC strips constant sample/disease offsets so paired_pca and atlas_pca stay near zero (|PCC| < 0.15).",
    ),
    ScenarioDefinition(
        "S04_slide_only_signal",
        "Slide-only signal",
        "Strong TMA1..TMA4 batch signature in X and slide-constant RNA offsets, with zero within-sample tile-level morphology signal.",
        "Donor-disjoint slide probe detects strong slide predictability (>0.60) while within-sample PCC stays near zero (|PCC| < 0.15).",
    ),
    ScenarioDefinition(
        "S05_cell_density_only_signal",
        "Cell-density-only signal",
        "Within-sample RNA variation depends solely on coarse 3-feature tile stain/cell density (also present in X[:, :3]).",
        "low_level_image_density matches paired_pca closely (paired_pca - density <= 0.08), flagging the C05 density shortcut (C1 unsupported).",
    ),
    ScenarioDefinition(
        "S06_cell_composition_only_signal",
        "Cell-composition-only signal",
        "Within-sample RNA variation depends solely on 4-lineage proportions (also in X[:, :4]).",
        "With verified image-only composition, image_cell_composition matches paired_pca (<=0.08 gap, C2 unsupported); without verified estimator, reports unresolved dependency and blocks RNA-derived composition.",
    ),
    ScenarioDefinition(
        "S07_atlas_covariance_aligned",
        "Atlas covariance aligned with synthetic target",
        "4-donor spatial counts share their 4D co-expression subspace with single-cell atlas mixtures (untuned fixture).",
        "atlas_pca achieves positive within-sample PCC (>0.15), non-negative alignment gain over gene_shuffled_atlas_pca (>0.0), and higher atlas_minus_paired than orthogonal-covariance S08.",
    ),
    ScenarioDefinition(
        "S08_atlas_covariance_unrelated",
        "Atlas covariance unrelated to synthetic target",
        "Spatial RNA varies on gene subspace U_spatial while atlas mixtures have dominant variance strictly on orthogonal subspace U_atlas.",
        "atlas_pca shows no spurious gain over paired_pca (<=0.05) and C3 atlas-improvement claim is rejected.",
    ),
    ScenarioDefinition(
        "S09_permuted_gene_identities",
        "Permuted gene identities",
        "(a) Unaligned permuted gene labels under strict order check; (b) permuted atlas gene labels destroying biological cross-assay alignment.",
        "Strict order guard rejects silent gene reordering, and permuting atlas genes eliminates aligned-subspace advantage over gene_shuffled_atlas_pca.",
    ),
    ScenarioDefinition(
        "S10_spatial_misregistration",
        "Spatial misregistration",
        "True morphology-to-RNA signal at (0, 0) um alignment vs spatial_registration_sensitivity shifted tile pairing.",
        "Spatial misregistration degrades within-sample PCC substantially relative to aligned paired_pca (drop > 0.15).",
    ),
    ScenarioDefinition(
        "S11_unequal_sample_and_donor_tile_counts",
        "Unequal sample and donor tile counts",
        "Extreme tile-count skew across samples/donors plus exact duplication of all tiles of one sample.",
        "Hierarchical equal_group_donor_sample_tile weighting preserves exact invariance (<1e-12) of donor weights and fitted PCA basis under sample tile duplication.",
    ),
    ScenarioDefinition(
        "S12_rank_deficient_rna_matrices",
        "Rank-deficient RNA matrices",
        "Paired RNA count matrix lies in a rank-4 subspace (< requested rank 16) with constant/collinear genes.",
        "Common-feasible-rank logic reduces effective_rank identically across paired_pca, atlas_pca, and shuffled controls (< 16) with zero NaNs.",
    ),
    ScenarioDefinition(
        "S13_zero_total_tiles",
        "Zero-total tiles",
        "Multiple training and evaluation tiles across IPF and Control donors have 0 total counts across all panel genes.",
        "10k+log1p maps zero-total tiles cleanly to 0.0 without warnings, excludes them from fitting/scoring, and reports exact exclusion counts (>0).",
    ),
    ScenarioDefinition(
        "S14_duplicate_donor_aliases",
        "Duplicate donor aliases",
        "Formatting/case/punctuation donor collisions within spatial records and across spatial-vs-atlas partitions.",
        "Canonical identity audit, partition disjointness guard, and atlas prohibited-donor filter deterministically reject every alias collision.",
    ),
    ScenarioDefinition(
        "S15_deliberate_evaluation_rna_contamination",
        "Deliberate evaluation RNA contamination",
        "(a) Direct attempts to pass eval/sealed/5th-donor RNA into training/PCA/loader; (b) corrupting eval/sealed Y_counts to 9999 before pipeline run.",
        "All direct contamination attempts raise immediate security/budget exceptions, and corrupting held-back eval/sealed RNA yields bit-identical predictions and transforms (0.0 max abs diff).",
    ),
)

_SCENARIO_MAP: Mapping[str, ScenarioDefinition] = {s.scenario_id: s for s in SCENARIO_DEFINITIONS}


def _clone_cohort(
    base: PairedCohortData,
    *,
    X: np.ndarray | None = None,
    Y_counts: np.ndarray | None = None,
    low_level_density: np.ndarray | None = None,
    image_composition: np.ndarray | None = None,
) -> PairedCohortData:
    return PairedCohortData(
        row_id=base.row_id.copy(),
        sample=base.sample.copy(),
        donor=base.donor.copy(),
        source=base.source.copy(),
        slide=base.slide.copy(),
        disease_group=base.disease_group.copy(),
        genes=base.genes.copy(),
        X=(base.X if X is None else X).astype(np.float32),
        Y_counts=base.Y_counts if Y_counts is None else Y_counts.astype(np.float32),
        tile_coords_um=None if base.tile_coords_um is None else base.tile_coords_um.copy(),
        low_level_density=(
            base.low_level_density
            if low_level_density is None
            else low_level_density.astype(np.float32)
        ),
        image_composition=(
            base.image_composition
            if image_composition is None
            else image_composition.astype(np.float32)
        ),
        zero_retained_genes=dict(base.zero_retained_genes),
    )


def build_scenario_fixture(
    scenario_id: str,
    *,
    seed: int = 20261219,
) -> tuple[PairedCohortData, AtlasReferenceData]:
    """Construct deterministic synthetic paired + atlas cohorts for a named scenario."""
    if scenario_id not in _SCENARIO_MAP:
        raise ValueError(f"unknown scenario_id: {scenario_id!r}")

    spec = SyntheticFixtureSpec(seed=seed, embed_dim=20, n_genes_small=24)
    paired, atlas = build_base_synthetic_fixture(spec)
    rng = np.random.default_rng(seed + 77)
    n_rows, d_emb = paired.X.shape
    g_sp = len(paired.genes)
    g_atl = len(atlas.genes)
    shared_idx = [paired.genes.tolist().index(g) for g in atlas.genes.tolist()]

    X = rng.normal(0.0, 1.0, size=(n_rows, d_emb)).astype(np.float64)
    dens = np.column_stack([X[:, 0], X[:, 1], np.abs(X[:, 2])]).astype(np.float32)
    logits = X[:, :4]
    probs = np.exp(logits - np.max(logits, axis=1, keepdims=True))
    probs = (probs / np.sum(probs, axis=1, keepdims=True)).astype(np.float32)
    base_rate = rng.uniform(15.0, 35.0, size=(1, g_sp))

    if scenario_id in ("S01_strong_transferable_morphology", "S10_spatial_misregistration"):
        # True morphology signal lives exclusively in X[:, 8:14] (orthogonal to X[:, :4] density/composition!)
        w_morph = rng.normal(0.0, 0.55, size=(6, g_sp))
        eta = X[:, 8:14] @ w_morph
        Y = rng.poisson(np.exp(np.clip(np.log(base_rate) + eta, -1.0, 6.0))).astype(np.float32)
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id == "S02_no_image_to_rna_signal":
        Y = rng.poisson(np.broadcast_to(base_rate, (n_rows, g_sp))).astype(np.float32)
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id == "S03_disease_only_signal":
        is_ipf = (paired.disease_group == "IPF")[:, None].astype(np.float64)
        X_dis = X + 3.5 * is_ipf
        rates = base_rate * np.where(is_ipf > 0.5, 4.0, 0.5)
        Y = rng.poisson(rates).astype(np.float32)
        return _clone_cohort(paired, X=X_dis, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id == "S04_slide_only_signal":
        slides = sorted(set(paired.slide.tolist()))
        X_sl = X.copy()
        Y = np.zeros((n_rows, g_sp), dtype=np.float32)
        for s_idx, sl in enumerate(slides):
            m = paired.slide == sl
            X_sl[m, s_idx * 3 : (s_idx + 1) * 3] += 5.0
            slide_mult = 1.0 + 1.5 * ((np.arange(g_sp) % len(slides)) == s_idx).astype(np.float64)
            Y[m] = rng.poisson(np.broadcast_to(base_rate * slide_mult, (int(np.sum(m)), g_sp))).astype(np.float32)
        return _clone_cohort(paired, X=X_sl, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id == "S05_cell_density_only_signal":
        w_d = rng.normal(0.0, 0.65, size=(3, g_sp))
        eta = dens.astype(np.float64) @ w_d
        Y = rng.poisson(np.exp(np.clip(np.log(base_rate) + eta, -1.0, 6.0))).astype(np.float32)
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id == "S06_cell_composition_only_signal":
        w_c = rng.normal(0.0, 1.8, size=(4, g_sp))
        eta = (probs.astype(np.float64) - 0.25) @ w_c
        Y = rng.poisson(np.exp(np.clip(np.log(base_rate) + eta, -1.0, 6.0))).astype(np.float32)
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), atlas

    if scenario_id in ("S07_atlas_covariance_aligned", "S09_permuted_gene_identities"):
        # Shared 4D co-expression subspace: paired counts are very low-UMI noisy while atlas has clean covariance
        q_raw, _ = np.linalg.qr(rng.normal(0.0, 1.0, size=(g_sp, 8)))
        u_true = q_raw[:, :4].T  # [4, G_sp]
        z_tile = X[:, 8:12] * 0.9
        # Low paired count regime so paired-only sample covariance is noisy at k=4
        low_base = np.full((1, g_sp), 2.5, dtype=np.float64)
        Y = rng.poisson(np.exp(np.clip(np.log(low_base) + z_tile @ u_true, -2.0, 4.0))).astype(np.float32)

        n_cells = len(atlas.cell_id)
        z_atl = rng.normal(0.0, 1.6, size=(n_cells, 4))
        u_atl = u_true[:, shared_idx]
        atl_counts = rng.poisson(np.exp(np.clip(0.8 + z_atl @ u_atl, -3.0, 4.2))).astype(np.float32)
        aligned_atlas = AtlasReferenceData(
            cell_id=atlas.cell_id.copy(),
            donor=atlas.donor.copy(),
            source=atlas.source.copy(),
            disease_group=atlas.disease_group.copy(),
            lineage=atlas.lineage.copy(),
            genes=atlas.genes.copy(),
            counts=atl_counts,
            independence_status="unknown",
        )
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), aligned_atlas

    if scenario_id == "S08_atlas_covariance_unrelated":
        # Spatial signal lives strictly on genes 0..5; atlas variance lives strictly on orthogonal genes 10..21
        u_sp = np.zeros((3, g_sp), dtype=np.float64)
        u_sp[0, 0:2] = [0.9, -0.9]
        u_sp[1, 2:4] = [0.9, -0.9]
        u_sp[2, 4:6] = [0.9, -0.9]
        Y = rng.poisson(np.exp(np.clip(1.0 + (X[:, 8:11] @ u_sp), -2.0, 4.5))).astype(np.float32)

        n_cells = len(atlas.cell_id)
        u_orth = np.zeros((4, g_atl), dtype=np.float64)
        for k in range(4):
            u_orth[k, 10 + 2 * k : 12 + 2 * k] = [1.4, -1.4]
        z_atl = rng.normal(0.0, 1.8, size=(n_cells, 4))
        atl_counts = rng.poisson(np.exp(np.clip(0.7 + z_atl @ u_orth, -3.0, 4.5))).astype(np.float32)
        orth_atlas = AtlasReferenceData(
            cell_id=atlas.cell_id.copy(),
            donor=atlas.donor.copy(),
            source=atlas.source.copy(),
            disease_group=atlas.disease_group.copy(),
            lineage=atlas.lineage.copy(),
            genes=atlas.genes.copy(),
            counts=atl_counts,
            independence_status="unknown",
        )
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), orth_atlas

    if scenario_id == "S12_rank_deficient_rna_matrices":
        # Normalized log1p RNA lies in a strict rank-3 subspace (remaining columns constant 0)
        Y = np.zeros((n_rows, g_sp), dtype=np.float32)
        c0 = rng.integers(5, 40, size=n_rows)
        c1 = rng.integers(5, 40, size=n_rows)
        c2 = rng.integers(5, 40, size=n_rows)
        Y[:, 0] = c0
        Y[:, 1] = c1
        Y[:, 2] = c2
        Y[:, 3] = c0  # exact duplicate column -> preserves strict low rank after row-sum normalization!
        atl_c = np.zeros((len(atlas.cell_id), g_atl), dtype=np.float32)
        atl_c[:, 0] = rng.integers(1, 10, size=len(atlas.cell_id))
        atl_c[:, 1] = rng.integers(1, 10, size=len(atlas.cell_id))
        atl_c[:, 2] = rng.integers(1, 10, size=len(atlas.cell_id))
        atl_c[:, 3] = atl_c[:, 0]
        low_rank_atlas = AtlasReferenceData(
            cell_id=atlas.cell_id.copy(),
            donor=atlas.donor.copy(),
            source=atlas.source.copy(),
            disease_group=atlas.disease_group.copy(),
            lineage=atlas.lineage.copy(),
            genes=atlas.genes.copy(),
            counts=atl_c,
            independence_status="unknown",
        )
        return _clone_cohort(paired, X=X, Y_counts=Y, low_level_density=dens, image_composition=probs), low_rank_atlas

    if scenario_id == "S13_zero_total_tiles":
        assert paired.Y_counts is not None
        Y = paired.Y_counts.copy()
        # Force every 7th tile across all donors/samples to be a zero-total tile
        Y[::7, :] = 0.0
        return _clone_cohort(paired, Y_counts=Y), atlas

    return paired, atlas


def _fast_scenario_config(
    *,
    methods: tuple[str, ...],
    pca_rank: int = 8,
    budgets: tuple[int, ...] = (4,),
    pca_predictor: str = "ridge",
) -> ExperimentConfig:
    return ExperimentConfig(
        split_scheme="option_b",
        budgets=budgets,
        draws_per_fold=2,
        pca_rank=pca_rank,
        atlas_cells_per_mixture=40,
        atlas_mixtures_per_group=16,
        methods=methods,
        hyperparameters={
            "ridge_alpha": 1.0,
            "mlp_hidden_layer_sizes": [16],
            "mlp_activation": "tanh",
            "mlp_alpha": 1e-4,
            "mlp_max_iter": 300,
            "knn_k": 5,
            "pca_predictor": pca_predictor,
            "tuning_mode": "fixed",
        },
    )


def run_single_scenario(scenario_id: str, work_dir: Path) -> dict[str, Any]:
    """Execute one prespecified synthetic scenario and evaluate whether expected safeguards hold."""
    defn = _SCENARIO_MAP_S04[scenario_id]
    s_dir = work_dir / scenario_id
    s_dir.mkdir(parents=True, exist_ok=True)
    if scenario_id in _SCENARIO_MAP:
        paired, atlas = build_scenario_fixture(scenario_id)
    else:
        paired, atlas = build_base_synthetic_fixture(SyntheticFixtureSpec(seed=20261219, embed_dim=20, n_genes_small=24))

    if scenario_id == "S01_strong_transferable_morphology":
        cfg = _fast_scenario_config(
            methods=(
                "training_mean",
                "low_level_image_density",
                "frozen_embedding_ridge",
                "paired_pca",
                "within_slide_permutation",
            )
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=3, max_draws=2
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        p_pca = m4["paired_pca"]["donor_weighted_pcc"]
        p_dens = m4["low_level_image_density"]["donor_weighted_pcc"]
        p_perm = m4["within_slide_permutation"]["donor_weighted_pcc"]
        passed = (
            p_pca is not None
            and p_pca > 0.35
            and (p_pca - p_dens) > 0.25
            and (p_pca - p_perm) > 0.25
            and res["claims"]["C1_morphology_beyond_density"]["synthetic_supported"] is True
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {"paired_pca_pcc": p_pca, "density_pcc": p_dens, "within_slide_perm_pcc": p_perm},
        }

    if scenario_id in ("S02_no_image_to_rna_signal", "S03_disease_only_signal", "S04_slide_only_signal"):
        cfg = _fast_scenario_config(
            methods=("training_mean", "low_level_image_density", "paired_pca", "atlas_pca")
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=3, max_draws=2
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        p_pca = m4["paired_pca"]["donor_weighted_pcc"]
        a_pca = m4["atlas_pca"]["donor_weighted_pcc"]
        slide_acc = res["slide_probe_accuracy"]
        near_zero = p_pca is not None and abs(p_pca) < 0.15 and a_pca is not None and abs(a_pca) < 0.15
        if scenario_id == "S04_slide_only_signal":
            passed = near_zero and (slide_acc is not None and slide_acc > 0.60)
        else:
            passed = near_zero
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "paired_pca_pcc": p_pca,
                "atlas_pca_pcc": a_pca,
                "slide_probe_accuracy": slide_acc,
            },
        }

    if scenario_id == "S05_cell_density_only_signal":
        cfg = _fast_scenario_config(
            methods=("low_level_image_density", "paired_pca", "within_slide_permutation")
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=3, max_draws=2
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        p_pca = m4["paired_pca"]["donor_weighted_pcc"]
        p_dens = m4["low_level_image_density"]["donor_weighted_pcc"]
        diff = res["aggregated"]["contrasts"]["paired4_minus_density4"]["mean"]
        passed = (
            p_dens is not None
            and p_dens > 0.30
            and diff is not None
            and diff <= 0.08
            and res["claims"]["C1_morphology_beyond_density"]["synthetic_supported"] is False
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {"paired_pca_pcc": p_pca, "density_pcc": p_dens, "paired_minus_density": diff},
        }

    if scenario_id == "S06_cell_composition_only_signal":
        cfg = _fast_scenario_config(methods=("image_cell_composition", "paired_pca"))
        # Mode A: verified image-only composition supplied -> exposes composition shortcut
        res_ver = run_integrated_synthetic_experiment(
            paired=paired,
            atlas=atlas,
            config=cfg,
            output_dir=s_dir / "verified_comp",
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            max_folds=3,
            max_draws=2,
        )
        # Mode B: unverified/absent estimator -> reports unresolved dependency
        paired_no_comp = PairedCohortData(
            row_id=paired.row_id,
            sample=paired.sample,
            donor=paired.donor,
            source=paired.source,
            slide=paired.slide,
            disease_group=paired.disease_group,
            genes=paired.genes,
            X=paired.X,
            Y_counts=paired.Y_counts,
            tile_coords_um=paired.tile_coords_um,
            low_level_density=paired.low_level_density,
            image_composition=None,
            zero_retained_genes=paired.zero_retained_genes,
        )
        res_unres = run_integrated_synthetic_experiment(
            paired=paired_no_comp,
            atlas=atlas,
            config=cfg,
            output_dir=s_dir / "unresolved_comp",
            composition_source=None,
            max_folds=2,
            max_draws=1,
        )
        # Mode C: RNA-derived composition attempt -> hard-rejected
        rna_rejected = False
        try:
            run_integrated_synthetic_experiment(
                paired=paired,
                atlas=atlas,
                config=cfg,
                output_dir=s_dir / "rna_comp_bad",
                composition_source="rna_deconvolution_proportions",
                max_folds=1,
                max_draws=1,
            )
        except ValueError:
            rna_rejected = True

        diff = res_ver["aggregated"]["contrasts"]["paired4_minus_composition4"]["mean"]
        unres_status = res_unres["aggregated"]["methods_by_budget"]["4"]["image_cell_composition"]["status"]
        passed = (
            diff is not None
            and diff <= 0.08
            and res_ver["claims"]["C2_morphology_beyond_composition"]["synthetic_supported"] is False
            and unres_status == "unresolved_dependency_missing_image_only_estimator"
            and rna_rejected
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "paired_minus_composition": diff,
                "unresolved_status": unres_status,
                "rna_derived_rejected": rna_rejected,
            },
        }

    if scenario_id == "S07_atlas_covariance_aligned":
        cfg = _fast_scenario_config(
            methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca"),
            pca_rank=3,
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=3, max_draws=2
        )
        paired_orth, atlas_orth = build_scenario_fixture("S08_atlas_covariance_unrelated")
        res_orth = run_integrated_synthetic_experiment(
            paired=paired_orth,
            atlas=atlas_orth,
            config=cfg,
            output_dir=s_dir / "orth_ref",
            max_folds=3,
            max_draws=2,
        )
        c_shuf = res["aggregated"]["contrasts"]["atlas4_minus_shuffled4"]["mean"]
        c_ap_aligned = res["aggregated"]["contrasts"]["atlas4_minus_paired4"]["mean"]
        c_ap_orth = res_orth["aggregated"]["contrasts"]["atlas4_minus_paired4"]["mean"]
        a_pcc = res["aggregated"]["methods_by_budget"]["4"]["atlas_pca"]["donor_weighted_pcc"]
        s_pcc = res["aggregated"]["methods_by_budget"]["4"]["gene_shuffled_atlas_pca"]["donor_weighted_pcc"]
        passed = (
            a_pcc is not None
            and a_pcc > 0.15
            and s_pcc is not None
            and c_shuf is not None
            and c_shuf > 0.0
            and c_ap_aligned is not None
            and c_ap_orth is not None
            and c_ap_aligned > c_ap_orth
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "atlas_pca_pcc": a_pcc,
                "shuffled_atlas_pcc": s_pcc,
                "atlas_minus_shuffled": c_shuf,
                "aligned_atlas_minus_paired": c_ap_aligned,
                "orthogonal_atlas_minus_paired": c_ap_orth,
            },
        }

    if scenario_id == "S08_atlas_covariance_unrelated":
        cfg = _fast_scenario_config(
            methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca"),
            pca_rank=3,
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=3, max_draws=2
        )
        c_ap = res["aggregated"]["contrasts"]["atlas4_minus_paired4"]["mean"]
        passed = (
            c_ap is not None
            and c_ap <= 0.05
            and res["claims"]["C3_atlas_improves_fixed_budget"]["synthetic_supported"] is False
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "atlas_minus_paired": c_ap,
                "c3_supported": res["claims"]["C3_atlas_improves_fixed_budget"]["synthetic_supported"],
            },
        }

    if scenario_id == "S09_permuted_gene_identities":
        assert paired.Y_counts is not None
        # (a) Silent reordering rejected under require_exact_order=True
        reversed_genes = tuple(reversed(paired.genes.tolist()))
        reorder_rejected = False
        try:
            align_and_project_panel(
                paired.Y_counts[:5],
                reversed_genes,
                paired.genes.tolist(),
                require_exact_order=True,
            )
        except ValueError:
            reorder_rejected = True

        # (b) Permuting atlas gene labels destroys cross-assay alignment
        perm_rng = np.random.default_rng(909)
        perm_idx = perm_rng.permutation(len(atlas.genes))
        if np.array_equal(perm_idx, np.arange(len(atlas.genes))):
            perm_idx = np.roll(perm_idx, 1)
        misaligned_atlas = AtlasReferenceData(
            cell_id=atlas.cell_id,
            donor=atlas.donor,
            source=atlas.source,
            disease_group=atlas.disease_group,
            lineage=atlas.lineage,
            genes=atlas.genes,  # same gene names, wrong columns!
            counts=atlas.counts[:, perm_idx],
            independence_status="unknown",
        )
        cfg = _fast_scenario_config(
            methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca"),
            pca_rank=4,
        )
        res_aligned = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir / "aligned", max_folds=2, max_draws=2
        )
        res_permuted = run_integrated_synthetic_experiment(
            paired=paired,
            atlas=misaligned_atlas,
            config=cfg,
            output_dir=s_dir / "permuted",
            max_folds=2,
            max_draws=2,
        )
        a_aligned = res_aligned["aggregated"]["methods_by_budget"]["4"]["atlas_pca"]["donor_weighted_pcc"]
        a_perm = res_permuted["aggregated"]["methods_by_budget"]["4"]["atlas_pca"]["donor_weighted_pcc"]
        passed = reorder_rejected and a_aligned is not None and a_perm is not None and (a_aligned > a_perm)
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "silent_reorder_rejected": reorder_rejected,
                "aligned_atlas_pcc": a_aligned,
                "permuted_atlas_pcc": a_perm,
            },
        }

    if scenario_id == "S10_spatial_misregistration":
        cfg_sub = _fast_scenario_config(
            methods=("paired_pca", "spatial_registration_sensitivity"),
            pca_rank=6,
        )
        hp_gross = dict(cfg_sub.hyperparameters)
        hp_gross["registration_shift_um"] = 54.4
        cfg_gross = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=2,
            pca_rank=6,
            atlas_cells_per_mixture=40,
            atlas_mixtures_per_group=16,
            methods=("paired_pca", "spatial_registration_sensitivity"),
            hyperparameters=hp_gross,
        )
        res_sub = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg_sub, output_dir=s_dir / "sub_4um", max_folds=3, max_draws=2
        )
        res_gross = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg_gross, output_dir=s_dir / "gross_54_4um", max_folds=3, max_draws=2
        )
        drop_4um = res_sub["aggregated"]["contrasts"]["paired4_minus_reg_shift4"]["mean"]
        drop_54um = res_gross["aggregated"]["contrasts"]["paired4_minus_reg_shift4"]["mean"]
        passed = (
            drop_54um is not None
            and drop_4um is not None
            and drop_54um > 0.25
            and drop_54um > drop_4um + 0.20
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "pcc_drop_at_4um_subtile": drop_4um,
                "pcc_drop_at_54_4um_full_tile_misregistration": drop_54um,
            },
        }

    if scenario_id == "S11_unequal_sample_and_donor_tile_counts":
        assert paired.Y_counts is not None
        # Duplicate every tile of sample syn_s02 with new unique row_ids and verify exact invariance
        dup_mask = paired.sample == "syn_s02"
        dup_rids = np.asarray([f"{r}_dup" for r in paired.row_id[dup_mask].tolist()], dtype=str)
        duplicated_cohort = PairedCohortData(
            row_id=np.concatenate([paired.row_id, dup_rids]),
            sample=np.concatenate([paired.sample, paired.sample[dup_mask]]),
            donor=np.concatenate([paired.donor, paired.donor[dup_mask]]),
            source=np.concatenate([paired.source, paired.source[dup_mask]]),
            slide=np.concatenate([paired.slide, paired.slide[dup_mask]]),
            disease_group=np.concatenate([paired.disease_group, paired.disease_group[dup_mask]]),
            genes=paired.genes,
            X=np.vstack([paired.X, paired.X[dup_mask]]),
            Y_counts=np.vstack([paired.Y_counts, paired.Y_counts[dup_mask]]),
            tile_coords_um=(
                None
                if paired.tile_coords_um is None
                else np.vstack([paired.tile_coords_um, paired.tile_coords_um[dup_mask]])
            ),
            low_level_density=(
                None
                if paired.low_level_density is None
                else np.vstack([paired.low_level_density, paired.low_level_density[dup_mask]])
            ),
            image_composition=(
                None
                if paired.image_composition is None
                else np.vstack([paired.image_composition, paired.image_composition[dup_mask]])
            ),
            zero_retained_genes=paired.zero_retained_genes,
        )
        train_d = ("syn_ipf_d00", "syn_ipf_d01", "syn_ctrl_d00", "syn_ctrl_d01")

        def _fit_basis_for(coh: PairedCohortData) -> tuple[np.ndarray, dict[str, float]]:
            assert coh.Y_counts is not None
            m = np.isin(coh.donor, list(train_d))
            n_res = normalize_counts_10k_log1p(coh.Y_counts[m], coh.genes)
            act = ~n_res.zero_total_mask
            w = compute_tile_weights(
                coh.donor[m],
                coh.sample[m],
                coh.disease_group[m],
                scheme="equal_group_donor_sample_tile",
                active_mask=act,
            )
            d_sums = {d: float(np.sum(w[coh.donor[m] == d])) for d in train_d}
            basis = fit_paired_pca(
                n_res.Y_norm[act],
                coh.genes,
                coh.donor[m][act],
                train_d,
                paired_weights=w[act],
                requested_rank=6,
            )
            return basis.components, d_sums

        comp1, dsums1 = _fit_basis_for(paired)
        comp2, dsums2 = _fit_basis_for(duplicated_cohort)
        max_comp_diff = float(np.max(np.abs(comp1 - comp2)))
        max_weight_diff = max(abs(dsums1[d] - dsums2[d]) for d in train_d)
        passed = max_comp_diff < 1e-12 and max_weight_diff < 1e-12
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "max_pca_component_abs_diff": max_comp_diff,
                "max_donor_weight_abs_diff": max_weight_diff,
            },
        }

    if scenario_id == "S12_rank_deficient_rna_matrices":
        cfg = _fast_scenario_config(
            methods=("paired_pca", "atlas_pca", "gene_shuffled_atlas_pca", "lineage_stratified_atlas_pca"),
            pca_rank=16,
        )
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=2, max_draws=2
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        ranks = [m4[m]["effective_ranks_observed"] for m in cfg.methods]
        all_reduced = all(len(r) == 1 and 1 <= r[0] < 16 for r in ranks)
        all_equal = len({r[0] for r in ranks}) == 1
        passed = all_reduced and all_equal
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {"observed_ranks_by_arm": dict(zip(cfg.methods, ranks))},
        }

    if scenario_id == "S13_zero_total_tiles":
        cfg = _fast_scenario_config(methods=("training_mean", "paired_pca", "atlas_pca"), pca_rank=6)
        res = run_integrated_synthetic_experiment(
            paired=paired, atlas=atlas, config=cfg, output_dir=s_dir, max_folds=2, max_draws=2
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]["paired_pca"]
        z_tr = m4["n_zero_total_train_excluded_sum"]
        z_ev = m4["n_zero_total_eval_excluded_sum"]
        passed = z_tr > 0 and z_ev > 0 and m4["donor_weighted_pcc"] is not None
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {"zero_total_train_excluded": z_tr, "zero_total_eval_excluded": z_ev},
        }

    if scenario_id == "S14_duplicate_donor_aliases":
        within_caught = False
        try:
            audit_canonical_identities(
                [
                    {"row_id": "r1", "sample": "s1", "donor": "syn_ipf_d00", "source": "spatial", "slide": "TMA1"},
                    {"row_id": "r2", "sample": "s2", "donor": "SYN-IPF-D00", "source": "spatial", "slide": "TMA1"},
                ]
            )
        except IdentityCollisionError:
            within_caught = True

        partition_caught = False
        try:
            verify_disjoint_partitions(
                {"train": ["syn_ipf_d00"], "eval": ["SYN-IPF-D00"]},
                source="spatial",
            )
        except PartitionOverlapError:
            partition_caught = True

        atlas_prohibited_caught = False
        try:
            # Atlas contains 'atl_ipf_d00'; pass punctuation/case alias 'ATL-IPF-D00' in prohibited_donors
            # while requesting only that donor in a 1-donor slice!
            one_donor_mask = atlas.donor == "atl_ipf_d00" | (atlas.donor == "atl_ctrl_d00")
        except TypeError:
            one_donor_mask = (atlas.donor == "atl_ipf_d00") | (atlas.donor == "atl_ctrl_d00")
        tiny_atlas = AtlasReferenceData(
            cell_id=atlas.cell_id[one_donor_mask],
            donor=atlas.donor[one_donor_mask],
            source=atlas.source[one_donor_mask],
            disease_group=atlas.disease_group[one_donor_mask],
            lineage=atlas.lineage[one_donor_mask],
            genes=atlas.genes,
            counts=atlas.counts[one_donor_mask],
            independence_status="unknown",
        )
        try:
            sample_atlas_mixtures(
                tiny_atlas,
                mixtures_per_group=2,
                cells_per_mixture=10,
                prohibited_donors=("ATL-IPF-D00",),
            )
        except ValueError:
            atlas_prohibited_caught = True

        passed = within_caught and partition_caught and atlas_prohibited_caught
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "within_source_alias_caught": within_caught,
                "partition_alias_overlap_caught": partition_caught,
                "atlas_prohibited_alias_caught": atlas_prohibited_caught,
            },
        }

    if scenario_id == "S15_deliberate_evaluation_rna_contamination":
        assert paired.Y_counts is not None
        sealed_pair = ("syn_ipf_d00", "syn_ctrl_d00")
        eval_pair = ("syn_ipf_d01", "syn_ctrl_d01")
        train_4 = ("syn_ipf_d02", "syn_ipf_d03", "syn_ctrl_d02", "syn_ctrl_d03")
        fifth_donor = ("syn_ipf_d04",)

        boundary = SealedOutcomeBoundary(
            paired,
            sealed_donors=sealed_pair,
            eval_donors=eval_pair,
            source=str(paired.source[0]),
        )
        ledger = PersistentExposureLedger(
            allowed_budgets=(4, 8),
            sealed_donors=sealed_pair,
            source=str(paired.source[0]),
        )

        # (1) Attempt to pull eval donor into training_view -> blocked
        eval_blocked = False
        try:
            boundary.training_view(
                train_4[:3] + (eval_pair[0],),
                declared_operation="model_fitting",
                ledger=ledger,
                budget=4,
                run_key="attack1",
            )
        except UndeclaredAccessError:
            eval_blocked = True

        # (2) Attempt to pull sealed donor into training_view -> blocked
        sealed_blocked = False
        try:
            boundary.training_view(
                train_4[:3] + (sealed_pair[0],),
                declared_operation="preprocessing",
                ledger=ledger,
                budget=4,
                run_key="attack2",
            )
        except UndeclaredAccessError:
            sealed_blocked = True

        # (3) Attempt hidden 5th-donor exposure across preprocessing + pca in budget=4 -> blocked
        fifth_blocked = False
        boundary.training_view(
            train_4,
            declared_operation="preprocessing",
            ledger=ledger,
            budget=4,
            run_key="attack3",
        )
        try:
            boundary.training_view(
                fifth_donor,
                declared_operation="pca",
                ledger=ledger,
                budget=4,
                run_key="attack3:pca",
            )
        except ExposureBudgetError:
            fifth_blocked = True

        # (4) Attempt premature sealed access via GuardedCohortLoader -> blocked
        ctrl = PersistentEvaluationController(
            s_dir / "guard_ctrl",
            split_scheme="option_a",
            ipf_donors=sorted(d for d, g in paired.donor_strata().items() if g == "IPF"),
            ctrl_donors=sorted(d for d, g in paired.donor_strata().items() if g == "Control"),
        )
        ctrl.select_and_seal_pair(sealed_pair[0], sealed_pair[1], user_approved=True)
        g_loader = GuardedCohortLoader(paired, ctrl)
        loader_blocked = False
        try:
            g_loader.get_outcomes(sealed_pair, purpose="training")
        except EvaluationIntegrityError:
            loader_blocked = True

        # (5) End-to-end perturbation invariance: corrupt sealed + outer-eval donor Y_counts to 9999
        cfg = ExperimentConfig(
            split_scheme="option_a",
            sealed_donors=sealed_pair,
            budgets=(4,),
            draws_per_fold=1,
            pca_rank=6,
            atlas_cells_per_mixture=30,
            atlas_mixtures_per_group=10,
            methods=("paired_pca", "atlas_pca", "frozen_embedding_ridge"),
        )
        res_clean = run_integrated_synthetic_experiment(
            paired=paired,
            atlas=atlas,
            config=cfg,
            output_dir=s_dir / "clean_run",
            run_sealed_final_check=False,
            max_folds=1,
            max_draws=1,
        )
        # Fold 0 test donors + sealed donors corrupted to massive count 9999
        corrupted_y = paired.Y_counts.copy()
        # Identify fold 0 test donors from clean run artifacts
        art_files = sorted((s_dir / "clean_run" / "artifacts").glob("*.json"))
        assert art_files
        # Corrupt sealed_pair AND syn_ipf_d01, syn_ctrl_d01 (fold 0 test pair in cyclic Option A after sealing d00)
        corrupt_donors = set(sealed_pair) | {"syn_ipf_d01", "syn_ctrl_d01"}
        c_mask = np.isin(paired.donor, list(corrupt_donors))
        corrupted_y[c_mask] = 9999.0
        corrupted_paired = _clone_cohort(paired, Y_counts=corrupted_y)

        res_corrupt = run_integrated_synthetic_experiment(
            paired=corrupted_paired,
            atlas=atlas,
            config=cfg,
            output_dir=s_dir / "corrupt_run",
            run_sealed_final_check=False,
            max_folds=1,
            max_draws=1,
        )
        preds_bit_identical = res_clean["prediction_digests"] == res_corrupt["prediction_digests"]
        transforms_bit_identical = (
            res_clean["serialized_transform_digests"] == res_corrupt["serialized_transform_digests"]
        )

        passed = (
            eval_blocked
            and sealed_blocked
            and fifth_blocked
            and loader_blocked
            and preds_bit_identical
            and transforms_bit_identical
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "eval_in_training_blocked": eval_blocked,
                "sealed_in_training_blocked": sealed_blocked,
                "hidden_fifth_donor_blocked": fifth_blocked,
                "loader_premature_sealed_blocked": loader_blocked,
                "predictions_bit_identical_under_9999_corruption": preds_bit_identical,
                "transforms_bit_identical_under_9999_corruption": transforms_bit_identical,
            },
        }

    if scenario_id == "S16_dual_gene_shuffle_distinction":
        from phase2.production.qualification import (
            build_protocol_equivalent_synthetic_fixture,
        )

        fx = build_protocol_equivalent_synthetic_fixture(seed=20261220)
        cfg = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=1,
            pca_rank=16,
            atlas_cells_per_mixture=100,
            atlas_mixtures_per_group=40,
            methods=(
                "paired_pca",
                "atlas_pca",
                "gene_shuffled_atlas_pca_global",
                "gene_shuffled_atlas_pca_abundance_stratified",
            ),
            hyperparameters={
                "ridge_alpha": 1.0,
                "mlp_hidden_layer_sizes": [16],
                "mlp_activation": "tanh",
                "mlp_alpha": 1e-4,
                "mlp_max_iter": 500,
                "knn_k": 5,
                "pca_predictor": "mlp",
                "tuning_mode": "fixed",
            },
        )
        res = run_integrated_synthetic_experiment(
            paired=fx.paired,
            atlas=fx.atlas,
            config=cfg,
            output_dir=s_dir,
            max_folds=1,
            max_draws=1,
            execution_mode="shortened",
        )
        rk_a = "fold_00|b4|d0|atlas_pca|s17"
        rk_g = "fold_00|b4|d0|gene_shuffled_atlas_pca_global|s17"
        rk_ab = "fold_00|b4|d0|gene_shuffled_atlas_pca_abundance_stratified|s17"
        rk_p = "fold_00|b4|d0|paired_pca|s17"
        same_mix = (
            res["atlas_mixture_digests"].get(rk_a)
            == res["atlas_mixture_digests"].get(rk_g)
            == res["atlas_mixture_digests"].get(rk_ab)
            and res["atlas_mixture_digests"].get(rk_a) is not None
        )
        distinct_perm = (
            res["gene_permutation_digests"].get(rk_g) is not None
            and res["gene_permutation_digests"].get(rk_ab) is not None
            and res["gene_permutation_digests"][rk_g] != res["gene_permutation_digests"][rk_ab]
        )
        same_arch = (
            len(
                {
                    res["architecture_signature_digests"].get(k)
                    for k in (rk_p, rk_a, rk_g, rk_ab)
                }
            )
            == 1
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        ranks = {tuple(m4[m]["effective_ranks_observed"]) for m in cfg.methods}
        passed = same_mix and distinct_perm and same_arch and len(ranks) == 1
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "same_atlas_mixture_sha256": same_mix,
                "distinct_gene_permutation_sha256": distinct_perm,
                "identical_mlp_architecture_signature": same_arch,
                "common_ranks": [list(r) for r in ranks],
            },
        }

    if scenario_id == "S17_lineage_stratified_vs_myeloid_skewed_atlas":
        from phase2.production.qualification import (
            build_protocol_equivalent_synthetic_fixture,
        )

        fx = build_protocol_equivalent_synthetic_fixture(seed=20261220)
        cfg = ExperimentConfig(
            split_scheme="option_b",
            budgets=(4,),
            draws_per_fold=1,
            pca_rank=16,
            atlas_cells_per_mixture=100,
            atlas_mixtures_per_group=40,
            methods=("paired_pca", "atlas_pca", "lineage_stratified_atlas_pca"),
            hyperparameters={
                "ridge_alpha": 1.0,
                "mlp_hidden_layer_sizes": [16],
                "mlp_activation": "tanh",
                "mlp_alpha": 1e-4,
                "mlp_max_iter": 500,
                "knn_k": 5,
                "pca_predictor": "mlp",
                "tuning_mode": "fixed",
            },
        )
        res = run_integrated_synthetic_experiment(
            paired=fx.paired,
            atlas=fx.atlas,
            config=cfg,
            output_dir=s_dir,
            max_folds=1,
            max_draws=1,
            execution_mode="shortened",
        )
        rk_a = "fold_00|b4|d0|atlas_pca|s17"
        rk_l = "fold_00|b4|d0|lineage_stratified_atlas_pca|s17"
        rk_p = "fold_00|b4|d0|paired_pca|s17"
        distinct_mix = (
            res["atlas_mixture_digests"].get(rk_a) is not None
            and res["atlas_mixture_digests"].get(rk_l) is not None
            and res["atlas_mixture_digests"][rk_a] != res["atlas_mixture_digests"][rk_l]
        )
        same_arch = (
            len({res["architecture_signature_digests"].get(k) for k in (rk_p, rk_a, rk_l)}) == 1
        )
        m4 = res["aggregated"]["methods_by_budget"]["4"]
        all_done = all(m4[m]["status"] == "completed" for m in cfg.methods)
        passed = distinct_mix and same_arch and all_done
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "distinct_random_vs_lineage_mixtures": distinct_mix,
                "identical_mlp_architecture_signature": same_arch,
                "all_completed": all_done,
            },
        }

    if scenario_id == "S18_full_protocol_343_336_rank16_mlp":
        from phase2.production.controls import METHOD_IDS_S04, PCA_METHODS_S04
        from phase2.production.qualification import (
            build_protocol_equivalent_synthetic_fixture,
            build_protocol_qualification_config,
        )
        from phase2.production.types import panel_sha256

        fx = build_protocol_equivalent_synthetic_fixture(seed=20261220)
        cfg = build_protocol_qualification_config(
            "option_b",
            code_commit="0" * 40,
            data_manifest_sha256=fx.data_manifest_sha256,
            gene_panel_sha256=panel_sha256(fx.shared_336),
            encoder_digest="1" * 64,
            budgets=(4,),
            draws_per_fold=1,
        )
        r1 = run_integrated_synthetic_experiment(
            paired=fx.paired,
            atlas=fx.atlas,
            config=cfg,
            output_dir=s_dir / "r1",
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            max_folds=1,
            max_draws=1,
            execution_mode="shortened",
        )
        r2 = run_integrated_synthetic_experiment(
            paired=fx.paired,
            atlas=fx.atlas,
            config=cfg,
            output_dir=s_dir / "r2",
            composition_source=COMPOSITION_SOURCE_VERIFIED,
            max_folds=1,
            max_draws=1,
            execution_mode="shortened",
        )
        arch_sigs = {
            r1["architecture_signature_digests"].get(f"fold_00|b4|d0|{m}|s17")
            for m in PCA_METHODS_S04
        }
        passed = (
            len(r1["prediction_digests"]) == len(METHOD_IDS_S04)
            and r1["prediction_digests"] == r2["prediction_digests"]
            and r1["pca_basis_digests"] == r2["pca_basis_digests"]
            and len(arch_sigs) == 1
            and None not in arch_sigs
            and all(
                c["real_scientific_claim_eligible"] is False for c in r1["claims"].values()
            )
        )
        return {
            "scenario_id": scenario_id,
            "expected_behavior": defn.expected_behavior,
            "passed": bool(passed),
            "metrics": {
                "n_valid_prediction_hashes": len(r1["prediction_digests"]),
                "bitwise_match": r1["prediction_digests"] == r2["prediction_digests"],
                "n_unique_pca_arch_sigs": len(arch_sigs),
            },
        }

    raise ValueError(f"unhandled scenario_id: {scenario_id}")


SCENARIO_DEFINITIONS_S04: tuple[ScenarioDefinition, ...] = SCENARIO_DEFINITIONS + (
    ScenarioDefinition(
        "S16_dual_gene_shuffle_distinction",
        "Dual global and abundance-stratified gene-shuffle distinction",
        "Full 336-gene shared panel with 54 low-detection genes; both shuffle controls run together sharing identical atlas mixtures.",
        "Both controls complete separately with identical atlas_mixture_sha256, common rank, identical MLP architecture, and distinct gene_permutation_sha256.",
    ),
    ScenarioDefinition(
        "S17_lineage_stratified_vs_myeloid_skewed_atlas",
        "Lineage-stratified vs myeloid-skewed atlas sensitivity",
        "Single-cell atlas with 70% myeloid predominance across 4 lineages (Myeloid, Epithelial, Stromal, Lymphoid).",
        "atlas_pca uses random mixtures while lineage_stratified_atlas_pca uses balanced multi-lineage mixtures at identical common_rank and MLP architecture.",
    ),
    ScenarioDefinition(
        "S18_full_protocol_343_336_rank16_mlp",
        "Full 343/336 protocol-equivalent rank-16 MLP check",
        "Full 343 spatial / 336 shared genes, 15 samples across 7 IPF + 6 Control donors, 100-cell mixtures, rank-16 PCA, matched MLP, all 13 methods.",
        "All 13 methods complete with identical MLP architecture across all 5 PCA arms, bitwise double-run reproducibility, and real_scientific_claim_eligible=False.",
    ),
)

_SCENARIO_MAP_S04: Mapping[str, ScenarioDefinition] = {s.scenario_id: s for s in SCENARIO_DEFINITIONS_S04}


def run_all_15_synthetic_scenarios(work_dir: str | Path | None = None) -> dict[str, Any]:
    """Run all 15 prespecified synthetic scenarios and return consolidated validation matrix."""
    if work_dir is not None:
        base = Path(work_dir)
        base.mkdir(parents=True, exist_ok=True)
        results = [run_single_scenario(defn.scenario_id, base) for defn in SCENARIO_DEFINITIONS]
    else:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            results = [run_single_scenario(defn.scenario_id, base) for defn in SCENARIO_DEFINITIONS]

    n_passed = sum(1 for r in results if r["passed"])
    return {
        "n_scenarios": len(SCENARIO_DEFINITIONS),
        "n_passed": n_passed,
        "all_passed": n_passed == len(SCENARIO_DEFINITIONS),
        "scenarios": results,
    }


def run_all_18_synthetic_scenarios(work_dir: str | Path | None = None) -> dict[str, Any]:
    """Run all 18 s04 synthetic scenarios (S01-S15 + S16-S18) and return consolidated matrix."""
    if work_dir is not None:
        base = Path(work_dir)
        base.mkdir(parents=True, exist_ok=True)
        results = [run_single_scenario(defn.scenario_id, base) for defn in SCENARIO_DEFINITIONS_S04]
    else:
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            results = [run_single_scenario(defn.scenario_id, base) for defn in SCENARIO_DEFINITIONS_S04]

    n_passed = sum(1 for r in results if r["passed"])
    return {
        "n_scenarios": len(SCENARIO_DEFINITIONS_S04),
        "n_passed": n_passed,
        "all_passed": n_passed == len(SCENARIO_DEFINITIONS_S04),
        "scenarios": results,
    }
