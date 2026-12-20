"""Reusable baseline predictors, scientific control specs, and perturbation controls (s03).

Reuses ``phase2.models.fit_predict`` and ``phase2.production.transforms.FeatureScaler``
wherever compatible. Never introduces optimal transport, flow matching, or RNA-derived
composition shortcuts.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from types import MappingProxyType
from typing import Any
import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import Ridge
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from phase2.models import fit_predict
from phase2.production.transforms.pca import FittedPCABasis
from phase2.production.transforms.rna import FeatureScaler, _normalize_row_weights
from phase2.production.types import (
    validate_1d_id_array,
    validate_2d_float_array,
    validate_nonempty_token,
)

COMPOSITION_SOURCE_VERIFIED = "image_only_verified"

DEFAULT_HYPERPARAMETERS: dict[str, Any] = {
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
    "gene_shuffle_mode": "global",
    "gene_shuffle_n_strata": 4,
    "gene_shuffle_low_detection_mode": "own_stratum",
    "within_slide_permute_scope": "sample",
    "tuning_mode": "fixed",
}

METHOD_IDS: tuple[str, ...] = (
    "training_mean",
    "low_level_image_density",
    "image_cell_composition",
    "frozen_embedding_ridge",
    "frozen_embedding_mlp",
    "knn5_cosine",
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca",
    "lineage_stratified_atlas_pca",
    "within_slide_permutation",
    "spatial_registration_sensitivity",
)

METHOD_IDS_S04: tuple[str, ...] = (
    "training_mean",
    "low_level_image_density",
    "image_cell_composition",
    "frozen_embedding_ridge",
    "frozen_embedding_mlp",
    "knn5_cosine",
    "paired_pca",
    "atlas_pca",
    "gene_shuffled_atlas_pca_global",
    "gene_shuffled_atlas_pca_abundance_stratified",
    "lineage_stratified_atlas_pca",
    "within_slide_permutation",
    "spatial_registration_sensitivity",
)


@dataclass(frozen=True)
class ControlSpec:
    """Scientific control specification documenting what each method falsifies."""

    method_id: str
    alternative_explanation_tested: str
    weakens_morphology_claim_if: str
    weakens_atlas_claim_if: str
    unsupported_interpretation: str

    def to_dict(self) -> dict[str, str]:
        return asdict(self)


_RAW_CONTROL_SPECS: tuple[ControlSpec, ...] = (
    ControlSpec(
        method_id="training_mean",
        alternative_explanation_tested=(
            "Constant cross-tile mean expression offset and library-level baseline MSE."
        ),
        weakens_morphology_claim_if=(
            "Frozen-embedding predictors fail to achieve positive within-sample gene PCC "
            "or lower MSE than the training-mean predictor (whose PCC is 0.0 on variable genes)."
        ),
        weakens_atlas_claim_if=(
            "Neither paired_pca nor atlas_pca outperforms training_mean on held-out donors."
        ),
        unsupported_interpretation=(
            "Beating training_mean in MSE alone does not demonstrate transferable within-sample "
            "spatial RNA morphology."
        ),
    ),
    ControlSpec(
        method_id="low_level_image_density",
        alternative_explanation_tested=(
            "Coarse stain, intensity, texture, or foreground cellularity density shortcuts "
            "unrelated to specific molecular morphology."
        ),
        weakens_morphology_claim_if=(
            "Frozen-embedding models fail to exceed low-level image-only density features "
            "in within-sample gene PCC across development donors."
        ),
        weakens_atlas_claim_if=(
            "Atlas-assisted PCA gains disappear relative to a low-level image-density predictor "
            "with identical evaluation splits."
        ),
        unsupported_interpretation=(
            "Cannot substitute for an image-only cell-composition estimator or rule out all "
            "high-order morphological confounders."
        ),
    ),
    ControlSpec(
        method_id="image_cell_composition",
        alternative_explanation_tested=(
            "Coarse cell-type proportion shifts inferred strictly from H&E images rather than "
            "sub-type or niche-specific molecular morphology."
        ),
        weakens_morphology_claim_if=(
            "Frozen-embedding predictors add no transferable within-sample PCC over a verified "
            "image-only cell-composition baseline."
        ),
        weakens_atlas_claim_if=(
            "Atlas-assisted RNA subspace gains do not improve upon image-only composition regression."
        ),
        unsupported_interpretation=(
            "Unverified or RNA-derived cell fractions are strictly prohibited and invalid; "
            "missing estimator must remain marked unresolved."
        ),
    ),
    ControlSpec(
        method_id="frozen_embedding_ridge",
        alternative_explanation_tested=(
            "Whether linear regression on frozen pathology embeddings already captures the "
            "transferable within-sample RNA signal without nonlinear MLP capacity or PCA."
        ),
        weakens_morphology_claim_if=(
            "Linear frozen-embedding Ridge performs at or below low_level_image_density "
            "or within_slide_permutation null levels."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to outperform direct fixed-hyperparameter frozen_embedding_ridge "
            "at the same donor budget."
        ),
        unsupported_interpretation=(
            "Fixed alpha=1.0 Ridge does not constitute a fully tuned competitive ceiling; "
            "do not extrapolate to optimally tuned linear models."
        ),
    ),
    ControlSpec(
        method_id="frozen_embedding_mlp",
        alternative_explanation_tested=(
            "Whether a direct nonlinear MLP on frozen embeddings matches or exceeds PCA-bottleneck "
            "models without external single-cell atlas covariance."
        ),
        weakens_morphology_claim_if=(
            "Direct MLP fails to outperform low_level_image_density or collapses under "
            "within_slide_permutation."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to outperform direct frozen_embedding_mlp at matched donor splits "
            "and fixed model seed."
        ),
        unsupported_interpretation=(
            "Direct MLP with fixed architecture is an exploratory benchmark, not evidence "
            "that complex architectures or flow matching are required."
        ),
    ),
    ControlSpec(
        method_id="knn5_cosine",
        alternative_explanation_tested=(
            "Non-parametric nearest-neighbor template retrieval in standardized frozen-embedding "
            "space without learned regression weights or atlas covariance."
        ),
        weakens_morphology_claim_if=(
            "5-NN cosine retrieval matches low_level_image_density or fails to generalize "
            "above zero within-sample PCC."
        ),
        weakens_atlas_claim_if=(
            "Simple 5-NN cosine retrieval matches or exceeds atlas_pca at matched donor budgets."
        ),
        unsupported_interpretation=(
            "Retrieval performance reflects patch similarity coverage of small training draws "
            "and cannot be interpreted as mechanistic cell-level matching."
        ),
    ),
    ControlSpec(
        method_id="paired_pca",
        alternative_explanation_tested=(
            "Pure rank-K linear subspace regularization fitted exclusively on paired training RNA "
            "without any external single-cell atlas information."
        ),
        weakens_morphology_claim_if=(
            "paired_pca fails to outperform training_mean, low_level_image_density, or "
            "within_slide_permutation."
        ),
        weakens_atlas_claim_if=(
            "paired_pca matches or outperforms atlas_pca at the exact same common feasible rank K, "
            "predictor capacity, hyperparameters, and mu_paired reconstruction."
        ),
        unsupported_interpretation=(
            "Low-rank PCA gain alone does not distinguish biological subspace structure from "
            "generic variance-reduction regularization."
        ),
    ),
    ControlSpec(
        method_id="atlas_pca",
        alternative_explanation_tested=(
            "Primary hypothesis: 50/50 separately-centered single-cell atlas-assisted PCA basis "
            "improves transferable gene prediction over paired_pca at identical rank and capacity."
        ),
        weakens_morphology_claim_if=(
            "atlas_pca fails to beat low_level_image_density or within_slide_permutation controls."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to beat paired_pca, gene_shuffled_atlas_pca, or competitive direct "
            "baselines, or loses gains under lineage stratification."
        ),
        unsupported_interpretation=(
            "Even a positive delta_PCC on B1 with unknown GSE136831 donor independence is "
            "exploratory feasibility only, never confirmatory label savings."
        ),
    ),
    ControlSpec(
        method_id="gene_shuffled_atlas_pca",
        alternative_explanation_tested=(
            "Generic covariance shrinkage, rank regularization, or sparsity-tier artifacts "
            "from adding external matrices with broken biological gene-to-gene alignment."
        ),
        weakens_morphology_claim_if=(
            "N/A directly for morphology; primarily tests the atlas alignment mechanism."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to clearly beat both global deranged and abundance-stratified "
            "gene-shuffled atlas controls sharing identical cell memberships."
        ),
        unsupported_interpretation=(
            "Beating a global gene shuffle alone does not rule out expression-abundance or "
            "low-detection gene artifacts unless abundance-stratified controls are also cleared."
        ),
    ),
    ControlSpec(
        method_id="lineage_stratified_atlas_pca",
        alternative_explanation_tested=(
            "Sensitivity to GSE136831 random-mixture myeloid predominance (68-77% myeloid) "
            "versus balanced multi-lineage tissue composition."
        ),
        weakens_morphology_claim_if=(
            "N/A directly for morphology; evaluates atlas lineage-composition sensitivity."
        ),
        weakens_atlas_claim_if=(
            "Atlas advantage disappears or reverses sign when mixtures are balanced across "
            "cell lineages rather than randomly sampled."
        ),
        unsupported_interpretation=(
            "Lineage-stratified single-cell mixtures still lack measured spatial neighborhoods "
            "and do not establish true tissue niches."
        ),
    ),
    ControlSpec(
        method_id="within_slide_permutation",
        alternative_explanation_tested=(
            "Spurious sample-level expression marginal matching, donor-level shifts, or "
            "pipeline leakage unrelated to tile-specific spatial pairing."
        ),
        weakens_morphology_claim_if=(
            "Unpermuted frozen-embedding models fail to substantially outperform models trained "
            "on within-sample permuted image-to-RNA pairs."
        ),
        weakens_atlas_claim_if=(
            "Atlas-assisted PCA retains apparent advantage over paired_pca under permuted "
            "image-to-RNA tile pairing."
        ),
        unsupported_interpretation=(
            "Null performance under within-sample permutation does not guarantee absence of "
            "cross-sample batch or slide confounding."
        ),
    ),
    ControlSpec(
        method_id="spatial_registration_sensitivity",
        alternative_explanation_tested=(
            "Sensitivity of RNA prediction to plausible micro-scale spatial misregistration "
            "(+/-2 um and +/-4 um boundary flux or 54.4 um grid offset) without eval-RNA tuning."
        ),
        weakens_morphology_claim_if=(
            "Sub-tile registration shifts (+/-2 to +/-4 um) collapse baseline PCC disproportionately "
            "or invert method ordering."
        ),
        weakens_atlas_claim_if=(
            "Atlas-minus-paired delta_PCC flips sign under plausible +/-2 or +/-4 um boundary-flux "
            "perturbations."
        ),
        unsupported_interpretation=(
            "Simulated boundary-flux shifts do not replace manual landmark verification of the "
            "288 blinded overlays for non-rigid warp."
        ),
    ),
)

SCIENTIFIC_CONTROL_SPECS: Mapping[str, ControlSpec] = MappingProxyType(
    {spec.method_id: spec for spec in _RAW_CONTROL_SPECS}
)

_S04_SHUFFLE_SPECS: tuple[ControlSpec, ...] = (
    ControlSpec(
        method_id="gene_shuffled_atlas_pca_global",
        alternative_explanation_tested=(
            "Generic covariance shrinkage or rank regularization from adding an external matrix "
            "with globally deranged gene-to-gene alignment and identical mixture cell memberships."
        ),
        weakens_morphology_claim_if=(
            "N/A directly for morphology; primarily tests the atlas gene-alignment mechanism."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to clearly beat globally deranged gene_shuffled_atlas_pca_global "
            "sharing identical cell memberships and predictor architecture."
        ),
        unsupported_interpretation=(
            "Beating a global gene shuffle alone does not rule out expression-abundance or "
            "low-detection gene artifacts unless gene_shuffled_atlas_pca_abundance_stratified "
            "is also cleared."
        ),
    ),
    ControlSpec(
        method_id="gene_shuffled_atlas_pca_abundance_stratified",
        alternative_explanation_tested=(
            "Expression-abundance tier and low-detection sparsity artifacts (e.g., 54 <1% "
            "low-detection genes) in atlas-assisted PCA with identical mixture cell memberships."
        ),
        weakens_morphology_claim_if=(
            "N/A directly for morphology; primarily tests abundance-tier confounding in atlas PCA."
        ),
        weakens_atlas_claim_if=(
            "atlas_pca fails to clearly beat abundance-stratified "
            "gene_shuffled_atlas_pca_abundance_stratified sharing identical cell memberships."
        ),
        unsupported_interpretation=(
            "Clearing abundance-stratified shuffling still does not establish spatial niche "
            "fidelity or biological donor independence from GSE136831."
        ),
    ),
)

EXTENDED_CONTROL_SPECS: Mapping[str, ControlSpec] = MappingProxyType(
    {
        **{spec.method_id: spec for spec in _RAW_CONTROL_SPECS},
        **{spec.method_id: spec for spec in _S04_SHUFFLE_SPECS},
    }
)


def _validate_seed(seed: int, name: str = "seed") -> int:
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or not (0 <= int(seed) < 2**32):
        raise ValueError(f"{name} must be an integer in [0, 2**32)")
    return int(seed)


def _merge_hyperparameters(hyperparameters: Mapping[str, Any] | None) -> dict[str, Any]:
    merged = dict(DEFAULT_HYPERPARAMETERS)
    if hyperparameters is not None:
        if not isinstance(hyperparameters, Mapping):
            raise ValueError("hyperparameters must be a mapping")
        for key, value in hyperparameters.items():
            merged[str(key)] = value
    return merged


def _is_uniform_weight(weights: np.ndarray | None) -> bool:
    if weights is None:
        return True
    if weights.size <= 1:
        return True
    return bool(np.allclose(weights, weights[0], rtol=1e-12, atol=1e-12))


def _collapse_exact_duplicate_rows(
    X_tr: np.ndarray,
    Y_tr: np.ndarray,
    w_norm: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Collapse exact duplicate ``(X_tr, Y_tr)`` rows in order of first appearance, summing weights.

    Guarantees exact mathematical invariance when all tiles of a sample are duplicated while
    keeping distinct tiles with identical features untouched.
    """
    n = X_tr.shape[0]
    if n <= 1:
        return X_tr, Y_tr, w_norm
    seen: dict[bytes, int] = {}
    unique_indices: list[int] = []
    summed_w: list[float] = []
    x_c = np.ascontiguousarray(X_tr, dtype=np.float64)
    y_c = np.ascontiguousarray(Y_tr, dtype=np.float64)
    for i in range(n):
        key = x_c[i].tobytes() + b"|" + y_c[i].tobytes()
        pos = seen.get(key)
        wi = 1.0 / n if w_norm is None else float(w_norm[i])
        if pos is None:
            seen[key] = len(unique_indices)
            unique_indices.append(i)
            summed_w.append(wi)
        else:
            summed_w[pos] += wi
    if len(unique_indices) == n:
        return X_tr, Y_tr, w_norm
    idx_arr = np.asarray(unique_indices, dtype=np.int64)
    if w_norm is None:
        return X_tr[idx_arr], Y_tr[idx_arr], None
    w_arr = np.asarray(summed_w, dtype=np.float64)
    w_arr = w_arr / float(np.sum(w_arr))
    return X_tr[idx_arr], Y_tr[idx_arr], w_arr


def validate_composition_source(
    composition_source: str | None,
    *,
    has_composition_array: bool,
    composition_provenance: Mapping[str, Any] | None = None,
) -> None:
    """Strictly reject any RNA-derived or unverified cell-composition features.

    Only ``composition_source == "image_only_verified"`` is permitted.
    """
    if composition_provenance is not None:
        if not isinstance(composition_provenance, Mapping):
            raise ValueError("composition_provenance must be a mapping when provided")
        for key, val in composition_provenance.items():
            val_str = str(val).casefold()
            key_str = str(key).casefold()
            if key_str in ("uses_rna", "uses_eval_rna", "rna_derived") and bool(val):
                raise ValueError(
                    f"image_cell_composition rejects RNA-derived/eval-RNA provenance ({key}={val!r})"
                )
            if key_str == "source_modality" and "rna" in val_str:
                raise ValueError(
                    f"image_cell_composition rejects RNA-derived modality ({key}={val!r})"
                )

    if composition_source is None:
        if has_composition_array:
            raise ValueError(
                "image_cell_composition requires composition_source='image_only_verified' "
                "when image_composition is supplied"
            )
        return

    if not isinstance(composition_source, str) or not composition_source.strip():
        raise ValueError("composition_source must be a non-empty string or None")

    norm = composition_source.strip().casefold()
    if "rna" in norm:
        raise ValueError(
            f"image_cell_composition hard-rejects RNA-derived composition_source: {composition_source!r}"
        )
    if norm != COMPOSITION_SOURCE_VERIFIED:
        raise ValueError(
            f"image_cell_composition requires composition_source={COMPOSITION_SOURCE_VERIFIED!r}; "
            f"got {composition_source!r}"
        )


def predict_training_mean(
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_eval: np.ndarray,
    *,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Predict training mean (reusing ``phase2.models.fit_predict`` when unweighted)."""
    s = _validate_seed(seed)
    X_tr = validate_2d_float_array(X_train, "X_train", dtype=np.float64)
    Y_tr = validate_2d_float_array(Y_train, "Y_train", n_rows=X_tr.shape[0], dtype=np.float64)
    X_ev = validate_2d_float_array(X_eval, "X_eval", n_cols=X_tr.shape[1], allow_zero_rows=True, dtype=np.float64)
    if X_ev.shape[0] == 0:
        return np.empty((0, Y_tr.shape[1]), dtype=np.float64)

    w_norm = None if sample_weight is None else _normalize_row_weights(sample_weight, X_tr.shape[0])
    if _is_uniform_weight(w_norm):
        return fit_predict("mean", X_tr, Y_tr, X_ev, seed=s)

    mean_vec = w_norm @ Y_tr
    pred = np.broadcast_to(mean_vec, (X_ev.shape[0], Y_tr.shape[1])).copy()
    if not np.isfinite(pred).all():
        raise ValueError("training_mean produced non-finite predictions")
    return pred


def predict_frozen_embedding_ridge(
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_eval: np.ndarray,
    *,
    alpha: float = 1.0,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Fit standardized Ridge regression with fixed ``alpha``."""
    s = _validate_seed(seed)
    if isinstance(alpha, bool) or not np.isfinite(alpha) or float(alpha) < 0.0:
        raise ValueError("alpha must be a finite nonnegative float")
    X_tr = validate_2d_float_array(X_train, "X_train", dtype=np.float64)
    Y_tr = validate_2d_float_array(Y_train, "Y_train", n_rows=X_tr.shape[0], dtype=np.float64)
    X_ev = validate_2d_float_array(X_eval, "X_eval", n_cols=X_tr.shape[1], allow_zero_rows=True, dtype=np.float64)
    if X_ev.shape[0] == 0:
        return np.empty((0, Y_tr.shape[1]), dtype=np.float64)

    w_norm = None if sample_weight is None else _normalize_row_weights(sample_weight, X_tr.shape[0])
    if sample_weight is None and float(alpha) == 1.0:
        return fit_predict("ridge", X_tr, Y_tr, X_ev, seed=s)
    X_u, Y_u, w_u = _collapse_exact_duplicate_rows(X_tr, Y_tr, w_norm)
    if _is_uniform_weight(w_u) and X_u.shape[0] == X_tr.shape[0] and float(alpha) == 1.0:
        return fit_predict("ridge", X_u, Y_u, X_ev, seed=s)

    with threadpool_limits(limits=1, user_api="blas"):
        scaler = StandardScaler().fit(X_u, sample_weight=w_u)
        Z_tr = scaler.transform(X_u)
        Z_ev = scaler.transform(X_ev)
        model = Ridge(alpha=float(alpha), fit_intercept=True, solver="auto")
        fit_w = None if w_u is None else w_u * float(X_u.shape[0])
        model.fit(Z_tr, Y_u, sample_weight=fit_w)
        pred = np.asarray(model.predict(Z_ev), dtype=np.float64).reshape((X_ev.shape[0], Y_tr.shape[1]))
    if not np.isfinite(pred).all():
        raise ValueError("ridge produced non-finite predictions")
    return pred


def predict_frozen_embedding_mlp(
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_eval: np.ndarray,
    *,
    hidden_layer_sizes: Sequence[int] = (16,),
    activation: str = "tanh",
    alpha: float = 1e-4,
    max_iter: int = 500,
    tol: float = 1e-4,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Fit standardized MLPRegressor with fixed architecture, sample weights, and seed."""
    s = _validate_seed(seed)
    hls = tuple(int(h) for h in hidden_layer_sizes)
    if not hls or any(h <= 0 for h in hls):
        raise ValueError("hidden_layer_sizes must contain positive integers")

    X_tr = validate_2d_float_array(X_train, "X_train", dtype=np.float64)
    Y_tr = validate_2d_float_array(Y_train, "Y_train", n_rows=X_tr.shape[0], dtype=np.float64)
    X_ev = validate_2d_float_array(X_eval, "X_eval", n_cols=X_tr.shape[1], allow_zero_rows=True, dtype=np.float64)
    if X_ev.shape[0] == 0:
        return np.empty((0, Y_tr.shape[1]), dtype=np.float64)

    w_norm = None if sample_weight is None else _normalize_row_weights(sample_weight, X_tr.shape[0])
    if (
        sample_weight is None
        and hls == (16,)
        and activation == "tanh"
        and float(alpha) == 1e-4
        and int(max_iter) == 500
        and float(tol) == 1e-4
    ):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            return fit_predict("mlp", X_tr, Y_tr, X_ev, seed=s)

    X_u, Y_u, w_u = _collapse_exact_duplicate_rows(X_tr, Y_tr, w_norm)
    if (
        _is_uniform_weight(w_u)
        and X_u.shape[0] == X_tr.shape[0]
        and hls == (16,)
        and activation == "tanh"
        and float(alpha) == 1e-4
        and int(max_iter) == 500
        and float(tol) == 1e-4
    ):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            return fit_predict("mlp", X_u, Y_u, X_ev, seed=s)

    with threadpool_limits(limits=1, user_api="blas"):
        scaler = StandardScaler().fit(X_u, sample_weight=w_u)
        model = MLPRegressor(
            hidden_layer_sizes=hls,
            activation=activation,
            solver="lbfgs",
            alpha=float(alpha),
            max_iter=int(max_iter),
            tol=float(tol),
            random_state=s,
        )
        target = Y_u[:, 0] if Y_u.shape[1] == 1 else Y_u
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            model.fit(scaler.transform(X_u), target, sample_weight=w_u)
        pred = np.asarray(model.predict(scaler.transform(X_ev)), dtype=np.float64).reshape(
            (X_ev.shape[0], Y_tr.shape[1])
        )
    if not np.isfinite(pred).all():
        raise ValueError("mlp produced non-finite predictions")
    return pred


def predict_low_level_density(
    density_train: np.ndarray,
    Y_train: np.ndarray,
    density_eval: np.ndarray,
    *,
    predictor: str = "ridge",
    alpha: float = 1.0,
    hidden_layer_sizes: Sequence[int] = (16,),
    activation: str = "tanh",
    mlp_alpha: float = 1e-4,
    max_iter: int = 500,
    tol: float = 1e-4,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Predict RNA strictly from low-level image-only summary density features."""
    if predictor == "ridge":
        return predict_frozen_embedding_ridge(
            density_train,
            Y_train,
            density_eval,
            alpha=alpha,
            sample_weight=sample_weight,
            seed=seed,
        )
    if predictor == "mlp":
        return predict_frozen_embedding_mlp(
            density_train,
            Y_train,
            density_eval,
            hidden_layer_sizes=hidden_layer_sizes,
            activation=activation,
            alpha=mlp_alpha,
            max_iter=max_iter,
            tol=tol,
            sample_weight=sample_weight,
            seed=seed,
        )
    raise ValueError(f"unsupported density_predictor: {predictor!r}")


def predict_image_cell_composition(
    comp_train: np.ndarray,
    Y_train: np.ndarray,
    comp_eval: np.ndarray,
    *,
    composition_source: str,
    composition_provenance: Mapping[str, Any] | None = None,
    predictor: str = "ridge",
    alpha: float = 1.0,
    hidden_layer_sizes: Sequence[int] = (16,),
    activation: str = "tanh",
    mlp_alpha: float = 1e-4,
    max_iter: int = 500,
    tol: float = 1e-4,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Predict RNA from verified image-only cell-composition features."""
    validate_composition_source(
        composition_source,
        has_composition_array=True,
        composition_provenance=composition_provenance,
    )
    if predictor == "ridge":
        return predict_frozen_embedding_ridge(
            comp_train,
            Y_train,
            comp_eval,
            alpha=alpha,
            sample_weight=sample_weight,
            seed=seed,
        )
    if predictor == "mlp":
        return predict_frozen_embedding_mlp(
            comp_train,
            Y_train,
            comp_eval,
            hidden_layer_sizes=hidden_layer_sizes,
            activation=activation,
            alpha=mlp_alpha,
            max_iter=max_iter,
            tol=tol,
            sample_weight=sample_weight,
            seed=seed,
        )
    raise ValueError(f"unsupported composition_predictor: {predictor!r}")


def predict_knn5_cosine(
    X_train: np.ndarray,
    Y_train: np.ndarray,
    X_eval: np.ndarray,
    *,
    train_donors: Sequence[str] | np.ndarray | None = None,
    allowed_train_donors: Sequence[str] | None = None,
    sample_weight: np.ndarray | None = None,
    k: int = 5,
) -> tuple[np.ndarray, int]:
    """Retrieve average RNA of ``k`` nearest distinct training patches by cosine similarity.

    Standardizes embeddings strictly on ``X_train`` (honoring ``sample_weight`` and collapsing
    exact duplicate ``(X, Y)`` tiles so duplicating sample tiles cannot hijack neighbor slots),
    handles zero-norm vectors safely without NaN or division-by-zero warnings, and breaks ties
    deterministically by training row order.
    """
    if isinstance(k, bool) or not isinstance(k, (int, np.integer)) or int(k) <= 0:
        raise ValueError("k must be a positive integer")
    X_tr = validate_2d_float_array(X_train, "X_train", dtype=np.float64)
    Y_tr = validate_2d_float_array(Y_train, "Y_train", n_rows=X_tr.shape[0], dtype=np.float64)
    X_ev = validate_2d_float_array(X_eval, "X_eval", n_cols=X_tr.shape[1], allow_zero_rows=True, dtype=np.float64)

    if train_donors is not None and allowed_train_donors is not None:
        # Validate training donor boundary before deduplication
        _ = FeatureScaler().fit(
            X_tr,
            train_donors=train_donors,
            allowed_train_donors=allowed_train_donors,
        )

    w_norm = None if sample_weight is None else _normalize_row_weights(sample_weight, X_tr.shape[0])
    X_u, Y_u, w_u = _collapse_exact_duplicate_rows(X_tr, Y_tr, w_norm)

    k_eff = min(int(k), X_u.shape[0])
    if X_ev.shape[0] == 0:
        return np.empty((0, Y_tr.shape[1]), dtype=np.float64), k_eff

    if w_u is not None:
        mu = w_u @ X_u
        std = np.sqrt(np.maximum(0.0, w_u @ ((X_u - mu) ** 2)))
    else:
        mu = np.mean(X_u, axis=0)
        std = np.std(X_u, axis=0)
    scale = np.where(std == 0.0, 1.0, std)
    Z_tr = (X_u - mu) / scale
    Z_ev = (X_ev - mu) / scale

    tr_norms = np.linalg.norm(Z_tr, axis=1)
    ev_norms = np.linalg.norm(Z_ev, axis=1)

    Z_tr_unit = np.zeros_like(Z_tr, dtype=np.float64)
    Z_ev_unit = np.zeros_like(Z_ev, dtype=np.float64)
    tr_pos = tr_norms > 0.0
    ev_pos = ev_norms > 0.0
    if np.any(tr_pos):
        Z_tr_unit[tr_pos] = Z_tr[tr_pos] / tr_norms[tr_pos, None]
    if np.any(ev_pos):
        Z_ev_unit[ev_pos] = Z_ev[ev_pos] / ev_norms[ev_pos, None]

    # Similarity matrix [N_eval, N_train_unique]; zero-norm rows/cols naturally yield 0.0.
    sims = Z_ev_unit @ Z_tr_unit.T
    sims = np.clip(sims, -1.0, 1.0)

    preds = np.empty((X_ev.shape[0], Y_u.shape[1]), dtype=np.float64)
    for i in range(X_ev.shape[0]):
        order = np.argsort(-sims[i], kind="stable")[:k_eff]
        if w_u is not None:
            nw = w_u[order]
            nw_sum = float(np.sum(nw))
            preds[i] = (nw / nw_sum) @ Y_u[order] if nw_sum > 0 else np.mean(Y_u[order], axis=0)
        else:
            preds[i] = np.mean(Y_u[order], axis=0)

    if not np.isfinite(preds).all():
        raise ValueError("knn5_cosine produced non-finite predictions")
    return preds, k_eff


def predict_pca_regression(
    X_train: np.ndarray,
    Y_train_norm: np.ndarray,
    X_eval: np.ndarray,
    basis: FittedPCABasis,
    *,
    predictor: str = "mlp",
    hyperparameters: Mapping[str, Any] | None = None,
    sample_weight: np.ndarray | None = None,
    seed: int = 17,
) -> np.ndarray:
    """Predict PCA scores from embeddings and reconstruct using ``basis.mu_paired``."""
    hp = _merge_hyperparameters(hyperparameters)
    scores_train = basis.project(Y_train_norm)
    if predictor == "mlp":
        pred_scores = predict_frozen_embedding_mlp(
            X_train,
            scores_train,
            X_eval,
            hidden_layer_sizes=hp["mlp_hidden_layer_sizes"],
            activation=str(hp["mlp_activation"]),
            alpha=float(hp["mlp_alpha"]),
            max_iter=int(hp["mlp_max_iter"]),
            tol=float(hp["mlp_tol"]),
            sample_weight=sample_weight,
            seed=seed,
        )
    elif predictor == "ridge":
        pred_scores = predict_frozen_embedding_ridge(
            X_train,
            scores_train,
            X_eval,
            alpha=float(hp["ridge_alpha"]),
            sample_weight=sample_weight,
            seed=seed,
        )
    else:
        raise ValueError(f"unsupported pca_predictor: {predictor!r}")
    if pred_scores.shape[0] == 0:
        return np.empty((0, len(basis.genes)), dtype=np.float64)
    pred_y = basis.reconstruct(pred_scores)
    if not np.isfinite(pred_y).all():
        raise ValueError("pca regression produced non-finite predictions")
    return pred_y


def _derange_indices(rng: np.random.Generator, size: int) -> np.ndarray:
    """Return a deterministic derangement (no fixed points) when ``size >= 2``."""
    if size <= 1:
        return np.arange(size, dtype=np.int64)
    identity = np.arange(size, dtype=np.int64)
    for _ in range(64):
        perm = rng.permutation(size).astype(np.int64)
        if not np.any(perm == identity):
            return perm
    perm = identity.copy()
    for i in range(size - 1, 0, -1):
        j = int(rng.integers(0, i))
        perm[i], perm[j] = perm[j], perm[i]
    return perm


def permute_within_sample_rows(
    Y_train: np.ndarray,
    group_ids: Sequence[str] | np.ndarray,
    *,
    seed: int = 43,
) -> tuple[np.ndarray, np.ndarray]:
    """Permute RNA rows within each sample or slide, preserving group marginals.

    Returns ``(Y_permuted, permutation_indices)``. Each group of size >= 2 undergoes
    a strict derangement so image-to-RNA pairing is destroyed deterministically.
    """
    s = _validate_seed(seed)
    Y = validate_2d_float_array(Y_train, "Y_train", dtype=np.float64)
    groups = validate_1d_id_array(group_ids, "group_ids", n_rows=Y.shape[0])

    rng = np.random.default_rng(s)
    perm_global = np.arange(Y.shape[0], dtype=np.int64)
    by_group: dict[str, list[int]] = {}
    for i, g in enumerate(groups.tolist()):
        by_group.setdefault(g, []).append(i)

    for g in sorted(by_group.keys()):
        idx = np.asarray(by_group[g], dtype=np.int64)
        der = _derange_indices(rng, len(idx))
        perm_global[idx] = idx[der]

    return Y[perm_global].copy(), perm_global


def shift_spatial_registration_rows(
    Y_train: np.ndarray,
    sample_ids: Sequence[str] | np.ndarray,
    *,
    tile_coords_um: np.ndarray | None = None,
    shift_um: float = 4.0,
    tile_pitch_um: float = 54.4,
    shift_axis: str = "x",
) -> tuple[np.ndarray, dict[str, Any]]:
    """Simulate spatial misregistration via grid shift / boundary-flux mixing on training rows.

    For a sub-tile offset (e.g. ``±2 µm`` or ``±4 µm`` on a ``54.4 µm`` grid), blends each
    training tile with its directional neighbor by ``flux_alpha = min(1.0, |shift_um| / tile_pitch_um)``.
    For a full-tile offset (``|shift_um| >= tile_pitch_um``), swaps strictly to the shifted tile.
    Never touches evaluation RNA.
    """
    if isinstance(shift_um, bool) or not np.isfinite(shift_um):
        raise ValueError("shift_um must be a finite float")
    if isinstance(tile_pitch_um, bool) or not np.isfinite(tile_pitch_um) or float(tile_pitch_um) <= 0.0:
        raise ValueError("tile_pitch_um must be a positive finite float")
    if shift_axis not in ("x", "y", "xy"):
        raise ValueError("shift_axis must be one of ('x', 'y', 'xy')")

    Y = validate_2d_float_array(Y_train, "Y_train", dtype=np.float64)
    samples = validate_1d_id_array(sample_ids, "sample_ids", n_rows=Y.shape[0])
    coords = None
    if tile_coords_um is not None:
        coords = validate_2d_float_array(
            tile_coords_um, "tile_coords_um", n_rows=Y.shape[0], n_cols=2, dtype=np.float64
        )

    shift_val = float(shift_um)
    pitch = float(tile_pitch_um)
    flux_alpha = float(min(1.0, abs(shift_val) / pitch))
    step_sign = 1 if shift_val >= 0.0 else -1

    Y_out = Y.copy()
    neighbor_idx = np.arange(Y.shape[0], dtype=np.int64)
    n_shifted_tiles = 0

    by_sample: dict[str, list[int]] = {}
    for i, sid in enumerate(samples.tolist()):
        by_sample.setdefault(sid, []).append(i)

    for sid in sorted(by_sample.keys()):
        idx = np.asarray(by_sample[sid], dtype=np.int64)
        n_s = len(idx)
        if n_s <= 1 or flux_alpha == 0.0:
            continue

        if coords is not None:
            sc = coords[idx]
            if shift_axis == "x":
                order = np.lexsort((sc[:, 0], sc[:, 1]))
            elif shift_axis == "y":
                order = np.lexsort((sc[:, 1], sc[:, 0]))
            else:
                order = np.lexsort((sc[:, 0] + sc[:, 1], sc[:, 1]))
            ordered_idx = idx[order]
            shifted_ordered = np.roll(ordered_idx, -step_sign)
            neighbor_idx[ordered_idx] = shifted_ordered
        else:
            shifted = np.roll(idx, -step_sign)
            neighbor_idx[idx] = shifted

        n_shifted_tiles += n_s

    if flux_alpha > 0.0:
        Y_out = (1.0 - flux_alpha) * Y + flux_alpha * Y[neighbor_idx]

    meta = {
        "shift_um": shift_val,
        "tile_pitch_um": pitch,
        "shift_axis": shift_axis,
        "flux_alpha": flux_alpha,
        "used_tile_coords": coords is not None,
        "n_shifted_tiles": int(n_shifted_tiles),
        "n_total_tiles": int(Y.shape[0]),
        "uses_eval_rna": False,
    }
    return Y_out, meta
