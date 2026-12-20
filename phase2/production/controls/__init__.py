"""Production competitive baselines and scientific negative controls (Phase 2 s03)."""
from __future__ import annotations

from phase2.production.controls.baselines import (
    COMPOSITION_SOURCE_VERIFIED,
    DEFAULT_HYPERPARAMETERS,
    EXTENDED_CONTROL_SPECS,
    METHOD_IDS,
    METHOD_IDS_S04,
    SCIENTIFIC_CONTROL_SPECS,
    ControlSpec,
    permute_within_sample_rows,
    predict_frozen_embedding_mlp,
    predict_frozen_embedding_ridge,
    predict_image_cell_composition,
    predict_knn5_cosine,
    predict_low_level_density,
    predict_pca_regression,
    predict_training_mean,
    shift_spatial_registration_rows,
    validate_composition_source,
)
from phase2.production.controls.matrix import (
    PCA_METHODS,
    PCA_METHODS_S04,
    MethodRunResult,
    run_comparison_matrix,
)

__all__ = [
    "COMPOSITION_SOURCE_VERIFIED",
    "DEFAULT_HYPERPARAMETERS",
    "EXTENDED_CONTROL_SPECS",
    "METHOD_IDS",
    "METHOD_IDS_S04",
    "PCA_METHODS",
    "PCA_METHODS_S04",
    "SCIENTIFIC_CONTROL_SPECS",
    "ControlSpec",
    "MethodRunResult",
    "permute_within_sample_rows",
    "predict_frozen_embedding_mlp",
    "predict_frozen_embedding_ridge",
    "predict_image_cell_composition",
    "predict_knn5_cosine",
    "predict_low_level_density",
    "predict_pca_regression",
    "predict_training_mean",
    "run_comparison_matrix",
    "shift_spatial_registration_rows",
    "validate_composition_source",
]
