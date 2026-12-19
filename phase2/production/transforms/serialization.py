"""Pure-JSON, provenance-bound serialization for fitted PCA bases and feature scalers."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.transforms.pca import FittedPCABasis
from phase2.production.transforms.rna import FeatureScaler
from phase2.production.types import (
    canonical_json,
    panel_sha256,
    sha256_json,
    validate_gene_sequence,
)

TRANSFORM_SCHEMA_VERSION = "s03.transform.v1"


def serialize_transform(obj: FittedPCABasis | FeatureScaler) -> str:
    """Serialize a fitted transform object to canonical pure JSON with SHA-256 integrity."""
    if isinstance(obj, FittedPCABasis):
        payload: dict[str, Any] = {
            "schema_version": TRANSFORM_SCHEMA_VERSION,
            "transform_kind": obj.transform_kind,
            "genes": list(obj.genes),
            "panel_sha256": obj.panel_sha256,
            "fit_scope": dict(obj.fit_scope),
            "weighting_scheme": obj.weighting_scheme,
            "atlas_weighting_scheme": obj.atlas_weighting_scheme,
            "assay_weights": list(obj.assay_weights),
            "effective_rank": int(obj.effective_rank),
            "requested_rank": int(obj.requested_rank),
            "mu_paired": [float(v) for v in obj.mu_paired.tolist()],
            "mu_atlas": (
                [float(v) for v in obj.mu_atlas.tolist()] if obj.mu_atlas is not None else None
            ),
            "components": [[float(v) for v in row] for row in obj.components.tolist()],
            "explained_variance": [float(v) for v in obj.explained_variance.tolist()],
            "provenance": dict(obj.provenance),
        }
    elif isinstance(obj, FeatureScaler):
        if not obj.is_fitted or obj.mean_ is None or obj.scale_ is None or obj.zero_variance_mask_ is None:
            raise ValueError("cannot serialize unfitted FeatureScaler")
        payload = {
            "schema_version": TRANSFORM_SCHEMA_VERSION,
            "transform_kind": "feature_scaler",
            "genes": [],
            "panel_sha256": "",
            "fit_scope": obj.fit_scope(),
            "weighting_scheme": obj.weighting_scheme_,
            "effective_rank": 0,
            "requested_rank": 0,
            "n_features": int(obj.n_features_),
            "mean": [float(v) for v in obj.mean_.tolist()],
            "scale": [float(v) for v in obj.scale_.tolist()],
            "zero_variance_mask": [bool(v) for v in obj.zero_variance_mask_.tolist()],
            "provenance": dict(obj.provenance_),
        }
    else:
        raise TypeError(f"unsupported transform type for serialization: {type(obj).__name__}")

    record = dict(payload)
    record["payload_sha256"] = sha256_json(payload)
    return canonical_json(record)


def save_transform(obj: FittedPCABasis | FeatureScaler, path: str | Path) -> Path:
    """Save a fitted transform as pure JSON to ``path`` and return the resolved Path."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(serialize_transform(obj) + "\n", encoding="utf-8")
    return target


def deserialize_transform(
    raw_json: str,
    *,
    expected_genes: Sequence[str] | np.ndarray | None = None,
    expected_fit_scope: Mapping[str, Any] | None = None,
    expected_panel_sha256: str | None = None,
) -> FittedPCABasis | FeatureScaler:
    """Deserialize and rigorously verify a JSON transform payload against expected provenance."""
    record = json.loads(raw_json)
    if not isinstance(record, dict):
        raise ValueError("serialized transform must be a JSON object")
    recorded_sha = record.get("payload_sha256")
    if not isinstance(recorded_sha, str) or not recorded_sha:
        raise ValueError("serialized transform missing payload_sha256")
    payload = {k: v for k, v in record.items() if k != "payload_sha256"}
    if sha256_json(payload) != recorded_sha:
        raise ValueError("serialized transform failed payload_sha256 integrity check (tampered?)")

    if payload.get("schema_version") != TRANSFORM_SCHEMA_VERSION:
        raise ValueError(f"unsupported transform schema_version: {payload.get('schema_version')!r}")

    kind = payload.get("transform_kind")
    fit_scope = payload.get("fit_scope")
    if not isinstance(fit_scope, dict):
        raise ValueError("serialized transform missing fit_scope object")

    if expected_fit_scope is not None:
        for key, expected_val in expected_fit_scope.items():
            if fit_scope.get(key) != expected_val:
                raise ValueError(
                    f"incompatible fit_scope for {key!r}: "
                    f"got {fit_scope.get(key)!r}, expected {expected_val!r}"
                )

    if kind in ("paired_pca", "atlas_assisted_pca"):
        genes = validate_gene_sequence(payload.get("genes"), "genes")
        computed_sha = panel_sha256(genes)
        if payload.get("panel_sha256") != computed_sha:
            raise ValueError("serialized transform panel_sha256 does not match ordered genes")
        if expected_panel_sha256 is not None and computed_sha != expected_panel_sha256:
            raise ValueError(
                f"incompatible panel_sha256: got {computed_sha!r}, expected {expected_panel_sha256!r}"
            )
        if expected_genes is not None:
            exp_g = validate_gene_sequence(expected_genes, "expected_genes")
            if genes != exp_g:
                raise ValueError("serialized transform gene list/order does not match expected_genes")

        eff_rank = int(payload["effective_rank"])
        req_rank = int(payload["requested_rank"])
        mu_paired = np.asarray(payload["mu_paired"], dtype=np.float64)
        mu_atlas_raw = payload.get("mu_atlas")
        mu_atlas = (
            np.asarray(mu_atlas_raw, dtype=np.float64) if mu_atlas_raw is not None else None
        )
        components = np.asarray(payload["components"], dtype=np.float64)
        explained_variance = np.asarray(payload["explained_variance"], dtype=np.float64)

        if eff_rank <= 0 or mu_paired.shape != (len(genes),):
            raise ValueError("incompatible PCA mean dimensions in serialized transform")
        if mu_atlas is not None and mu_atlas.shape != (len(genes),):
            raise ValueError("incompatible PCA mu_atlas dimensions in serialized transform")
        if components.shape != (eff_rank, len(genes)):
            raise ValueError("incompatible PCA component shape in serialized transform")
        if explained_variance.shape != (eff_rank,):
            raise ValueError("incompatible PCA explained_variance shape in serialized transform")
        if (
            not np.isfinite(mu_paired).all()
            or not np.isfinite(components).all()
            or not np.isfinite(explained_variance).all()
            or (mu_atlas is not None and not np.isfinite(mu_atlas).all())
        ):
            raise ValueError("serialized PCA transform contains non-finite values")

        assay_w_raw = payload.get("assay_weights", [1.0, 0.0])
        if not isinstance(assay_w_raw, list) or len(assay_w_raw) != 2:
            raise ValueError("invalid assay_weights in serialized PCA transform")

        return FittedPCABasis(
            transform_kind=str(kind),
            genes=genes,
            panel_sha256=computed_sha,
            mu_paired=mu_paired,
            mu_atlas=mu_atlas,
            components=components,
            explained_variance=explained_variance,
            effective_rank=eff_rank,
            requested_rank=req_rank,
            weighting_scheme=str(payload["weighting_scheme"]),
            atlas_weighting_scheme=payload.get("atlas_weighting_scheme"),
            assay_weights=(float(assay_w_raw[0]), float(assay_w_raw[1])),
            fit_scope=fit_scope,
            provenance=dict(payload.get("provenance", {})),
        )

    if kind == "feature_scaler":
        if expected_genes is not None:
            raise ValueError("expected_genes provided for feature_scaler transform")
        if expected_panel_sha256 is not None:
            raise ValueError("expected_panel_sha256 provided for feature_scaler transform")
        n_features = int(payload["n_features"])
        mean = np.asarray(payload["mean"], dtype=np.float64)
        scale = np.asarray(payload["scale"], dtype=np.float64)
        zvar = np.asarray(payload["zero_variance_mask"], dtype=bool)
        if mean.shape != (n_features,) or scale.shape != (n_features,) or zvar.shape != (n_features,):
            raise ValueError("incompatible FeatureScaler dimensions in serialized transform")
        if not np.isfinite(mean).all() or not np.isfinite(scale).all() or np.any(scale <= 0.0):
            raise ValueError("invalid mean/scale values in serialized FeatureScaler")

        scaler = FeatureScaler()
        scaler.mean_ = mean
        scaler.scale_ = scale
        scaler.zero_variance_mask_ = zvar
        scaler.n_features_ = n_features
        scaler.n_train_rows_ = int(fit_scope["n_train_rows"])
        scaler.n_train_donors_ = int(fit_scope["n_train_donors"])
        scaler.allowed_train_donors_sha256_ = str(fit_scope["allowed_train_donors_sha256"])
        scaler.weighting_scheme_ = str(payload["weighting_scheme"])
        scaler.split_fold_draw_id_ = str(fit_scope.get("split_fold_draw_id", ""))
        scaler.provenance_ = dict(payload.get("provenance", {}))
        return scaler

    raise ValueError(f"unsupported transform_kind: {kind!r}")


def load_transform(
    path: str | Path,
    *,
    expected_genes: Sequence[str] | np.ndarray | None = None,
    expected_fit_scope: Mapping[str, Any] | None = None,
    expected_panel_sha256: str | None = None,
) -> FittedPCABasis | FeatureScaler:
    """Load and verify a JSON transform file against optional gene, panel, and fit-scope guards."""
    raw = Path(path).read_text(encoding="utf-8")
    return deserialize_transform(
        raw,
        expected_genes=expected_genes,
        expected_fit_scope=expected_fit_scope,
        expected_panel_sha256=expected_panel_sha256,
    )
