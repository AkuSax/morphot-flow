"""Prepared-input runner bridge: adapter-shaped B1/atlas structures + supplied embeddings -> runner.

This module closes the gap between the metadata-only real-data adapters
(``phase2.production.adapters``) and the production evaluation pipeline
(``run_integrated_synthetic_experiment``). The adapters emit validated *metadata*
(per-sample coded inventory, atlas donor counts, independence status, manifest
digests) but never RNA outcomes; the runner consumes in-memory
``PairedCohortData`` / ``AtlasReferenceData``. The bridge:

1. Builds a ``PairedCohortData`` whose sample/donor/slide/group axes and row
   counts come from an adapter inventory (``inventory_b1_artifacts`` /
   ``RealB1CohortAdapter.load_metadata_only`` output) and whose ``X`` comes ONLY
   from caller-supplied embeddings (``SuppliedEmbeddings``). Missing, mis-shaped,
   non-finite, degenerate, or mock/placeholder-labelled embeddings are rejected:
   there is no synthetic feature substitution.
2. Builds an ``AtlasReferenceData`` whose donor-group sizes, independence status
   and panel come from adapter atlas metadata (``GSE136831AtlasAdapter.inspect_metadata``).
3. Fills RNA outcomes (spatial ``Y_counts`` and atlas counts) ONLY from an explicit
   ``SyntheticRNAFixture``. Real RNA outcomes are never loaded here:
   ``open_real_outcome_bridge`` always raises ``RealOutcomeLockedError``.
4. Runs the real evaluation pipeline with ``execution_context="synthetic"`` forced,
   binds encoder identity and the prepared-input manifest digest into the config,
   keeps the Option A sealed pair / Stage 4 final-holdout machinery untouched, and
   refuses to resume an output directory prepared from different inputs.

See ``PREPARED_INPUTS.md`` in this directory for limitations.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.runner.experiment_runner import run_integrated_synthetic_experiment
from phase2.production.types import (
    ATLAS_INDEPENDENCE_STATES,
    AtlasReferenceData,
    ExperimentConfig,
    PRIMARY_DISEASE_GROUPS,
    PROTOCOL_RULES,
    PairedCohortData,
    ROOT,
    canonical_json,
    panel_sha256,
    sha256_hex,
    sha256_json,
)

PREPARED_INPUT_SCHEMA = "runner.prepared_inputs.v1"
PREPARED_SPATIAL_SOURCE = "b1_prepared_synthetic_rna"
PREPARED_ATLAS_SOURCE = "gse136831_prepared_synthetic_rna"
SYNTHETIC_RNA_LABEL = "synthetic_rna_fixture"
MANIFEST_FILENAME = "prepared_input_manifest.json"
_B19_CODE = "B19"
_ATLAS_LINEAGES = ("Epithelial", "Myeloid", "Stromal", "Lymphoid", "Endothelial")
_CONFIG_DEFAULT_ENCODER = ("synthetic-mock-256to224", "synthetic-mock-sha256-v1")
_CONFIG_DEFAULT_MANIFEST = "synthetic-manifest-v1"

LIMITATIONS: tuple[str, ...] = (
    "RNA outcomes (spatial Y_counts and atlas counts) are synthetic fixtures; results are engineering "
    "evidence only and never real_scientific_claim_eligible.",
    "Real B1 outcome loading is not implemented in this bridge and is hard-locked "
    "(open_real_outcome_bridge always raises), even when every pre-outcome gate is set.",
    "Atlas donor identities are synthetic tokens sized from adapter donor-group counts (optionally capped); "
    "GSE136831 cell metadata and lineage labels are not read.",
    "low_level_density and image_composition are passed through only when supplied; they are never derived "
    "from embeddings, so methods that need them report unavailable instead of using a substitute.",
    "tile_coords_um are passed through only when supplied; spatial-registration-sensitivity controls need them.",
    "max_tiles_per_sample truncation (first-N rows) is recorded in the manifest but changes the cohort; "
    "do not use it for full-protocol qualification.",
)


class PreparedInputError(ValueError):
    """Prepared adapter structures or supplied embeddings failed validation."""


class RealOutcomeLockedError(PermissionError):
    """Real RNA outcomes are locked; the bridge never loads them."""


# --------------------------------------------------------------------------- real-outcome lock


def open_real_outcome_bridge(
    *,
    human_registration_reviewed: bool = False,
    encoder_embeddings_ready: bool = False,
    user_protocol_approved: bool = False,
    allow_outcomes: bool = False,
) -> None:
    """Hard lock on real outcomes: always raises ``RealOutcomeLockedError``.

    Missing gates are reported via ``evaluate_real_run_gates``. Even with every gate
    set, this bridge does not implement real-outcome loading (s04 verdict J: NO-GO).
    """
    from phase2.production.adapters.entry import evaluate_real_run_gates

    status = evaluate_real_run_gates(
        human_registration_reviewed=human_registration_reviewed,
        encoder_embeddings_ready=encoder_embeddings_ready,
        user_protocol_approved=user_protocol_approved,
        allow_outcomes=allow_outcomes,
    )
    if not status["ready"]:
        raise RealOutcomeLockedError(
            f"real B1 outcomes locked; missing pre-outcome gates: {status['missing_gates']}"
        )
    raise RealOutcomeLockedError(
        "real B1 outcome loading is not implemented in the prepared-input bridge; "
        "only synthetic RNA fixtures are supported (real outcome modelling remains NO-GO)"
    )


# --------------------------------------------------------------------------- supplied embeddings


def _is_mock_feature_source(source: str | None) -> bool:
    from phase2.production.adapters.b1_adapter import MOCK_FEATURE_MARKERS

    if not source or not str(source).strip():
        return True
    s = str(source).strip().casefold()
    if s in MOCK_FEATURE_MARKERS:
        return True
    return any(tok in s for tok in ("mock", "synthetic", "placeholder", "fake", "random"))


@dataclass(frozen=True)
class SuppliedEmbeddings:
    """Caller-supplied per-sample frozen-encoder embeddings (one row per tile, adapter row order)."""

    by_sample: Mapping[str, np.ndarray]
    encoder_name: str
    encoder_digest: str
    feature_source: str
    row_ids: Mapping[str, Sequence[str]] | None = None
    tile_coords_um: Mapping[str, np.ndarray] | None = None
    low_level_density: Mapping[str, np.ndarray] | None = None
    image_composition: Mapping[str, np.ndarray] | None = None

    def __post_init__(self) -> None:
        if _is_mock_feature_source(self.feature_source):
            raise PreparedInputError(
                f"feature_source {self.feature_source!r} is mock/synthetic/placeholder; supplied embeddings required"
            )
        for name in ("encoder_name", "encoder_digest"):
            val = getattr(self, name)
            if not isinstance(val, str) or not val.strip():
                raise PreparedInputError(f"{name} must be a non-empty string")
        for name in ("encoder_name", "encoder_digest"):
            if _is_mock_feature_source(getattr(self, name)):
                raise PreparedInputError(
                    f"{name} {getattr(self, name)!r} is a mock/synthetic/placeholder marker; "
                    "supply the real encoder identity"
                )
        if not self.by_sample:
            raise PreparedInputError("by_sample embeddings must not be empty")

    @classmethod
    def from_directory(
        cls,
        embeddings_dir: str | Path,
        sample_codes: Sequence[str],
        *,
        encoder_name: str,
        encoder_digest: str,
        feature_source: str,
        mmap: bool = True,
    ) -> SuppliedEmbeddings:
        """Load ``<dir>/<code>/X.npy`` (+ optional ``row_ids.txt``), the ``RealB1CohortAdapter`` layout."""
        root = Path(embeddings_dir)
        if not root.is_dir():
            raise PreparedInputError(f"embeddings_dir does not exist: {root}")
        by_sample: dict[str, np.ndarray] = {}
        row_ids: dict[str, list[str]] = {}
        for code in sample_codes:
            x_path = root / str(code) / "X.npy"
            if not x_path.is_file():
                raise PreparedInputError(f"missing supplied embedding array for {code}: {x_path}")
            by_sample[str(code)] = np.load(x_path, mmap_mode="r" if mmap else None, allow_pickle=False)
            rid_path = root / str(code) / "row_ids.txt"
            if rid_path.is_file():
                row_ids[str(code)] = [
                    ln.strip() for ln in rid_path.read_text(encoding="utf-8").splitlines() if ln.strip()
                ]
        return cls(
            by_sample=by_sample,
            encoder_name=encoder_name,
            encoder_digest=encoder_digest,
            feature_source=feature_source,
            row_ids=row_ids or None,
        )

    def digest(self, sample_codes: Sequence[str] | None = None) -> str:
        """SHA-256 over sample order, shapes and float32 bytes of the supplied embeddings."""
        codes = list(sample_codes) if sample_codes is not None else sorted(self.by_sample)
        parts: list[dict[str, Any]] = []
        for code in codes:
            arr = np.ascontiguousarray(np.asarray(self.by_sample[code], dtype=np.float32))
            parts.append({"code": code, "shape": list(arr.shape), "sha256": sha256_hex(arr.tobytes())})
        return sha256_json(parts)


# --------------------------------------------------------------------------- synthetic RNA fixture


@dataclass(frozen=True)
class SyntheticRNAFixture:
    """Explicitly synthetic RNA outcome generator coupled to supplied embeddings via a random latent map."""

    seed: int = 20261220
    latent_dim: int = 8
    signal_scale: float = 0.45
    depth: float = 3.0
    atlas_cells_per_donor: int = 40
    atlas_donors_per_group: int | None = 4
    label: str = field(default=SYNTHETIC_RNA_LABEL, init=False)

    def __post_init__(self) -> None:
        if self.latent_dim <= 0 or self.atlas_cells_per_donor <= 0:
            raise PreparedInputError("latent_dim and atlas_cells_per_donor must be positive")
        if self.atlas_donors_per_group is not None and self.atlas_donors_per_group <= 0:
            raise PreparedInputError("atlas_donors_per_group must be positive or None")
        if not (np.isfinite(self.signal_scale) and np.isfinite(self.depth) and self.depth > 0):
            raise PreparedInputError("signal_scale/depth must be finite and depth positive")

    def params(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "seed": self.seed,
            "latent_dim": self.latent_dim,
            "signal_scale": self.signal_scale,
            "depth": self.depth,
            "atlas_cells_per_donor": self.atlas_cells_per_donor,
            "atlas_donors_per_group": self.atlas_donors_per_group,
        }

    def _programs(self, n_genes: int) -> tuple[np.ndarray, np.ndarray]:
        rng = np.random.default_rng([self.seed, n_genes, 1])
        W = rng.normal(0.0, 1.0, size=(self.latent_dim, n_genes))
        base = rng.uniform(-0.3, 0.9, size=(n_genes,))
        return W, base

    def spatial_counts(self, X: np.ndarray, n_genes: int) -> np.ndarray:
        X64 = np.asarray(X, dtype=np.float64)
        mu = X64.mean(axis=0)
        sd = X64.std(axis=0)
        sd[sd < 1e-12] = 1.0
        Z = (X64 - mu) / sd
        rng_p = np.random.default_rng([self.seed, X64.shape[1], 2])
        P = rng_p.normal(0.0, 1.0 / np.sqrt(X64.shape[1]), size=(X64.shape[1], self.latent_dim))
        W, base = self._programs(n_genes)
        rate = self.depth * np.exp(np.clip(base + self.signal_scale * (Z @ P) @ W, -4.0, 4.0))
        rng_y = np.random.default_rng([self.seed, X64.shape[0], 3])
        return rng_y.poisson(rate).astype(np.float32)

    def atlas_counts(self, gene_idx: np.ndarray, n_genes_full: int, n_cells: int) -> np.ndarray:
        W, base = self._programs(n_genes_full)
        rng = np.random.default_rng([self.seed, n_cells, 4])
        lat = rng.normal(0.0, 1.0, size=(n_cells, self.latent_dim))
        rate = self.depth * np.exp(np.clip(base + self.signal_scale * lat @ W, -4.0, 4.0))
        return rng.poisson(rate[:, gene_idx]).astype(np.float32)


# --------------------------------------------------------------------------- prepared inputs


@dataclass(frozen=True)
class PreparedRunnerInputs:
    """Runner-ready paired cohort + atlas assembled from adapter structures and supplied embeddings."""

    paired: PairedCohortData
    atlas: AtlasReferenceData
    manifest: Mapping[str, Any]
    manifest_sha256: str
    encoder_name: str
    encoder_digest: str
    rna_source: str = SYNTHETIC_RNA_LABEL

    @property
    def real_outcomes_loaded(self) -> bool:
        return False


def _active_samples(b1_inventory: Mapping[str, Any], protocol_rule: str) -> list[Mapping[str, Any]]:
    samples = b1_inventory.get("samples")
    if not isinstance(samples, Sequence) or not samples:
        raise PreparedInputError("b1_inventory must contain a non-empty 'samples' list (adapter inventory)")
    if b1_inventory.get("outcomes_loaded") not in (False, None):
        raise PreparedInputError("b1_inventory reports outcomes_loaded; prepared inputs must be outcome-free")
    active: list[Mapping[str, Any]] = []
    for s in samples:
        for key in ("code", "donor_code", "group", "slide"):
            if not isinstance(s.get(key), str) or not s[key].strip():
                raise PreparedInputError(f"inventory sample missing {key!r}: {s.get('code')!r}")
        is_primary = s.get("is_primary", s["group"] in PRIMARY_DISEASE_GROUPS)
        if not is_primary or s["group"] not in PRIMARY_DISEASE_GROUPS:
            continue
        if protocol_rule == "v1_exclude_b19" and s["code"] == _B19_CODE:
            continue
        active.append(s)
    codes = [s["code"] for s in active]
    if len(set(codes)) != len(codes):
        raise PreparedInputError("duplicate sample codes in b1_inventory")
    if not active:
        raise PreparedInputError("no active primary samples after protocol filtering")
    return active


def _sample_rows(s: Mapping[str, Any]) -> int:
    v2 = s.get("v2") or {}
    n = v2.get("n_rows")
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or int(n) <= 0:
        raise PreparedInputError(f"inventory sample {s['code']!r} lacks a positive v2.n_rows")
    return int(n)


def _zero_retained_for(
    s: Mapping[str, Any], b1_inventory: Mapping[str, Any], genes: Sequence[str]
) -> tuple[str, ...]:
    gene_set = set(genes)
    zr: set[str] = set()
    measured = (s.get("v2") or {}).get("measured_zero_retained") or {}
    zr.update(str(g) for g in measured)
    if s["code"] == _B19_CODE:
        zr.update(str(g) for g in (b1_inventory.get("b19_zero_retained_genes") or {}))
    return tuple(sorted(g for g in zr if g in gene_set))


def _per_sample_optional(
    mapping: Mapping[str, np.ndarray] | None, code: str, n_rows: int, name: str, n_cols: int | None = None
) -> np.ndarray | None:
    if mapping is None:
        return None
    if code not in mapping:
        raise PreparedInputError(f"{name} supplied for some samples but missing for {code!r}")
    arr = np.asarray(mapping[code], dtype=np.float64)
    if arr.ndim != 2 or arr.shape[0] < n_rows or (n_cols is not None and arr.shape[1] != n_cols):
        raise PreparedInputError(f"{name} for {code!r} has shape {arr.shape}, expected ({n_rows}, …)")
    if not np.all(np.isfinite(arr[:n_rows])):
        raise PreparedInputError(f"{name} for {code!r} contains non-finite values")
    return arr[:n_rows]


def build_prepared_inputs(
    *,
    b1_inventory: Mapping[str, Any],
    atlas_metadata: Mapping[str, Any],
    embeddings: SuppliedEmbeddings,
    rna_fixture: SyntheticRNAFixture,
    genes: Sequence[str],
    protocol_rule: str = "v2_retain_b19",
    shared_genes: Sequence[str] | None = None,
    max_tiles_per_sample: int | None = None,
) -> PreparedRunnerInputs:
    """Assemble runner inputs from adapter structures, supplied embeddings and a synthetic RNA fixture.

    ``genes`` is the spatial outcome panel (e.g. ``load_reference_panels().spatial_343`` or a subset).
    ``shared_genes`` (default ``load_reference_panels().shared_336``) defines the atlas/target panel as
    ``genes ∩ shared_genes`` in spatial order.
    """
    if not isinstance(rna_fixture, SyntheticRNAFixture):
        raise RealOutcomeLockedError(
            "rna_fixture must be a SyntheticRNAFixture; real outcomes are locked (see open_real_outcome_bridge)"
        )
    if not isinstance(embeddings, SuppliedEmbeddings):
        raise PreparedInputError("embeddings must be a SuppliedEmbeddings instance")
    if protocol_rule not in PROTOCOL_RULES:
        raise PreparedInputError(f"unsupported protocol_rule: {protocol_rule!r}")
    if max_tiles_per_sample is not None and (isinstance(max_tiles_per_sample, bool) or max_tiles_per_sample < 2):
        raise PreparedInputError("max_tiles_per_sample must be None or an integer >= 2")
    gene_list = [str(g) for g in genes]
    if len(gene_list) < 2 or len(set(gene_list)) != len(gene_list):
        raise PreparedInputError("genes must be >= 2 unique gene symbols")

    if shared_genes is None:
        from phase2.production.types import load_reference_panels

        shared_genes = load_reference_panels(ROOT).shared_336
    shared_set = set(str(g) for g in shared_genes)
    atlas_genes = [g for g in gene_list if g in shared_set]
    if len(atlas_genes) < 2:
        raise PreparedInputError("fewer than 2 genes shared between spatial panel and atlas shared panel")
    full_shared = len(atlas_genes) == len(shared_set)

    active = _active_samples(b1_inventory, protocol_rule)
    codes = [str(s["code"]) for s in active]
    extra = sorted(set(embeddings.by_sample) - set(codes))
    missing = [c for c in codes if c not in embeddings.by_sample]
    if missing:
        raise PreparedInputError(f"supplied embeddings missing for active samples: {missing}")

    embed_dim: int | None = None
    row_id_list: list[str] = []
    cols: dict[str, list[Any]] = {k: [] for k in ("sample", "donor", "slide", "group")}
    x_blocks: list[np.ndarray] = []
    coord_blocks: list[np.ndarray] = []
    dens_blocks: list[np.ndarray] = []
    comp_blocks: list[np.ndarray] = []
    zero_retained: dict[str, tuple[str, ...]] = {}
    sample_records: list[dict[str, Any]] = []
    truncated = False

    for s in active:
        code = str(s["code"])
        n_inv = _sample_rows(s)
        arr = np.asarray(embeddings.by_sample[code])
        if arr.ndim != 2:
            raise PreparedInputError(f"embeddings for {code!r} must be 2-D, got shape {arr.shape}")
        if arr.shape[0] != n_inv:
            raise PreparedInputError(
                f"embeddings for {code!r} have {arr.shape[0]} rows; adapter inventory declares {n_inv}"
            )
        if embed_dim is None:
            embed_dim = int(arr.shape[1])
            if embed_dim < 2:
                raise PreparedInputError("embedding dimension must be >= 2")
        elif arr.shape[1] != embed_dim:
            raise PreparedInputError(f"embedding dim mismatch for {code!r}: {arr.shape[1]} != {embed_dim}")
        n_use = n_inv if max_tiles_per_sample is None else min(n_inv, int(max_tiles_per_sample))
        truncated = truncated or n_use < n_inv
        X = np.asarray(arr[:n_use], dtype=np.float32)
        if not np.all(np.isfinite(X)):
            raise PreparedInputError(f"embeddings for {code!r} contain non-finite values")
        if n_use > 1 and float(np.max(np.ptp(X, axis=0))) == 0.0:
            raise PreparedInputError(f"embeddings for {code!r} are constant across tiles (degenerate)")

        if embeddings.row_ids is not None and code in embeddings.row_ids:
            rids = [str(r) for r in embeddings.row_ids[code]]
            if len(rids) != n_inv:
                raise PreparedInputError(f"row_ids for {code!r} have {len(rids)} entries; expected {n_inv}")
            rids = rids[:n_use]
        else:
            rids = [f"{code}_r{i:05d}" for i in range(n_use)]
        coords = _per_sample_optional(embeddings.tile_coords_um, code, n_use, "tile_coords_um", 2)
        dens = _per_sample_optional(embeddings.low_level_density, code, n_use, "low_level_density")
        comp = _per_sample_optional(embeddings.image_composition, code, n_use, "image_composition")

        row_id_list.extend(rids)
        cols["sample"].extend([code] * n_use)
        cols["donor"].extend([str(s["donor_code"])] * n_use)
        cols["slide"].extend([str(s["slide"])] * n_use)
        cols["group"].extend([str(s["group"])] * n_use)
        x_blocks.append(X)
        if coords is not None:
            coord_blocks.append(coords)
        if dens is not None:
            dens_blocks.append(dens)
        if comp is not None:
            comp_blocks.append(comp)
        zr = _zero_retained_for(s, b1_inventory, gene_list)
        if zr:
            zero_retained[code] = zr
        sample_records.append(
            {
                "code": code,
                "donor": str(s["donor_code"]),
                "group": str(s["group"]),
                "slide": str(s["slide"]),
                "n_rows_inventory": n_inv,
                "n_rows_used": n_use,
                "zero_retained": list(zr),
            }
        )

    X_all = np.vstack(x_blocks)
    Y = rna_fixture.spatial_counts(X_all, len(gene_list))
    # Mirror documented zero-retained structure (e.g. B19 VPREB3) in the synthetic outcomes.
    sample_arr = np.asarray(cols["sample"], dtype=str)
    for code, zr_genes in zero_retained.items():
        rows = sample_arr == code
        for g in zr_genes:
            Y[rows, gene_list.index(g)] = 0.0

    paired = PairedCohortData(
        row_id=np.asarray(row_id_list, dtype=str),
        sample=sample_arr,
        donor=np.asarray(cols["donor"], dtype=str),
        source=np.full(len(row_id_list), PREPARED_SPATIAL_SOURCE),
        slide=np.asarray(cols["slide"], dtype=str),
        disease_group=np.asarray(cols["group"], dtype=str),
        genes=np.asarray(gene_list, dtype=str),
        X=X_all,
        Y_counts=Y,
        tile_coords_um=np.vstack(coord_blocks) if coord_blocks else None,
        low_level_density=np.vstack(dens_blocks).astype(np.float32) if dens_blocks else None,
        image_composition=np.vstack(comp_blocks).astype(np.float32) if comp_blocks else None,
        zero_retained_genes=zero_retained,
    )

    atlas, atlas_record = _build_atlas(atlas_metadata, rna_fixture, gene_list, atlas_genes, set(cols["donor"]))

    manifest: dict[str, Any] = {
        "schema": PREPARED_INPUT_SCHEMA,
        "protocol_rule": protocol_rule,
        "b1_manifest_sha256": b1_inventory.get("b1_manifest_sha256"),
        "spatial_panel_sha256": panel_sha256(gene_list),
        "atlas_panel_sha256": panel_sha256(atlas_genes),
        "atlas_panel_is_full_shared": full_shared,
        "samples": sample_records,
        "n_rows": int(len(row_id_list)),
        "embedding_dim": int(embed_dim or 0),
        "embeddings_sha256": embeddings.digest(codes),
        "unused_supplied_embedding_codes": extra,
        "encoder_name": embeddings.encoder_name,
        "encoder_digest": embeddings.encoder_digest,
        "feature_source": embeddings.feature_source,
        "optional_inputs": {
            "tile_coords_um": bool(coord_blocks),
            "low_level_density": bool(dens_blocks),
            "image_composition": bool(comp_blocks),
        },
        "max_tiles_per_sample": max_tiles_per_sample,
        "truncated": truncated,
        "rna_source": SYNTHETIC_RNA_LABEL,
        "rna_fixture": rna_fixture.params(),
        "real_outcomes_loaded": False,
        "atlas": atlas_record,
    }
    return PreparedRunnerInputs(
        paired=paired,
        atlas=atlas,
        manifest=manifest,
        manifest_sha256=sha256_json(manifest),
        encoder_name=embeddings.encoder_name,
        encoder_digest=embeddings.encoder_digest,
    )


def _build_atlas(
    atlas_metadata: Mapping[str, Any],
    rna_fixture: SyntheticRNAFixture,
    spatial_genes: Sequence[str],
    atlas_genes: Sequence[str],
    spatial_donors: set[str],
) -> tuple[AtlasReferenceData, dict[str, Any]]:
    if atlas_metadata.get("counts_loaded") not in (False, None):
        raise PreparedInputError("atlas_metadata reports counts_loaded; prepared atlas inputs must be count-free")
    status = atlas_metadata.get("independence_status")
    if status not in ATLAS_INDEPENDENCE_STATES:
        raise PreparedInputError(f"atlas_metadata independence_status invalid: {status!r}")
    group_sizes: dict[str, int] = {}
    for grp, key in (("IPF", "n_ipf_donors"), ("Control", "n_ctrl_donors")):
        n = atlas_metadata.get(key)
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or int(n) <= 0:
            raise PreparedInputError(f"atlas_metadata lacks positive {key}")
        cap = rna_fixture.atlas_donors_per_group
        group_sizes[grp] = int(n) if cap is None else min(int(n), int(cap))

    cell_ids: list[str] = []
    donors: list[str] = []
    groups: list[str] = []
    lineages: list[str] = []
    for grp, n_d in group_sizes.items():
        for d in range(n_d):
            donor = f"synatl_{grp.lower()}_d{d:03d}"
            if donor in spatial_donors:
                raise PreparedInputError(f"synthetic atlas donor token collides with spatial donor {donor!r}")
            for c in range(rna_fixture.atlas_cells_per_donor):
                cell_ids.append(f"{donor}_c{c:04d}")
                donors.append(donor)
                groups.append(grp)
                lineages.append(_ATLAS_LINEAGES[c % len(_ATLAS_LINEAGES)])
    gene_idx = np.asarray([list(spatial_genes).index(g) for g in atlas_genes], dtype=int)
    counts = rna_fixture.atlas_counts(gene_idx, len(spatial_genes), len(cell_ids))
    atlas = AtlasReferenceData(
        cell_id=np.asarray(cell_ids, dtype=str),
        donor=np.asarray(donors, dtype=str),
        source=np.full(len(cell_ids), PREPARED_ATLAS_SOURCE),
        disease_group=np.asarray(groups, dtype=str),
        lineage=np.asarray(lineages, dtype=str),
        genes=np.asarray(list(atlas_genes), dtype=str),
        counts=counts,
        independence_status=str(status),
    )
    record = {
        "dataset": atlas_metadata.get("dataset"),
        "atlas_manifest_sha256": atlas_metadata.get("atlas_manifest_sha256"),
        "independence_status": str(status),
        "biological_independence_proven": bool(atlas_metadata.get("biological_independence_proven", False)),
        "adapter_donor_counts": {
            "IPF": int(atlas_metadata["n_ipf_donors"]),
            "Control": int(atlas_metadata["n_ctrl_donors"]),
        },
        "fixture_donor_counts": group_sizes,
        "n_cells": len(cell_ids),
    }
    return atlas, record


# --------------------------------------------------------------------------- runner entry point


def _bind_config(config: ExperimentConfig, prepared: PreparedRunnerInputs) -> ExperimentConfig:
    updates: dict[str, Any] = {}
    if (config.encoder_name, config.encoder_digest) == _CONFIG_DEFAULT_ENCODER:
        updates["encoder_name"] = prepared.encoder_name
        updates["encoder_digest"] = prepared.encoder_digest
    elif (config.encoder_name, config.encoder_digest) != (prepared.encoder_name, prepared.encoder_digest):
        raise PreparedInputError("config encoder identity does not match supplied embeddings")
    if config.data_manifest_sha256 == _CONFIG_DEFAULT_MANIFEST:
        updates["data_manifest_sha256"] = prepared.manifest_sha256
    elif config.data_manifest_sha256 != prepared.manifest_sha256:
        raise PreparedInputError("config.data_manifest_sha256 does not match the prepared-input manifest")
    atlas_status = prepared.atlas.independence_status
    if config.atlas_independence_status != atlas_status:
        raise PreparedInputError(
            f"config.atlas_independence_status {config.atlas_independence_status!r} != adapter status {atlas_status!r}"
        )
    if config.protocol_rule != prepared.manifest["protocol_rule"]:
        raise PreparedInputError("config.protocol_rule does not match prepared inputs")
    if config.sealed_donors is not None:
        donors = set(prepared.paired.donor.tolist())
        missing = [d for d in config.sealed_donors if d not in donors]
        if missing:
            raise PreparedInputError(f"sealed_donors not present in prepared cohort: {missing}")
    return replace(config, **updates) if updates else config


def run_prepared_input_experiment(
    *,
    prepared: PreparedRunnerInputs,
    config: ExperimentConfig,
    output_dir: str | Path,
    run_sealed_final_check: bool = True,
    execution_mode: str = "final",
    max_folds: int | None = None,
    max_draws: int | None = None,
    resume: bool = False,
    n_workers: int = 1,
    composition_source: str | None = None,
    composition_provenance: Mapping[str, Any] | None = None,
    repo_root: str | Path = ROOT,
) -> dict[str, Any]:
    """Run the production evaluation pipeline on prepared inputs (synthetic-RNA context only)."""
    if not isinstance(prepared, PreparedRunnerInputs):
        raise PreparedInputError("prepared must be a PreparedRunnerInputs from build_prepared_inputs")
    if prepared.rna_source != SYNTHETIC_RNA_LABEL or prepared.manifest.get("real_outcomes_loaded"):
        raise RealOutcomeLockedError("prepared inputs do not carry synthetic RNA; real outcomes are locked")
    if sha256_json(dict(prepared.manifest)) != prepared.manifest_sha256:
        raise PreparedInputError("prepared manifest digest mismatch (inputs mutated after build)")
    bound = _bind_config(config, prepared)

    out_root = Path(output_dir)
    manifest_path = out_root / MANIFEST_FILENAME
    record = {
        "prepared_input_manifest_sha256": prepared.manifest_sha256,
        "config_digest": bound.digest(),
        "manifest": prepared.manifest,
    }
    if manifest_path.is_file():
        prior = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not resume:
            raise PreparedInputError(f"{manifest_path} exists; pass resume=True or use a fresh output_dir")
        if (
            prior.get("prepared_input_manifest_sha256") != prepared.manifest_sha256
            or prior.get("config_digest") != bound.digest()
        ):
            raise PreparedInputError("resume refused: output_dir was prepared from different inputs/config")
    else:
        out_root.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(canonical_json(record) + "\n", encoding="utf-8")

    result = run_integrated_synthetic_experiment(
        paired=prepared.paired,
        atlas=prepared.atlas,
        config=bound,
        output_dir=out_root,
        run_sealed_final_check=run_sealed_final_check,
        composition_source=composition_source,
        composition_provenance=composition_provenance,
        max_folds=max_folds,
        max_draws=max_draws,
        execution_mode=execution_mode,
        execution_context="synthetic",
        resume=resume,
        n_workers=n_workers,
        repo_root=repo_root,
    )
    eligible = [cid for cid, c in result.get("claims", {}).items() if c.get("real_scientific_claim_eligible")]
    if eligible:  # defensive: synthetic context must never yield real claims
        raise RuntimeError(f"synthetic prepared-input run produced real-eligible claims: {eligible}")
    result["prepared_input"] = {
        "manifest_sha256": prepared.manifest_sha256,
        "manifest_path": str(manifest_path),
        "rna_source": SYNTHETIC_RNA_LABEL,
        "real_outcomes_loaded": False,
        "real_scientific_claim_eligible": False,
        "limitations": list(LIMITATIONS),
    }
    return result


__all__ = [
    "LIMITATIONS",
    "PREPARED_INPUT_SCHEMA",
    "PreparedInputError",
    "PreparedRunnerInputs",
    "RealOutcomeLockedError",
    "SuppliedEmbeddings",
    "SyntheticRNAFixture",
    "build_prepared_inputs",
    "open_real_outcome_bridge",
    "run_prepared_input_experiment",
]
