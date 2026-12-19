"""Shared production interfaces, schemas, array validators, and synthetic fixture contracts (s03).

Owned exclusively by the coordinator. Workers import from ``phase2.production.types`` and must not
edit this file. All helpers are deterministic, offline, and free of real patient identifiers.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import csv
from dataclasses import asdict, dataclass, field
import hashlib
import json
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

import numpy as np

from phase2.data import make_batch

ROOT = Path(__file__).resolve().parents[2]
S03_CONTRACT_VERSION = "3.0.0"
CONFIG_SCHEMA_VERSION = "s03.v1"

LOCKED_PANEL_LEN = 343
LOCKED_PANEL_SHA256 = "ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158"
EXACT_SHARED_LEN = 336

PRIMARY_DISEASE_GROUPS = ("IPF", "Control")
SPLIT_SCHEMES = ("option_a", "option_b")
PAIRING_MODES = ("cyclic", "all_pairs")
PROTOCOL_RULES = ("v2_retain_b19", "v1_exclude_b19")
PANEL_MODES = ("shared_336", "spatial_343", "shared_alias_custom")

WEIGHTING_SCHEMES = (
    "equal_group_donor_sample_tile",
    "equal_donor_sample_tile",
    "equal_sample_tile",
    "equal_tile",
)
WEIGHTING_ALIASES = {
    "equal_group_donor_sample": "equal_group_donor_sample_tile",
    "hierarchical": "equal_group_donor_sample_tile",
}

EXPOSURE_OPERATIONS = (
    "model_fitting",
    "preprocessing",
    "pca",
    "feature_selection",
    "hyperparameter_selection",
    "early_stopping",
    "cross_sample_normalization",
    "protocol_selection",
)

ATLAS_INDEPENDENCE_STATES = (
    "unknown",
    "documented_disjoint",
    "documented_overlap_excluded",
)

SEALED_EVALUATION_CLASSIFICATION = "descriptive_final_check"

UNKNOWN_ID_TOKENS = frozenset(
    {"unknown", "na", "n/a", "nan", "none", "null", "missing", "unk", "?"}
)


def canonical_json(obj: Any) -> str:
    """Serialize JSON canonically with sorted keys and strict rejection of NaN/Infinity."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha256_hex(data: bytes | str) -> str:
    """Compute lowercase SHA-256 hex digest of bytes or UTF-8 string."""
    raw = data.encode("utf-8") if isinstance(data, str) else bytes(data)
    return hashlib.sha256(raw).hexdigest()


def sha256_json(obj: Any) -> str:
    """Compute SHA-256 hex digest of canonical JSON representation."""
    return sha256_hex(canonical_json(obj))


def panel_sha256(genes: Sequence[str]) -> str:
    """Compute canonical newline-joined UTF-8 SHA-256 of an ordered gene list."""
    validated = validate_gene_sequence(genes, "genes")
    return sha256_hex("\n".join(validated))


def normalize_weighting_scheme(name: str) -> str:
    """Return canonical weighting scheme identifier or raise ValueError."""
    if not isinstance(name, str):
        raise ValueError("weighting_scheme must be a string")
    canonical = WEIGHTING_ALIASES.get(name, name)
    if canonical not in WEIGHTING_SCHEMES:
        raise ValueError(f"unsupported weighting_scheme: {name!r}")
    return canonical


def validate_nonempty_token(value: Any, field_name: str) -> str:
    """Validate a clean non-empty identifier string with no surrounding whitespace or NUL."""
    if (
        not isinstance(value, str)
        or not value
        or value != value.strip()
        or "\x00" in value
    ):
        raise ValueError(f"{field_name} must be a non-empty string without surrounding whitespace")
    if value.casefold() in UNKNOWN_ID_TOKENS:
        raise ValueError(f"{field_name} uses placeholder unknown token: {value!r}")
    return value


def validate_gene_sequence(genes: Sequence[str], field_name: str = "genes") -> tuple[str, ...]:
    """Validate an ordered sequence of unique, case-collision-free gene identifiers."""
    if isinstance(genes, (str, bytes)) or not isinstance(genes, (Sequence, np.ndarray)):
        raise ValueError(f"{field_name} must be an ordered sequence of gene strings")
    if isinstance(genes, np.ndarray) and genes.ndim != 1:
        raise ValueError(f"{field_name} array must be 1D")
    cleaned = tuple(validate_nonempty_token(str(g) if isinstance(g, np.str_) else g, field_name) for g in genes)
    if not cleaned:
        raise ValueError(f"{field_name} must not be empty")
    if len(set(cleaned)) != len(cleaned):
        raise ValueError(f"{field_name} contains duplicate gene names")
    folded: dict[str, str] = {}
    for g in cleaned:
        k = g.casefold()
        if k in folded:
            raise ValueError(f"{field_name} contains case-fold gene collision: {folded[k]!r} vs {g!r}")
        folded[k] = g
    return cleaned


def validate_1d_id_array(
    values: Sequence[str] | np.ndarray,
    field_name: str,
    *,
    n_rows: int | None = None,
    unique: bool = False,
) -> np.ndarray:
    """Validate a 1D string array of non-placeholder identifiers."""
    if isinstance(values, (str, bytes)):
        raise ValueError(f"{field_name} must be a 1D sequence of strings, not a scalar string")
    arr = np.asarray(values, dtype=object)
    if arr.ndim != 1:
        raise ValueError(f"{field_name} must be 1D")
    if n_rows is not None and arr.shape[0] != n_rows:
        raise ValueError(f"{field_name} length {arr.shape[0]} != expected {n_rows}")
    cleaned = [validate_nonempty_token(v, field_name) for v in arr.tolist()]
    if unique and len(set(cleaned)) != len(cleaned):
        raise ValueError(f"{field_name} contains duplicate identifiers")
    return np.asarray(cleaned, dtype=str)


def validate_2d_float_array(
    values: Any,
    field_name: str,
    *,
    n_rows: int | None = None,
    n_cols: int | None = None,
    allow_zero_rows: bool = False,
    dtype: Any = np.float64,
) -> np.ndarray:
    """Validate a finite 2D real numeric matrix and cast to ``dtype``."""
    arr = np.asarray(values)
    if arr.ndim != 2 or arr.dtype.kind not in "iuf":
        raise ValueError(f"{field_name} must be a 2D real numeric matrix")
    if not allow_zero_rows and arr.shape[0] == 0:
        raise ValueError(f"{field_name} must have at least one row")
    if arr.shape[1] == 0:
        raise ValueError(f"{field_name} must have at least one column")
    if n_rows is not None and arr.shape[0] != n_rows:
        raise ValueError(f"{field_name} row count {arr.shape[0]} != expected {n_rows}")
    if n_cols is not None and arr.shape[1] != n_cols:
        raise ValueError(f"{field_name} col count {arr.shape[1]} != expected {n_cols}")
    out = arr.astype(dtype, copy=False)
    if not np.isfinite(out).all():
        raise ValueError(f"{field_name} contains non-finite values")
    return out


def validate_count_matrix(
    values: Any,
    field_name: str = "Y_counts",
    *,
    n_rows: int | None = None,
    n_cols: int | None = None,
    dtype: Any = np.float64,
) -> np.ndarray:
    """Validate a 2D finite nonnegative integer-valued RNA count matrix."""
    arr = validate_2d_float_array(values, field_name, n_rows=n_rows, n_cols=n_cols, dtype=dtype)
    if np.any(arr < 0) or np.any(arr != np.floor(arr)):
        raise ValueError(f"{field_name} must contain nonnegative integer counts")
    return arr


@dataclass(frozen=True)
class ReferencePanels:
    """Authoritative Phase 2 gene panels derived from committed feasibility reference records."""

    spatial_343: tuple[str, ...]
    shared_336: tuple[str, ...]
    missing_from_atlas_7: tuple[str, ...]
    missing_without_alias_6: tuple[str, ...]
    alias_candidates: Mapping[str, str]
    low_detection_54: tuple[str, ...]
    atlas_mean_umi_ipf: Mapping[str, float]
    atlas_mean_umi_ctrl: Mapping[str, float]

    @property
    def spatial_343_sha256(self) -> str:
        return panel_sha256(self.spatial_343)

    @property
    def shared_336_sha256(self) -> str:
        return panel_sha256(self.shared_336)


def load_reference_panels(root: Path = ROOT) -> ReferencePanels:
    """Reconstruct and verify the 343 spatial and 336 exact shared panels from committed metadata."""
    csv_path = root / "phase2" / "feasibility" / "reference" / "s02_panel_detection.csv"
    agg_path = root / "phase2" / "feasibility" / "reference" / "s02_aggregate.json"
    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    agg = json.loads(agg_path.read_text(encoding="utf-8"))

    shared_exact: list[str] = []
    aliases: dict[str, str] = {}
    low_det: list[str] = []
    mean_ipf: dict[str, float] = {}
    mean_ctrl: dict[str, float] = {}

    for r in rows:
        gene = validate_nonempty_token(r["gene"], "gene")
        match_kind = r["match"].strip()
        if match_kind == "exact":
            shared_exact.append(gene)
            mean_ipf[gene] = float(r["IPF_mean_umi"])
            mean_ctrl[gene] = float(r["Control_mean_umi"])
            if r["below_1pct_IPF_and_Control"].strip() == "True":
                low_det.append(gene)
        elif match_kind.startswith("alias_candidate_"):
            target = match_kind.removeprefix("alias_candidate_")
            aliases[gene] = validate_nonempty_token(target, "alias_target")
        else:
            raise ValueError(f"unexpected match classification in s02_panel_detection.csv: {match_kind!r}")

    shared_336 = tuple(sorted(shared_exact))
    if len(shared_336) != EXACT_SHARED_LEN:
        raise ValueError(f"expected {EXACT_SHARED_LEN} exact shared genes, got {len(shared_336)}")

    missing_7 = tuple(sorted(validate_gene_sequence(agg["panel"]["missing"], "missing_panel")))
    spatial_343 = tuple(sorted(shared_336 + missing_7))
    if len(spatial_343) != LOCKED_PANEL_LEN:
        raise ValueError(f"expected {LOCKED_PANEL_LEN} spatial genes, got {len(spatial_343)}")
    if panel_sha256(spatial_343) != LOCKED_PANEL_SHA256:
        raise ValueError("reconstructed 343-gene spatial panel failed SHA-256 verification")

    alias_targets = set(aliases.values())
    missing_6 = tuple(g for g in missing_7 if g not in alias_targets)
    return ReferencePanels(
        spatial_343=spatial_343,
        shared_336=shared_336,
        missing_from_atlas_7=missing_7,
        missing_without_alias_6=missing_6,
        alias_candidates=aliases,
        low_detection_54=tuple(sorted(low_det)),
        atlas_mean_umi_ipf=mean_ipf,
        atlas_mean_umi_ctrl=mean_ctrl,
    )


@runtime_checkable
class ExposureTrackerProtocol(Protocol):
    """Shared protocol for recording donor exposure across preprocessing, PCA, tuning, and fitting."""

    def record_exposure(
        self,
        *,
        operation: str,
        paired_donors: Sequence[str],
        budget: int | None = None,
        atlas_donors: Sequence[str] = (),
        run_key: str = "",
    ) -> Mapping[str, Any]: ...


@runtime_checkable
class OutcomeAccessGuardProtocol(Protocol):
    """Shared protocol enforcing sealed-donor and evaluation-RNA boundaries at data access time."""

    def authorize_outcome_access(
        self,
        *,
        purpose: str,
        requested_donors: Sequence[str],
        execution_token: str | None = None,
    ) -> None: ...


@dataclass(frozen=True)
class ExperimentConfig:
    """Complete, hash-bound experiment configuration schema for Phase 2 s03."""

    split_scheme: str
    pairing_mode: str = "cyclic"
    protocol_rule: str = "v2_retain_b19"
    panel_mode: str = "shared_336"
    alias_map: dict[str, str] = field(default_factory=dict)
    weighting_scheme: str = "equal_group_donor_sample_tile"
    budgets: tuple[int, ...] = (4, 8)
    draws_per_fold: int = 5
    draw_seed: int = 0
    model_seed: int = 17
    atlas_mixture_seed: int = 29
    control_shuffle_seed: int = 43
    norm_target_total: float = 10_000.0
    pca_rank: int = 16
    atlas_cells_per_mixture: int = 100
    atlas_mixtures_per_group: int = 40
    atlas_sampling_with_replacement: bool = False
    atlas_lineage_stratified: bool = False
    atlas_independence_status: str = "unknown"
    encoder_name: str = "synthetic-mock-256to224"
    encoder_digest: str = "synthetic-mock-sha256-v1"
    hyperparameters: dict[str, Any] = field(
        default_factory=lambda: {
            "ridge_alpha": 1.0,
            "mlp_hidden_layer_sizes": [16],
            "mlp_activation": "tanh",
            "mlp_alpha": 1e-4,
            "mlp_max_iter": 500,
            "knn_k": 5,
            "tuning_mode": "fixed",
        }
    )
    methods: tuple[str, ...] = (
        "mean",
        "ridge",
        "mlp",
        "knn5_cosine",
        "paired_pca",
        "atlas_pca",
        "atlas_pca_gene_shuffled",
    )
    code_commit: str = "64d9a2c"
    data_manifest_sha256: str = "synthetic-manifest-v1"
    gene_panel_sha256: str = ""
    sealed_donors: tuple[str, str] | None = None
    sealed_classification: str = SEALED_EVALUATION_CLASSIFICATION
    acceptable_loss_margin_pcc: float | None = None
    config_version: str = CONFIG_SCHEMA_VERSION

    def __post_init__(self) -> None:
        validate_experiment_config(self)

    def to_dict(self) -> dict[str, Any]:
        raw = asdict(self)
        raw["budgets"] = list(self.budgets)
        raw["methods"] = list(self.methods)
        raw["sealed_donors"] = list(self.sealed_donors) if self.sealed_donors is not None else None
        raw["weighting_scheme"] = normalize_weighting_scheme(self.weighting_scheme)
        return raw

    def digest(self) -> str:
        return sha256_json(self.to_dict())


def validate_experiment_config(cfg: ExperimentConfig) -> None:
    """Validate all scientific, statistical, and provenance invariants on ExperimentConfig."""
    if cfg.config_version != CONFIG_SCHEMA_VERSION:
        raise ValueError(f"unsupported config_version: {cfg.config_version!r}")
    if cfg.split_scheme not in SPLIT_SCHEMES:
        raise ValueError(f"split_scheme must be one of {SPLIT_SCHEMES}")
    if cfg.pairing_mode not in PAIRING_MODES:
        raise ValueError(f"pairing_mode must be one of {PAIRING_MODES}")
    if cfg.protocol_rule not in PROTOCOL_RULES:
        raise ValueError(f"protocol_rule must be one of {PROTOCOL_RULES}")
    if cfg.panel_mode not in PANEL_MODES:
        raise ValueError(f"panel_mode must be one of {PANEL_MODES}")
    normalize_weighting_scheme(cfg.weighting_scheme)
    if not cfg.budgets or any(not isinstance(b, int) or isinstance(b, bool) or b <= 0 or b % 2 != 0 for b in cfg.budgets):
        raise ValueError("budgets must be non-empty positive even integers")
    if cfg.draws_per_fold <= 0:
        raise ValueError("draws_per_fold must be positive")
    for seed_name in ("draw_seed", "model_seed", "atlas_mixture_seed", "control_shuffle_seed"):
        val = getattr(cfg, seed_name)
        if isinstance(val, bool) or not isinstance(val, int) or not (0 <= val < 2**32):
            raise ValueError(f"{seed_name} must be an integer in [0, 2**32)")
    if cfg.norm_target_total <= 0 or not np.isfinite(cfg.norm_target_total):
        raise ValueError("norm_target_total must be positive and finite")
    if cfg.pca_rank <= 0:
        raise ValueError("pca_rank must be positive")
    if cfg.atlas_cells_per_mixture <= 0 or cfg.atlas_mixtures_per_group <= 0:
        raise ValueError("atlas mixture counts must be positive")
    if cfg.atlas_independence_status not in ATLAS_INDEPENDENCE_STATES:
        raise ValueError(f"atlas_independence_status must be one of {ATLAS_INDEPENDENCE_STATES}")
    if cfg.sealed_classification != SEALED_EVALUATION_CLASSIFICATION:
        raise ValueError(
            f"sealed_classification must be {SEALED_EVALUATION_CLASSIFICATION!r}; confirmatory labels are unsupported"
        )
    if cfg.split_scheme == "option_a":
        if cfg.sealed_donors is not None:
            if len(cfg.sealed_donors) != 2 or cfg.sealed_donors[0] == cfg.sealed_donors[1]:
                raise ValueError("option_a sealed_donors must be None or a pair of 2 distinct donor IDs")
            for d in cfg.sealed_donors:
                validate_nonempty_token(d, "sealed_donor")
    elif cfg.sealed_donors is not None:
        raise ValueError("option_b must not declare sealed_donors")
    if not cfg.methods:
        raise ValueError("methods must not be empty")
    validate_nonempty_token(cfg.code_commit, "code_commit")
    validate_nonempty_token(cfg.data_manifest_sha256, "data_manifest_sha256")
    validate_nonempty_token(cfg.encoder_name, "encoder_name")
    validate_nonempty_token(cfg.encoder_digest, "encoder_digest")
    if cfg.gene_panel_sha256:
        validate_nonempty_token(cfg.gene_panel_sha256, "gene_panel_sha256")
    if cfg.acceptable_loss_margin_pcc is not None:
        if not np.isfinite(cfg.acceptable_loss_margin_pcc) or cfg.acceptable_loss_margin_pcc < 0:
            raise ValueError("acceptable_loss_margin_pcc must be None or a nonnegative finite float")


@dataclass(frozen=True)
class PairedCohortData:
    """Validated paired spatial cohort container with distinct donor/sample/source/slide/tile axes."""

    row_id: np.ndarray
    sample: np.ndarray
    donor: np.ndarray
    source: np.ndarray
    slide: np.ndarray
    disease_group: np.ndarray
    genes: np.ndarray
    X: np.ndarray
    Y_counts: np.ndarray | None
    tile_coords_um: np.ndarray | None = None
    low_level_density: np.ndarray | None = None
    image_composition: np.ndarray | None = None
    zero_retained_genes: Mapping[str, tuple[str, ...]] = field(default_factory=dict)

    def __post_init__(self) -> None:
        rids = validate_1d_id_array(self.row_id, "row_id", unique=True)
        n = len(rids)
        sids = validate_1d_id_array(self.sample, "sample", n_rows=n)
        dids = validate_1d_id_array(self.donor, "donor", n_rows=n)
        srcs = validate_1d_id_array(self.source, "source", n_rows=n)
        slds = validate_1d_id_array(self.slide, "slide", n_rows=n)
        grps = validate_1d_id_array(self.disease_group, "disease_group", n_rows=n)
        genes = np.asarray(validate_gene_sequence(self.genes.tolist() if isinstance(self.genes, np.ndarray) else self.genes), dtype=str)
        X = validate_2d_float_array(self.X, "X", n_rows=n, dtype=np.float32)

        # Verify each sample belongs to a single donor, slide, source, and disease_group.
        sample_meta: dict[str, tuple[str, str, str, str]] = {}
        donor_group: dict[str, str] = {}
        for s, d, src, sld, grp in zip(sids.tolist(), dids.tolist(), srcs.tolist(), slds.tolist(), grps.tolist()):
            meta = (d, src, sld, grp)
            if sample_meta.setdefault(s, meta) != meta:
                raise ValueError(f"sample {s!r} has inconsistent donor/source/slide/group metadata")
            if donor_group.setdefault(d, grp) != grp:
                raise ValueError(f"donor {d!r} mapped to multiple disease groups")

        object.__setattr__(self, "row_id", rids)
        object.__setattr__(self, "sample", sids)
        object.__setattr__(self, "donor", dids)
        object.__setattr__(self, "source", srcs)
        object.__setattr__(self, "slide", slds)
        object.__setattr__(self, "disease_group", grps)
        object.__setattr__(self, "genes", genes)
        object.__setattr__(self, "X", X)

        if self.Y_counts is not None:
            Y = validate_count_matrix(self.Y_counts, "Y_counts", n_rows=n, n_cols=len(genes), dtype=np.float32)
            object.__setattr__(self, "Y_counts", Y)
        if self.tile_coords_um is not None:
            coords = validate_2d_float_array(self.tile_coords_um, "tile_coords_um", n_rows=n, n_cols=2, dtype=np.float64)
            object.__setattr__(self, "tile_coords_um", coords)
        if self.low_level_density is not None:
            dens = validate_2d_float_array(self.low_level_density, "low_level_density", n_rows=n, dtype=np.float32)
            object.__setattr__(self, "low_level_density", dens)
        if self.image_composition is not None:
            comp = validate_2d_float_array(self.image_composition, "image_composition", n_rows=n, dtype=np.float32)
            object.__setattr__(self, "image_composition", comp)

    @property
    def patient(self) -> np.ndarray:
        """Alias preserving compatibility with phase2.data.make_batch / phase2.design.score."""
        return self.donor

    def without_outcomes(self) -> PairedCohortData:
        """Return a shallow copy with Y_counts stripped for query-only / guarded interfaces."""
        return PairedCohortData(
            row_id=self.row_id,
            sample=self.sample,
            donor=self.donor,
            source=self.source,
            slide=self.slide,
            disease_group=self.disease_group,
            genes=self.genes,
            X=self.X,
            Y_counts=None,
            tile_coords_um=self.tile_coords_um,
            low_level_density=self.low_level_density,
            image_composition=self.image_composition,
            zero_retained_genes=self.zero_retained_genes,
        )

    def donor_strata(self) -> dict[str, str]:
        return {str(d): str(g) for d, g in zip(self.donor.tolist(), self.disease_group.tolist())}

    def sample_to_donor(self) -> dict[str, str]:
        return {str(s): str(d) for s, d in zip(self.sample.tolist(), self.donor.tolist())}

    def sample_to_slide(self) -> dict[str, str]:
        return {str(s): str(sl) for s, sl in zip(self.sample.tolist(), self.slide.tolist())}


@dataclass(frozen=True)
class AtlasReferenceData:
    """Validated single-cell atlas fixture/reference container."""

    cell_id: np.ndarray
    donor: np.ndarray
    source: np.ndarray
    disease_group: np.ndarray
    lineage: np.ndarray
    genes: np.ndarray
    counts: np.ndarray
    independence_status: str = "unknown"

    def __post_init__(self) -> None:
        cids = validate_1d_id_array(self.cell_id, "cell_id", unique=True)
        n = len(cids)
        dids = validate_1d_id_array(self.donor, "donor", n_rows=n)
        srcs = validate_1d_id_array(self.source, "source", n_rows=n)
        grps = validate_1d_id_array(self.disease_group, "disease_group", n_rows=n)
        lins = validate_1d_id_array(self.lineage, "lineage", n_rows=n)
        genes = np.asarray(
            validate_gene_sequence(self.genes.tolist() if isinstance(self.genes, np.ndarray) else self.genes),
            dtype=str,
        )
        counts = validate_count_matrix(self.counts, "atlas_counts", n_rows=n, n_cols=len(genes), dtype=np.float32)
        if self.independence_status not in ATLAS_INDEPENDENCE_STATES:
            raise ValueError(f"invalid independence_status: {self.independence_status!r}")

        object.__setattr__(self, "cell_id", cids)
        object.__setattr__(self, "donor", dids)
        object.__setattr__(self, "source", srcs)
        object.__setattr__(self, "disease_group", grps)
        object.__setattr__(self, "lineage", lins)
        object.__setattr__(self, "genes", genes)
        object.__setattr__(self, "counts", counts)


@dataclass(frozen=True)
class SyntheticFixtureSpec:
    """Contract for generating deterministic synthetic B1-shaped paired + atlas cohorts."""

    seed: int = 20261218
    n_ipf_donors: int = 7
    n_ctrl_donors: int = 6
    embed_dim: int = 24
    use_full_343_panel: bool = False
    n_genes_small: int = 32
    include_b19_like_duplicate_sample: bool = True
    include_ctrl_duplicate_sample: bool = True
    include_zero_total_tiles: bool = True
    n_atlas_ipf_donors: int = 6
    n_atlas_ctrl_donors: int = 6
    cells_per_atlas_donor: int = 140


def build_base_synthetic_fixture(
    spec: SyntheticFixtureSpec = SyntheticFixtureSpec(),
) -> tuple[PairedCohortData, AtlasReferenceData]:
    """Build a deterministic synthetic paired + atlas fixture mirroring primary B1 structure.

    Uses ``phase2.data.make_batch`` for paired batch validation and strictly synthetic IDs
    (``syn_ipf_d*``, ``syn_ctrl_d*``, ``syn_s*``, ``atl_ipf_d*``, ``atl_ctrl_d*``).
    """
    rng = np.random.default_rng(spec.seed)
    if spec.use_full_343_panel:
        panels = load_reference_panels()
        spatial_genes = list(panels.spatial_343)
        atlas_genes = list(panels.shared_336)
    else:
        if spec.n_genes_small < 20:
            raise ValueError("n_genes_small must be >= 20 to support rank-16 PCA")
        spatial_genes = [f"SG_{i:03d}" for i in range(spec.n_genes_small)]
        atlas_genes = spatial_genes[:-2]  # leave 2 spatial-only genes to exercise shared projection

    g_spatial = len(spatial_genes)
    g_atlas = len(atlas_genes)
    shared_idx = [spatial_genes.index(g) for g in atlas_genes]

    # True transferable latent morphology -> RNA mapping on a 6D subspace
    latent_dim = 6
    w_img_to_lat = rng.normal(0.0, 0.7, size=(spec.embed_dim, latent_dim))
    basis_rna = rng.normal(0.0, 0.65, size=(latent_dim, g_spatial))
    base_log_rate = rng.uniform(0.4, 1.8, size=(g_spatial,))

    ipf_donors = [f"syn_ipf_d{i:02d}" for i in range(spec.n_ipf_donors)]
    ctrl_donors = [f"syn_ctrl_d{i:02d}" for i in range(spec.n_ctrl_donors)]
    all_donors = [(d, "IPF") for d in ipf_donors] + [(d, "Control") for d in ctrl_donors]

    tma_names = ("TMA1", "TMA2", "TMA3", "TMA4")
    tile_counts_cycle = (24, 30, 18, 42, 20, 64, 28)

    rows: list[dict[str, Any]] = []
    sample_to_donor: dict[str, str] = {}
    row_slides: list[str] = []
    row_groups: list[str] = []
    row_coords: list[tuple[float, float]] = []
    row_density: list[np.ndarray] = []
    row_comp: list[np.ndarray] = []
    zero_retained: dict[str, tuple[str, ...]] = {}

    sample_counter = 1
    for d_idx, (donor_id, group) in enumerate(all_donors):
        slide = tma_names[d_idx % len(tma_names)]
        n_samples = 1
        is_last_ipf = group == "IPF" and donor_id == ipf_donors[-1]
        is_last_ctrl = group == "Control" and donor_id == ctrl_donors[-1]
        if (is_last_ipf and spec.include_b19_like_duplicate_sample) or (
            is_last_ctrl and spec.include_ctrl_duplicate_sample
        ):
            n_samples = 2

        for s_local in range(n_samples):
            is_b19_like = is_last_ipf and s_local == 0 and spec.include_b19_like_duplicate_sample
            sname = "syn_sB19" if is_b19_like else f"syn_s{sample_counter:02d}"
            sample_counter += 1
            sample_to_donor[sname] = donor_id
            n_tiles = tile_counts_cycle[(d_idx + s_local) % len(tile_counts_cycle)]

            for t in range(n_tiles):
                x = rng.normal(0.0, 1.0, size=(spec.embed_dim,)).astype(np.float32)
                gx, gy = float((t % 8) * 54.4), float((t // 8) * 54.4)
                dens = np.array(
                    [float(np.mean(x[:4])), float(np.std(x[:4])), float(np.mean(np.abs(x[4:8])))],
                    dtype=np.float32,
                )
                logits_c = np.array([x[0], x[1], x[2], -0.5 * (x[0] + x[1])], dtype=np.float64)
                probs_c = np.exp(logits_c - np.max(logits_c))
                probs_c /= np.sum(probs_c)

                lat = x.astype(np.float64) @ w_img_to_lat
                group_shift = 0.25 if group == "IPF" else -0.25
                rates = np.exp(np.clip(base_log_rate + lat @ basis_rna + group_shift * basis_rna[0], -3.0, 4.5))
                counts = rng.poisson(rates * 4.0).astype(np.int32)

                if is_b19_like:
                    # Documented zero-retained gene (analogous to B19 VPREB3)
                    vpreb_col = spatial_genes.index("VPREB3") if "VPREB3" in spatial_genes else (g_spatial - 3)
                    counts[vpreb_col] = 0
                    zero_retained[sname] = (spatial_genes[vpreb_col],)

                if spec.include_zero_total_tiles and t == 0 and (d_idx % 4 == 1):
                    counts[:] = 0

                rows.append(
                    {
                        "name": sname,
                        "row_id": f"{sname}_tile{t:03d}",
                        "img_embed": x,
                        "spot_gexp": counts,
                    }
                )
                row_slides.append(slide)
                row_groups.append(group)
                row_coords.append((gx, gy))
                row_density.append(dens)
                row_comp.append(probs_c.astype(np.float32))

    batch = make_batch(rows, sample_to_donor, spatial_genes)
    n_total = len(rows)
    paired = PairedCohortData(
        row_id=batch["row_id"],
        sample=batch["sample"],
        donor=batch["patient"],
        source=np.full(n_total, "synthetic_spatial_b1"),
        slide=np.asarray(row_slides, dtype=str),
        disease_group=np.asarray(row_groups, dtype=str),
        genes=batch["genes"],
        X=batch["X"],
        Y_counts=batch["Y"],
        tile_coords_um=np.asarray(row_coords, dtype=np.float64),
        low_level_density=np.vstack(row_density),
        image_composition=np.vstack(row_comp),
        zero_retained_genes=zero_retained,
    )

    # Synthetic single-cell atlas aligned on shared latent covariance with myeloid predominance
    lineages = ("Myeloid", "Epithelial", "Stromal", "Lymphoid")
    lineage_probs = (0.70, 0.14, 0.08, 0.08)
    atlas_basis = basis_rna[:, shared_idx]
    atlas_base = base_log_rate[shared_idx]

    cell_ids: list[str] = []
    cell_donors: list[str] = []
    cell_groups: list[str] = []
    cell_lineages: list[str] = []
    cell_counts: list[np.ndarray] = []

    atl_donors = (
        [(f"atl_ipf_d{i:02d}", "IPF") for i in range(spec.n_atlas_ipf_donors)]
        + [(f"atl_ctrl_d{i:02d}", "Control") for i in range(spec.n_atlas_ctrl_donors)]
    )
    for adonor, agroup in atl_donors:
        g_shift = 0.25 if agroup == "IPF" else -0.25
        for c in range(spec.cells_per_atlas_donor):
            lin = str(rng.choice(lineages, p=lineage_probs))
            z = rng.normal(0.0, 1.1, size=(latent_dim,))
            rates = np.exp(np.clip(atlas_base + z @ atlas_basis + g_shift * atlas_basis[0] - 2.2, -4.0, 3.2))
            umi = rng.poisson(rates).astype(np.float32)
            cell_ids.append(f"{adonor}_c{c:04d}")
            cell_donors.append(adonor)
            cell_groups.append(agroup)
            cell_lineages.append(lin)
            cell_counts.append(umi)

    atlas = AtlasReferenceData(
        cell_id=np.asarray(cell_ids, dtype=str),
        donor=np.asarray(cell_donors, dtype=str),
        source=np.full(len(cell_ids), "synthetic_atlas_gse136831"),
        disease_group=np.asarray(cell_groups, dtype=str),
        lineage=np.asarray(cell_lineages, dtype=str),
        genes=np.asarray(atlas_genes, dtype=str),
        counts=np.vstack(cell_counts),
        independence_status="unknown",
    )
    return paired, atlas
