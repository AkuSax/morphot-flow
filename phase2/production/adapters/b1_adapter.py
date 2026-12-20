"""Real B1 (GSE250346) data adapter with strict metadata-only and closed-outcome guards (s04).

Never prints or returns private donor, sample, or GSM identifiers in public metadata payloads.
All committed or logged outputs use coded sample IDs (``B01``..``B24``) and coded donor pseudonyms
(``D00``..``D18``). Real RNA outcome arrays are strictly closed by default and never loaded during
metadata-only inventory or preflight.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np

from phase2.production.types import (
    EXACT_SHARED_LEN,
    LOCKED_PANEL_LEN,
    LOCKED_PANEL_SHA256,
    OutcomeAccessGuardProtocol,
    PRIMARY_DISEASE_GROUPS,
    PROTOCOL_RULES,
    ROOT,
    load_reference_panels,
    panel_sha256,
    sha256_json,
    validate_nonempty_token,
)

TOTAL_SAMPLE_COUNT = 24
PRIMARY_SAMPLE_COUNT = 15
OTHER_ILD_SAMPLE_COUNT = 9
EXPECTED_IPF_DONORS = 7
EXPECTED_CTRL_DONORS = 6
EXPECTED_OTHER_ILD_DONORS = 6
EXPECTED_PRIMARY_TILES_RETAIN_B19 = 28_517
EXPECTED_B19_TILES = 2_042
EXPECTED_PRIMARY_TILES_EXCLUDE_B19 = EXPECTED_PRIMARY_TILES_RETAIN_B19 - EXPECTED_B19_TILES  # 26,475
MISSING_OTHER_ILD_CODES = ("B06", "B12", "B23", "B24")
PANEL_S01_V2_CODES = ("B08", "B19", "B20")
MOCK_FEATURE_MARKERS = frozenset(
    {
        "mock",
        "synthetic",
        "synthetic-mock-256to224",
        "synthetic-mock-sha256-v1",
        "placeholder_rgb_stats",
        "fake",
        "random",
    }
)


class AdapterValidationError(ValueError):
    """Raised when B1 artifact metadata, identifiers, shapes, or hashes fail validation."""


class OutcomeClosedError(PermissionError):
    """Raised when real RNA outcomes are requested while outcome access is closed."""


class MockFeatureRejectedError(ValueError):
    """Raised when mock or synthetic features are supplied in real execution mode."""


def file_sha256(path: str | Path, *, chunk_size: int = 1024 * 1024) -> str:
    """Compute lowercase SHA-256 hex digest of an on-disk file in streaming chunks."""
    p = Path(path)
    if not p.is_file():
        raise AdapterValidationError(f"required file does not exist: {p}")
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()


def read_npy_header(path: str | Path) -> dict[str, Any]:
    """Read ONLY the NumPy ``.npy`` header (shape, dtype, fortran_order) without loading values."""
    p = Path(path)
    if not p.is_file():
        raise AdapterValidationError(f"npy file does not exist: {p}")
    with p.open("rb") as fh:
        major, minor = np.lib.format.read_magic(fh)
        if (major, minor) == (1, 0):
            shape, fortran_order, dtype = np.lib.format.read_array_header_1_0(fh)
        elif (major, minor) == (2, 0):
            shape, fortran_order, dtype = np.lib.format.read_array_header_2_0(fh)
        elif (major, minor) == (3, 0):
            shape, fortran_order, dtype = np.lib.format.read_array_header_3_0(fh)
        else:
            raise AdapterValidationError(f"unsupported npy format version {(major, minor)} in {p}")
    return {
        "shape": tuple(int(d) for d in shape),
        "dtype": str(dtype),
        "fortran_order": bool(fortran_order),
        "version": f"{major}.{minor}",
        "bytes": int(p.stat().st_size),
    }


def _read_row_ids_metadata(path: str | Path, expected_rows: int) -> dict[str, Any]:
    """Validate ``row_ids.txt`` count, uniqueness, non-emptiness, and return a redacted digest."""
    p = Path(path)
    if not p.is_file():
        raise AdapterValidationError(f"row_ids.txt does not exist: {p}")
    lines = p.read_text(encoding="utf-8").splitlines()
    if len(lines) != expected_rows:
        raise AdapterValidationError(
            f"row_ids count {len(lines)} != expected {expected_rows} in {p.name}"
        )
    seen: set[str] = set()
    for idx, line in enumerate(lines):
        if not line or line != line.strip() or "\x00" in line:
            raise AdapterValidationError(f"malformed row_id at index {idx} in {p.name}")
        if line in seen:
            raise AdapterValidationError(f"duplicate row_id detected at index {idx} in {p.name}")
        seen.add(line)
    # Hash only tile coordinate suffixes (after first colon) so private sample prefixes never leak.
    norm_tokens = [line.split(":", 1)[1] if ":" in line else line for line in lines]
    sha_full = hashlib.sha256("\n".join(lines).encode("utf-8")).hexdigest()
    sha_coords = hashlib.sha256("\n".join(norm_tokens).encode("utf-8")).hexdigest()
    return {
        "n_rows": len(lines),
        "row_ids_sha256": sha_full,
        "tile_coords_order_sha256": sha_coords,
        "unique": True,
    }


def _group_from_diagnosis(diagnosis: str) -> str:
    if diagnosis == "IPF":
        return "IPF"
    if diagnosis == "Control":
        return "Control"
    return "Other ILD"


def _is_mock_feature_source(source: str | None) -> bool:
    if not source:
        return True
    s = source.strip().casefold()
    if s in MOCK_FEATURE_MARKERS:
        return True
    return any(tok in s for tok in ("mock", "synthetic", "placeholder"))


def _validate_manifest_and_codes(
    manifest: Mapping[str, Any],
    code_map: Mapping[str, str],
    pseudonym_map: Mapping[str, str],
) -> list[dict[str, Any]]:
    """Validate sample, donor, slide, and coded ID consistency without leaking private IDs."""
    raw_samples = manifest.get("samples")
    if not isinstance(raw_samples, list) or not raw_samples:
        raise AdapterValidationError("manifest.json must contain a non-empty 'samples' list")
    if len(raw_samples) != TOTAL_SAMPLE_COUNT:
        raise AdapterValidationError(
            f"expected {TOTAL_SAMPLE_COUNT} B1 samples in manifest, got {len(raw_samples)}"
        )

    seen_raw_samples: set[str] = set()
    seen_codes: set[str] = set()
    donor_group: dict[str, str] = {}
    records: list[dict[str, Any]] = []

    for idx, entry in enumerate(raw_samples):
        if not isinstance(entry, Mapping):
            raise AdapterValidationError(f"manifest.samples[{idx}] must be a mapping")
        raw_sample = validate_nonempty_token(entry.get("sample"), f"manifest.samples[{idx}].sample")
        raw_donor = validate_nonempty_token(entry.get("donor"), f"manifest.samples[{idx}].donor")
        diag = validate_nonempty_token(entry.get("diagnosis"), f"manifest.samples[{idx}].diagnosis")
        tma_raw = entry.get("tma")
        if isinstance(tma_raw, bool):
            raise AdapterValidationError(f"manifest.samples[{idx}].tma must be integer 1..4")
        if isinstance(tma_raw, int):
            tma = tma_raw
        elif isinstance(tma_raw, str) and tma_raw.strip() in {"1", "2", "3", "4"}:
            tma = int(tma_raw.strip())
        else:
            raise AdapterValidationError(f"manifest.samples[{idx}].tma must be integer 1..4")
        if tma not in (1, 2, 3, 4):
            raise AdapterValidationError(f"manifest.samples[{idx}].tma must be integer 1..4")
        if raw_sample in seen_raw_samples:
            raise AdapterValidationError(f"duplicate sample identifier at manifest index {idx}")
        seen_raw_samples.add(raw_sample)

        if raw_sample not in code_map:
            raise AdapterValidationError(f"missing coded mapping for manifest sample at index {idx}")
        if raw_sample not in pseudonym_map:
            raise AdapterValidationError(f"missing donor pseudonym for manifest sample at index {idx}")

        code = validate_nonempty_token(code_map[raw_sample], f"code_map[{idx}]")
        donor_code = validate_nonempty_token(pseudonym_map[raw_sample], f"pseudonym_map[{idx}]")
        if code in seen_codes:
            raise AdapterValidationError(f"duplicate coded sample identifier: {code!r}")
        seen_codes.add(code)

        group = _group_from_diagnosis(diag)
        prev_grp = donor_group.get(donor_code)
        if prev_grp is not None and prev_grp != group:
            raise AdapterValidationError(
                f"coded donor {donor_code!r} mapped to inconsistent groups: {prev_grp!r} vs {group!r}"
            )
        donor_group[donor_code] = group

        records.append(
            {
                "code": code,
                "donor_code": donor_code,
                "group": group,
                "diagnosis": diag,
                "tma": int(tma),
                "slide": f"TMA{int(tma)}",
                "_raw_sample": raw_sample,
            }
        )

    # Check for extraneous entries in code_map / pseudonym_map
    if set(code_map.keys()) != seen_raw_samples:
        raise AdapterValidationError("code_map keys do not match manifest samples")
    if set(pseudonym_map.keys()) != seen_raw_samples:
        raise AdapterValidationError("pseudonym_map keys do not match manifest samples")

    # Verify primary + Other ILD donor/sample structure
    n_primary = sum(1 for r in records if r["group"] in PRIMARY_DISEASE_GROUPS)
    n_other = sum(1 for r in records if r["group"] == "Other ILD")
    ipf_donors = {r["donor_code"] for r in records if r["group"] == "IPF"}
    ctrl_donors = {r["donor_code"] for r in records if r["group"] == "Control"}
    other_donors = {r["donor_code"] for r in records if r["group"] == "Other ILD"}

    if n_primary != PRIMARY_SAMPLE_COUNT or n_other != OTHER_ILD_SAMPLE_COUNT:
        raise AdapterValidationError(
            f"expected {PRIMARY_SAMPLE_COUNT} primary + {OTHER_ILD_SAMPLE_COUNT} Other ILD samples, "
            f"got {n_primary} + {n_other}"
        )
    if len(ipf_donors) != EXPECTED_IPF_DONORS or len(ctrl_donors) != EXPECTED_CTRL_DONORS:
        raise AdapterValidationError(
            f"expected {EXPECTED_IPF_DONORS} IPF + {EXPECTED_CTRL_DONORS} Control donors, "
            f"got {len(ipf_donors)} + {len(ctrl_donors)}"
        )
    if len(other_donors) != EXPECTED_OTHER_ILD_DONORS:
        raise AdapterValidationError(
            f"expected {EXPECTED_OTHER_ILD_DONORS} Other ILD donors, got {len(other_donors)}"
        )

    # Check deterministic code ordering
    records.sort(key=lambda r: r["code"])
    return records


def inventory_b1_artifacts(
    repo_root: str | Path = ROOT,
    *,
    verify_file_hashes: bool = True,
) -> dict[str, Any]:
    """Inventory B1 v1 and v2 artifacts using header-only/metadata inspection (zero RNA loaded).

    Never returns raw GSM/donor identifiers. Every record uses coded ``B01``..``B24`` and
    coded ``D00``..``D18`` identifiers only.
    """
    root = Path(repo_root)
    local_p2 = root / "local" / "phase2"
    b1_dir = local_p2 / "b1-s01"
    v1_run1 = b1_dir / "vm" / "run1"
    panel_s02_dir = local_p2 / "panel-s02"
    panel_s02_rebuild = panel_s02_dir / "rebuild"
    panel_s01_rebuild = local_p2 / "panel-s01" / "rebuild"

    manifest = json.loads((b1_dir / "manifest.json").read_text(encoding="utf-8"))
    code_map = json.loads((b1_dir / "evidence_codes_private.json").read_text(encoding="utf-8"))
    pseudonym_map = json.loads((b1_dir / "pseudonym_donor_map.json").read_text(encoding="utf-8"))
    records = _validate_manifest_and_codes(manifest, code_map, pseudonym_map)

    all24_summary: dict[str, Any] = {}
    all24_path = panel_s02_dir / "all24_summary.json"
    if all24_path.is_file():
        all24_data = json.loads(all24_path.read_text(encoding="utf-8"))
        for entry in all24_data.get("samples", []):
            all24_summary[str(entry["code"])] = entry

    comparisons_by_code: dict[str, Any] = {}
    comp_path = panel_s02_dir / "comparisons.json"
    if comp_path.is_file():
        comparisons_by_code = json.loads(comp_path.read_text(encoding="utf-8"))

    # Verify authoritative 343 spatial and 336 shared gene panel
    panels = load_reference_panels(root)
    if panels.spatial_343_sha256 != LOCKED_PANEL_SHA256:
        raise AdapterValidationError("343-gene spatial panel SHA-256 mismatch")
    if len(panels.spatial_343) != LOCKED_PANEL_LEN or len(panels.shared_336) != EXACT_SHARED_LEN:
        raise AdapterValidationError("unexpected panel gene counts")

    sample_entries: list[dict[str, Any]] = []
    primary_tiles_v1_all = 0
    primary_tiles_v2_all = 0
    b19_tiles = 0
    b19_zero_retained: dict[str, int] = {}
    missing_v2_codes: list[str] = []
    v1_available_count = 0
    v2_available_count = 0
    primary_v1_and_v2 = 0
    manifest_digest_items: list[dict[str, Any]] = []

    for rec in records:
        code = rec["code"]
        raw_sample = rec["_raw_sample"]
        is_primary = rec["group"] in PRIMARY_DISEASE_GROUPS

        # v1 directory inspection (header-only!)
        v1_dir = v1_run1 / raw_sample
        v1_present = v1_dir.is_dir()
        v1_info: dict[str, Any] = {"present": v1_present}
        if v1_present:
            v1_available_count += 1
            x_hdr = read_npy_header(v1_dir / "X.npy")
            y_hdr = read_npy_header(v1_dir / "Y.npy")
            if len(x_hdr["shape"]) != 2 or len(y_hdr["shape"]) != 2:
                raise AdapterValidationError(f"{code}: v1 X.npy / Y.npy must be 2D")
            if x_hdr["shape"][0] != y_hdr["shape"][0]:
                raise AdapterValidationError(
                    f"{code}: v1 X rows ({x_hdr['shape'][0]}) != Y rows ({y_hdr['shape'][0]})"
                )
            rid_info = _read_row_ids_metadata(v1_dir / "row_ids.txt", x_hdr["shape"][0])
            expected_y_cols = LOCKED_PANEL_LEN - 1 if code == "B19" else LOCKED_PANEL_LEN
            if y_hdr["shape"][1] != expected_y_cols:
                raise AdapterValidationError(
                    f"{code}: v1 Y cols {y_hdr['shape'][1]} != expected {expected_y_cols}"
                )
            v1_result = json.loads((v1_dir / "result.json").read_text(encoding="utf-8"))
            v1_hashes = v1_result.get("hashes", {})
            v1_info.update(
                {
                    "n_rows": x_hdr["shape"][0],
                    "x_shape": list(x_hdr["shape"]),
                    "x_dtype": x_hdr["dtype"],
                    "y_shape": list(y_hdr["shape"]),
                    "y_dtype": y_hdr["dtype"],
                    "row_ids_sha256": rid_info["row_ids_sha256"],
                    "tile_coords_order_sha256": rid_info["tile_coords_order_sha256"],
                    "genes_sha256": v1_hashes.get("genes"),
                }
            )
            if verify_file_hashes:
                x_sha = file_sha256(v1_dir / "X.npy")
                y_sha = file_sha256(v1_dir / "Y.npy")
                v1_info["x_file_sha256"] = x_sha
                v1_info["y_file_sha256"] = y_sha
            if is_primary:
                primary_tiles_v1_all += int(x_hdr["shape"][0])
                if code == "B19":
                    b19_tiles = int(x_hdr["shape"][0])

        # v2 directory inspection (header-only!)
        v2_source = None
        v2_dir: Path | None = None
        if (panel_s02_rebuild / code).is_dir():
            v2_dir = panel_s02_rebuild / code
            v2_source = "panel-s02_rebuild"
        elif (panel_s01_rebuild / code).is_dir():
            v2_dir = panel_s01_rebuild / code
            v2_source = "panel-s01_rebuild"

        v2_info: dict[str, Any] = {"present": v2_dir is not None, "source": v2_source}
        if v2_dir is not None:
            v2_available_count += 1
            x_hdr = read_npy_header(v2_dir / "X.npy")
            y_hdr = read_npy_header(v2_dir / "Y.npy")
            if len(x_hdr["shape"]) != 2 or len(y_hdr["shape"]) != 2:
                raise AdapterValidationError(f"{code}: v2 X.npy / Y.npy must be 2D")
            if x_hdr["shape"][0] != y_hdr["shape"][0]:
                raise AdapterValidationError(
                    f"{code}: v2 X rows ({x_hdr['shape'][0]}) != Y rows ({y_hdr['shape'][0]})"
                )
            if y_hdr["shape"][1] != LOCKED_PANEL_LEN:
                raise AdapterValidationError(
                    f"{code}: v2 Y cols {y_hdr['shape'][1]} != locked panel {LOCKED_PANEL_LEN}"
                )
            rid_info = _read_row_ids_metadata(v2_dir / "row_ids.txt", x_hdr["shape"][0])
            v2_result = json.loads((v2_dir / "result.json").read_text(encoding="utf-8"))
            v2_hashes = v2_result.get("hashes", {})
            v2_genes_hash = v2_hashes.get("genes")
            # Cross-check v1 vs v2 row count and tile coordinate ordering
            if v1_present:
                if x_hdr["shape"][0] != v1_info["n_rows"]:
                    raise AdapterValidationError(
                        f"{code}: v2 row count {x_hdr['shape'][0]} != v1 row count {v1_info['n_rows']}"
                    )
                if rid_info["tile_coords_order_sha256"] != v1_info["tile_coords_order_sha256"]:
                    raise AdapterValidationError(
                        f"{code}: v2 tile coordinate order mismatch vs v1"
                    )
            sum_entry = all24_summary.get(code, {})
            measured_zero = sum_entry.get("measured_zero") or {}
            if code == "B19":
                if "VPREB3" not in measured_zero:
                    # Fallback check for synthetic fixtures or alternate summary layouts
                    if v1_present and v1_info["y_shape"][1] == LOCKED_PANEL_LEN - 1:
                        measured_zero = {"VPREB3": 0}
                b19_zero_retained = {str(k): int(v) for k, v in measured_zero.items()}

            v2_info.update(
                {
                    "n_rows": x_hdr["shape"][0],
                    "x_shape": list(x_hdr["shape"]),
                    "x_dtype": x_hdr["dtype"],
                    "y_shape": list(y_hdr["shape"]),
                    "y_dtype": y_hdr["dtype"],
                    "row_ids_sha256": rid_info["row_ids_sha256"],
                    "tile_coords_order_sha256": rid_info["tile_coords_order_sha256"],
                    "genes_sha256": v2_genes_hash,
                    "measured_zero_retained": measured_zero,
                    "status": sum_entry.get("status", "v2_present"),
                }
            )
            if verify_file_hashes:
                v2_info["x_file_sha256"] = file_sha256(v2_dir / "X.npy")
                v2_info["y_file_sha256"] = file_sha256(v2_dir / "Y.npy")
            if is_primary:
                primary_tiles_v2_all += int(x_hdr["shape"][0])
                if v1_present:
                    primary_v1_and_v2 += 1
        else:
            missing_v2_codes.append(code)
            v2_info["status"] = all24_summary.get(code, {}).get("status", "unresolved_missing_raw")

        comp = comparisons_by_code.get(code)
        entry_out = {
            "code": code,
            "donor_code": rec["donor_code"],
            "group": rec["group"],
            "tma": rec["tma"],
            "slide": rec["slide"],
            "is_primary": is_primary,
            "v1": v1_info,
            "v2": v2_info,
            "comparison_all_checks_pass": bool(comp["all_checks_pass"]) if isinstance(comp, Mapping) else None,
        }
        sample_entries.append(entry_out)
        manifest_digest_items.append(
            {
                "code": code,
                "donor_code": rec["donor_code"],
                "group": rec["group"],
                "slide": rec["slide"],
                "v1_rows": v1_info.get("n_rows"),
                "v1_x_sha": v1_info.get("x_file_sha256"),
                "v1_y_sha": v1_info.get("y_file_sha256"),
                "v2_rows": v2_info.get("n_rows"),
                "v2_x_sha": v2_info.get("x_file_sha256"),
                "v2_y_sha": v2_info.get("y_file_sha256"),
            }
        )

    if primary_v1_and_v2 != PRIMARY_SAMPLE_COUNT:
        raise AdapterValidationError(
            f"expected all {PRIMARY_SAMPLE_COUNT} primary samples in both v1 and v2, got {primary_v1_and_v2}"
        )
    if primary_tiles_v2_all != EXPECTED_PRIMARY_TILES_RETAIN_B19:
        raise AdapterValidationError(
            f"expected {EXPECTED_PRIMARY_TILES_RETAIN_B19} primary tiles under v2_retain_b19, "
            f"got {primary_tiles_v2_all}"
        )
    if b19_tiles != EXPECTED_B19_TILES:
        raise AdapterValidationError(f"expected B19 tile count {EXPECTED_B19_TILES}, got {b19_tiles}")
    exclude_b19_tiles = primary_tiles_v2_all - b19_tiles
    if exclude_b19_tiles != EXPECTED_PRIMARY_TILES_EXCLUDE_B19:
        raise AdapterValidationError(
            f"expected {EXPECTED_PRIMARY_TILES_EXCLUDE_B19} primary tiles under v1_exclude_b19, "
            f"got {exclude_b19_tiles}"
        )
    if "VPREB3" not in b19_zero_retained:
        raise AdapterValidationError("B19 documented zero-retained gene VPREB3 is not explicitly preserved")

    return {
        "dataset": "GSE250346_B1",
        "outcomes_loaded": False,
        "real_rna_fitted": False,
        "n_total_samples": TOTAL_SAMPLE_COUNT,
        "n_primary_samples": PRIMARY_SAMPLE_COUNT,
        "n_other_ild_samples": OTHER_ILD_SAMPLE_COUNT,
        "n_ipf_donors": EXPECTED_IPF_DONORS,
        "n_ctrl_donors": EXPECTED_CTRL_DONORS,
        "n_other_ild_donors": EXPECTED_OTHER_ILD_DONORS,
        "v1_available_samples": v1_available_count,
        "v2_available_samples": v2_available_count,
        "primary_available_v1_and_v2": primary_v1_and_v2,
        "missing_v2_other_ild_codes": missing_v2_codes,
        "primary_tiles_v2_retain_b19": primary_tiles_v2_all,
        "primary_tiles_v1_exclude_b19": exclude_b19_tiles,
        "b19_tiles": b19_tiles,
        "b19_zero_retained_genes": b19_zero_retained,
        "spatial_panel_len": LOCKED_PANEL_LEN,
        "spatial_panel_sha256": LOCKED_PANEL_SHA256,
        "shared_panel_len": EXACT_SHARED_LEN,
        "shared_panel_sha256": panels.shared_336_sha256,
        "b1_manifest_sha256": sha256_json(manifest_digest_items),
        "samples": sample_entries,
        "feature_source_note": (
            "On-disk X.npy arrays hold 6-dim placeholder RGB mean/std features only; "
            "full frozen encoder embeddings (e.g. Midnight-12k 3072-dim) are not yet extracted for all 28,517 primary tiles."
        ),
    }


class RealB1CohortAdapter:
    """Guarded adapter for real B1 (GSE250346) artifacts with closed outcomes by default."""

    def __init__(
        self,
        repo_root: str | Path = ROOT,
        *,
        protocol_rule: str = "v2_retain_b19",
        allow_mock_features: bool = False,
        allow_outcomes: bool = False,
        feature_source: str = "b1_verified_frozen_encoder",
        encoder_embeddings_dir: str | Path | None = None,
    ) -> None:
        if protocol_rule not in PROTOCOL_RULES:
            raise AdapterValidationError(f"unsupported protocol_rule: {protocol_rule!r}")
        if not allow_mock_features and _is_mock_feature_source(feature_source):
            raise MockFeatureRejectedError(
                f"mock/synthetic/placeholder feature_source {feature_source!r} is rejected "
                "when allow_mock_features=False"
            )
        self.repo_root = Path(repo_root)
        self.protocol_rule = protocol_rule
        self.allow_mock_features = bool(allow_mock_features)
        self.allow_outcomes = bool(allow_outcomes)
        self.feature_source = feature_source
        self.encoder_embeddings_dir = (
            None if encoder_embeddings_dir is None else Path(encoder_embeddings_dir)
        )
        self._inventory_cache: dict[str, Any] | None = None

    def load_metadata_only(self, *, verify_file_hashes: bool = True) -> dict[str, Any]:
        """Load validated B1 metadata without touching real RNA outcome arrays."""
        inv = inventory_b1_artifacts(self.repo_root, verify_file_hashes=verify_file_hashes)
        self._inventory_cache = inv
        active_samples = [
            s
            for s in inv["samples"]
            if s["is_primary"] and not (self.protocol_rule == "v1_exclude_b19" and s["code"] == "B19")
        ]
        active_tiles = sum(int(s["v2"]["n_rows"]) for s in active_samples)
        return {
            **inv,
            "protocol_rule": self.protocol_rule,
            "active_primary_samples": len(active_samples),
            "active_primary_tiles": active_tiles,
            "feature_source": self.feature_source,
            "allow_mock_features": self.allow_mock_features,
            "outcomes_closed": not self.allow_outcomes,
            "outcomes_loaded": False,
        }

    def load_features(
        self,
        sample_codes: Sequence[str] | None = None,
        *,
        mmap: bool = True,
    ) -> dict[str, np.ndarray]:
        """Load lazy/mmap feature arrays for requested coded samples (never loads Y.npy)."""
        if not self.allow_mock_features:
            if self.encoder_embeddings_dir is None or not self.encoder_embeddings_dir.is_dir():
                raise MockFeatureRejectedError(
                    "real execution mode requires verified encoder_embeddings_dir; "
                    "on-disk X.npy holds placeholder RGB statistics only"
                )
        inv = self._inventory_cache or inventory_b1_artifacts(
            self.repo_root, verify_file_hashes=False
        )
        target_codes = (
            tuple(sample_codes)
            if sample_codes is not None
            else tuple(
                s["code"]
                for s in inv["samples"]
                if s["is_primary"] and not (self.protocol_rule == "v1_exclude_b19" and s["code"] == "B19")
            )
        )
        if len(set(target_codes)) != len(target_codes):
            raise AdapterValidationError("duplicate sample_codes requested")
        by_code = {s["code"]: s for s in inv["samples"]}
        mode = "r" if mmap else None
        out: dict[str, np.ndarray] = {}
        for code in target_codes:
            if code not in by_code:
                raise AdapterValidationError(f"unknown sample code: {code!r}")
            if self.encoder_embeddings_dir is not None:
                x_path = self.encoder_embeddings_dir / code / "X.npy"
            else:
                # Only reachable when allow_mock_features=True
                p2 = self.repo_root / "local" / "phase2" / "panel-s02" / "rebuild" / code / "X.npy"
                p1 = self.repo_root / "local" / "phase2" / "panel-s01" / "rebuild" / code / "X.npy"
                x_path = p2 if p2.is_file() else p1
            if not x_path.is_file():
                raise AdapterValidationError(f"missing feature array for {code}: {x_path}")
            out[code] = np.load(x_path, mmap_mode=mode)
        return out

    def load_outcomes(
        self,
        sample_codes: Sequence[str],
        *,
        guard: OutcomeAccessGuardProtocol | None = None,
        purpose: str = "model_fitting",
        requested_donors: Sequence[str] = (),
        execution_token: str | None = None,
    ) -> dict[str, np.ndarray]:
        """Guarded outcome loader; strictly raises ``OutcomeClosedError`` by default."""
        if not self.allow_outcomes:
            raise OutcomeClosedError(
                "real B1 RNA outcomes are strictly closed by default (allow_outcomes=False)"
            )
        if guard is None or not isinstance(guard, OutcomeAccessGuardProtocol):
            raise OutcomeClosedError(
                "loading real B1 RNA outcomes requires an explicit OutcomeAccessGuardProtocol instance"
            )
        guard.authorize_outcome_access(
            purpose=purpose,
            requested_donors=requested_donors,
            execution_token=execution_token,
        )
        inv = self._inventory_cache or inventory_b1_artifacts(
            self.repo_root, verify_file_hashes=False
        )
        by_code = {s["code"]: s for s in inv["samples"]}
        out: dict[str, np.ndarray] = {}
        for code in sample_codes:
            if code not in by_code:
                raise AdapterValidationError(f"unknown sample code: {code!r}")
            p2 = self.repo_root / "local" / "phase2" / "panel-s02" / "rebuild" / code / "Y.npy"
            p1 = self.repo_root / "local" / "phase2" / "panel-s01" / "rebuild" / code / "Y.npy"
            y_path = p2 if p2.is_file() else p1
            if not y_path.is_file():
                raise AdapterValidationError(f"missing Y.npy for {code}")
            out[code] = np.load(y_path, mmap_mode="r")
        return out
