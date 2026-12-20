"""Swedish Visium S-BSST1410 external-validation metadata adapter (metadata-only, s05).

Reads only local cached files and the committed ``phase2/s05/sweden/summary.json``:

  * the cached image-alignment ZIP (oligo spot coordinates and tissue flags only);
  * the cached metadata TSV (sample key, condition, donor alias, block alias).

Never downloads, never opens matrix or expression data, and never reports ``outcomes_loaded=True``.
The S-BSST1410 cohort is an external validation set: every donor carries
``role="external_validation_only"`` and must stay out of training and model selection.

The manifest SHA-256 covers only ordinal-indexed fields and source-file digests, so sample keys
and image names never enter the digest. Sample keys are returned in memory for the coordinator.
"""
from __future__ import annotations

import copy
import csv
import io
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any
import zipfile

from phase2.production.adapters.b1_adapter import AdapterValidationError, file_sha256
from phase2.production.types import ROOT, sha256_json

DATASET = "S-BSST1410"
ROLE = "external_validation_only"
EXPECTED_SECTIONS = 25
EXPECTED_BLOCKS = 16
EXPECTED_DONORS = 8
EXPECTED_CONDITION_DONORS = {"IPF": 4, "control": 4}
SCALE_TOL = 0.02  # matches the s05 resolver's relative tolerance
REQUIRED_TSV_COLUMNS = ("sample_id", "condition", "subject_alias", "tissue_alias")
ALIGN_PREFIX = "image_alignment_jsons/"

DEFAULT_CACHE_RELPATH = "local/phase2/s05/cache/sweden_sbsst1410/hs_image_alignment_jsons.zip"
DEFAULT_SUMMARY_RELPATH = "phase2/s05/sweden/summary.json"
DEFAULT_METADATA_RELPATH = "local/phase2/donor-review/sweden.tsv"


class SwedenCacheMissingError(AdapterValidationError):
    """Raised when a required local cache file is absent. The adapter never downloads."""


class SwedenOutcomeLockedError(PermissionError):
    """Raised by every method that would load counts, expression, or outcomes."""


class SwedenManifestDigestError(AdapterValidationError):
    """Raised when the computed manifest digest differs from the pinned expected digest."""


def _load_summary(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, Mapping):
        raise AdapterValidationError("summary.json must be a JSON object")
    return dict(data)


def _load_metadata_rows(path: Path) -> list[dict[str, str]]:
    text = path.read_text(encoding="utf-8-sig")
    reader = csv.DictReader(io.StringIO(text, newline=None), delimiter="\t")
    fields = reader.fieldnames or []
    missing = [c for c in REQUIRED_TSV_COLUMNS if c not in fields]
    if missing:
        raise AdapterValidationError(f"metadata TSV missing required columns: {missing}")
    rows = [dict(r) for r in reader]
    for idx, row in enumerate(rows):
        for col in REQUIRED_TSV_COLUMNS:
            value = row.get(col)
            if not value or value != value.strip():
                raise AdapterValidationError(f"metadata TSV row {idx} has empty or padded {col!r}")
    return rows


class SwedenVisiumAdapter:
    """Metadata-only adapter for the Swedish Visium S-BSST1410 external-validation cohort."""

    def __init__(
        self,
        repo_root: str | Path = ROOT,
        *,
        cache_zip: str | Path | None = None,
        summary_path: str | Path | None = None,
        metadata_tsv: str | Path | None = None,
        expected_manifest_sha256: str | None = None,
    ) -> None:
        self.repo_root = Path(repo_root)
        self.cache_zip = Path(cache_zip) if cache_zip is not None else self.repo_root / DEFAULT_CACHE_RELPATH
        self.summary_path = (
            Path(summary_path) if summary_path is not None else self.repo_root / DEFAULT_SUMMARY_RELPATH
        )
        self.metadata_tsv = (
            Path(metadata_tsv) if metadata_tsv is not None else self.repo_root / DEFAULT_METADATA_RELPATH
        )
        self.expected_manifest_sha256 = expected_manifest_sha256
        self.outcomes_loaded = False
        self._inventory: dict[str, Any] | None = None

    # ------------------------------------------------------------------ helpers
    def _require_files(self) -> None:
        required = (
            ("alignment cache ZIP", self.cache_zip),
            ("summary.json", self.summary_path),
            ("metadata TSV", self.metadata_tsv),
        )
        for label, path in required:
            if not path.is_file():
                raise SwedenCacheMissingError(
                    f"{label} is missing at {path}. This adapter reads only local cached files "
                    "and never downloads; restore the cache from the approved s05 step first."
                )

    def _build_inventory(self) -> dict[str, Any]:
        self._require_files()
        summary_sha = file_sha256(self.summary_path)
        zip_sha = file_sha256(self.cache_zip)
        tsv_sha = file_sha256(self.metadata_tsv)

        summary = _load_summary(self.summary_path)
        details = summary.get("records_detail")
        if not isinstance(details, Mapping):
            raise AdapterValidationError("summary.json lacks records_detail")
        if summary.get("records") != EXPECTED_SECTIONS or len(details) != EXPECTED_SECTIONS:
            raise AdapterValidationError(
                f"summary.json must hold {EXPECTED_SECTIONS} records, got "
                f"{summary.get('records')} / {len(details)}"
            )
        ordinals = [f"{i:02d}" for i in range(EXPECTED_SECTIONS)]
        if sorted(details) != ordinals:
            raise AdapterValidationError("summary.json record ordinals must be 00..24")

        rows = _load_metadata_rows(self.metadata_tsv)
        if len(rows) != EXPECTED_SECTIONS:
            raise AdapterValidationError(f"metadata TSV must hold {EXPECTED_SECTIONS} sections")
        section_ids = [r["sample_id"] for r in rows]
        if len(set(section_ids)) != EXPECTED_SECTIONS:
            raise AdapterValidationError("metadata TSV sample_id values must be unique")

        donor_of_block: dict[str, set[str]] = {}
        condition_of_donor: dict[str, set[str]] = {}
        for r in rows:
            donor_of_block.setdefault(r["tissue_alias"], set()).add(r["subject_alias"])
            condition_of_donor.setdefault(r["subject_alias"], set()).add(r["condition"])
        if len(condition_of_donor) != EXPECTED_DONORS:
            raise AdapterValidationError(
                f"expected {EXPECTED_DONORS} donors, got {len(condition_of_donor)}"
            )
        if len(donor_of_block) != EXPECTED_BLOCKS:
            raise AdapterValidationError(f"expected {EXPECTED_BLOCKS} blocks, got {len(donor_of_block)}")
        if any(len(v) != 1 for v in donor_of_block.values()):
            raise AdapterValidationError("each block must belong to exactly one donor")
        if any(len(v) != 1 for v in condition_of_donor.values()):
            raise AdapterValidationError("each donor must have exactly one condition")
        cond_counts: dict[str, int] = {}
        for donor, conds in condition_of_donor.items():
            cond = next(iter(conds))
            cond_counts[cond] = cond_counts.get(cond, 0) + 1
        if cond_counts != EXPECTED_CONDITION_DONORS:
            raise AdapterValidationError(f"condition donor counts {cond_counts} != expected")

        # Ordinal order is the sorted sample key order used by the s05 resolver.
        by_key = sorted(rows, key=lambda r: r["sample_id"])
        sections: list[dict[str, Any]] = []
        total_spots = 0
        with zipfile.ZipFile(self.cache_zip) as archive:
            names = set(archive.namelist())
            for ordinal, row in zip(ordinals, by_key):
                sid = row["sample_id"]
                member = f"{ALIGN_PREFIX}{sid}.json"
                if member not in names:
                    raise AdapterValidationError(f"alignment JSON missing from cache ZIP for ordinal {ordinal}")
                align = json.loads(archive.read(member).decode("utf-8"))
                if f"{align.get('serialNumber')}-{align.get('area')}" != sid:
                    raise AdapterValidationError(f"alignment JSON identity mismatch at ordinal {ordinal}")
                oligo = align.get("oligo")
                if not isinstance(oligo, list) or not oligo:
                    raise AdapterValidationError(f"alignment JSON has no oligo spots at ordinal {ordinal}")

                rec = details[ordinal]
                gene = rec.get("gene", {})
                a = rec.get("alignment", {})
                if gene.get("gene_pass") is not True or a.get("pass") is not True:
                    raise AdapterValidationError(f"summary record {ordinal} did not pass its checks")
                if int(a.get("spots", -1)) != len(oligo):
                    raise AdapterValidationError(f"spot count mismatch at ordinal {ordinal}")
                if float(a.get("scale_from_dia_rel_err", 1.0)) > SCALE_TOL or float(
                    a.get("hires_scale_rel_err", 1.0)
                ) > SCALE_TOL:
                    raise AdapterValidationError(f"scale tolerance exceeded at ordinal {ordinal}")

                in_tissue = sum(1 for spot in oligo if bool(spot.get("tissue")))
                total_spots += len(oligo)
                sections.append(
                    {
                        "ordinal": ordinal,
                        "section_key": sid,
                        "block": row["tissue_alias"],
                        "donor": row["subject_alias"],
                        "condition": row["condition"],
                        "role": ROLE,
                        "image_file": f"{sid}.jpg",
                        "scale_factors": {
                            "affine_scale_fit": float(a["scale_fit"]),
                            "spot_diameter_rel_err": float(a["scale_from_dia_rel_err"]),
                            "hires_scale_rel_err": float(a["hires_scale_rel_err"]),
                            "jpeg_wh": [int(v) for v in rec["jpeg_wh"]],
                            "hires_wh": [int(v) for v in rec["hires_wh"]],
                        },
                        "spot_count": len(oligo),
                        "in_tissue_spot_count": in_tissue,
                    }
                )

        donors: list[dict[str, Any]] = []
        for donor in sorted(condition_of_donor):
            donor_secs = [s for s in sections if s["donor"] == donor]
            donors.append(
                {
                    "donor": donor,
                    "condition": next(iter(condition_of_donor[donor])),
                    "role": ROLE,
                    "n_sections": len(donor_secs),
                    "n_blocks": len({s["block"] for s in donor_secs}),
                }
            )

        # Digest payload: ordinal-indexed fields and source-file digests only (no sample keys).
        payload = {
            "dataset": DATASET,
            "role": ROLE,
            "sections": [
                {
                    "ordinal": s["ordinal"],
                    "block": s["block"],
                    "donor": s["donor"],
                    "condition": s["condition"],
                    "spot_count": s["spot_count"],
                    "in_tissue_spot_count": s["in_tissue_spot_count"],
                    "scale_factors": s["scale_factors"],
                }
                for s in sections
            ],
            "sources": {
                "summary_json_sha256": summary_sha,
                "alignment_zip_sha256": zip_sha,
                "metadata_tsv_sha256": tsv_sha,
            },
        }
        manifest_sha = sha256_json(payload)
        return {
            "dataset": DATASET,
            "role": ROLE,
            "outcomes_loaded": False,
            "counts_loaded": False,
            "n_sections": len(sections),
            "n_blocks": len({s["block"] for s in sections}),
            "n_donors": len(donors),
            "condition_donor_counts": dict(EXPECTED_CONDITION_DONORS),
            "total_spots": total_spots,
            "total_in_tissue_spots": sum(s["in_tissue_spot_count"] for s in sections),
            "sections": sections,
            "donors": donors,
            "source_sha256": {
                "summary_json": summary_sha,
                "alignment_zip": zip_sha,
                "metadata_tsv": tsv_sha,
            },
            "manifest_sha256": manifest_sha,
        }

    # --------------------------------------------------------------- public API
    def inventory(self) -> dict[str, Any]:
        """Return the metadata inventory and verify the manifest digest when one is pinned."""
        if self._inventory is None:
            inv = self._build_inventory()
            if self.expected_manifest_sha256 is not None and inv["manifest_sha256"] != self.expected_manifest_sha256:
                raise SwedenManifestDigestError(
                    "Swedish manifest SHA-256 does not match the pinned digest; "
                    "the cache or summary.json has changed since the digest was recorded"
                )
            self._inventory = inv
        return copy.deepcopy(self._inventory)

    def donor_groups(self) -> dict[str, list[str]]:
        """Map each donor alias to its sorted section keys for donor-level averaging."""
        inv = self.inventory()
        groups: dict[str, list[str]] = {}
        for sec in inv["sections"]:
            groups.setdefault(sec["donor"], []).append(sec["section_key"])
        return {donor: sorted(keys) for donor, keys in sorted(groups.items())}

    def load_counts(self, *args: Any, **kwargs: Any) -> None:
        """Locked: this adapter never loads count matrices."""
        raise SwedenOutcomeLockedError("Swedish S-BSST1410 counts are locked in the metadata-only adapter")

    def load_expression(self, *args: Any, **kwargs: Any) -> None:
        """Locked: this adapter never loads expression values."""
        raise SwedenOutcomeLockedError("Swedish S-BSST1410 expression is locked in the metadata-only adapter")

    def load_outcomes(self, *args: Any, **kwargs: Any) -> None:
        """Locked: outcomes are never available from this adapter."""
        raise SwedenOutcomeLockedError("Swedish S-BSST1410 outcomes are locked in the metadata-only adapter")
