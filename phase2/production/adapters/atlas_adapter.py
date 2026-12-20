"""GSE136831 single-cell atlas metadata-only adapter with strict independence guard (s04).

Inspects ``local/phase2/reference-s02/``, ``local/phase2/reference-s01/``, and
``local/phase2/downloads/gse136831/`` without loading full count matrices or upgrading
``independence_status`` above ``"unknown"`` without documented crosswalk evidence.
Never leaks private atlas donor identifiers into committed outputs.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any
import zipfile

import numpy as np

from phase2.production.adapters.b1_adapter import AdapterValidationError, file_sha256
from phase2.production.types import (
    ATLAS_INDEPENDENCE_STATES,
    EXACT_SHARED_LEN,
    ROOT,
    load_reference_panels,
    sha256_json,
)

EXPECTED_ATLAS_TOTAL_GENES = 45_947
EXPECTED_ATLAS_TOTAL_CELLS = 312_928
EXPECTED_ATLAS_EXTRACTED_GENES = 337  # 336 exact shared + 1 alias candidate (CTGF)
EXPECTED_ATLAS_IPF_DONORS = 32
EXPECTED_ATLAS_CTRL_DONORS = 28
EXPECTED_ATLAS_COPD_DONORS = 18


class AtlasIndependenceError(ValueError):
    """Raised when attempting to upgrade atlas donor independence without crosswalk evidence."""


def read_npz_headers(path: str | Path) -> dict[str, dict[str, Any]]:
    """Inspect ``.npy`` array headers inside an ``.npz`` archive without loading array values."""
    p = Path(path)
    if not p.is_file():
        raise AdapterValidationError(f"npz file does not exist: {p}")
    headers: dict[str, dict[str, Any]] = {}
    with zipfile.ZipFile(p, "r") as zf:
        for info in zf.infolist():
            if not info.filename.endswith(".npy"):
                continue
            key = info.filename.removesuffix(".npy")
            with zf.open(info.filename, "r") as fh:
                major, minor = np.lib.format.read_magic(fh)
                if (major, minor) == (1, 0):
                    shape, fortran, dtype = np.lib.format.read_array_header_1_0(fh)
                elif (major, minor) == (2, 0):
                    shape, fortran, dtype = np.lib.format.read_array_header_2_0(fh)
                elif (major, minor) == (3, 0):
                    shape, fortran, dtype = np.lib.format.read_array_header_3_0(fh)
                else:
                    raise AdapterValidationError(
                        f"unsupported npy version {(major, minor)} inside {p.name}:{info.filename}"
                    )
            headers[key] = {
                "shape": tuple(int(d) for d in shape),
                "dtype": str(dtype),
                "fortran_order": bool(fortran),
                "uncompressed_bytes": int(info.file_size),
            }
    return headers


class GSE136831AtlasAdapter:
    """Metadata-only adapter for GSE136831 single-cell atlas reference artifacts."""

    def __init__(
        self,
        repo_root: str | Path = ROOT,
        *,
        independence_status: str = "unknown",
        crosswalk_evidence: str | None = None,
    ) -> None:
        if independence_status not in ATLAS_INDEPENDENCE_STATES:
            raise AtlasIndependenceError(f"invalid independence_status: {independence_status!r}")
        if independence_status != "unknown" and not (
            isinstance(crosswalk_evidence, str) and crosswalk_evidence.strip()
        ):
            raise AtlasIndependenceError(
                f"cannot set independence_status={independence_status!r} without documented crosswalk evidence; "
                "must remain 'unknown'"
            )
        self.repo_root = Path(repo_root)
        self.independence_status = independence_status
        self.crosswalk_evidence = crosswalk_evidence

    def inspect_metadata(self, *, verify_file_hashes: bool = True) -> dict[str, Any]:
        """Validate GSE136831 reference-s02, reference-s01, and download metadata without loading counts."""
        local_p2 = self.repo_root / "local" / "phase2"
        ref2 = local_p2 / "reference-s02"
        ref1 = local_p2 / "reference-s01"
        dl = local_p2 / "downloads" / "gse136831"

        stream_path = ref2 / "stream_info.json"
        donor_order_path = ref2 / "donor_order.json"
        panel_counts_path = ref2 / "panel_counts.npz"
        cell_panel_total_path = ref2 / "cell_panel_total.npz"
        donor_det_path = ref2 / "donor_detection.npz"

        for required in (stream_path, donor_order_path, panel_counts_path, donor_det_path):
            if not required.is_file():
                raise AdapterValidationError(f"missing required GSE136831 artifact: {required}")

        stream_info = json.loads(stream_path.read_text(encoding="utf-8"))
        donor_order = json.loads(donor_order_path.read_text(encoding="utf-8"))

        hdr = stream_info.get("header", {})
        n_genes_total = int(hdr.get("rows", 0))
        n_cells_total = int(hdr.get("cols", 0))
        if n_genes_total != EXPECTED_ATLAS_TOTAL_GENES:
            raise AdapterValidationError(
                f"atlas total genes {n_genes_total} != expected {EXPECTED_ATLAS_TOTAL_GENES}"
            )
        if n_cells_total != EXPECTED_ATLAS_TOTAL_CELLS:
            raise AdapterValidationError(
                f"atlas total cells {n_cells_total} != expected {EXPECTED_ATLAS_TOTAL_CELLS}"
            )

        ipf_count = len(donor_order.get("IPF", []))
        ctrl_count = len(donor_order.get("Control", []))
        copd_count = len(donor_order.get("COPD", []))
        if ipf_count != EXPECTED_ATLAS_IPF_DONORS or ctrl_count != EXPECTED_ATLAS_CTRL_DONORS:
            raise AdapterValidationError(
                f"unexpected atlas donor counts: IPF={ipf_count}, Control={ctrl_count}"
            )
        if copd_count != EXPECTED_ATLAS_COPD_DONORS:
            raise AdapterValidationError(f"unexpected atlas COPD donor count: {copd_count}")

        panel_counts_hdr = read_npz_headers(panel_counts_path)
        donor_det_hdr = read_npz_headers(donor_det_path)
        cell_total_hdr = (
            read_npz_headers(cell_panel_total_path) if cell_panel_total_path.is_file() else {}
        )

        # Verify gene axis alignment (337 = 336 exact shared + CTGF alias candidate)
        with np.load(donor_det_path, allow_pickle=False) as d:
            atlas_genes = [str(g) for g in d["genes"].tolist()]
        if len(atlas_genes) != EXPECTED_ATLAS_EXTRACTED_GENES:
            raise AdapterValidationError(
                f"expected {EXPECTED_ATLAS_EXTRACTED_GENES} extracted atlas genes, got {len(atlas_genes)}"
            )
        if len(set(atlas_genes)) != len(atlas_genes):
            raise AdapterValidationError("duplicate genes in GSE136831 donor_detection.npz")

        panels = load_reference_panels(self.repo_root)
        missing_exact = sorted(set(panels.shared_336) - set(atlas_genes))
        extra_genes = sorted(set(atlas_genes) - set(panels.shared_336))
        if missing_exact:
            raise AdapterValidationError(
                f"GSE136831 missing exact shared panel genes: {missing_exact[:5]}"
            )
        if len(panels.shared_336) != EXACT_SHARED_LEN:
            raise AdapterValidationError(f"expected {EXACT_SHARED_LEN} exact shared genes")

        # Verify cell/gene metadata files in reference-s01
        meta_files = {
            "gene_ids_gz": (ref1 / "GSE136831_AllCells.GeneIDs.txt.gz").is_file(),
            "cell_barcodes_gz": (ref1 / "GSE136831_AllCells.cellBarcodes.txt.gz").is_file(),
            "metadata_table_gz": (
                ref1 / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz"
            ).is_file(),
        }
        mtx_path = dl / "GSE136831_RawCounts_Sparse.mtx.gz"
        raw_mtx_present = mtx_path.is_file()
        raw_mtx_bytes = int(mtx_path.stat().st_size) if raw_mtx_present else None

        artifact_hashes: dict[str, str] = {}
        if verify_file_hashes:
            artifact_hashes["stream_info_json"] = file_sha256(stream_path)
            artifact_hashes["donor_order_json"] = file_sha256(donor_order_path)
            artifact_hashes["panel_counts_npz"] = file_sha256(panel_counts_path)
            artifact_hashes["donor_detection_npz"] = file_sha256(donor_det_path)
            if cell_panel_total_path.is_file():
                artifact_hashes["cell_panel_total_npz"] = file_sha256(cell_panel_total_path)

        # Verify SHA256SUMS record against stream_info without re-hashing 2.15 GB raw file every call
        verify_info = stream_info.get("verify", {})
        raw_mtx_sha256_recorded = verify_info.get("sha256")
        if raw_mtx_sha256_recorded:
            artifact_hashes["raw_mtx_gz_recorded_sha256"] = str(raw_mtx_sha256_recorded)

        atlas_manifest_payload = {
            "dataset": "GSE136831",
            "n_genes_total": n_genes_total,
            "n_cells_total": n_cells_total,
            "n_extracted_genes": len(atlas_genes),
            "n_exact_shared_genes": EXACT_SHARED_LEN,
            "shared_336_sha256": panels.shared_336_sha256,
            "n_ipf_donors": ipf_count,
            "n_ctrl_donors": ctrl_count,
            "n_copd_donors": copd_count,
            "artifact_hashes": artifact_hashes,
        }

        return {
            "dataset": "GSE136831",
            "counts_loaded": False,
            "independence_status": self.independence_status,
            "biological_independence_proven": False,
            "n_genes_total": n_genes_total,
            "n_cells_total": n_cells_total,
            "n_extracted_genes": len(atlas_genes),
            "n_exact_shared_genes": EXACT_SHARED_LEN,
            "alias_candidate_extra_genes": extra_genes,
            "shared_336_sha256": panels.shared_336_sha256,
            "n_donors_total": ipf_count + ctrl_count + copd_count,
            "n_ipf_donors": ipf_count,
            "n_ctrl_donors": ctrl_count,
            "n_copd_donors": copd_count,
            "panel_counts_headers": panel_counts_hdr,
            "cell_panel_total_headers": cell_total_hdr,
            "donor_detection_headers": donor_det_hdr,
            "reference_s01_metadata_files": meta_files,
            "raw_mtx_gz_present": raw_mtx_present,
            "raw_mtx_gz_bytes": raw_mtx_bytes,
            "raw_mtx_verified_in_stream_info": bool(verify_info.get("sha256sums", False)),
            "artifact_hashes": artifact_hashes,
            "atlas_manifest_sha256": sha256_json(atlas_manifest_payload),
            "remaining_data_dependencies": [
                "Full frozen encoder embeddings (e.g., Midnight-12k 3,072-dim) for 28,517 primary B1 tiles",
                "4 deferred Other-ILD raw GEO sample rebuilds (B06, B12, B23, B24; ~3.1 GB) if Other-ILD modeling is requested",
                "Documented cross-study donor crosswalk or procurement statement for GSE136831 vs GSE250346",
                "External validation spatial cohort (e.g., S-BSST1410 / E-MTAB-14121)",
            ],
        }
