"""Full January 20 protocol-equivalent synthetic cohort fixture (Phase 2 s04).

Constructs a deterministic synthetic paired spatial + single-cell atlas fixture matching
the full real-protocol dimensions (343 ordered spatial genes, 336 exact shared atlas genes,
54 low-detection genes, 7 IPF + 6 Control donors, 15 primary samples across 4 TMAs,
unequal tile counts, zero-total tiles in both groups, zero-retained VPREB3 in syn_sB19,
and >= 200 cells/donor in the atlas across 4 lineages with 70% myeloid skew).

Strictly synthetic identifiers only; never reads real B1 RNA.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from phase2.data import make_batch
from phase2.production.types import (
    EXACT_SHARED_LEN,
    LOCKED_PANEL_LEN,
    LOCKED_PANEL_SHA256,
    AtlasReferenceData,
    PairedCohortData,
    load_reference_panels,
    panel_sha256,
    sha256_json,
)

PROTOCOL_EQUIVALENT_SPEC: dict[str, Any] = {
    "seed": 20261220,
    "embed_dim": 32,
    "n_ipf_donors": 7,
    "n_ctrl_donors": 6,
    "n_samples": 15,
    "n_slides": 4,
    "n_spatial_genes": LOCKED_PANEL_LEN,
    "n_shared_atlas_genes": EXACT_SHARED_LEN,
    "n_atlas_ipf_donors": 6,
    "n_atlas_ctrl_donors": 6,
    "cells_per_atlas_donor": 220,
    "atlas_lineage_probs": {
        "Myeloid": 0.70,
        "Epithelial": 0.14,
        "Stromal": 0.08,
        "Lymphoid": 0.08,
    },
    "is_synthetic": True,
}


@dataclass(frozen=True)
class ProtocolEquivalentFixture:
    """Bundled protocol-equivalent synthetic cohort, atlas, reference panels, and manifest."""

    paired: PairedCohortData
    atlas: AtlasReferenceData
    spatial_343: tuple[str, ...]
    shared_336: tuple[str, ...]
    low_detection_54: tuple[str, ...]
    data_manifest_sha256: str
    manifest: dict[str, Any]


def build_protocol_equivalent_synthetic_fixture(
    *,
    seed: int = 20261220,
    embed_dim: int = 32,
    cells_per_atlas_donor: int = 220,
) -> ProtocolEquivalentFixture:
    """Build the full January 20 protocol-equivalent synthetic fixture (343/336 genes).

    Guarantees:
    - Exact 343 ordered spatial genes verified against ``LOCKED_PANEL_SHA256``.
    - Exact 336 shared atlas genes including the committed 54 low-detection genes.
    - 7 synthetic IPF + 6 synthetic Control donors, 15 primary samples across TMA1..TMA4.
    - Unequal tile counts, explicit zero-total tiles in both IPF and Control.
    - ``syn_sB19`` sample with zero-retained ``VPREB3`` column.
    - 6 IPF + 6 Control atlas donors with ``cells_per_atlas_donor >= 200`` across 4 lineages
      (Myeloid 70%, Epithelial 14%, Stromal 8%, Lymphoid 8%) supporting 100 cells/mixture
      without replacement.
    - Known deterministic signal structure (transferable morphology + aligned atlas covariance
      on shared genes + distinct density and composition features).
    """
    if cells_per_atlas_donor < 200:
        raise ValueError("cells_per_atlas_donor must be >= 200 for protocol-equivalent fixture")
    if embed_dim < 16:
        raise ValueError("embed_dim must be >= 16")

    panels = load_reference_panels()
    spatial_343 = panels.spatial_343
    shared_336 = panels.shared_336
    low_det_54 = panels.low_detection_54

    if len(spatial_343) != LOCKED_PANEL_LEN or panels.spatial_343_sha256 != LOCKED_PANEL_SHA256:
        raise ValueError("343-gene spatial panel failed SHA-256 verification")
    if len(shared_336) != EXACT_SHARED_LEN:
        raise ValueError(f"expected {EXACT_SHARED_LEN} shared genes, got {len(shared_336)}")

    rng = np.random.default_rng(int(seed))
    g_sp = len(spatial_343)
    g_atl = len(shared_336)
    shared_idx = [spatial_343.index(g) for g in shared_336]
    low_det_set = set(low_det_54)

    # Known deterministic signal structure:
    # - dims 0..2 drive coarse density shortcut features
    # - dims 3..6 drive 4-lineage image-only composition features
    # - dims 8..15 drive transferable spatial RNA morphology (aligned with atlas covariance)
    latent_dim = 8
    w_img_to_lat = rng.normal(0.0, 0.55, size=(latent_dim, latent_dim))
    basis_rna = rng.normal(0.0, 0.45, size=(latent_dim, g_sp))

    # Realistic expression tiers matching reference low-detection stratum (54 genes <1%).
    base_log_rate = np.empty(g_sp, dtype=np.float64)
    for gi, g in enumerate(spatial_343):
        if g in low_det_set:
            base_log_rate[gi] = float(rng.uniform(-4.0, -2.5))
        else:
            base_log_rate[gi] = float(rng.uniform(-0.6, 1.3))

    ipf_donors = [f"syn_ipf_d{i:02d}" for i in range(7)]
    ctrl_donors = [f"syn_ctrl_d{i:02d}" for i in range(6)]
    all_donors = [(d, "IPF") for d in ipf_donors] + [(d, "Control") for d in ctrl_donors]

    tma_names = ("TMA1", "TMA2", "TMA3", "TMA4")
    # Unequal tile counts spanning small to large samples (15 samples total).
    tile_counts_cycle = (24, 36, 18, 48, 22, 64, 30, 28, 40, 20, 52, 26, 34, 44, 19)

    rows: list[dict[str, Any]] = []
    sample_to_donor: dict[str, str] = {}
    row_slides: list[str] = []
    row_groups: list[str] = []
    row_coords: list[tuple[float, float]] = []
    row_density: list[np.ndarray] = []
    row_comp: list[np.ndarray] = []
    zero_retained: dict[str, tuple[str, ...]] = {}
    n_zero_ipf = 0
    n_zero_ctrl = 0
    sample_counter = 1

    # Mild density and composition couplings distinct from dims 8..15 morphology.
    w_dens = rng.normal(0.0, 0.12, size=(3, g_sp))
    w_comp = rng.normal(0.0, 0.20, size=(4, g_sp))
    vpreb_col = spatial_343.index("VPREB3")

    for d_idx, (donor_id, group) in enumerate(all_donors):
        slide = tma_names[d_idx % len(tma_names)]
        # Last IPF donor and last Control donor each have 2 samples -> 15 total samples.
        is_last_ipf = group == "IPF" and donor_id == ipf_donors[-1]
        is_last_ctrl = group == "Control" and donor_id == ctrl_donors[-1]
        n_samples = 2 if (is_last_ipf or is_last_ctrl) else 1

        for s_local in range(n_samples):
            is_b19_like = is_last_ipf and s_local == 0
            sname = "syn_sB19" if is_b19_like else f"syn_s{sample_counter:02d}"
            sample_counter += 1
            sample_to_donor[sname] = donor_id
            n_tiles = tile_counts_cycle[(sample_counter - 2) % len(tile_counts_cycle)]

            X_s = rng.normal(0.0, 1.0, size=(n_tiles, embed_dim)).astype(np.float64)
            dens_s = np.column_stack([X_s[:, 0], X_s[:, 1], np.abs(X_s[:, 2])])
            logits_c = X_s[:, 3:7]
            logits_c = logits_c - np.max(logits_c, axis=1, keepdims=True)
            comp_s = np.exp(logits_c)
            comp_s /= np.sum(comp_s, axis=1, keepdims=True)

            lat_s = X_s[:, 8:16] @ w_img_to_lat
            group_shift = 0.20 if group == "IPF" else -0.20
            eta = (
                base_log_rate[None, :]
                + lat_s @ basis_rna
                + dens_s @ w_dens
                + (comp_s - 0.25) @ w_comp
                + group_shift * basis_rna[0:1, :]
            )
            rates = np.exp(np.clip(eta, -5.0, 3.8))
            # Negative-binomial-like overdispersed sparse integer counts via Gamma-Poisson mixture.
            gamma_scale = rng.gamma(shape=3.0, scale=1.0 / 3.0, size=rates.shape)
            counts_s = rng.poisson(rates * gamma_scale * 2.5).astype(np.int32)

            if is_b19_like:
                counts_s[:, vpreb_col] = 0
                zero_retained[sname] = ("VPREB3",)

            # Explicit zero-total tiles in both IPF and Control groups.
            if d_idx in (0, 2, 7, 9) and s_local == 0:
                counts_s[0, :] = 0
                if group == "IPF":
                    n_zero_ipf += 1
                else:
                    n_zero_ctrl += 1

            for t in range(n_tiles):
                gx, gy = float((t % 8) * 54.4), float((t // 8) * 54.4)
                rows.append(
                    {
                        "name": sname,
                        "row_id": f"{sname}_tile{t:03d}",
                        "img_embed": X_s[t].astype(np.float32),
                        "spot_gexp": counts_s[t],
                    }
                )
                row_slides.append(slide)
                row_groups.append(group)
                row_coords.append((gx, gy))
                row_density.append(dens_s[t].astype(np.float32))
                row_comp.append(comp_s[t].astype(np.float32))

    batch = make_batch(rows, sample_to_donor, list(spatial_343))
    n_total = len(rows)
    paired = PairedCohortData(
        row_id=batch["row_id"],
        sample=batch["sample"],
        donor=batch["patient"],
        source=np.full(n_total, "synthetic_spatial_b1_protocol"),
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

    # Single-cell atlas: 6 IPF + 6 Control donors, >= 200 cells/donor, 70% myeloid skew.
    lineages = ("Myeloid", "Epithelial", "Stromal", "Lymphoid")
    lineage_probs = (0.70, 0.14, 0.08, 0.08)
    atlas_basis = basis_rna[:, shared_idx]
    atlas_base = base_log_rate[shared_idx]

    cell_ids: list[str] = []
    cell_donors: list[str] = []
    cell_groups: list[str] = []
    cell_lineages: list[str] = []
    count_blocks: list[np.ndarray] = []

    atl_donors = (
        [(f"atl_ipf_d{i:02d}", "IPF") for i in range(6)]
        + [(f"atl_ctrl_d{i:02d}", "Control") for i in range(6)]
    )
    for adonor, agroup in atl_donors:
        g_shift = 0.20 if agroup == "IPF" else -0.20
        lins = rng.choice(lineages, size=cells_per_atlas_donor, p=lineage_probs)
        z_atl = rng.normal(0.0, 1.1, size=(cells_per_atlas_donor, latent_dim))
        rates = np.exp(
            np.clip(atlas_base[None, :] + z_atl @ atlas_basis + g_shift * atlas_basis[0:1, :] - 1.6, -5.5, 3.0)
        )
        umi = rng.poisson(rates).astype(np.float32)
        for c in range(cells_per_atlas_donor):
            cell_ids.append(f"{adonor}_c{c:04d}")
            cell_donors.append(adonor)
            cell_groups.append(agroup)
            cell_lineages.append(str(lins[c]))
        count_blocks.append(umi)

    atlas = AtlasReferenceData(
        cell_id=np.asarray(cell_ids, dtype=str),
        donor=np.asarray(cell_donors, dtype=str),
        source=np.full(len(cell_ids), "synthetic_atlas_gse136831_protocol"),
        disease_group=np.asarray(cell_groups, dtype=str),
        lineage=np.asarray(cell_lineages, dtype=str),
        genes=np.asarray(shared_336, dtype=str),
        counts=np.vstack(count_blocks),
        independence_status="unknown",
    )

    shared_sha = panel_sha256(shared_336)
    manifest: dict[str, Any] = {
        "schema": "s04.synthetic_protocol_fixture.v1",
        "is_synthetic": True,
        "seed": int(seed),
        "embed_dim": int(embed_dim),
        "n_ipf_donors": len(ipf_donors),
        "n_ctrl_donors": len(ctrl_donors),
        "n_samples": len(sample_to_donor),
        "n_slides": len(tma_names),
        "n_tiles_total": int(n_total),
        "n_zero_total_tiles_ipf": int(n_zero_ipf),
        "n_zero_total_tiles_ctrl": int(n_zero_ctrl),
        "zero_retained_genes": {k: list(v) for k, v in sorted(zero_retained.items())},
        "n_spatial_genes": g_sp,
        "n_shared_atlas_genes": g_atl,
        "n_low_detection_genes": len(low_det_54),
        "spatial_343_sha256": LOCKED_PANEL_SHA256,
        "shared_336_sha256": shared_sha,
        "n_atlas_ipf_donors": 6,
        "n_atlas_ctrl_donors": 6,
        "cells_per_atlas_donor": int(cells_per_atlas_donor),
        "n_atlas_cells_total": int(len(cell_ids)),
        "atlas_lineage_probs": dict(zip(lineages, lineage_probs)),
    }
    data_manifest_sha256 = sha256_json(manifest)
    manifest["data_manifest_sha256"] = data_manifest_sha256

    return ProtocolEquivalentFixture(
        paired=paired,
        atlas=atlas,
        spatial_343=spatial_343,
        shared_336=shared_336,
        low_detection_54=low_det_54,
        data_manifest_sha256=data_manifest_sha256,
        manifest=manifest,
    )
