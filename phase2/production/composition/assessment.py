"""Structured feasibility assessment of image-only composition estimators for human lung H&E (s04)."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from phase2.production.composition.interface import (
    COMPOSITION_TIERS,
    evaluate_composition_claim_permissions,
)

B1_PATCH_GEOMETRY: dict[str, Any] = {
    "patch_px": 256,
    "mpp_um_per_px": 0.2125,
    "fov_um": 54.4,
    "approx_magnification": "40x",
    "patch_area_um2": round(256 * 256 * 0.2125 * 0.2125, 2),
    "patch_area_mm2": round((256 * 256 * 0.2125 * 0.2125) / 1e6, 6),
    "boundary_truncation_note": (
        "At 54.4 um FOV (256x256 px), edge-crossing nuclei represent a non-trivial fraction "
        "of patch objects; overlapping context padding is required for segmentation models."
    ),
}

RANKED_CANDIDATES: tuple[dict[str, Any], ...] = (
    {
        "rank": 1,
        "candidate_id": "cellvit_pannuke",
        "display_name": "CellViT (PanNuke 5-class)",
        "highest_tier": "broad_predicted_cell_categories",
        "output_classes": [
            "Neoplastic",
            "Inflammatory",
            "Connective",
            "Dead",
            "Epithelial",
        ],
        "code_license": "Apache-2.0 / MIT (TIO-IKIM/CellViT)",
        "weight_data_license": "CC-BY-NC-SA-4.0 (PanNuke training data non-commercial restriction)",
        "commercial_or_nc_constraint": "Non-commercial / share-alike weights; confirm research-only compliance before real B1 use.",
        "native_mpp_um_per_px": 0.25,
        "b1_256px_compatibility": (
            "Native x40 (~0.25 um/px) is closely matched to B1 0.2125 um/px (ratio ~1.18x); "
            "requires context/reflect padding or overlapping windows to mitigate 256x256 boundary truncation."
        ),
        "domain_shift_risk": "high_pan_cancer_to_non_neoplastic_ipf_lung",
        "local_weights_available": True,
        "local_weight_files": [
            "CellViT-256-x40.pth",
            "CellViT-SAM-H-x20.pth",
            "CellViT-SAM-H-x40.pth",
        ],
        "runtime_deps_available": False,
        "missing_runtime_deps": ["timm", "einops", "cellvit_repo_code"],
        "recommended_role": "bounded_image_only_pilot_for_exploratory_broad_categories",
        "notes": (
            "Best available local candidate for broad nuclear category counts/fractions, "
            "but PanNuke outputs 5 coarse pan-cancer categories — NOT validated lung-specific "
            "macrophage/fibroblast/AT1/AT2/endothelial composition."
        ),
    },
    {
        "rank": 2,
        "candidate_id": "ruifrok_stain_nuclei_proxy",
        "display_name": "Ruifrok H&E stain deconvolution + morphological nuclei proxy",
        "highest_tier": "nuclear_morphology",
        "output_classes": [
            "tissue_fraction",
            "hematoxylin_od_quantiles",
            "eosin_od_q50",
            "nuclei_count",
            "nuclei_density_per_mm2",
            "nuclear_area_fraction",
            "nuclear_mean_area_um2",
            "nuclear_mean_eccentricity",
        ],
        "code_license": "Permissive internal (NumPy/SciPy only)",
        "weight_data_license": "None (zero pretrained weights)",
        "commercial_or_nc_constraint": "None; zero external weight or license risk.",
        "native_mpp_um_per_px": None,
        "b1_256px_compatibility": (
            "Resolution-aware via mpp_um_per_px parameter; fast, deterministic on CPU at 256x256 px."
        ),
        "domain_shift_risk": "moderate_stain_calibration_sensitivity_no_cell_types",
        "local_weights_available": True,
        "local_weight_files": [],
        "runtime_deps_available": True,
        "missing_runtime_deps": [],
        "recommended_role": "immediate_zero_weight_c1_strengthener",
        "notes": (
            "Immediately runnable today with zero external dependencies to strengthen C1 beyond "
            "simple pixel intensity/density. Strictly below cell-type composition."
        ),
    },
    {
        "rank": 3,
        "candidate_id": "stardist_2d_versatile_he",
        "display_name": "StarDist H&E (2D_versatile_he)",
        "highest_tier": "nuclear_morphology",
        "output_classes": [
            "nuclei_instance_mask",
            "nuclei_count",
            "nuclei_density",
            "nuclear_area_shape",
        ],
        "code_license": "BSD-3-Clause",
        "weight_data_license": "BSD-3-Clause / permissive (MoNuSeg-derived public model)",
        "commercial_or_nc_constraint": "Permissive BSD-3.",
        "native_mpp_um_per_px": 0.25,
        "b1_256px_compatibility": "Good instance splitting on 256x256 patches with border overlap; nuclei only.",
        "domain_shift_risk": "moderate_nuclei_only_no_cell_types",
        "local_weights_available": False,
        "local_weight_files": [],
        "runtime_deps_available": False,
        "missing_runtime_deps": ["stardist", "tensorflow_or_csbdeep"],
        "recommended_role": "optional_permissive_nuclear_segmentation_upgrade",
        "notes": (
            "Permissive nuclei instance segmentation (count/area/shape only); does NOT classify "
            "cell types and adds TensorFlow/csbdeep dependency overhead."
        ),
    },
    {
        "rank": 4,
        "candidate_id": "hovernet_pannuke_monusac",
        "display_name": "HoVer-Net (PanNuke / MoNuSAC)",
        "highest_tier": "broad_predicted_cell_categories",
        "output_classes": [
            "Neoplastic/Epithelial",
            "Inflammatory",
            "Connective",
            "Dead",
            "Non-neoplastic epithelial (PanNuke 5-class) / Lymphocyte-Macrophage-Neutrophil (MoNuSAC 4-class)",
        ],
        "code_license": "GPL-3.0 / academic non-commercial variants",
        "weight_data_license": "CC-BY-NC-SA-4.0 (PanNuke) / academic non-commercial (MoNuSAC)",
        "commercial_or_nc_constraint": "GPLv3 copyleft + non-commercial weights.",
        "native_mpp_um_per_px": 0.25,
        "b1_256px_compatibility": "Requires large receptive-field context tiles (e.g. 270->80 valid output); severe boundary truncation on isolated 256x256 patches.",
        "domain_shift_risk": "high_pan_cancer_to_non_neoplastic_ipf_lung",
        "local_weights_available": False,
        "local_weight_files": [],
        "runtime_deps_available": False,
        "missing_runtime_deps": ["hovernet_or_tiatoolbox", "pretrained_weights"],
        "recommended_role": "deprioritized_superseded_by_local_cellvit",
        "notes": (
            "Similar pan-cancer->IPF domain shift and NC weight restriction as CellViT, "
            "with stricter GPLv3 code obligations and no local weights available."
        ),
    },
    {
        "rank": 5,
        "candidate_id": "lizard_conic_hovernext",
        "display_name": "Lizard / CoNIC / Hover-NeXt",
        "highest_tier": "broad_predicted_cell_categories",
        "output_classes": [
            "Neutrophil",
            "Epithelial",
            "Lymphocyte",
            "Plasma",
            "Eosinophil",
            "Connective",
        ],
        "code_license": "Mixed (MIT/Apache/academic depending on repo)",
        "weight_data_license": "Non-commercial / CC-BY-NC-SA-4.0 (colon challenge data)",
        "commercial_or_nc_constraint": "Non-commercial training dataset restriction.",
        "native_mpp_um_per_px": 0.5,
        "b1_256px_compatibility": "Coarser 0.5 um/px native scale (~2.35x coarser than B1 0.2125 um/px) plus small-patch truncation.",
        "domain_shift_risk": "severe_colon_specific_to_human_lung_ipf",
        "local_weights_available": False,
        "local_weight_files": [],
        "runtime_deps_available": False,
        "missing_runtime_deps": ["hovernext_or_conic_code", "pretrained_weights"],
        "recommended_role": "not_recommended_for_human_lung_ipf",
        "notes": (
            "Trained on colon histology (CoNIC/Lizard); severe organ domain shift and resolution "
            "mismatch make it unsuitable for non-neoplastic human lung IPF/Control patches."
        ),
    },
)


def get_composition_feasibility_assessment(
    local_weights_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Return structured s04 image-only composition feasibility assessment."""
    tier_permissions = {
        tier: evaluate_composition_claim_permissions(
            tier,
            is_synthetic=False,
            validated_on_lung_tissue=(tier == "validated_cell_type_composition"),
        )
        for tier in COMPOSITION_TIERS
    }

    local_inventory: list[dict[str, Any]] = []
    if local_weights_dir is not None:
        wdir = Path(local_weights_dir)
        if wdir.is_dir():
            for p in sorted(wdir.glob("*.pth")):
                local_inventory.append(
                    {
                        "name": p.name,
                        "size_bytes": int(p.stat().st_size),
                    }
                )

    return {
        "schema": "s04.composition_feasibility.v1",
        "b1_patch_geometry": dict(B1_PATCH_GEOMETRY),
        "composition_tiers": list(COMPOSITION_TIERS),
        "tier_claim_permissions_real": tier_permissions,
        "ranked_candidates": [dict(c) for c in RANKED_CANDIDATES],
        "local_weights_inventory": local_inventory,
        "claim_narrowing_specification": {
            "validated_lung_cell_type_estimator_available": False,
            "narrowed_claim_c2_status": (
                "C2_morphology_beyond_composition remains blocked. "
                "Zero-weight Ruifrok proxy strengthens C1 (C1_morphology_beyond_density) only. "
                "A bounded CellViT-PanNuke pilot could unlock exploratory "
                "C2_beyond_broad_nuclear_categories with explicit PanNuke->IPF domain-shift caveat."
            ),
            "blocks_primary_c3_c4_experiment": False,
            "optional_method_status_if_unrun": (
                "unresolved_dependency_missing_image_only_composition_estimator"
            ),
            "rna_derived_composition_allowed": False,
        },
        "recommended_next_step": (
            "Use RuifrokStainNucleiEstimator immediately as a zero-weight C1 strengthener. "
            "Optionally authorize a bounded, strictly image-only CellViT-256-x40 pilot "
            "(after confirming timm/einops/CellViT code availability and PanNuke CC-BY-NC-SA-4.0 "
            "research-only compliance) for exploratory C2_beyond_broad_nuclear_categories. "
            "Do not delay the primary paired-versus-atlas (C3/C4) experiment."
        ),
    }
