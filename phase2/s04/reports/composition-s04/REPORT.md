# Image-Derived Composition Feasibility (`composition-s04`)

## Question

What practical, strictly image-only composition or tissue-proxy estimators are feasible for human lung H&E patches (`256x256 px` at `0.2125 µm/px`, `54.4 µm` FOV, ~40x) without using evaluation RNA, accepting new licenses, or launching a large model-training project — and how does estimator availability govern scientific Claims `C1`, `C2`, and `C3`/`C4`?

## Evidence inventory

- Local weights inspected (no Phase 1 outcomes opened):
  - `local/vision/weights/cellvit/CellViT-256-x40.pth`: `187,224,155` bytes (`178.6 MB`), safely inspected via `torch.load(..., map_location='cpu', weights_only=True, mmap=True)`: `arch='CellViT256'`, `epoch=129`, `model_state_dict` (`439` tensors, `46,764,240` parameters), `data.dataset='PanNuke'`, `data.num_nuclei_classes=6` (`Background`, `Neoplastic`, `Inflammatory`, `Connective`, `Dead`, `Epithelial`), `data.num_tissue_classes=19` (includes `Lung`), `model.backbone='ViT256'`, `transformations.normalize={'mean': [0.5, 0.5, 0.5], 'std': [0.5, 0.5, 0.5]}`.
  - `local/vision/weights/cellvit/CellViT-SAM-H-x20.pth`: `2,799,315,877` bytes (`2,669.6 MB`).
  - `local/vision/weights/cellvit/CellViT-SAM-H-x40.pth`: `2,799,315,941` bytes (`2,669.6 MB`).
- Active Python environment package probe: `numpy`, `scipy`, `sklearn`, `PIL`, `torch`, `torchvision` are installed; `cv2`, `skimage`, `timm`, `einops`, `cellvit`, `stardist`, and `tiatoolbox` are not installed.
- Code inspected (read-only): `phase2/s04/CONTRACT_S04.md`, `phase2/production/controls/baselines.py`, `phase2/production/types.py`, `phase2/s03/SCIENTIFIC_CONTROLS_MATRIX_S03.md`, `streams/vision/cellvit/infer.py`.

## Assessment

We separate five distinct evidence tiers from weakest to strongest:
1. `tissue_fraction`
2. `nuclei_density`
3. `nuclear_morphology`
4. `broad_predicted_cell_categories`
5. `validated_cell_type_composition`

Ranked candidate comparison:

| Rank | Candidate | Highest Tier | License / Weight Constraint | Native Scale vs B1 (`0.2125 µm/px`) | Domain-Shift Risk | Local Readiness |
|---:|---|---|---|---|---|---|
| 1 | CellViT (PanNuke 5-class) | `broad_predicted_cell_categories` | Apache/MIT code; PanNuke CC-BY-NC-SA-4.0 non-commercial weights | x40 (`~0.25 µm/px`, closely matched); needs context padding for `256x256` edges | High (pan-cancer to non-neoplastic IPF lung; coarse 5 classes only) | Weights local; missing `timm`, `einops`, `cellvit` |
| 2 | Ruifrok H&E stain + nuclei proxy | `nuclear_morphology` | Internal permissive; zero weights | Scale-aware via `mpp_um_per_px` | Moderate stain sensitivity; no cell-type classification | Ready now (NumPy/SciPy only) |
| 3 | StarDist H&E (`2D_versatile_he`) | `nuclear_morphology` | BSD-3 permissive | `~0.25 µm/px`; nuclei instance only | Moderate (no cell types) | Not installed (needs `stardist` / TF) |
| 4 | HoVer-Net (PanNuke / MoNuSAC) | `broad_predicted_cell_categories` | GPLv3 code; NC PanNuke / MoNuSAC weights | `~0.25 µm/px`; large context crop limits isolated `256x256` patches | High (pan-cancer to IPF lung) | No local weights or runtime |
| 5 | Lizard / CoNIC / Hover-NeXt | `broad_predicted_cell_categories` | Mixed code; NC colon dataset weights | `~0.5 µm/px` (~2.35x coarser than B1) | Severe (colon-specific to lung IPF) | No local weights or runtime |

Claim-gating implication:
- Unavailability of a `validated_cell_type_composition` estimator **narrows Claim C2** (`C2_morphology_beyond_composition` and `C2_validated_cell_type_composition` remain blocked) and **does NOT block the primary paired-versus-atlas (`C3`/`C4`) experiment**.
- `RuifrokStainNucleiEstimator` strengthens `C1` (`C1_morphology_beyond_density`) immediately with zero license or dependency risk.
- A bounded image-only `CellViT-256-x40` pilot can only unlock exploratory `C2_beyond_broad_nuclear_categories` with an explicit PanNuke-to-IPF domain-shift caveat, never validated macrophage/fibroblast/AT1/AT2/endothelial composition.

## Utilities and tests

Implemented under `phase2/production/composition/`:
- `interface.py`: `COMPOSITION_TIERS`, `CompositionEstimate` (rejecting `uses_rna=True`, non-finite arrays, duplicate/mismatched `row_ids` or `feature_names`, invalid SHA-256 digests, and mutability), `ImageOnlyCompositionEstimator`, `SyntheticCompositionAdapter` (`is_synthetic=True`, blocked from all real claims), and `evaluate_composition_claim_permissions()`.
- `proxy_estimators.py`: zero-weight deterministic `RuifrokStainNucleiEstimator` (NumPy/SciPy Ruifrok & Johnston H&E optical density deconvolution, tissue fraction, OD quantiles, Otsu/connected-component nuclear density, mean area in `µm²`, and second-moment eccentricity) plus safe `inspect_local_cellvit_checkpoint()`.
- `assessment.py`: `B1_PATCH_GEOMETRY`, `RANKED_CANDIDATES`, and `get_composition_feasibility_assessment()`.
- `test_composition_s04.py`: `13` unit and synthetic H&E recovery tests covering all 5 tiers, zero-RNA enforcement, synthetic-vs-real claim gating, determinism, row-ID preservation, blank/eosin/low-nuclei/high-nuclei/elongated-nuclei recovery, float-vs-uint8 equivalence, and non-blocking `C3`/`C4` semantics.

## Unresolved dependencies

- `cellvit_runtime_deps` (owner: `coordinator`, non-blocking for `C3`/`C4`): `timm`, `einops`, and TIO-IKIM `CellViT` model code are absent from the active Python environment.
- `pannuke_nc_compliance` (owner: `user`, non-blocking for `C3`/`C4`): Confirm research-only non-commercial compliance with PanNuke CC-BY-NC-SA-4.0 before any real B1 CellViT inference.
- `validated_lung_composition_estimator` (owner: `user`, non-blocking for `C3`/`C4`): No validated lung-specific image-only cell-type composition estimator exists in-repo; Claim `C2_morphology_beyond_composition` remains blocked.

## Recommendation

Deploy `RuifrokStainNucleiEstimator` immediately as a zero-weight `C1` confound-control strengthener, leave `image_cell_composition` marked optional (`unresolved_dependency_missing_image_only_composition_estimator`) for primary `C3`/`C4` execution unless a bounded `CellViT-256-x40` image-only pilot is explicitly approved, and never substitute RNA-derived cell fractions or synthetic adapter outputs into real biological claims.
