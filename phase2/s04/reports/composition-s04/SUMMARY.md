# `composition-s04` Summary

- **Status:** `complete`
- **Headline:** No validated lung-specific image-only cell-type composition estimator is immediately runnable on B1 `256x256` H&E patches (`0.2125 µm/px`, `54.4 µm` FOV). This **narrows Claim C2** (`C2_morphology_beyond_composition` remains blocked) without blocking the primary paired-versus-atlas (`C3`/`C4`) experiment.
- **Key findings:** Local CellViT PanNuke weights exist (`CellViT-256-x40.pth`, `178.6 MB`, `46,764,240` params; `CellViT-SAM-H-x20/x40.pth`, `2,669.6 MB` each), but runtime packages (`timm`, `einops`, `cellvit`) are absent, PanNuke weights carry CC-BY-NC-SA-4.0 non-commercial restrictions, and its 5 classes are coarse pan-cancer categories rather than validated lung cell types.
- **Utilities:** Added `phase2/production/composition/` (`interface.py`, `proxy_estimators.py`, `assessment.py`, `test_composition_s04.py`) implementing the 5-tier taxonomy, strict zero-RNA `CompositionEstimate` validation, `SyntheticCompositionAdapter`, claim-permission gating, and zero-weight deterministic `RuifrokStainNucleiEstimator` (`nuclear_morphology` tier, CPU-only, NumPy/SciPy).
- **Tests:** `13/13` passing under `-W error`.
- **Next dependency:** Run `RuifrokStainNucleiEstimator` as an immediate `C1` strengthener; optionally approve a bounded image-only `CellViT-256-x40` pilot after dependency and license confirmation.
