# `features-s03` Summary

- **Status:** `partial` (offline production extraction, integrity, slide-confounding, and benchmark scaffolding complete; real-weight GPU inference remains deferred pending user approval).
- **Headline:** Implemented `phase2/production/features/` covering all 17 brief requirements: explicit `256x256` (`54.4 um`) to `224x224` `fov_preserving_resize_224` (`0.2429 um/px`) vs `center_crop_224` (`47.6 um` FOV) preprocessing, `DeterministicMockEncoder`, atomic crash-resumable batching, corruption/collapse/reproducibility verification, donor-disjoint and disease-stratified slide probes, coded B1 LOSO infeasibility (`TMA2` leaves `3` Control donors for `k=8`), C04 harmful-slide-dependence test, multi-scale/offset dry-run interfaces, and `GPU_BENCHMARK_SPEC.md`.
- **Tests:** `11` stdlib `unittest` tests pass under `-W error` (`0` failures).
- **Limitations:** No model weights downloaded, no licenses accepted, no GPU jobs run, and no real RNA outcomes opened. Local `Midnight-12k` checkpoint remains partial (`259.9 MB / 4.55 GB`, `5.72%`).
- **Next dependency:** User decision on encoder choice/license and authorization for the cost-bounded cross-TMA GPU pilot specified in `GPU_BENCHMARK_SPEC.md`.
