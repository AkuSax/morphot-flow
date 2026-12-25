# Phase 3 Shootout Capacity Exception (P0.2 Resolution)

**Date:** 2026-12-25  
**Reference:** `work/review-astra-phase3-final-go.md` (P0 condition #2)  
**Pilot Artifact:** `gpu_pilot_report.json` (`code_sha256: 249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd`)

## Exception Basis

In the A100-SXM4-40GB pilot (`exit_status.json`: `rc = 0`), `gpu_pilot_report.json` recorded:
- `peak_cuda_reserved_gb = 38.48` (decimal GB, i.e., `36,702 MiB` / `35.84 GiB`), causing `memory_within_limits = false` against `run.py`'s `VRAM_LIMIT_GB = 36.0` (40 GB card guardrail).
- That reservation spike occurred solely in the synthetic combined `ridge_max` stress test (`605,495` train rows × `219,879` query rows; live `peak_cuda_alloc_mb = 17,901.6 MiB` = `18.77 GB` decimal). No real outer fold combines `605,495` training rows with `219,879` query rows (folds 3 and 4 have `64,402` and `142,289` query rows).
- Peak host RSS was `18.77 GB` (`17,899.7 MiB`), well below `RSS_LIMIT_GB = 70.0`.

## Resolution for Full Shootout Launch

1. **Target Hardware:** Launch the full 5-fold × 34-arm × 3-seed UNI2-h shootout on a single On-Demand **NVIDIA A100-SXM4-80GB** (`a2-ultragpu-1g`: **80 GB HBM2e VRAM**, **170 GB host RAM**, 12 vCPU) in `us-central1`, per Astra 6.3 High's recommendation.
2. **Headroom Margin:** On 80 GB VRAM / 170 GB RAM, the pilot's combined worst-case reservation (`38.48 GB` decimal) and peak live allocation (`23.16 GB` decimal in `ridge_nested_max`) leave **>41 GB free VRAM** and **>150 GB free host RAM** — eliminating CUDA OOM and allocator-fragmentation risk without altering the verified pilot `code_sha256`.
3. **Clean Prefix & Single-VM Execution:** Execute against a clean `gs://agrosbio-morphot-data/experiments/phase3_shootout/` prefix so sequential fold execution avoids multi-shard upload races, validates donor fold 3 before fold 4 calibration reuse, and runs `--mode select` automatically upon completion of all 170 checkpoints (`39,678` paired records, `12` independent comparison components).
