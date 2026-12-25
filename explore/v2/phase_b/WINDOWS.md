# Phase B historical window preflight

Run from the repository root in PowerShell.

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
.\run.ps1 python -m explore.v2.phase_b.windows preflight
.\run.ps1 python -m unittest -v explore.v2.phase_b.test_windows
```

The default pair is `NE08` (systemic sclerosis skin) and `NG01` (head and neck cancer). Both have full tissue tile coverage. They represent different studies and organs. Use `--sections ID1 ID2` to select another pair from the retained historical external cohort in the A1 manifest. The preflight requires different studies and organs and at most 0.55 µm per pixel.

## Placement

The preflight reads the 56 µm tile centres, tissue tile count and frozen tile features from `local/explore/runs23dec/last_runs.tar`. It requires one finite 512-component feature row per tissue tile and unique tile centres. It uses the A2 split at the median tissue tile position on the longer axis. A 200 µm guard band separates acquisition and evaluation. Half `0` acquires on the low side. Half `1` acquires on the high side. The section box extends 28 µm past the extreme tissue tile centres.

Each direction uses the A2 lattice with 150 µm spacing and at least 50% tissue per candidate. The pool must have at least eight candidates and support four non-overlapping squares. The preflight samples at most 100 candidates with the A2 seed `[CRC32(section ID), half, 300]`. The same pool serves both selectors. Each placement contains four 300 µm squares with a total area of 0.36 mm².

V-optimal selection uses Γ = I, prior scale `0.1 / tr(C)` and 2.5 assumed cells per tile. `C` is the covariance of the frozen features of the target tiles. The 20 random placements use the A2 greedy rule with random scores. Each placement uses its own PCG64 stream, seeded with `[CRC32(section ID), half, 300, draw]`. Draw indices run from 0 to 19. Two draws can select the same windows. Keep all 20 draws for downstream fitting.

The historical tile cache uses assay-derived bounds and registration. The placement function uses tile inputs only. A prospective run needs tile geometry and prediction locations fixed from H&E before assay matching.

## Output and coverage gates

The command writes one JSON report to standard output. Exit code `0` means both sections passed the placement and cell cache gates. Exit code `1` means at least one gate failed. Exit code `2` means the command could not validate the requested pair or read the historical manifest.

- `sections[].placement_ready` requires full tissue tile coverage and valid placements in both directions. A failed direction has a `blocker`.
- `sections[].complete` also requires all eligible cell rows, valid count and feature shapes, at least two cached target cells per direction and at least one cached cell in every selected window. The cell denominator is `inside` in the historical cell metadata. Count checks read shape metadata only.
- `sections[].plan.directions[].vopt` and `random` index `candidate_lo_um`. Each index identifies one square by its lower x and y edges. The upper edges are exclusive. `candidate_tissue` records the tissue fraction for each candidate.
- `target_tile_rows` indexes `data/tiles/ID.npz` and the aligned `data/tilef/ID.npy`. `target_mask_sha256` hashes the target row indices as little-endian 64-bit integers, followed by their x and y coordinates as little-endian 64-bit floats. Every placement in the direction shares this mask.
- `cell_rows(plan, half, cell_um)` returns cell row indices for the target and for each window in placement order. Use `um` from `local/explore/new/x/ID.cells.npz` to match cached counts and features. All placements in a direction share the target rows. `cell_cache.yields` counts cached rows only. A low yield leaves the placement fixed.
- `select_windows(section_id, tile_um, tile_z, tissue_tiles)` returns a plan from tile arrays. `preflight()` checks the default pair and returns the report. Wall times are in `placement_seconds` and `preflight_seconds`.

## Local run

| Section | Tissue tiles present | Eligible cells present | Candidates used in halves 0 / 1 | Target tiles in halves 0 / 1 | Placement time |
|---|---:|---:|---:|---:|---:|
| NE08 | 1,218 / 1,218 | 4,685 / 4,685 | 66 / 65 | 551 / 559 | 0.459 s |
| NG01 | 2,149 / 2,149 | 10,000 / 24,457 | 100 / 100 | 994 / 1,010 | 0.592 s |

The two-section preflight took 1.52 s with one OpenBLAS thread. Both sections produced every placement. Both have frozen and LoRA feature rows for all cached cells. NE08 passed all cache gates. NG01 needs 14,457 more eligible cell rows with counts and features for the full-density comparison. The preflight exited with code `1`.

A direct NumPy calculation matched all four V-optimal choices in each direction for both sections. Two preflight runs produced identical plans and cached cell yields.

The A1 audit found 39 historical external sections. Sixteen have incomplete tissue tile coverage. The five with all eligible cells belong to the same skin study. The two-section scoring check needs full cell coverage for a second study. Correlation, transcript yield and calibration time are outside this preflight.
