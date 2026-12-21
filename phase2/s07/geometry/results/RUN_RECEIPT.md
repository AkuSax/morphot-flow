# B01 geometry run receipt

Run date 2026-12-21. Both saved B01 runs evaluated 308 perturbations on 346 kept tiles. The freeze SHA-256 matches the [freeze record](../FREEZE.json).

| Run | Sample elapsed time | Run record |
|---|---:|---|
| B01 pre-A4 and pre-A5 pilot | 555.2 s | `local/phase2/s07/geometry/pilot/B01.json` and `pilot/smoke2_B01.out` |
| B01 after A5 | 338.3 s | `local/phase2/s07/geometry/samples/B01.json` and `logs/B01.log` under the same directory |
| B02 before A5 | 358.5 s | `local/phase2/s07/geometry/run_primary.out` and `pilot/stale_pre_A5/B02.json` under the same directory |

The pilot log ends at 555.3 s. The amended run wrapper records 340.3 s in `run_main.out`. The separate `run_primary.out` records that its runner skipped B01 and that B02 completed with failed checks. The process check found no active predecessor `phase2.s07.geometry.run` process. This closeout ran tests and summaries on existing data.

The pilot passed C0, C2, C3, C4, and the recorded C5 check. It failed C1 and the original inverse-residual check. C1 found five spurious flip-ins per identity scenario. The amended B01 run passed C0–C5 as implemented. C0 found zero tissue-fraction error. C1 found zero identity flips. C2 found a maximum analytic IoU error of 0.002621. C3 found a maximum relative calibration error of 7.11 × 10⁻¹⁴. C4 found zero mean Jaccard under permutation. C5 compared the H&E and coordinate hashes with the s06 record. It stored the tile-array hash without a reference comparison. [Check table](checks.csv)

A5 excludes image-side results for smooth seed 1 at 25 µm, all four smooth seeds at 30 and 50 µm, and `s06shape` at 50 µm. The 99th-percentile inverse residual exceeded 0.5 µm in these ten scenarios. [Variant table](per_sample_all_tiles.csv)

The amended B01 record matches the current `run.py` and `sens.py` hashes. Its stored `aggregate.py` hash differs from the current file. The current code regenerated all 308 variant rows, 1,008 stratum rows, and 42 breakpoint rows in memory. Each table matched its saved CSV. [Variant table](per_sample_all_tiles.csv) · [Stratum table](cohort_summary.csv) · [Breakpoints](breakpoints.csv)

Python 3.11.1 and NumPy 2.4.6 ran 16 tests in 34.355 s. All passed. The tests cover the synthetic geometry checks, point retention, and tile-fraction bounds.

```powershell
py -3.11 -B -m unittest phase2.s07.geometry.test_geometry phase2.s07.test_points -v
```
