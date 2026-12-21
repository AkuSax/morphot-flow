# W2 production audit (s07b-w2)

## Verdicts

**(A) Second registration: none applied.** B1 and TMA5 use the authors' registered H&E as delivered. Shifts and fields exist only as diagnostics: the B1 grid peak, sensitivity shifts, simulated misregistration, and s06 field fits. None feeds the production coordinate map.

**(B) Scale: no error for registered H&E.** 0.2125 um/px is used everywhere on this path, and 256 px = 54.4 um. Measured XRes is 4.705882 px/um in all 24 B1 runs, the 4 local gz files and the 6 TMA5 crops. 0.5029 appears only in a probe report field (`s05/origins/probe.py:20,116`).

## Coordinate chain (as implemented)

**B1 (TMA1-4)**
1. Xenium transcript um (x_location, y_location), qv >= 20, controls removed.
2. Origin (0,0): `feasibility/reconstruction/single_sample.py:31,436`.
3. Pixel index px = floor((um - 0)/0.2125) for landmark crops (`single_sample.py:445`).
4. Tile lattice px = 256k (`single_sample.py:182-188`).
5. Tile origin um = px * 0.2125 via `rc.apply_affine(pixel_to_um)` (`single_sample.py:519`).
6. Half-open assignment, 54.4 um tiles (`single_sample.py:521`; `feasibility/reconstruction/__init__.py:32-33,166`).
7. Grid peak (+/-40 um, 2 um step) is written to `criteria.registration_peak` (`single_sample.py:459-483`). It is never applied.

**TMA5 (review crops only)**
1. Nuclear transcript um (`s05/coord_probe/*.nuclear.npz`).
2. Subtract stain-correlation origin: `s05/prepare_tma5.py:38`, `s05/whole_check.py:28`.
3. px = (um - origin)/0.2125, edge coordinates (`s06/geometry/core.py:4`), via `b1/overlays.py:34-38` windows.
4. Origin = base - peak * 1.7 um (`s05/translation.py:52`), so the sign is consistent with step 3.

## Findings (see production_audit.json)

- **single_sample.py:436, 519 (A-01, ok):** origin fixed at 0. Tile and landmark maps have no offset.
- **single_sample.py:467-483 (A-02, ok):** 21/24 B1 peaks at (0,0). Three are non-zero: (2,2), (2,2), (2,4) um. Recorded only.
- **prepare_tma5.py:38 (A-03, ok):** translation only.
- **production/registration/cli.py:243 (A-10, minor):** `--pixel-um` is user-overridable with no check against the TIFF tag.
- **single_sample.py:433-434 (A-11, minor):** naive 1/XRes; two cached headers (XRes 47058.8) would read 2.1e-5 um/px. Not B1 inputs.
- **b1/overlays.py:34-38 (A-15, minor):** floor/ceil crop start offsets the H&E panel +0.09 to +0.30 um per axis (bound 0.43 um); far below 5 um.
- **translation.py:11-12 (A-14, minor):** origins on a 1.7 um grid.

## Measured support

- TMA5 crops at 0.2125 contain all nuclear points (span 0.73-0.91 of crop; 0.31-0.38 at 0.5029).
- TMA5 head ranges fall inside all six matched crops (ord35 chosen over ord42 by containment).
- B1 landmark residuals at origin 0: per-sample median 1.3-4.0 um, mean below 1 um in 22/24. No systematic offset; scatter is the surrogate's limit.
- Registered files and crops are single-IFD. No pyramid confusion.
