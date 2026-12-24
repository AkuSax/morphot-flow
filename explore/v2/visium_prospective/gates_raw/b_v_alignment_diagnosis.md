# B-V CytAssist frame diagnosis: patient3 (GSM10279693), patient5 (GSM10279695), patient6 (GSM10279696); control patient1 (GSM10279691); secondary HD patient4 (GSM10279702)

Pre-freeze, 24 December 2026. Inputs: TIFF headers/pages, `alignment.json`, `tissue_positions.csv`, `tissue_hires_image.png`, `scalefactors_json.json`, `HE.tif` pixels. No `.h5` / matrix member was extracted or opened. Code: `recover_frames_vm.py` (+ `gates_vm.image_gates_recovered`). Raw: `raw_recover_brca.json.gz`, overlays `overlay_*.png` (hires | HE.tif rendered through the recovered affine | |difference|).

## Diagnosis: why `HE.tif` is 37,738 x 37,738 while `hires / scalef` is ~168 k x 108 k

| | patient1 (control) | patient3 | patient5 | patient6 |
|---|---|---|---|---|
| `HE.tif` | 22,596 x 22,596, 1 page, ImageJ | 37,738 x 37,738, 1 page, ImageJ | same | same |
| header XResolution (px/um) | 2.2596 (0.4426 um/px) | 2.902898 (**0.34448 um/px**) | same | same |
| `hires / scalef` (full-res frame) | 22,596 x 22,596 | 168,448 x 108,565 | 91,117 x 126,464 | 144,386 x 124,458 |
| pitch mpp in the **full-res frame** | 0.4409 | 0.1724 | 0.1721 | 0.1722 |
| `transformImages` scale (CytAssist px per `HE.tif` px) | 0.0939 | 0.0735 | 0.0745 | 0.0736 |
| full-res px per `HE.tif` px (fit) | 1.0000 | **2.0002** | **1.9985** | **2.0005** |

* In patient3/5/6 the `HE.tif` is a **2x-downsampled, 13 mm square crop** of the image Space Ranger ran on (a 0.172 um/px slide scan). Its header mpp (0.3445) is 2x the full-res pitch mpp (0.1722), and `cytAssistInfo.transformImages` maps CytAssist <-> `HE.tif` (not <-> full resolution), as it does for the control where the two frames coincide.
* Hence "37,738 vs 168 k x 108 k": different pixel grids (2x scale AND crop origin), not a truncated or mismatched scan. The identity assumption of the first gate run therefore gave NCC 0.03-0.31.
* `spot_diameter_fullres` (~348.5 px) is a full-res (0.172 um/px) quantity; 55 um / 348.5 = 0.158 um/px, 8.4% below the pitch (the known spot-diameter bias of every CytAssist section), and in `HE.tif` pixels the spot is ~174 px.
* `CytAssist.tif` is 3,000 x 3,000, never a frame owner.

## Recovered mapping (fixed rule)

`he_xy = inv(transformImages) @ (imageX, imageY, 1)` from `alignment.json` oligo entries (slide x,y -> `transform` -> imageX/Y verified to 2.5e-4 px); `fullres_xy = A @ he_xy + t` by least squares over all 14,336 spots. Residual 0.408 / 0.408 / 0.409 full-res px; control 0.408 with A = I, t = 0.

| section | A scale | rotation | t (full-res px, x, y) | `HE.tif` mpp (pitch / header) | axis ratio |
|---|---|---|---|---|---|
| patient3 | 2.00019 | +0.0498 deg | 14200.4, 45983.7 | 0.34478 / 0.34448 | 0.9988 |
| patient5 | 1.99851 | -0.0056 deg | 10677.7, 9488.1 | 0.34403 / 0.34448 | 0.9988 |
| patient6 | 2.00050 | +0.0211 deg | 31640.0, 45129.5 | 0.34450 / 0.34448 | 0.9988 |

## Image verification (HE.tif -> hires PNG, grayscale NCC over the valid footprint)

| section | NCC at recovered affine | NCC in lattice bbox | best wrong dihedral | +-8 px shift (max) | template-search peak vs chain | G3 >=0.50 / >=0.95 (min mask) | action |
|---|---|---|---|---|---|---|---|
| patient1 control | 0.9825 | 0.979 | 0.113 | 0.478 | +2 px (3 positions only) | 2255 / 6 | keep_frame_only |
| patient3 | **0.940** | 0.944 | 0.123 | 0.478 | (+1, 0) px, peak 0.867 vs 0.376 second | 6856 / 1081 | keep_frame_only |
| patient5 | **0.973** | 0.968 | 0.275 | 0.754 | (0, 0) px, 0.938 vs 0.695 | 3500 / 234 | exclude S5 (Dice 0.549, in_tissue 68%) |
| patient6 | **0.954** | 0.895 | 0.477 | 0.772 | (+1, 0) px, 0.862 vs 0.660 | 2467 / 95 | keep_frame_only (in_tissue 90.3%) |

All three pass NCC >= 0.90, uniqueness (free template search peaks at the chain position within 1 hires px = ~14 um), orientation/shift/scale nulls (NCC 0.37-0.68 at +-4% scale), axis ratio within 1 +- 0.02, header-vs-pitch mpp within 0.14%. The image check cannot confirm better than ~1 hires px (~14 um); sub-pixel accuracy is that of the metadata chain. patient6 is the weakest (bbox NCC 0.895 < 0.90; in_tissue fraction 90.3% only just above the frozen 0.90 line that makes the mask Dice uninformative).

## HD patient4 (GSM10279702)

`HE.tif` (22,596 px) = `hires / scalef`; NCC against the hires PNG is 0.994 at identity (ECC translation/Euclidean/affine all return the identity; wrong orientations <= 0.05). The frozen 0.869 came from comparing the 4 um/px mask-scale image up-sampled to 6,000 px. Frame exact; still dropped at G3 (135 eligible tiles < 500). See `hd_patient4_ncc_check.json`.
