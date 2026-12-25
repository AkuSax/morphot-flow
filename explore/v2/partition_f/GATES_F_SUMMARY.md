# Partition F Pre-Freeze Image- & Metadata-Only QC Gates

**Seal compliance:** `zero_rna_count_access = True` (`rna_count_files_opened = []`, `h5_dataset_paths_accessed = []`).
**Total staged GCS footprint (`gs://agrosbio-morphot-data/staging_f/`):** **39.003 GiB**.

## Summary Table

| Slot | Accession | Provenance | Tier | Sections / Donors / Slides | Min p (donor / slide) | mpp (um/px) | NCC | Dice (`min`) | Dim / Axis / NCC Pass |
|---|---|---|---|---|---|---|---|---|---|
| F1 | `GSE335979` | `PROVEN_DISJOINT` | primary | 10 / 10 / 6 | 0.001953 / 0.03125 | 0.3804–0.3841 | 0.957–0.996 | 0.856–0.990 | 10/10 · 10/10 · 10/10 |
| F1 | `GSE335979` | `PROVEN_DISJOINT` | all | 16 / 16 / 8 | 3.052e-05 / 0.007812 | 0.3804–0.7647 | 0.957–1.000 | 0.856–0.999 | 16/16 · 16/16 · 16/16 |
| F2 | `GSE268014` | `NO_MATCHING_IDENTIFIER_FOUND` | primary | 25 / 25 / 8 | 5.96e-08 / 0.007812 | 0.4263–0.4274 | 0.058–1.000 | 0.533–0.997 | 21/25 · 25/25 · 23/25 |

## F1 — `GSE335979` (Aging Human DLPFC, Visium HD 16 um, `PROVEN_DISJOINT`)

- Staged prefix: `gs://agrosbio-morphot-data/staging_f/visium_hd_brain_gse335979` (21.574 GiB)
- Primary: 10 donors across 6 slides (HD2, HD3, HD4, HD6, HD7, HD8)
- Sensitivity: 6 donors (lower-res ~0.764 um/px)
- **Important G2 diagnostic (full-capture Visium HD arrays):** Every F1 section fills most of the 6.5 × 6.5 mm HD capture array, so shrinking the coordinate grid (`sc = 0.85–0.925`) pulls boundary bins slightly inward off the tissue edge and trips the raw `g2_rule` `shift_ok` heuristic (`action=drop` / `exclude`). Physically, all sections are verified `identity`-oriented by `hires_ncc` (`>= 0.957`, gap `> +0.4` over every non-identity transform on flagged sections like `GSM9824673` and `GSM9824678`). **Downstream extraction must apply `identity` on all F1 sections**, never the Dice-tie mask transform.

| GSM | Donor | Slide | Tier | mpp | axis_r | dim_err | NCC (`id`) | id_Dice | raw_tf (by) | raw_action | 6x6 comp | 6x6 ≥0.50 | 6x6 ≥0.90 | 6x6 ≥0.95 | 6x6 eroded | 3x3 ≥0.50 | 3x3 eroded | ctr≤2px |
|---|---|---|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `GSM9824666` | `1013Y` | `HD6` | primary | 0.3804 | 1.0000 | 0.00000 | 0.990 | 0.958 | identity (dice) | drop | 4761 | 4266 | 2030 | 963 | 361 | 17238 | 1475 | YES |
| `GSM9824667` | `1385` | `HD7` | primary | 0.3841 | 1.0000 | 0.00001 | 0.980 | 0.975 | identity (dice) | drop | 4761 | 4149 | 3787 | 3446 | 1286 | 16723 | 5046 | YES |
| `GSM9824668` | `1512` | `HD8` | primary | 0.3806 | 1.0000 | 0.00008 | 0.985 | 0.901 | identity (dice) | drop | 4761 | 3041 | 2659 | 2400 | 806 | 12397 | 3341 | YES |
| `GSM9824669` | `1756` | `HD1` | sensitivity | 0.7639 | 1.0000 | 0.00001 | 1.000 | 0.989 | identity (dice) | drop | 4761 | 4674 | 4521 | 4470 | 4336 | 18971 | 17639 | YES |
| `GSM9824670` | `2721` | `HD7` | sensitivity | 0.7647 | 1.0000 | 0.00002 | 0.999 | 0.963 | identity (dice) | drop | 4761 | 3734 | 3551 | 3350 | 1807 | 15197 | 7463 | YES |
| `GSM9824671` | `3192Y` | `HD2` | sensitivity | 0.7638 | 1.0000 | 0.00001 | 0.999 | 0.999 | identity (dice) | drop | 4761 | 4758 | 4751 | 4746 | 4722 | 19296 | 19131 | YES |
| `GSM9824672` | `5893` | `HD8` | primary | 0.3806 | 1.0000 | 0.00003 | 0.982 | 0.950 | identity (dice) | drop | 4761 | 4081 | 2442 | 1178 | 54 | 16545 | 238 | YES |
| `GSM9824673` | `845Y` | `HD2` | primary | 0.3805 | 1.0000 | 0.00011 | 0.996 | 0.946 | antitranspose (dice) | exclude | 4761 | 4550 | 4541 | 4540 | 4519 | 18363 | 18248 | YES |
| `GSM9824674` | `BEB19014A053` | `HD1` | sensitivity | 0.7637 | 1.0000 | 0.00012 | 0.997 | 0.983 | identity (dice) | drop | 4761 | 4347 | 4211 | 4181 | 2933 | 17652 | 12004 | YES |
| `GSM9824675` | `BEB19070A062` | `HD3` | primary | 0.3805 | 1.0001 | 0.00005 | 0.977 | 0.883 | identity (dice) | drop | 4761 | 4208 | 672 | 293 | 4 | 17036 | 9 | YES |
| `GSM9824676` | `BEB19137A041` | `HD6` | primary | 0.3804 | 1.0000 | 0.00008 | 0.989 | 0.972 | identity (dice) | drop | 4761 | 3423 | 2682 | 2243 | 904 | 13844 | 3571 | YES |
| `GSM9824677` | `BEB21171A008` | `HD3` | primary | 0.3804 | 1.0000 | 0.00004 | 0.977 | 0.952 | identity (dice) | drop | 4761 | 4543 | 2312 | 1518 | 118 | 18345 | 483 | YES |
| `GSM9824678` | `Hct15HAAA038` | `HD5` | sensitivity | 0.7640 | 1.0000 | 0.00008 | 0.991 | 0.837 | flipud (dice) | exclude | 4761 | 3666 | 1381 | 1024 | 119 | 14877 | 487 | YES |
| `GSM9824679` | `Hct15HABA021` | `HD5` | sensitivity | 0.7642 | 1.0000 | 0.00013 | 0.991 | 0.903 | identity (dice) | keep | 4761 | 3454 | 673 | 345 | 38 | 13851 | 162 | YES |
| `GSM9824680` | `HCT17HFKA030` | `HD4` | primary | 0.3804 | 1.0000 | 0.00002 | 0.957 | 0.856 | identity (dice) | drop | 4761 | 3190 | 815 | 406 | 22 | 12864 | 76 | YES |
| `GSM9824681` | `HCTZZVA029` | `HD4` | primary | 0.3804 | 1.0000 | 0.00011 | 0.976 | 0.990 | identity (dice) | drop | 4761 | 4206 | 3601 | 3180 | 568 | 17103 | 2389 | YES |

## F2 — `GSE268014` (WashU HNSCC, Visium 55 um, `NO_MATCHING_IDENTIFIER_FOUND`)

- Staged prefix: `gs://agrosbio-morphot-data/staging_f/visium_hnscc_gse268014` (17.429 GiB)
- Primary: 25 donors across 8 independent slides (Visium1, Visium2, Visium3, Visium4, Visium5, Visium6, Visium7, Visium8)
- **Resolution note:** `mpp_pitch` (`100.0 / measured_pitch_px`) differs from naive `55.0 / spot_diameter_fullres` (`~0.362 um/px`) by the classic Space Ranger `65 um` vs `55 um` diameter ratio (`0.362 × 65/55 ≈ 0.427 um/px`); downstream extraction must use **`mpp_pitch`**.
- Excluded/Skipped: `{"GSM8348695": "Excluded from primary (P5457_1, low-res 0.9254 um/px, unindexed slide) per Astra P0.", "GSM9701483": "Skipped completely (swapped-filename Bright.tif.gz FFPE Visium HD slide P5684).", "GSM9701484": "Skipped completely (swapped-filename Bright.tif.gz FFPE Visium HD slide P5624).", "GSM8693473-GSM8693483": "Skipped completely (11 scRNA-seq libraries, 1.93 GiB)."}`

| GSM | Donor | Slide | HPV | mpp_pitch | mpp_sd55 | axis_r | dim_err | tf (by) | NCC | Dice (`min`) | action | in_tissue | E_full (≥0.50) | tf90 | tf95 | eroded 56um |
|---|---|---|---|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---:|---:|---:|
| `GSM8283897` | `P5909` | `Visium8` | - | 0.4268 | 0.3619 | 1.0046 | 0.00006 | identity (dice) | 0.999 | 0.986 | keep | 4048 | 3968 | 3492 | 3316 | 2689 |
| `GSM8283898` | `P5903` | `Visium8` | + | 0.4267 | 0.3619 | 1.0046 | 0.00009 | identity (dice) | 1.000 | 0.996 | keep | 4096 | 4076 | 3870 | 3800 | 3644 |
| `GSM8283899` | `P5767` | `Visium7` | + | 0.4268 | 0.3620 | 1.0046 | 0.00027 | identity (dice) | 0.998 | 0.980 | keep | 3333 | 3219 | 2870 | 2717 | 2102 |
| `GSM8283900` | `P5766` | `Visium6` | + | 0.4267 | 0.3619 | 1.0046 | 0.00035 | identity (dice) | 0.997 | 0.976 | keep | 4128 | 3947 | 3431 | 3240 | 2612 |
| `GSM8283901` | `P5764` | `Visium6` | + | 0.4265 | 0.3617 | 1.0046 | 0.00034 | identity (dice) | 0.997 | 0.886 | keep | 3606 | 2889 | 2166 | 1924 | 1408 |
| `GSM8283902` | `P5756` | `Visium7` | - | 0.4265 | 0.3618 | 1.0046 | 0.00025 | identity (dice) | 0.997 | 0.943 | keep | 2685 | 2470 | 1484 | 1124 | 322 |
| `GSM8283903` | `P5751` | `Visium5` | - | 0.4273 | 0.3624 | 1.0046 | 0.00008 | identity (dice) | 0.999 | 0.952 | keep | 2978 | 2781 | 1666 | 1294 | 488 |
| `GSM8283904` | `P5736` | `Visium5` | - | 0.4274 | 0.3625 | 1.0046 | 0.00002 | identity (dice) | 0.998 | 0.920 | drop | 4908 | 4307 | 2564 | 2022 | 623 |
| `GSM8283905` | `P5735` | `Visium4` | + | 0.4265 | 0.3617 | 1.0046 | 0.00011 | identity (dice) | 0.999 | 0.992 | keep | 4054 | 4004 | 3572 | 3324 | 2261 |
| `GSM8283906` | `P5710` | `Visium4` | + | 0.4268 | 0.3620 | 1.0046 | 0.00008 | identity (dice) | 0.999 | 0.961 | keep | 3416 | 3194 | 2529 | 2361 | 1728 |
| `GSM8283907` | `P5709` | `Visium7` | - | 0.4267 | 0.3618 | 1.0046 | 0.00006 | identity (dice) | 0.999 | 0.829 | keep | 3371 | 2342 | 1377 | 1142 | 519 |
| `GSM8283908` | `P5707` | `Visium6` | - | 0.4265 | 0.3617 | 1.0046 | 0.00015 | identity (dice) | 0.998 | 0.954 | keep | 3137 | 2913 | 2074 | 1757 | 828 |
| `GSM8283909` | `P5692` | `Visium8` | + | 0.4266 | 0.3618 | 1.0046 | 0.00015 | identity (dice) | 1.000 | 0.997 | keep | 3676 | 3671 | 3523 | 3420 | 3023 |
| `GSM8283910` | `P5684` | `Visium3` | - | 0.4266 | 0.3618 | 1.0046 | 0.00005 | identity (dice) | 1.000 | 0.991 | keep | 4541 | 4493 | 4236 | 4084 | 3522 |
| `GSM8283911` | `P5666` | `Visium4` | - | 0.4267 | 0.3619 | 1.0046 | 0.00009 | identity (dice) | 0.998 | 0.835 | keep | 2263 | 1667 | 535 | 346 | 81 |
| `GSM8283912` | `P5659` | `Visium6` | - | 0.4266 | 0.3618 | 1.0046 | 0.00001 | identity (dice) | 0.996 | 0.668 | drop | 4423 | 2064 | 173 | 71 | 7 |
| `GSM8283913` | `P5636` | `Visium8` | + | 0.4268 | 0.3620 | 1.0046 | 0.00012 | identity (dice) | 0.999 | 0.991 | keep | 3632 | 3569 | 3153 | 2929 | 2515 |
| `GSM8283914` | `P5624` | `Visium3` | - | 0.4268 | 0.3620 | 1.0046 | 0.00010 | identity (dice) | 1.000 | 0.982 | keep | 3440 | 3351 | 2714 | 2491 | 1847 |
| `GSM8283915` | `P5612` | `Visium7` | - | 0.4264 | 0.3616 | 1.0046 | 0.00018 | identity (dice) | 0.998 | 0.923 | keep | 3467 | 3018 | 2053 | 1680 | 637 |
| `GSM8283916` | `P5469` | `Visium1` | - | 0.4264 | 0.3616 | 1.0046 | 0.17350 | rot270 (dice) | 0.297 | 0.533 | drop | 1057 | 511 | 293 | 229 | 127 |
| `GSM8283917` | `P5456` | `Visium2` | - | 0.4269 | 0.3621 | 1.0046 | 0.02617 | transpose (hires_ncc) | 1.000 | 0.983 | keep_apply_transform | 3050 | 2975 | 2526 | 2352 | 1934 |
| `GSM8283918` | `P5448` | `Visium1` | - | 0.4263 | 0.3616 | 1.0046 | 0.27260 | rot180 (dice) | 0.058 | 0.652 | drop | 1351 | 851 | 512 | 425 | 251 |
| `GSM8283919` | `P5418` | `Visium2` | - | 0.4268 | 0.3620 | 1.0046 | 0.05374 | transpose (hires_ncc) | 1.000 | 0.963 | keep_apply_transform | 3213 | 3036 | 2051 | 1709 | 970 |
| `GSM8283920` | `P5219` | `Visium3` | - | 0.4267 | 0.3619 | 1.0046 | 0.00014 | identity (dice) | 0.999 | 0.967 | keep | 3816 | 3636 | 2462 | 2012 | 1148 |
| `GSM8283921` | `P5217` | `Visium3` | - | 0.4268 | 0.3620 | 1.0046 | 0.00006 | identity (dice) | 0.999 | 0.903 | keep | 2882 | 2454 | 1153 | 819 | 346 |
