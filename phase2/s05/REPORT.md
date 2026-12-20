# s05 donor expansion decision

Read the [current data assessment](DATA_RESOLUTION.md) first. This report describes the original cohort decision.

Keep 13 documented primary donors. Add zero donors now. Prioritize the 2 TMA5 controls and 4 IPF candidates. Qualify Sweden separately. Do not pool assays. This review changes no approved protocol. The review used no real expression values.

## Decisions

| Question | Evidence | Decision |
|---|---|---|
| Can we expand Xenium? | [TMA5](TMA5.md) has six candidate donors supported by the GEO naming rule. The slide and registered crops use different scales. | Verify the crop coordinates. Check blinded landmarks for new samples. |
| Are the atlas and evaluation donors independent? | [Atlas review](ATLAS.md) identifies the reused controls in a different publication. No source excludes overlap with Xenium. | Keep independence unknown. Follow the current training exclusion rule. |
| Can another atlas replace the primary one? | Both alternatives cover all 336 Ensembl IDs. Each main comparison has only three IPF and three control donors. | Test GSE128033 separately after source review. Do not pool the two studies. |
| Can we claim an effect beyond cell composition? | The annotation inventory contains regions. No validated lung cell fraction estimator passed review. | Limit the claim to the actual image baselines. |
| Can we use Rutgers? | [Rutgers review](RUTGERS.md) confirms two duplicate IPF image pairs. | Defer pending a corrected donor map and image selection rules. |

## Swedish validation

[BioStudies S-BSST1410](https://www.ebi.ac.uk/biostudies/studies/S-BSST1410) contains 25 linked image and spatial records from 16 blocks and 8 donors. Four donors have IPF. Four are controls. The two ZIP files total 1,850,565,474 bytes. This check read only the archive directories, alignment metadata and JPEG headers.

All 124,800 spot centers and their recorded circles fit within the corresponding JPEG dimensions. The alignment files mark 101,907 spots as tissue. Bounds cannot detect a shifted or rotated image. Check landmark overlays, the gene list and donor provenance before scoring. Freeze the Visium scoring rules before inspecting outcomes. Keep these donors outside model selection. Average sections within each donor.

## Training design

The following counts assume two separate evaluation groups. Each group contains 2 IPF and 2 control donors. Training draws contain equal numbers from each diagnosis.

| IPF and control donors | Training pool | Four-donor sets | Eight-donor sets | Nested pairs |
|---|---|---:|---:|---:|
| 7 and 6 | 3 and 2 | 3 | 0 | 0 |
| 8 and 8 | 4 and 4 | 36 | 1 | 36 |
| 9 and 8 | 5 and 4 | 60 | 5 | 180 |
| 11 and 8 | 7 and 4 | 126 | 35 | 1,260 |

Both new controls matter. Losing either leaves fewer than four controls for training. With both controls and one new IPF donor, one balanced eight-donor set becomes possible. Two new IPF donors permit five distinct eight-donor sets. The original protocol asks for five distinct four-donor draws. It does not require five distinct eight-donor sets. At 19 donors every eight-donor draw uses the same four training controls. Four final donors support a descriptive check only.

If expansion fails, use the proposed 13-donor cross-validation design only after a protocol amendment. Do not count repeated draws as independent patients. Complete the 288 existing blinded annotations in parallel.

## Reproduction

Run from the repository root with the existing local metadata cache. The checks require private local files outside Git. The eleven tests cover this review only.

    python -B -W error -m unittest phase2.s05.test_release_map phase2.s05.check_review phase2.s05.tma5_test_headers phase2.s05.rutgers_check_test -v
    python -B -W error phase2/verify_swedish_links.py --cache-dir local/phase2/donor-review
    python -B -W error phase2/s05/sweden_bounds.py
    python -B -W error phase2/s05/splits.py

Use `python -B -m phase2.s05.sweden_headers` to refresh the Swedish headers from the cached ZIP directory. See the separate reports for the network probes.
