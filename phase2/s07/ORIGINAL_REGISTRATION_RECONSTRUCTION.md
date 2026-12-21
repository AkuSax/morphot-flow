# s07 B: reconstruction of the original registration

Status date: 2026-12-21. This report reconstructs how Vannan et al. registered H&E to Xenium for GSE250346. It also audits our production code for a second registration and for scale errors.

Inputs were public sources, metadata and code only. No outcomes, gene data or review keys were read. Nothing was uploaded and nothing was committed.

Machine-readable files are in [reconstruction/](reconstruction/):

- `sources.json`
- `locations.json`
- `coordinate_chain.json`
- `tma5_origin_lattice.json`
- `corrections.json`
- `search_log.jsonl`

Worker outputs are in `w1/` (sources) and `w2/` (production audit).

## Verdict

Item | Finding | Evidence
---|---|---
Same section | Yes. The same slide was quenched, H&E stained and scanned on an Aperio CS2 at ×20. | documented
Direction | BigWarp in ImageJ 2.14.0. H&E is the moving image and DAPI morphology is the target. The warp is a thin-plate spline, not an affine. | documented
Landmarks | About 200 per image pair. Manual placement is inferred, not stated. No landmark or warp files are released in the GEO release, the code, its tags, Zenodo or HEST. | documented / not found
Accuracy | No number is published. The only QC was a manual review for visual artifacts. | documented
DAPI level | Not stated. The output is at 0.2125 µm/px according to tags in 24 of 24 B1 files and 6 of 6 TMA5 crops. The authors also scaled annotations by 0.2125 µm/px. | measured + documented
Exclusions | No registration exclusion is published. Three samples share one Xenium output because their FOVs overlap. One of them has `remove_coordinates` and `remove_nuclei` files, whose status is still UNRESOLVED. None of the three is in B1. | measured
Public crops | Per-sample `*_registered_HE.tif(f).gz` files are listed at GEO sample level. Whole-TMA `.svs.tiff` files and the merged output are at series level. | measured
Corrections | No journal correction (Crossref, Nature). The GEO README records a codeword gene-label swap of about 35 genes, corrected in the 082024 RDS. There is no registration or coordinate correction. | documented
Preprint vs paper | Registration text is identical in v1 and v2 apart from "approximately" and a Xenium Explorer 3.0.0 sentence. The paper adds TMA5 (xenium-2.0.0.10, cell-boundary stain). v3 and v4 were not readable (HTTP 429). | documented / partial
Second registration | **None in production.** The B1 grid peaks (21/24 at 0; (2,2), (2,2), (2,4) µm) and the s06 field fits are recorded only. The TMA5 origin is a pure-translation crop-origin recovery. | code read
Scale | **No error on the H&E path.** 256 px is 54.4 µm. 0.5029 µm/px (the raw TMA5 slide) appears only in a probe report field. | code read + measured

## Coordinate chain

Authors:

1. A Xenium region gives transcript µm in the DAPI frame. TMA1–4 have one output per sample. TMA5 has one slide output.
2. The H&E of the same slide is warped into the DAPI pixel grid by BigWarp thin-plate spline.
3. A per-sample TIFF is exported at 0.2125 µm/px, in a single IFD.

Ours:

- **B1:** px = floor((µm − 0)/0.2125), then 256 px tiles from px 0 (`feasibility/reconstruction/single_sample.py:28-31,430-446,515-522`).
- **TMA5:** px = (µm − fitted origin)/0.2125 (`s05/prepare_tma5.py:38`, `s05/translation.py:52`). TMA5 is used for review crops only.

New observation on TMA5 origins: 11 of 12 fitted origin axes are exact multiples of 400 px (85 µm). The exception is the x origin of extra2, which is 8 px (1.7 µm) off. That is also the only non-zero whole-check residual (−1.7 µm). This is consistent with crops cut on a 400 px grid, which would put extra2 at x = 7650 µm. It is a hypothesis, not evidence of a transform.

## Residual risks

1. The thin-plate spline cannot be reconstructed. Accuracy rests only on our proxies: B1 local tile medians of 0.9–6.9 µm, and TMA5 at 0.6–1.8 µm ([s06](../s06/AUTOMATED_VERIFICATION.md)). The human gate is unchanged.
2. Two non-B1 TMA2 headers declare `unit=pixel` with XRes 47058.8 (px/cm). Code that derives the scale naively from tags would be off by 10⁴. Production hardcodes 0.2125. `registration/cli.py:243 --pixel-um` is not checked against the tags (minor).
3. Floor/ceil crop starts shift overlay panels by 0.09–0.30 µm (minor).

## Worker errors corrected

The errors are listed in `corrections.json`.

- W1 said there are no per-sample registered TIFFs. They are listed at GEO sample level.
- W1 reported `filelist.txt` as 404 because it used the wrong path. The correct path returns HTTP 200.
- W1 missed the merged-output exclusions.

## Next

1. Ask the authors for BigWarp landmark files, the DAPI level and the TMA5 crop origins. The questions in `s05/STUDY_QUESTIONS.md` are unsent.
2. Optionally snap extra2 to the 400 px grid, but only as a disclosed sensitivity check.
3. Add a tag-vs-`--pixel-um` assertion. This is a code change outside s07 B.
