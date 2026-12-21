# A direct morphology check on one original control

The [frozen supplement](DAPI_PROTOCOL.md) used the accessible [LungMAP viewer configuration](https://lungmap-data-submissions.s3.us-east-1.amazonaws.com/tmp/vitessce/configs/GSE250346/VUHD095.json). The [public projection](https://lungmap-data-submissions.s3.us-east-1.amazonaws.com/tmp/vitessce/processed_data/public/GSE250346/VUHD095/VUHD095.morphology_mip.pyramid.ome.tiff) and the original registered GEO H&E both have 14,301 × 12,477 pixels. The 186,916,228-byte TIFF stays local. The [receipt](dapi_check.json) records the URL, date and full SHA-256 values. The paired LungMAP H&E header also gave those dimensions. The two 262,144-byte range probes had SHA-256 efb3e96d5a2ad31acc1d2d860fe70dba572ddf3e1ffa028d376004343aa17307 (projection) and 879ad3380809c234db05944d69d9dd7fc03a11d9a3c09907099c2d345658386d (viewer H&E).

We compared DAPI intensity with a hematoxylin estimate. The measurement used no molecular positions. The s06 grid defined locations and risk groups. We used all 221 confident windows. One peak reached a search edge. The 0.85 µm bins give ±17 µm per axis.

| Prior nuclear vote | Windows | DAPI peak above 5 µm | Median displacement | Median vector disagreement |
|---|---:|---:|---:|---:|
| Above 5 µm | 43 | 36 | 7.32 µm | 1.32 µm |
| At most 5 µm | 178 | 12 | 1.90 µm | 0.51 µm |
| All | 221 | 48 | 2.45 µm | 0.59 µm |

The median peak correlation was 0.621. Mismatched windows gave 0.126. Their 95th percentile was 0.176. Of 211 native windows above this reference, 41 had shifts above 5 µm. Of 37 high-risk windows above the reference, 31 had shifts above 5 µm. The displacement 95th percentile fell from 13.33 to 10.58 µm after this descriptive restriction. The 4.25 µm search-center shift gave a maximum recovery error of 0.101 µm. That shift tests coordinate bookkeeping. It reuses the same texture.

The result weakens the hypothesis that transcript localization alone produces the warnings. Shared H&E texture, the original DAPI target, deformation and false peaks remain possible. The local windows are dependent. One accessible sample cannot estimate cohort prevalence. Do not treat these numbers as independent target registration error. No change to the original registration follows.

Run `.\run.ps1 python -m phase2.s07.dapi_check` from the repository root. The script downloads the projection only when absent. It checks the original H&E digest and dimensions. Compare the output hashes with the committed receipt.
