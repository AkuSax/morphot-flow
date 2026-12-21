# Phase 2 s08 | Independent channel confirmation

21 December 2026 · Technical evidence only

**The DAPI channel corroborates the local registration warnings.** A different measurement of nuclear structure gives a similar displacement in many of the same locations. The evidence weakens the explanation that pooled transcript localization alone caused the warnings. It does not certify individual matches. Keep the supplied images for technical work. Keep the existing release gates closed.

## Frozen comparison

We fixed [the protocol](PROTOCOL.md) in commit 9c197ee after the s07 pilot and before the new comparisons. We used [LungMAP LMEX0000004411](https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411) DAPI maximum-intensity projections and the original registered [GEO H&E images](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346). We checked file identity, dimensions, scale and hashes. We applied no new registration. See [reproduction steps](README.md), [file checks](receipt.json), [sample results](samples.csv) and [group results](results.json).

Of 15 primary samples, we reserved B08 for replication. The B10 DAPI link returned HTTP 403. We analyzed the other 13 samples from 11 donors. B08 had no second sample from its donor. Removing that donor gives the same analysis. We retained 9,314 of 9,384 confident s06 windows. The other 70 lacked full search support. We did not sample unflagged background or windows where the s06 vote lacked confidence.

We compared each 85 µm DAPI square with H&E at 0.85 µm per bin. We searched ±17 µm along each axis. The s06 vote used nuclear points on a 100 µm grid. Both methods estimate H&E position minus the reference position. We used 5 µm as the previous warning threshold. The test asks if the warnings recur. It cannot determine the maximum acceptable displacement for a 54.4 µm prediction tile.

| s06 vote magnitude | DAPI above 5 µm | Fraction | Median DAPI displacement | Median vector difference |
|---|---:|---:|---:|---:|
| Above 5 µm | 2,849 / 3,124 | 91.2% | 7.97 µm | 0.94 µm |
| At most 5 µm | 338 / 6,190 | 5.5% | 1.74 µm | 0.61 µm |

These rows count windows. Large samples contribute more windows. For the main test, we subtracted the low group fraction from the high group fraction in each sample. We averaged sample differences within each donor. We then gave each donor equal weight.

**The mean difference was 67.6 percentage points.** The 95% percentile interval was 50.9 to 78.7 points across 2,000 donor bootstrap draws. We used seed 20261221. Ten donors had positive differences. One had a negative difference. The two-sided exact sign test gave p = 0.01172. It tests the signs across donors. Donors on a common slide can share technical errors. The small donor count and shared slides limit generalization.

## Controls and conflicting evidence

- Median peak correlation was 0.681 for paired windows and 0.127 for mismatched windows. We paired each control with a window half a list away in the same image. This checks correspondence against unrelated positions. It cannot rule out a nearby incorrect peak.
- In 2,529 of 3,124 high-warning windows, directions agreed within 45°. The two methods disagreed on the threshold in 613 of 9,314 windows. Their vectors differed by more than 5 µm in 985 windows. The median vector difference was 0.68 µm. The 95th percentile was 15.33 µm.
- We kept 199 search-edge peaks. Moving the search center by 4.25 µm gave a recovery error above one bin in 131 windows. In 97 it exceeded 5 µm. The maximum was 48.75 µm. A different peak can win when the search limits change. This test reuses texture and checks position accounting. It does not simulate new tissue deformation.
- The frozen restriction removed edge peaks and required correlation above each sample's mismatched 95th percentile. It retained 8,779 windows. DAPI exceeded 5 µm in 2,449 of 2,701 high windows and 249 of 6,078 low windows. The donor difference was 68.6 points (95% interval 51.7 to 80.4). Six retained windows still had search recovery errors above 5 µm. The vector difference still exceeded 5 µm in 518 windows.

## Exploratory checks

B04 had one high window. DAPI did not flag it. DAPI flagged one of 1,088 low windows. This explains the single negative donor difference. Requiring at least ten windows in both groups left ten donors. Their mean difference was 74.3 points. We retained B04 in the primary analysis.

Omitting each donor in turn gave 65.3 to 74.3 points. B10 was the only sample from one missing primary donor. Assigning that donor either limiting difference (−100 or +100 points) gives a range of 53.6 to 70.3 points for the 12 nonpilot donors. This arithmetic bound does not account for unmeasured windows within samples.

Excluding the 131 windows with search recovery error above 0.85 µm gave 67.6 points. We chose this check after we saw the extreme errors. It does not change the frozen test.

## Slide and diagnosis

| Primary subset | Samples | Donors | Windows | Mean difference in percentage points |
|---|---:|---:|---:|---:|
| TMA1 | 4 | 3 | 2,584 | 53.8 |
| TMA2 | 3 | 3 | 1,231 | 71.8 |
| TMA3 | 2 | 2 | 3,205 | 84.6 |
| TMA4 | 4 | 3 | 2,294 | 65.7 |
| Control | 6 | 5 | 3,180 | 75.2 |
| IPF | 7 | 6 | 6,134 | 61.3 |

Both diagnoses and all four slides show the same direction. The contrast measures how well the warning separates groups. It does not measure the prevalence of misregistration. These small subsets cannot separate slide effects from disease effects.

## Secondary samples and missing files

We processed 22 of 24 original images. The B10 and B12 configurations listed public image links. The server returned HTTP 403 for both DAPI images. We cannot determine whether those files exist at the listed locations.

Seven other ILD samples met the identity checks. They covered five donors and 7,230 windows. DAPI flagged 3,233 of 3,454 high windows and 381 of 3,776 low windows. The mean donor difference was 79.1 points. These donors do not enter the primary analysis.

B21 failed the exact name rule. The configuration added a numeric suffix to both image names. The dimensions and scale matched. We processed it as a separate exploratory check. DAPI flagged 92 of 95 high windows and 12 of 815 low windows. We did not use this result to confirm identity.

## Pilot resolution check

The [paired replication](pilot.json) reproduced the [original B08 result](../s07/DAPI_RESULTS.md) from the native projection. Fourfold DAPI flagged 37 of 43 high windows. Native DAPI flagged 36. Both flagged 12 of 178 low windows. The median displacement changed from 2.45 to 2.41 µm.

The totals hide nine classification changes. Only native DAPI flagged four windows. Only fourfold DAPI flagged five. The other 212 agreed. The median change in the displacement vector had length 0.45 µm. The 95th percentile was 0.59 µm. The maximum was 8.73 µm. The median signed change was −0.31 µm horizontally and −0.32 µm vertically. Pyramid sampling could explain the offset. One pilot cannot establish the offset in every file. We made no correction.

## Decision

**GO for technical use of the warnings. NO-GO for automatic correction, registration certification or biological release.** The DAPI comparison uses a separate channel from the s06 point vote. Both comparisons use the same H&E. The producers used DAPI as the warp target. The test therefore lacks independent ground-truth landmarks. The shared image, repeated nuclear texture and local deformation can affect both estimates.

Do not repeat the non-expert audit. For an accuracy claim, first use independent checkpoints if they become available. Otherwise use blinded microscopy adjudication on a prespecified sample of high, low and discordant windows. Include random controls and a repeatability check. Keep the technical question separate from the effect on prediction. That effect requires a separately authorized comparison of the training arms under fixed perturbations. No result here qualifies TMA5 or Sweden. We opened no biological outcomes. We changed no production transform or acceptance gate.
