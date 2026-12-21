# s06 synthetic Xenium overlay challenge (Workstream D)

**State, 2026-12-20:** the challenge is built, frozen and scored. The verifier `phase2.s06.verify` (sha256 be10d08d…) **fails** the frozen criteria on P1 and P3. It abstains on 94% of cases. These results show sensitivity to injected errors only. They do not show that the original B1 or TMA5 alignment is correct.

## What was built

- **Data.** 2,460 blinded cases from genuine crops: 8 B1 samples (2 per TMA1–4) and 2 TMA5 samples. TMA5 is the unfamiliar slide. It uses the frozen provisional origins and is reported but not gated. Inputs were resolved through `geometry.run.inventory()`, and all 20 input hashes match.
- **Landmarks.** Landmarks are nuclear-transcript cell centroids. Each is at least 20 µm from every existing review-overlay centre, and landmarks are at least 60 µm apart.
- **Rendering.** Panels come from the unchanged B1 renderer, verified identical pixel for pixel. `panels.split_overlay` gives the verifier the same 370×370 interiors from real overlays, at 0.0799 µm per pixel.
- **Window jitter.** Window centres are jittered up to 6 µm. A legacy subset is left centred.
- **Cases:**
  - zero displacement;
  - translations of 1, 2, 3, 4, 5, 6, 8, 10, 15 and 20 µm along ±x, ±y and the 4 diagonals;
  - rotations, scaling, x/y flips, transposition and local warps;
  - partial mismatches;
  - random mismatches, both shifted and centre-preserving, within a sample and across slides;
  - empty, low-information, sparse, dense and adjacent-nucleus windows;
  - 5 stain failures and 6 artefacts.
- **Freeze.** The criteria (`challenge/CRITERIA.json`, sha256 46fcecc1…) were frozen before any case was built. Codes are random, shards are shuffled across slides, and the key stays private.

**Construction QC.** Cross-correlating spatial panels recovers every injected shift. The median error is 0.01 µm, and 98% are within 0.5 µm. In translation groups the H&E panels are byte-identical.

## Results ([RESULTS.md](challenge/RESULTS.md))

| | verify | center / accept-all |
|---|---|---|
| Abstention, acceptable_clean | 0.937 | 0 |
| FRR / FAR (FAR 95% CI) | 0.043 / 0.009 (0.003–0.014) | 0 / 1.0 |
| Differential median / P90; pair coverage | 0.17 / 0.38 µm; 3.6% (29 pairs) | 5.0 / 9.8 µm |
| Committed acceptable cases rejected | 36 of 52 | — |
| Absolute error, committed acceptable_clean | 9.6 µm median | — |
| Calibration on committed cases (n=137) | accuracy 0.55, ECE 0.25, AUROC 0.56 | — |
| Centre-preserving cross-slide mismatches accepted | 2 of 30 | 30 of 30 |

The verifier's results are similar on every slide (FAR 0–2.1%, coverage 1–6%), including TMA5.

**Centring.** A post-hoc nearest-blob shortcut errs by 0.87 µm on centred windows and by 3.84 µm on jittered ones. Centring would inflate apparent agreement, and jitter removes that shortcut.

## Gaps

1. **The verifier is not evaluable as it stands.** Its low FAR comes from abstention. When it commits, it is near chance and about 10 µm off. The likely cause is that it matches different nuclei in the two modalities. This is untested.
2. **Absolute errors include the unknown original residual.** Only the differential metrics cancel it. The B1 registration peaks were not added to the key.
3. **Statistical limits.** There are 10 sample clusters, cases within a landmark are correlated, and near-threshold n is small.
4. **Rendering bias.** The renderer adds a −0.09 to −0.30 µm offset per axis through pixel snapping, which real overlays share.
5. **Changes after the freeze.** All of these were made before any score was seen:
   - 21 classes were relabelled after fixing a float tolerance at the 3/8 µm bounds;
   - P6 excludes TMA5, as the frozen text says;
   - abstention was hardened.

   One baseline was added after the baselines were scored: `nearest_blob_leak` is post hoc and descriptive.

## Run

```
python -m phase2.s06.challenge.extract && python -m phase2.s06.challenge.build --jobs 3
python -m phase2.s06.challenge.qc
python -m phase2.s06.challenge.run verify && python -m phase2.s06.challenge.score verify
python -W error -m unittest phase2.s06.challenge.test_challenge
```

Provenance is in `FREEZE.json`, `BUILD.json` (input, geometry, key and manifest hashes), `QC.json` and `RESULTS.json` (method source hash). Private files are under `local/phase2/s06/challenge/`. No uploads, cloud, training or Git were used.

## Executive replication

The frozen challenge has 370 by 370 pixel panels. The original local screen resamples to 300 by 300. The repository Python environment produced a 370 by 369 panel because the figure layout changed. We corrected the interior crop to take the common square. This leaves the stored 370 by 370 challenge intact. The first replication stopped on that dimension mismatch. All 16 challenge tests then passed.

The post hoc resolution check used the same 2,460 challenge cases. The frozen run abstained on 2,306. The 300-pixel run abstained on 2,317. The decision changed on 42 cases. On the 360 real overlays the native square crop produced 234 abstentions versus 235 in the main screen. The failure to achieve adequate coverage persists. See resolution.py and resolution.json.

The 0.17 µm median differential error applies to the small subset of answered pairs only. The absolute error uses the original frame as a reference. Unknown original offsets can change the true class of a shifted pair. The lower false acceptance rate does not justify substitution.

## Gate scope and provenance correction

The original pooled calculation included TMA5 in the overall metrics. Only the slide gate excluded it. The independent challenge_b1.py calculation excludes all 492 TMA5 cases from every gate. On 1,968 B1 cases the verifier still fails P1 and P3. It resolves 27 of 649 shift pairs. It abstains on 93.67% of nominally acceptable clean cases. None of the five baselines qualifies. Keep the original pooled results as descriptive.

After scoring, the coordinator removed sample accession fields from the public receipt and its builder. The coordinator replaced the local workstation prefix in the two v2 task instructions with a repository placeholder. The original prompts remain in ignored storage. These changes did not alter challenge pixels, truth, raw answers or predictions. The new provenance inventory records current hashes only. It cannot retroactively freeze an earlier program.
