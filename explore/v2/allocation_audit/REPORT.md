# Conditional gene-allocation score and Experiment 7A

2026-12-24. Exploratory: every section scored here had already been opened. All numbers are in [tables.md](tables.md) and [results.json](results.json).

`S` is the gain in conditional log-likelihood, in nats per sampled 2 × 2 table, over "no allocation". It is zero for any predictor of the form spot factor × gene factor. "Cal" applies one temperature fitted on other data. The floor on predicted rates is 1e-3 unless stated. "Unit SE" is over studies (P1) or donors (P2).

## Verdict

**Do not make `S` Partition F's independent primary endpoint yet. Carry it as a secondary endpoint or a diagnostic.** It could be promoted for a Xenium-like assay, after the floor and temperature are frozen.

| Check against Astra §6 and §8 | Result |
|---|---|
| Spot and gene factors cancel; separable controls score 0 | Passes |
| Works on P1 (Xenium) for ridge predictors | Passes. Public ridge +0.098 (8/8 studies), same-section ridge +0.346 (7/8) |
| Enough informative tables on Visium | Weak. 21–36% of tables. Informative ones have a median of only 2–3 possible values |
| Stable paired estimate in at least half the donors (my proxy: difference > 2 MC SE, ridge − MoLF, cal) | Fails on L (4/11 cal, 10/11 uncal). Passes on B-V (6/8), B-HD (2/2), H (2/3) |
| MC SE below 10% of unit SE at 100,000 tables per section | Fails for MoLF on all four Visium cohorts, for the ridge and contrast on L and H, and for one P1 contrast |
| Calibration | Ridge: T 0.86–0.98. MoLF: T 0.19–0.24, so its log odds are about 5 times too large |
| MoLF result independent of the floor | Fails. P1 MoLF 5-draw cal is −0.008, +0.014, +0.059 at floors 1e-4, 1e-3, 1e-2 |

§8 also asks for an improvement of at least 5% of a simple model's gain over the separable control. That gain is positive in every cohort, but on Visium L it is only 0.003 with a donor SE of 0.0016. An absolute threshold from development repeatability is still needed there. I did not set one.

## Informative tables

| Cohort | Sections / units | Informative | Lowest unit | Same, after 50% thinning |
|---|---:|---:|---:|---:|
| P1 (Xenium) | 39 / 8 studies | 0.576 | 0.112 | 0.40–0.48 |
| L | 12 / 11 donors | 0.360 | 0.156 | 0.18–0.22 |
| B-V | 9 / 8 donors | 0.309 | 0.013 | 0.16–0.19 |
| B-HD | 2 / 2 donors | 0.341 | 0.199 | 0.16–0.20 |
| H | 3 / 3 donors | 0.213 | 0.102 | 0.10–0.12 |

## S leaderboards

P1, mean over 8 studies:

| Predictor | S uncal | S cal | Unit SE (cal) | Studies > 0 (cal) | Sign concordance |
|---|---:|---:|---:|---:|---:|
| MoLF, 1 draw | −0.542 | 0.008 | 0.036 | 6/8 | 0.533 |
| MoLF, 5 draws | −0.347 | 0.014 | 0.043 | 6/8 | 0.535 |
| Strict public ridge | 0.099 | 0.098 | 0.040 | 8/8 | 0.540 |
| Same-section ridge (A4) | 0.348 | 0.346 | 0.142 | 7/8 | 0.582 |
| H&E density, haematoxylin OD, total × historical proportions | 0 | 0 | 0 | — | 0.500 |

P2 (public ridge is a P1-only predictor):

| Cohort | MoLF uncal | MoLF cal | Ridge uncal | Ridge cal | Ridge − MoLF, cal | Donors > 0 |
|---|---:|---:|---:|---:|---:|---:|
| L | −0.0035 | 0.0023 | 0.0031 | 0.0032 | 0.0009 | 8/11 |
| B-V | −0.0183 | 0.0021 | 0.0086 | 0.0087 | 0.0066 | 6/8 |
| B-HD | 0.0096 | 0.0085 | 0.0286 | 0.0287 | 0.0202 | 2/2 |
| H | −0.0041 | 0.0002 | 0.0030 | 0.0030 | 0.0028 | 3/3 |

Ridge gains on Visium are about 10 to 100 times smaller than on P1. On L, ridge − MoLF is positive in 11/11 donors for `D` but 8/11 for calibrated `S`.

**Astra's two similar raw leads.** On P1, public ridge beats MoLF by 0.093 in raw r, and same-section ridge beats public ridge by 0.096.

| S gap | Cal | Uncal |
|---|---:|---:|
| Public − MoLF 5-draw | 0.084 (7/8 studies) | 0.446 |
| Same-section − public | 0.248 (6/8 studies) | 0.249 |

Calibrated, the second lead is worth 3 times the first. Uncalibrated, the first is 1.8 times the second. The order MoLF < public < same-section holds either way; the size of the MoLF gap is a calibration statement.

## Exact common-mask check (MoLF composition)

Reproduced. From one-draw MoLF to its composition transform, `D` rises in 7/8 studies (0.057 → 0.073) while the correct residual falls in 7/8 (0.143 → 0.108) and raw r falls in 8/8. The result is the same on an exact common mask.

| Version of "composition" | Changes S? |
|---|---|
| Exact positive row rescaling | No. Mean \|ΔS\| ≤ 4e-16 per table. The maximum is 1.4e-12 on P1's largest counts, above the 1e-14 target |
| Published pipeline (clip, CP100, log1p, then floor) | Yes. Mean \|ΔS\| 0.29 nats on P1. Cal S goes from 0.008 to 0.031 |
| Pseudocount added after division | Yes. Mean \|ΔS\| 0.067 |
| log1p composition used as a log rate | Yes. Mean \|ΔS\| 1.15 |

So the floor applied after normalisation moves MoLF's score by more than MoLF's own calibrated score. The rate conversion must be frozen before any confirmatory use.

## Yield swaps

Changing only totals leaves every table's `S` unchanged (largest change 2.3e-12 nats). This is true by construction, so it checks the code, not biology.

Raw r rankings do flip. Example: MoLF 5-draw composition against public ridge composition, each with its own total and then with totals exchanged.

| Study | MoLF own | Public own | MoLF comp., public total | Public comp., MoLF total | Own gap | Swapped gap |
|---|---:|---:|---:|---:|---:|---:|
| GSE300147 head and neck | 0.208 | 0.309 | 0.188 | 0.277 | −0.102 | −0.089 |
| GSE311609 lung and breast | 0.284 | 0.470 | 0.445 | 0.283 | −0.186 | +0.162 |
| GSE312932 sclerosis skin | 0.468 | 0.605 | 0.520 | 0.458 | −0.137 | +0.062 |
| GSE335962 bone marrow | 0.370 | 0.344 | 0.266 | 0.388 | +0.027 | −0.121 |
| GSE349917 brain tumours | 0.259 | 0.391 | 0.326 | 0.248 | −0.132 | +0.078 |
| GSE351850 breast atlas | 0.469 | 0.575 | 0.534 | 0.461 | −0.106 | +0.072 |
| Zenodo 15789780 kidney | 0.224 | 0.252 | 0.282 | 0.182 | −0.028 | +0.101 |
| Zenodo 17508360 diabetic skin | 0.405 | 0.503 | 0.402 | 0.334 | −0.097 | +0.068 |
| Mean | 0.336 | 0.431 | 0.370 | 0.329 | −0.095 | +0.042 |

- **Totals alone beat MoLF on raw r.** Fixed historical gene proportions × a common image-predicted total gets 0.395, against 0.336 for MoLF 5-draw (6/8 studies). Its `D` and `S` are 0. Its correct residual, 0.160, is also above MoLF's 0.149.
- **A common total nearly erases the ridge gap in raw r.** Public − same-section goes from −0.096 to −0.004. `D` (0.055 against 0.141) and residual (0.203 against 0.257) keep a gap.
- **`D` is not yield-invariant.** Public ridge `D` is 0.066 with its own total, 0.092 with a constant total and 0.041 with the same-section total.
- On P2, exchanging totals flips the pooled MoLF / ridge order on L, B-V and H, but not on B-HD.

## Binomial thinning, about 50% of molecules kept

P1, five seeds per field. `S` uses 50,000 tables per section here.

| Quantity, same-section ridge | Original | Uniform | Density up | Density down | Smooth field |
|---|---:|---:|---:|---:|---:|
| Raw r | 0.533 | 0.481 | 0.512 | 0.341 | 0.417 |
| Correct residual | 0.308 | 0.277 | 0.209 | 0.300 | 0.240 |
| D | 0.133 | 0.124 | 0.098 | 0.120 | 0.105 |
| CP100 r | 0.253 | 0.226 | 0.178 | 0.226 | 0.204 |
| S cal | 0.347 | 0.172 | 0.129 | 0.168 | 0.158 |
| S cal, per informative table | 0.443 | 0.259 | 0.245 | 0.242 | 0.255 |
| S cal / null variance | 0.121 | 0.128 | 0.134 | 0.104 | 0.126 |

- **`S` is not depth-invariant.** It about halves, a larger relative drop than raw r, `D` or CP r. The hoped-for pattern (stable allocation score, moving raw r) did not occur.
- Gain per unit null variance moves much less on P1 and H. It still moves on L (same-section ridge 0.009 → 0.013 under uniform thinning). It is a post-hoc normalisation, not a fix to adopt silently.
- Model orderings survive about as well for raw r as for `S`: 23–24 of 24 study-level pairs for r, 21–24 for calibrated `S`. All 3 pooled pairs hold for both.
- Raw r responds to the thinning pattern even with no gene information: H&E density goes from 0.355 to 0.556 (density up) or −0.020 (density down). Its `S` stays 0.

## Monte Carlo error

MC SE as a fraction of unit SE, calibrated, at 100,000 tables per section. The target is below 0.10.

| Quantity | P1 | L | B-V | B-HD | H |
|---|---:|---:|---:|---:|---:|
| MoLF (P1: 5-draw) | 0.06 | 0.14 | 0.14 | 0.29 | 1.41 |
| Same-section ridge | 0.02 | 0.12 | 0.09 | 0.10 | 0.22 |
| Ridge − MoLF | 0.02 | 0.15 | 0.10 | 0.09 | 0.21 |

P1 MoLF 5-draw − 1-draw is 0.24 (a difference of only 0.006). At 50,000 tables P1's single-model ratios are 0.03–0.08. If error falls as 1/√n, L's contrast needs about 240,000 tables, H's about 450,000 and the P1 draw contrast about 570,000. B-HD and H have 2 and 3 donors, so their unit SE is itself poorly known. A second independent table sample differs from the first by no more than about 2 standard errors of the difference.

## Checks

- 36 tests passed with 0 skips on the VM ([pytest.log](pytest.log)): brute force against the vectorised scorer, large counts, scale invariance, separable zero, Goodhart counterexample, spectral-gap inequality on 500 random graphs, linear-time `D` identity, count simulations, sampling.
- P1 published map scores reproduced to 2e-15. P2 A3 and A4 `D` reproduced from `score.json` to 1.1e-9.
- A4 − A3 on the exact common mask: L +0.030 (11/11 donors), B-V +0.042 (8/8), B-HD +0.076 (2/2), H +0.052 (3/3). Concatenating halves changes L to −0.004 (7/11).
- The 224 files in `density_decomp/` and `visium_prospective/` have the same SHA-256 as before the run.
- No sealed data: [inputs_manifest.txt](inputs_manifest.txt) lists every input. No Git commit. VM `morphot-alloc-cpu` and its disks are deleted.

## Choices made here, and limits

- Spot pairs stay within one spatial half, because the ridge halves are fitted separately. Pairs run from 0 to 2500 µm in four bands.
- The floor 1e-3 was fixed before scoring. P1 temperatures come from other studies; P2 temperatures come from all of P1, so MoLF's Visium temperature is borrowed from Xenium. Leave-one-donor-out temperatures give L MoLF 0.0026 and ridge 0.0041.
- Ridge z-scores were turned back into log1p with training means and standard deviations before conversion to rates.
- **`S` cannot separate biology from technical interaction.** In simulation, a predictor that learns a spatially varying gene-capture bias gains more than 0.05 nats. Registration and probe effects could do the same.
- Co-expressed gene pairs score lowest. MoLF's calibrated P1 gain on them is negative (−0.027).
- Not done: spatial aggregation of spots (Astra's remedy for mostly empty tables, and the obvious next step for Visium), depth-matched sensitivity, cross-programme "bridge" pairs, a correlated-programme simulation, and public ridge on P2.
