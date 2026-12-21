# s07 I: alternative registration protocols

Date: 21 December 2026. Lead: scientific coordinator I. Base: 047831a.
Scope: compare seven alternatives to the strict 5 µm, 10-of-12 human gate. This file decides nothing. The executive owns decisions.

## Constraints and disclosure

- No real expression, model outcomes, payments, uploads, Git, gate changes or new annotations. I edited only this file and `alternatives/`.
- Every alternative here is post hoc to s06 (CONTRACT_S07). No rule here can qualify the data by retrospective fit.
- I saw the aggregate reduced-audit score in `design_check.json` before I wrote the ranking. It reads: 60 random items, 33 pass, 6 fail, 8 unusable, 13 unresolved. Reliability failed (2 of 4 repeats disagree; 21.7% unresolved). Verdict INCONCLUSIVE. I did not open item keys or per-sample answers.
- Geometry numbers are proxies. They are not TRE. They give no biological tolerance (CONTRACT_S07).

## Bottom line

1. No alternative can qualify the current data now. Each needs new, independent evidence.
2. The decisive unknown is one question. Are the s06 local displacement fields (2–10 µm in most B1 samples) real residuals of the source TPS warp, or estimator artifacts? Every ranking below changes with that answer.
3. Best next path: a prespecified uncertainty-sensitivity analysis, plus one small landmark study that answers point 2. The strict gate stays as the only label for a "registered" claim.
4. Restriction to passing samples and provenance-only are the weakest options. Restriction leaves one control donor. Provenance-only conflicts with both proxy and human evidence, and does not cover TMA5.
5. A resolution-aware gate is attractive but not ready. Its threshold choice alone moves eligible control donors from 2 to 6 (see "Threshold forking").

## Verified sources (checked by me today)

| Claim | Source | Check |
|---|---|---|
| Source H&E was the moving image, warped to Xenium DAPI with BigWarp, "approximately 200 landmarks per image pair", "thin plate spline". QC: "manually reviewed for potential visual artifacts". No error metric. | Vannan 2025 Nat Genet 57:647, Methods "Image registration" | Verbatim, Europe PMC full-text XML, PMC11906353 |
| GEO supplies "registered" H&E crops. No separate alignment file. | `s05/COORDINATOR_VERIFICATION.md:9`, `s05/TMA5.md:29` | Repo record. GEO page blocked by bot check today. That the crops are the TPS outputs is my inference; s07 B owns the trace. |
| Same-section inter-observer error 0.57 ± 0.36 µm; intra 0.53 ± 0.32 µm; re-stained median TRE 2.3 and 0.9 µm; consecutive 7.1 µm. | HyReCo, arXiv 2106.13150, Sec. 3.0.1 and abstract | Verbatim, arXiv HTML |
| HEST-1k uses VALIS for Xenium; reports no alignment error; says public "alignment quality can be low"; patches 112 µm (224 px at 20×). | arXiv 2406.16192, Sec. 3.4, 4, 5.1 | Verbatim, arXiv HTML |
| CellViT++ nuclei matched to Xenium cells in 2/3/5 µm tiers; median F1 0.748/0.841/0.887; 0.2125 µm/px. | Tsang 2026, arXiv 2611.13649, Sec. 4.1, App. A.4 | Sec. 4.1 verbatim. Tier table from a tool summary of A.4, not verbatim. |
| FRE is not TRE; similarity is not accuracy. | Fitzpatrick 1998; Rohlfing 2012 | s06 verification (abstracts). Not re-read today. |

Inference from Vannan: about 200 landmarks per image pair, spread over a TMA with many cores, gives few landmarks per core. A TPS warp between sparse landmarks can leave local residuals of several µm. This makes real B1 residuals plausible. It does not prove them.

## Ranking

Rank = credibility of the next step for this experiment, given current evidence.

| Rank | Alternative | Role it can play | Decisive reason |
|---|---|---|---|
| 1 | Uncertainty sensitivity | Primary analysis guard, prespecified before outcomes | Keeps all donors. No selection bias. Standard for measurement error. It cannot certify registration. |
| 2 | Re-registration with new checkpoints | Only route to a "registered" claim if residuals are real | Fixes the cause. Heavy. Needs raw or DAPI images and fresh human checkpoints. |
| 3 | Targeted expert adjudication | Required component for 13 unresolved items and 6 fails | Resolves conflicts. Cannot estimate rates (verification bias). "Exceptions" must not override the gate. |
| 4 | Strict 5 µm 10-of-12 | Claim label; keep unchanged | Prospective and frozen. Current reader failed reliability. As an eligibility rule it likely removes the control arm. |
| 5 | Resolution-aware automation | Reported covariate; future gate only after calibration | Matches the 54.4 µm unit. Inputs unvalidated (G1, G3, G4). Threshold choice drives eligibility. |
| 6 | Coarser resolution (108.8 µm) | Prespecified secondary analysis | Halves geometric exposure. HEST uses 112 µm patches. Changes the question and the row count. Hides error, does not remove it. |
| 7a | Provenance only | Disclosure, not a gate | Zero burden. Conflicts with proxy and human evidence. Does not apply to TMA5, whose origins we fitted. |
| 7b | Restriction to passing samples | None | 7 IPF and 1 control donor pass the local screen. Design infeasible. Result would describe IPF only. |

## Comparison

Scale: + favorable, 0 neutral or mixed, − unfavorable.

| Dimension | Strict | Provenance | Resolution-aware | Expert | Sensitivity | Re-register | Coarser / restrict |
|---|---|---|---|---|---|---|---|
| Evidence for it | 0: precision supports 5 µm as lenient (HyReCo) | −: 6 human fails of 60; proxies fail 20/24 B1 | 0: proxies only | +: resolves ambiguity | 0: no data yet | +: if residuals are real | 0 / − |
| Precedent | −: no published 10/12 rule | +: HEST and most H&E-ST studies accept given alignment | 0: Tsang tiers, ASHLAR/VALIS consistency maps | +: ANHIR, HyReCo multi-annotator | +: generic measurement-error practice | +: Vannan, VALIS, HEST | +: HEST 112 µm / − |
| Main objection | Unreachable with current reader | Fit is not accuracy | Unvalidated, post hoc threshold | Selective review | Cannot qualify data | Leakage to audit landmarks | Changes question / bias |
| Human burden | − 360 + second reader | + none | + none until calibration | 0: about 20–40 items | + none | − new checkpoints | + none |
| Computation | + small | + none | + small | + none | − K reruns after authorization | − moderate | 0 |
| Selection bias | −: exclusion follows failure | +: none | −: threshold sets donors | −: flag-driven | +: none | 0 | −: restriction biased |
| Leakage risk | + low | + low | 0: uses transcript nuclei | 0 | + low if frozen first | −: warp tuned to marks | + low |
| Reproducibility | −: reader-dependent | + fixed source | + code and hashes | 0 | + code | 0 | + |
| Donor eligibility (IPF/control) | − likely few controls | + 7/6 (B1), 11/8 with TMA5 | 7/2 to 7/6 by threshold | 0 | + all | 0 | 0 / − 7/1 |
| Experiment feasible | − | + | 0 | 0 | + | 0, delayed | 0 / − |
| Uncertainty quantified | 0: wide per-sample CI | −: none | 0: proxy | 0 | +: direct | + if TRE measured | − |

## Geometry-only burden (`alternatives/burden.json`)

`burden.py` reads the frozen s06 P2 vote vectors (100 µm windows). For a rigid local shift (dx, dy), the expected share of uniformly placed cells that change a square tile of side L is 1 − (1 − |dx|/L)(1 − |dy|/L). This repeats the s06 `coherence.py` formula and adds L = 108.8 and 217.6 µm.

- Floor: clean TMA5 samples give 0.017–0.042 at 54.4 µm. This is estimator noise, not a shift.
- B1 samples that fail the s06 screen: 0.048–0.154 at 54.4 µm; 0.024–0.078 at 108.8 µm; 0.012–0.040 at 217.6 µm.
- Censoring near 10 µm affects 5–7% of windows in B03, B05, B14, B15. True values there may be larger.

### Threshold forking

Primary IPF and control donors kept, by screen (19 candidates: 11 IPF, 8 control):

| Screen | IPF | Control |
|---|---:|---:|
| s06 local screen pass | 7 | 1 |
| mean reassignment at 54.4 µm ≤ 0.05 | 7 | 2 |
| mean reassignment at 54.4 µm ≤ 0.10 | 7 | 6 |
| mean reassignment at 108.8 µm ≤ 0.05 | 7 | 6 |

A small change in an unanchored threshold moves the control arm from infeasible to nearly complete. This is the clearest reason not to adopt a resolution-aware gate now.

Diagnosis: I-B found that sample burden barely differs by diagnosis (controls 33.1%, IPF 28.1% of windows above 5 µm; `design_check.json` donor means 0.31 vs 0.31 in the 13-donor set). The control failure pattern depends on the flag threshold. It is weak evidence of a diagnosis effect (I-B hypergeometric p ≈ 0.12).

## Competing interpretations

Two Claude Haiku 5.5 workers at medium effort argued opposite cases. Files: `alternatives/IA_relaxation_case.md`, `alternatives/IB_strict_case.md`.

- I-A (relax): the gate tests nuclei at 5 µm, but the target is a 54.4 µm tile. Nucleus matching sits near chance in failing samples (B05 70% vs 67% null). Prefers resolution-aware automation, calibrated by 72 two-reader placements on B04, B01 and B05.
- I-B (keep strict): relaxing now picks the rule from the failures it should test. Registration error need not be neutral for the contrast. Only the paired arm fits its basis to misaligned labels, and a smooth rank-16 basis may tolerate shifts differently. Prefers a signed amendment, 12 fresh landmarks per sample and a second reader.

Adjudication:

- Both agree that the gate scale and the model scale differ. Both agree that any change is post hoc now. I accept both points.
- I reject I-A's gate as a next step. Its threshold has no anchor, and the forking table shows the cost.
- I accept I-B's contrast concern as a testable hypothesis. It is the main reason to make sensitivity analysis primary rather than optional. I add one point: misregistration mostly breaks the X–Y link in the shared MLP. That attenuates both arms. The net sign on the difference is unknown.
- I-B's 360-item confirmation is the right standard for a "registered" claim. It is not the smallest step that resolves the decisive unknown.

## Smallest credible confirmation

Purpose: decide whether the s06 local fields are real. It does not qualify any sample.

Design (prospective; freeze before any placement):

1. Strata. High: 12 windows with P2 magnitude 7–9.5 µm (uncensored), at most 2 per sample, from 6 B1 samples that cover TMA1–4 and both diagnoses. Low: 6 windows with P2 ≤ 2 µm from B04, B18, B20 and TMA5. Draw windows with a published seed.
2. Images. Fresh crops at native 0.2125 µm/px with random crop offsets (no centre anchoring). Use Xenium DAPI if available; otherwise the s06 nuclear dot field. Hide stratum and P2 vectors from readers.
3. Readers. Two readers. At least one trained in microscopy. Each places 2 corresponding nucleus pairs per window. Total 18 × 2 × 2 = 72 placements. Add 2 planted 8–12 µm shifts per reader.
4. Reliability first. Inter-reader median difference ≤ 1.5 µm (about 2.5× HyReCo same-section). Both planted shifts detected. Otherwise INCONCLUSIVE.
5. Decision on the high stratum (reader-mean residual per window):
   - Field real: ≥ 9 of 12 windows above 5 µm, and direction within 45° of P2.
   - Field artifact: ≤ 3 of 12 above 5 µm.
   - Otherwise inconclusive.
   - Operating characteristics (binomial, independent windows): if 90% of high windows truly exceed 5 µm, P(≥ 9) = 0.974. If 80%, 0.795. If 10%, P(≥ 9) < 0.0001. Windows within a sample are correlated; the two-per-sample cap limits this.
6. Low stratum: ≥ 5 of 6 at ≤ 5 µm, or the readers or the method are suspect.

Consequences:

- Field real: provenance-only fails. Re-registration becomes required for any "registered" claim. The sensitivity analysis uses measured magnitudes. Coarser tiles become a strong secondary.
- Field artifact: P2 is retired as a burden measure. The strict gate becomes reachable with a reliable reader. Provenance becomes a credible disclosure. Adjudicate the 6 human fails directly.
- Cost: about 72 placements, under 2 reader-hours. No RNA. No model.

Sensitivity analysis to freeze now (run only after outcome authorization; coordinate with s07 F, which froze `GEOMETRIC_SENSITIVITY_PROTOCOL.md`):

- Re-cut tiles under rigid shifts of 0, 5 and 10 µm in 4 directions, and under the s06 P2 field.
- Report the atlas-minus-paired difference and its CI for each. No selection among them.
- Prespecify: the conclusion is "robust" only if the CI sign is unchanged under all perturbations.

## Not authorized by this file

Extraction, outcomes, new annotations, any gate change, any sample qualification. Targeted or expert answers never enter the 10-of-12 count.

## Gaps

- GEO page blocked (reCAPTCHA). Pre-warp status of the crops is inferred, not traced.
- Tsang tier table and HEST appendix read through tool summaries only.
- No P2 null exists (G3). The burden floor comes from clean TMA5 samples only.
- DAPI availability for B1 is unknown.
- No precedent found for a resolution-aware registration gate in H&E-to-ST prediction.

## Reproduce

    .\run.ps1 python -B -m phase2.s07.alternatives.burden
    .\run.ps1 python -B -m unittest phase2.s07.alternatives.test_burden

Inputs: frozen `local/phase2/s06/geometry/samples/*.tiles.npz` (12-character SHA-256 prefixes in `burden.json`), `s06/cohorts.json`, private B1 manifest and code map. Output holds codes and counts only, no donor IDs.
