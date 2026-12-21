# s07 E — Registration standards and appropriate spatial resolution

Date 2026-12-21. Owner: s07 Workstream E. Companion: [PREDICTION_GEOMETRY.md](PREDICTION_GEOMETRY.md).
No expression values, gene identities, outcomes or new annotation were used.

**Evidence files.** All in `standards/`:
- `citations.jsonl` — 69 records: 56 verified in full text or official docs, 8 abstract only, 5 metadata only. Each record has a `coordinator_check` field.
- `search_log.jsonl` — 84 searches.
- `locations.json` — code and commit locations.
- Worker notes `W1_notes.md` (registration accuracy), `W2_notes.md` (measurement resolution), `W3_notes.md` (lung morphometry).
- Rebuild with `python -I -m phase2.s07.standards.build_index`.

**Labels.**
- **[C]** the coordinator re-read the primary text.
- **[W]** worker-verified in full text, not re-read by the coordinator.
- **[A]** abstract only.
- **[R]** repository evidence.
- **[An]** analytic (`geometry_budget.py`).

## 0. Bottom line

1. **No published sample-level registration pass threshold was found.** That covers histology registration in general and H&E-to-Xenium specifically. Benchmarks report error distributions:
   - ANHIR reports relative TRE and a *relative* robustness score (W1-01, W1-02 [W]).
   - ACROBAT reports the 90th-percentile TRE in µm and drops individual landmarks whose annotators disagree by more than 115 µm (W1-10 [W; full text not reachable by the coordinator]).
   - Both are landmark-level rules, not accept/reject rules for a sample.
2. **The 5 µm / 10-of-12 rule has no external provenance.** It was written on 2026-12-18 as a sanity cross-check, with no citation, and later promoted to a release gate. See PREDICTION_GEOMETRY §5 [R].
3. **A same-section benchmark attained median errors below 5 µm.** Our H&E was stained on the same section after the Xenium run (W3-05 [W], [R] E4). The nearest benchmark analogue is restained same-section registration: median TRE 0.9–2.2 µm after deformable registration, 1.7 µm affine. Landmark placement error on the same section is 0.57 ± 0.36 µm (W1-06–08 [C]). These numbers describe a different preparation. They do not bound the tails of the lung data.
4. **For the MorphOT task, the relevant quantity is the change in membership of each 54.4 µm tile.** Averaging uniformly over directions gives about 90% area at 4.4 µm and 80% at 8.9 µm [An]. A 7 µm nucleus keeps only 18% overlap at 5 µm [An].
   - 5 µm is therefore **too loose** for nucleus- or cell-level prediction.
   - It is of the **right order** for a 54.4 µm tile or a Visium spot.
   - It is **far too strict** for whole-slide or neighbourhood (≥ 100 µm) tasks.
5. **Overlap is not biological equivalence.** No published study was found that propagates registration error into spot-, patch- or cell-level expression prediction (W1 Q5, W2 Q5: searched, not found). That link must be measured; Workstream F does this geometrically with pooled coordinates.

## 1. What accuracy is achievable, and how precisely can it be measured?

| Setting | Error | Source |
|---|---|---|
| Landmark placement, same section, inter-observer | 0.57 ± 0.36 µm (intra-observer 0.53 ± 0.32) | Lotz et al. 2023 J Med Imaging 10:067501, §4 (W1-06) [C] |
| Landmark placement, consecutive sections, inter-observer | 1.1 ± 0.6 µm | same (W1-06) [C] |
| ANHIR annotator disagreement | 0.05% of image diagonal | Borovec et al. 2020 IEEE TMI, Landmarks (W1-03) [W] |
| ACROBAT annotator disagreement (consecutive WSIs, IHC to H&E) | median 90th-percentile 67.0 µm; landmarks > 115 µm excluded | Weitz et al. 2023 arXiv 2305.18033 (W1-10, W1-11) [W] |
| **Restained (same section), deformable** | **median 0.9 and 2.2 µm** (HyReCo subsets B and A) | Lotz 2023 abstract, §4.1.2, §4.2.2 (W1-07) [C] |
| Restained, affine only | 1.7 µm | Lotz 2023 §4.2.1, Table 3 (W1-08) [C] |
| Consecutive sections, deformable | 6.5 µm (HyReCo), 24.1 µm (ANHIR) | Lotz 2023 abstract (W1-07) [C] |
| Consecutive sections, affine to deformable | 20.2 → 5.3 µm | Lotz 2023 Table 3 (W1-08) [C] |
| Best ANHIR methods (mixed tissues, consecutive) | mean rTRE 0.44% of diagonal | Borovec 2020 abstract (W1-04) [W] |
| VALIS on multiplex cyclic imaging (same section) | maximum estimated ≈ 6 µm | Gatenbee et al. 2023 Nat Commun (W1-14) [W] |
| H&E to Xenium (Vannan 2025, our source) | BigWarp thin-plate spline, ≈ 200 landmarks per pair; **no µm error reported** | W1-18 [R, s06 verified] |
| H&E to Visium (COAST 2026) | pixels only, no µm conversion | W1-19 [W] |

Interpretation:
- Same-section registration is roughly an order of magnitude more accurate than serial-section registration. Deformation between physical sections, not the algorithm, drives the gap (Lotz 2023 §4.2.1 [C]).
- MorphOT's pairing is same-section, but Xenium processing (permeabilisation, probe cycles) precedes H&E staining. Deformation between the DAPI image and the H&E is plausible and has not been quantified in the literature.
- Our s06 automated proxies are not ground truth (`phase2/s06/AUTOMATED_VERIFICATION.md`). They estimate median local tile displacement of 3.0 µm for TMA1–4 (range across samples 0.9–6.9; tile p95 up to 10.9) and 0.7 µm for TMA5 (0.6–1.8) [R, private `local/phase2/s06/geometry`].
  - The TMA5 values match the restained literature.
  - The TMA1–4 values are above it.
  - Whether that excess is real deformation or estimator noise is unresolved; split-half disagreement has a median of 0.8 µm.

**Methodological constraints.**
- Fiducial fit error does not measure target accuracy (Fitzpatrick; W1-17 [W]).
- Image similarity and tissue overlap "do not provide valid evidence for accurate registrations" (Rohlfing 2012, W1-16 [W]).
- So correlation peaks and overlays cannot certify accuracy. Independent targets are required.
- Kartasalo 2018 uses pairwise TRE as "a direct measure of registration accuracy" (W1-15 [W]).

## 2. Is there a published acceptance threshold?

None was found for a sample. Searches: Europe PMC, OpenAlex (346 hits screened by title), PubMed, arXiv; queries in `search_log.jsonl`.

Nearest analogues:
- ANHIR "robustness": share of landmarks whose error falls below the *initial* error. Relative, not absolute (W1-02 [W]).
- ACROBAT: landmark exclusion at 115 µm annotator disagreement, based on annotator agreement and not on any task (W1-10 [W]).
- HEST-1k flags that "alignment quality can be low" in some public data and does not drop on a numeric threshold (W2-19 [W]).
- Xenium Explorer: alignment needs at least three keypoints. That is a fitting minimum, not a QC threshold (W2-22 [W]).
- Tsang et al. 2026 (arXiv 2611.13649) matched H&E nuclei to Xenium cells in 2, 3 and 5 µm tiers. These are matching radii, not registration gates (s06 LITERATURE_REVIEW §1 item 3 [R]; not re-read here).

Unread lead: an ISBI 2026 paper on unsupervised registration-QC for multi-stain WSI pairs (doi 10.1109/isbi61048.2026.11515726). Not verified.

**Conclusion.** Any threshold MorphOT adopts is a design choice. It must be justified from (a) measurement precision and (b) the prediction unit's error budget, not by citing precedent.

## 3. Dimensions that set the scale

| Quantity | Value | Source |
|---|---|---|
| Section thickness (Vannan 2025 Xenium) | 5 µm FFPE | W3-05 [W]; 10x CG000578 p.25 recommends 5 µm (W3-13 [W]) |
| Nuclear diameter, 5 main lung parenchymal cell types | 7.54–8.77 µm (mean) | Crapo et al. 1982 Am Rev Respir Dis (W3-01) [A] |
| Cell-size spread across lung cell types | up to 6-fold | Stone et al. 1992 (W3-04) [A] |
| Processing shrinkage, lung | linear ratio 0.6–0.7 after histological processing; 24–36% (secondary) | W3-09 [A], W3-10 [W]; unreconciled |
| Nuclei per mm², this cohort | ≈ 8,100 (H&E detector); 4,500–11,400 (Xenium-derived, TMA1–4) | PREDICTION_GEOMETRY §2 [R] |
| Mean nearest-nucleus distance | ≈ 5.5 µm (Poisson estimate); mean spacing ≈ 11 µm | [An] |
| Xenium pixel | 0.2125 µm/px | W2-05 [W]; [R] TIFF tags |
| Xenium cell boundary | nucleus expanded up to 15 µm (XOA 1.x); 5 µm in later versions (snippet only) | W2-06 [W], W2-08 [W], W2-07 [metadata] |

No published nuclei-per-mm² value for lung sections was found (W3 gap). The 5 µm section thickness and the 5 µm tolerance are numerically equal, but nothing links them (PREDICTION_GEOMETRY §5).

Implication:
- A 5 µm tolerance is about one nuclear radius to diameter (≈ 4–9 µm), and about half the mean spacing between nuclei.
- It therefore tests whether the *same nucleus* is identified in both images. It is an identity criterion.
- s06 showed that this is not a specific test under automatic nearest-neighbour matching: 53–73% of pairs pass 5 µm even after a deliberate 30 µm shift ([R] private s06 summary, "Null ≤5").

## 4. How molecular measurements are aggregated (prediction units in the literature)

| Unit | Physical size | Source |
|---|---|---|
| Visium spot | 55 µm diameter, 100 µm pitch, ≈ 5,000 spots per 6.5 × 6.5 mm area | 10x/Illumina tech note p.3 (W2-01, W2-02) [W] |
| Visium HD bins | 2, 8 (16) µm | W2-04 [W] (16 µm not verified) |
| HEST-Benchmark image patch | 224 px at 20× = **112 × 112 µm** "around each spot" | Jaume et al. 2024 arXiv 2406.16192 §3.2, §5.1 (W2-15) [C] |
| HEST Xenium supervision | transcripts pooled into **55 × 55 µm** "pseudo-Visium" patches without spacing | same §3.2 (W2-18) [C] |
| Spot-centred patch (BLEEP-type) | 224 px ≈ 55 µm | arXiv 2306.01859 (W2-20) [W] |
| iStar super-resolution | 16 px = 8 µm superpixels; supervision only inside 55 µm spot masks | Zhang et al. 2024 Nat Biotechnol, Methods (W2-11–W2-13) [W] |
| **MorphOT** | **54.4 µm image tile = 54.4 µm supervision square**, non-overlapping | PREDICTION_GEOMETRY §1 [R] |

Points:
- MorphOT's supervision unit has the same physical scale as the HEST Xenium pseudo-spot (55 µm) and the Visium spot (55 µm).
- HEST gives the model a larger image context (112 µm) than the supervised region (55 µm). MorphOT does not: image and target are the same square.
- In MorphOT, displacement therefore moves image and target windows relative to each other with no surrounding margin.
- iStar reports that it "can bypass the image registration step" when histology and spots come from the same slide (W2-14 [W]). That is its design claim, not a validation.
- No primary study was found that measures prediction degradation under controlled µm-scale misalignment (W2 Q5), or spill-over across spot borders (W2 Q4).

## 5. Error budget by task

From PREDICTION_GEOMETRY §3–4 [An]. "Budget" means the rigid shift at which a stated share of the unit's area stays unchanged. The 90% and 80% levels are illustrative. No source fixes them.

| Task | Unit | 90% budget | 80% budget | Literature registration practice | 5 µm gate is… |
|---|---|---:|---:|---|---|
| Nucleus | 7–9 µm | 0.6 µm | 1.1 µm | dense matching at 2–5 µm radii (Tsang 2026 [R]) | too loose |
| Cell | 10–20 µm (Xenium expansion up to 15 µm) | 1.2 µm | 2.4 µm | same-section restaining needed (0.9–2.2 µm) | too loose |
| Neighbourhood | 100–200 µm | 8–16 µm | 16–32 µm | serial-section accuracy adequate | strict |
| Visium spot | 55 µm | 4.3 µm | 8.7 µm | Space Ranger fiducial alignment; no µm QC found | about matched |
| **MorphOT tile** | **54.4 µm** | **4.4 µm** | **8.9 µm** | HEST uses additional VALIS registration for Xenium (see executive_sources.tsv) | **about matched in magnitude; wrong statistic** |
| Whole slide | mm | > 80 µm | — | — | far too strict |

"Wrong statistic":
- The tile depends on the **displacement at and across the tile boundaries**, everywhere a tile is used. The gate checks **12 points per sample**.
- Under a binomial model, the 10-of-12 rule passes a sample whose landmarks each pass with probability 0.9 only 89% of the time. It passes one with p = 0.7 25% of the time (`geometry_budget.json` `landmark_rule` [An]).
- Twelve points cannot map a spatially varying field. The original authors used about 200 to *fit* the warp (W1-18).

## 6. Assessment of the existing criteria (for Workstreams I and J)

| Criterion | Scientific basis found | Verdict on necessity for the MorphOT tile task |
|---|---|---|
| Nucleus correspondence within 5 µm | None external. It is consistent with nucleus size (§3) and close to the tile's 90% budget (§5), but that agreement was not the stated rationale. | **Not necessary as a per-landmark identity gate.** A displacement budget of similar magnitude, expressed on local support loss, is the task-relevant quantity. |
| ≥ 10 of 12 landmarks per sample | None. "12" is a CLI default (`b1/overlays.py:139`). "10" replaced the original "all ≥ 10 within tol" reading. | **Not justified.** Low statistical power, sampling biased to isolated nuclei, no spatial coverage. |
| Measurement by a non-expert reviewer | Expert same-section precision is 0.57 µm (W1-06 [C]). Non-expert precision is unknown; 2 of 4 repeats were discordant in the s06 audit ([R]). | Measurement reliability, not the threshold, limited the audit. |

**Defensible alternatives** (proposals only; values must be frozen before any new analysis, per s07 §17):
1. **Resolution-aware budget.** Express tolerance as a fraction of the supervised unit. Averaging over uniform directions gives about 90% overlap at 8% of the side and 80% at 16%. These are not worst-direction bounds. For 54.4 µm this gives ≈ 4.4 / 8.9 µm. Apply it to a local displacement summary (e.g. sample-level p90 of tile displacement, as ACROBAT uses the 90th-percentile TRE) rather than to single landmarks.
2. **Sensitivity analysis instead of a gate.** Re-tile under prespecified shifts (Workstream F), and report how much of the content in each tile is retained.
3. **Gross-error screen.** Keep a coarse rule (e.g. a correlation peak within ±4 µm, as in the original reconstruction protocol, plus overlays). It catches release, origin and scale errors (as found for TMA5 origins), which the literature does not cover.

Caveat on all three: s06 results are already known, so any new threshold is **post hoc** with respect to them. It needs independent justification (above) and should be reported next to the original rule.

## 7. Residual uncertainty and access limits

- Coordinator could not open the full text of:
  - ACROBAT (W1-10, W1-11);
  - Janesick 2023 on nature.com (worker read the PMC copy);
  - Crapo, Stone and Lum (abstract only);
  - ST-Net, behind a publisher login (patch geometry not established).
- 10x support pages returned HTTP 429. The XOA nucleus-expansion version history (15 → 5 µm) is from a snippet only.
- Not found:
  - human nuclear sizes per lung cell type from tissue sections;
  - nuclei per mm² in normal or IPF lung;
  - Xenium transcript localisation precision;
  - any downstream registration-error propagation study.
- Lung shrinkage values conflict (24–36% vs a 0.6–0.7 linear ratio) and are unreconciled.
- No geometric statement here establishes expression similarity or prediction performance.
