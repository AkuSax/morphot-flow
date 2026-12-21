# s07 E — MorphOT prediction geometry

Date 2026-12-21. Owner: s07 Workstream E. Status: **verified from production code and local run outputs**. No expression values, gene identities or outcomes were read.

Labels: **code** = read in the named file and line. **run** = measured from local run outputs. **analytic** = computed by [standards/geometry_budget.py](standards/geometry_budget.py) (tests in [standards/test_geometry_budget.py](standards/test_geometry_budget.py), 4 pass). **lit** = cited record in `standards/W*_citations.jsonl`. Machine-readable output: [standards/geometry_budget.json](standards/geometry_budget.json).

## 1. What the model sees and what it is trained to predict

| Quantity | Value | Source |
|---|---|---|
| Image pixel size | 0.2125 µm/px (registered H&E = Xenium morphology frame) | code `phase2/feasibility/reconstruction/__init__.py:31`; TIFF tags on all 24 B1 samples (`phase2/b1/REPORT.md:52`) |
| Tile | 256 × 256 px = **54.4 × 54.4 µm** (2,959 µm²) | code `single_sample.py:32` (`tile_px=256`), `extractor.py:31-34` |
| Stride | 256 px = tile width. **Non-overlapping** lattice anchored at H&E pixel (0, 0). | code `single_sample.py:182-188` (`full_tiles`) |
| Encoder input | 256 px tile resized bilinearly to 224 px (0.2429 µm/px). Same 54.4 µm field of view. | code `extractor.py:165-166`, `midnight_pilot.py:131` |
| Encoder | Midnight-12k (DINOv2 giant, patch 14 px). 16 × 16 tokens, each 3.4 µm. Embedding = [CLS, mean patch]. | code `midnight_pilot.py:68,124-131`; `DECISIONS_2026-12-20.md` Decision 4 |
| Available receptive field | Global attention can access the whole 54.4 µm tile. We did not measure the learned spatial weights. **No context outside the tile**: the 108.8 µm window in `benchmark_spec.py:62-65` is a benchmark spec, not the frozen pipeline. | code |
| Supervised region | **The same 54.4 µm square.** Transcripts are counted by their own (x, y) location, not by cell assignment. | code `__init__.py:203-223` (`aggregate_transcripts`), `single_sample.py:518-519` |
| Transcript filter | qv ≥ 20; control probes removed | code `single_sample.py:30, 252-270` |
| Boundary rule | Half-open: x0 ≤ x < x0 + 54.4 µm. A point on a shared edge goes to the right or lower tile. Each transcript lands in at most one tile. | code `__init__.py:32-33, 166-180` |
| Tile eligibility | Full tiles only (partial tiles at the image edge are dropped). Keep a tile when ≥ 50% of its pixels are tissue (summed RGB optical density > 0.15, near-black padding excluded). No buffer from the tissue edge. | code `single_sample.py:37-41, 170-174, 510-513` |
| Coordinate map | µm = px × 0.2125 + origin. Origin is (0, 0) for TMA1–4. For TMA5 it is the per-sample recovered origin (e.g. thousands of µm; integer pixel multiples). No warp is applied: the authors' registered image is used as is. | code `__init__.py:113-117`; run `local/phase2/s06/geometry/samples/*.json` (`transform.applied_unchanged: true`) |
| Training target | Tile counts → normalised to 10,000 → log1p → rank-16 PCA basis; atlas arm adds 100-cell pseudo-bulk mixtures. | `phase2/EXPERIMENT.md:30-45` |

So **image input and supervision cover the same physical square.** Even perfect registration leaves an edge effect. A nucleus or cell body that crosses the tile edge is cut in the image, and its transcripts are split between tiles by location. With registration perfect, this edge splitting already applies to every tile.

## 2. Tissue, nuclei and density (this cohort)

| Quantity | Value | Source |
|---|---|---|
| Kept tiles | 56,707 in the 24-sample B1 build; 28,517 in IPF and control samples | `phase2/b1/REPORT.md:85` |
| Tissue fraction of kept tiles (15 local samples, 30,565 kept tiles) | median 0.88; p5 0.56; 8.7% of kept tiles lie between 0.5 and 0.6. Tiles that miss the cut (0.4–0.5) number 7.9% of the kept count. | run, analytic json `tissue_fraction` |
| Transcripts falling in kept tiles | median 85% per sample (range 17–98%) | run `local/phase2/b1-s01/run1/*/result.json` |
| Nuclei per mm², H&E detector (s06) | TMA1–4 median 8,100 (7,550–8,990); TMA5 median 8,250 (6,510–8,440) | run, s06 detector (method-dependent) |
| Nuclei per mm², Xenium nuclear-transcript detector (s06) | TMA1–4 median 6,780 (4,550–11,360); TMA5 median 3,600 (1,870–5,850) | run (TMA5 lower: likely chemistry/detector, not biology — unverified) |
| Nuclei per tile | ≈ 24 (H&E) or ≈ 13–34 (Xenium-derived) | analytic from the above |
| Mean nearest-nucleus distance (Poisson estimate) | ≈ 5.5 µm; mean spacing 1/√ρ ≈ 11 µm | analytic |
| Nuclear / cell size, lung | see [REGISTRATION_STANDARDS.md](REGISTRATION_STANDARDS.md) §3 (W3 records) | lit |

The two detectors disagree, so the density is a range, not a point value. Both put about **15–35 nuclei in a tile**. This agrees with the s03 atlas note (`phase2/s03/reports/atlas-s03/SUMMARY.md:6`, "~15–45 cells").

## 3. How displacement changes each prediction unit (analytic)

A rigid shift of *s* µm moves a unit's footprint. The fraction of the unit's area that stays the same is the geometric overlap. For uniformly spread material (pixels, transcripts, nuclei), it is also the expected fraction of content that stays in the unit. Tile values are averaged over random shift directions. Axial and diagonal values bracket them.

| Unit | Size (µm) | 2 µm | 5 µm | 10 µm | 20 µm | Shift for 90% retained | for 80% |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nucleus (disk) | 7 | 0.64 | 0.18 | 0 | 0 | 0.55 µm | 1.1 µm |
| Cell (disk) | 15 | 0.83 | 0.58 | 0.22 | 0 | 1.2 µm | 2.4 µm |
| Visium spot (disk) | 55 | 0.95 | 0.88 | 0.77 | 0.55 | 4.3 µm | 8.7 µm |
| **MorphOT tile (square)** | **54.4** | **0.95** | **0.89** | **0.78** | **0.57** | **4.4 µm** | **8.9 µm** |
| Neighbourhood (disk) | 100 | 0.97 | 0.94 | 0.87 | 0.75 | 7.9 µm | 15.8 µm |
| Neighbourhood (disk) | 200 | 0.99 | 0.97 | 0.94 | 0.87 | 15.7 µm | 31.5 µm |
| Whole slide / core | ≥ 1,000 | ≈ 1 | ≈ 1 | ≈ 1 | 0.97+ | ≥ 80 µm | — |

Tile, 5 µm: axial 0.908, diagonal 0.874, direction-averaged 0.886.

Rule of thumb: to keep 90% overlap, the shift must stay below **≈ 8% of the unit's diameter**.

- **Rotation** by θ about a point at distance *r* displaces by ≈ *r*θ: 0.1° at 3 mm is 5.2 µm. Inside one tile, the extra shear from 0.1° is under 0.1 µm.
- **Scale error** ε displaces by ε*r*: 0.1% at 3 mm is 3 µm.

So global rotation and scale act on a tile as a local translation.

### What this means
1. **A 5 µm criterion is a nucleus-identity test, not a tile-level error budget.** At 5 µm, a 7 µm nucleus keeps only 18% overlap; a 54.4 µm tile keeps 89%. The 5 µm threshold is about half the mean nucleus spacing (≈ 11 µm). That is the distance at which one can still tell which nucleus a landmark belongs to.
2. **The tile's 90% budget (≈ 4.4 µm) is numerically close to 5 µm.** This is a coincidence of scale, not the stated provenance (§5). It also depends on choosing 90%, which no source fixes (REGISTRATION_STANDARDS §4).
3. **Edge effects already exist with perfect registration.** With 7 µm nuclei, 1 − (1 − 7/54.4)² ≈ **24% of nuclei in a tile cross its edge**. A 5 µm shift moves ≈ 11% of content. That is about 2–3 nuclei of ~24 leaving and the same number entering.
4. **Overlap is not expression similarity.** Neighbouring tissue is spatially autocorrelated. Expression change under a shift is therefore likely smaller than 1 − overlap. That is an assumption to test in Workstream F with pooled coordinates only. It must not be assumed here.
5. **Tissue-edge tiles are the sensitive set.** 8.7% of kept tiles sit within 0.1 of the 50% cut. A shift can flip their eligibility. Workstream F should report this per sample.

## 4. Comparison across prediction tasks

| Task | Unit | Registration need (90% overlap) | Is a 5 µm gate adequate? |
|---|---|---|---|
| 1. Single nucleus | ~5–10 µm | < ~1 µm | **No — too loose** (18% overlap at 5 µm) |
| 2. Single cell | ~10–20 µm | ~1–1.5 µm | **No — too loose** |
| 3. Neighbourhood composition | 50–200 µm | 4–16 µm | Adequate to generous |
| 4. Visium spot | 55 µm spot, 100 µm pitch | ~4.3 µm | About matched |
| 5. **MorphOT tile** | **54.4 µm square** | **~4.4 µm (90%) / ~8.9 µm (80%)** | **About matched as an error budget, but it is defined on the wrong quantity** (see below) |
| 6. Whole slide | mm | tens of µm | Far too strict |

"Wrong quantity": the gate checks 10 of 12 human-placed nucleus pairs. The tile depends on the mean local displacement over 54.4 µm. Twelve points per sample cannot estimate a spatially varying field. And s06 showed that nearest-neighbour nucleus matches within 10 µm pass 5 µm **53–73% of the time even after a deliberate 30 µm shift** (`local/phase2/s06/geometry/summary.md`, "Null ≤5" column; private). Under the binomial model, a sample whose landmarks each pass with p = 0.7 meets ≥ 10/12 with probability 0.25 (json `landmark_rule`). Human correspondence is chosen by eye and is not nearest-neighbour matching, but the gate itself does not control for this.

## 5. Provenance of "5 µm" and "10 of 12"

| Date / commit | Where | What it says | Justification given |
|---|---|---|---|
| 2026-12-18 `ec5bcec` | `phase2/feasibility/reconstruction/REPORT.md:103` | "≥ 10 manual nucleus landmarks pass `check_alignment` at a 5 µm tolerance" as a cross-check beside a ±4 µm correlation peak | **None.** No citation. The only related test is "a 12 µm misregistration fails at 5 µm" (`:142`). The brief (`feasibility/briefs/reconstruction.md:38-47`) asked only for a tolerance argument, with no value. |
| 2026-12-18 `e0b91f1` | `single_sample.py:33` `landmark_tol_um=5.0, landmark_min=10` | Encoded. The s02 reconstruction report (`feasibility/reconstruction/REPORT.md`, same commit) notes the wording is ambiguous: "≥ 10 points all within tol" (what `check_alignment` implements: `passed = all ≤ tol`) vs "≥ 10 points within tol" | None |
| 2026-12-18 `8a93d0c` | `phase2/b1/overlays.py:3,139` `--per-sample 12` default; docstring "tolerance stays 5 µm with at least 10 landmarks" | **12 first appears as a CLI default.** Candidates are automated isolated nuclei (≥ 20 nuclear transcripts, ≥ 15 µm separation, ≥ 20 µm from the edge, up to 60; `single_sample.py:442`), shown in a 30 µm window. Selection therefore favours sparse, unambiguous nuclei | None (12 = 10 required + 2 spare, inferred) |
| 2026-12-18 `3bfc975`, `5439ba6` | validity contract and decision | "Preserve the requirement of at least 10 landmarks within 5 µm" | Carried forward |
| 2026-12-20 s06 | `phase2/s06/LITERATURE_REVIEW.md` §1 item 6 | "Our 5 µm and ≥10/12 criteria are design choices" | Explicitly none found |
| 2026-12-20 `6bef603` | `production/s05/tma5_extension.py:37` `LANDMARKS_PER_SAMPLE = 12` | Hard-coded for TMA5 | Inherited |

**Conclusion (provenance):** both numbers were set by the coordinator on 2026-12-18 as a sanity cross-check, before the prediction geometry was fixed. No literature or task analysis supported them. They were later promoted to a release gate without re-derivation. Separately, "10 of 12" replaced the original "all ≥ 10 within tolerance" reading. Phase 1 "10 of 12 patients" (`docs/DECISIONS.md` D032) is an unrelated coincidence.

## 6. Reproduce

```
%USERPROFILE%\anaconda3\envs\cpgpt\python.exe -B -m unittest phase2.s07.standards.test_geometry_budget
%USERPROFILE%\anaconda3\envs\cpgpt\python.exe -B -m phase2.s07.standards.geometry_budget
```
Density and tissue-fraction sections need the private `local/` outputs. Without them, those keys are `null`.
