# Primary dataset decision · draft for December 23, 2026

Status: **coordinator recommendation, awaiting user decision.** Evidence is in
[REPORT.md](REPORT.md). No model results informed this choice.

## Recommendation

Adopt **path B, the GSE250346 reconstruction, as the primary source**, in two stages.
Keep **path A, CAMEO-Lung, as a cross-check and fallback**. Do not pursue path C unless B fails.

- **B1, now.** Use the 24 TMA1–4 samples with documented donor links: 19 donors, 7 IPF and
  6 control, plus 6 other ILD for descriptive use only. Fix the panel order as sorted Table 8
  names, checksum `ae3a7df6…f158` under the contract convention. Use the 336 genes shared
  with the atlas for atlas-assisted arms. Treat CCN2↔CTGF as a sensitivity analysis.
- **B2, conditional.** Add TMA5 and the inferred donor links only after a donor table
  is confirmed and the H&E origins pass the same registration criteria.

## Why

| Criterion | What decides it | Class |
|---|---|---|
| Feature identity | B has a documented name set and documented corrected labels. A's order is unresolved, and A may carry 35 pre-correction labels | documented / inferred |
| Patients | A's 19 patients are exactly B1's 19 donors. B can only add donors | measured |
| Alignment | B passed the preregistered test on 5 of 5 samples across TMA1–4, with grid peaks ≤ 2 µm per axis (≤ 2.83 µm radial) and exact replay on the one replayed sample. A cannot be checked without data | measured |
| Reproducibility | B uses public, ungated, checksummed inputs. A is gated and lacks an extraction record | measured / documented |
| Reference and independence | Equal: same panel, same donors, independence unknown | measured |
| Cost | A is cheaper if its order is verified. B costs 2–4 days and an encoder decision | inferred |

A and B share the same people. The choice is therefore about provenance and control, not
cohort size. B removes two failure modes that A cannot rule out today: unknown column order
and possible stale gene labels.

## What would change this

- **`record_check` on one CAMEO shard returns `verified`, with post-correction labels.**
  A becomes a fast equivalent for B1. Use it for early baselines if B is delayed.
- **Pilot registration fails on more than one TMA.** Fall back to A, pending its order.
- **The encoder cannot be settled by December 23.** Use A's precomputed UNI embeddings for
  paired-only baselines, but only once A's order is verified.
- **Neither A nor B is usable by December 27.** Open path C and report the January 20
  decision as at risk.

## Design consequences for EXPERIMENT.md

- With 7 IPF and 6 control documented donors, reserving 2 + 2 patients per group leaves 3
  balanced four-patient draws and no eight-patient arm. Choose one of these:
  - reserve 1 + 1 per group (60 draws, 5 eight-patient sets) and accept lower precision;
  - use B2 donors (126 draws);
  - replace fixed reservations with patient-level cross-validation.
- Report independence from GSE136831 as `unknown`. Do not use GSE135893.
- Run the shuffled-gene control over all 336 genes, and again with the 54 near-silent
  genes held fixed.
- Random atlas mixtures are 68–77% myeloid. Preregister the lineage-stratified variant
  as a sensitivity analysis.

## Smallest next experiment

`record_check` on one CAMEO-Lung shard that contains the already downloaded control
sample. It needs one user download and seconds of compute. A `verified` result settles A's
feature identity and its label version together. In parallel, and without user action
beyond the approved downloads, run the B1 build with placeholder features on all 24
documented samples. Use the same preregistered criteria. Fit no models.

## Addendum, December 18: provisional B1 build

Evidence is in [b1/REPORT.md](../b1/REPORT.md). It changes no recommendation above.

- B1 ran on all 24 documented samples. 23 pass every automated criterion. The exception is a panel
  failure with one fully QV-filtered gene, and the donor keeps a passing sample. Replay is exact.
- The "pilot registration fails on more than one TMA" trigger did not fire. TMA1 shows small
  consistent offsets, one at the 4 µm per-axis limit. Manual landmarks are needed before relying on TMA1.
- Decisions now needed: (1) primary dataset; (2) split scheme. Nested donor CV is proposed in
  [SPLITS.md](../b1/SPLITS.md) and gives up a sealed cohort. (3) Encoder: only Midnight-12k is
  usable without a new license, with input scale unverified. (4) Protocol v2 panel rule.
