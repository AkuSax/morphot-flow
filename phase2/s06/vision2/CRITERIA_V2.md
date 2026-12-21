# s06 vision v2 — frozen criteria (written before any v2 judgment exists)

Purpose: a small, independent replication of the v1 pilot with the v1 M defect corrected
(v1 M used the same offset in both panels, so the foreign transcript landmark lay on the H&E
landmark nucleus). v1 files and verdict are unchanged. No full-scale (288/360) review follows
from this run under any outcome.

## Design (build_v2.py, seed 20261221)

20 new B1 overlays: none of the 40 v1 sources, one per sample, only from samples whose
automated registration peak is (0, 0) µm. Each base yields 3 items, so there are 60 per reviewer:

| cond | n | construction | expected |
|---|---|---|---|
| S | 20 | same-frame control: one random offset (±5 µm/axis) shared by both panels | match |
| D3, D4 | 4+4 | signed axis displacement d = tx_offset − he_offset, |d| = 3 or 4 µm, signs ±x, ±y once each | match (≤ 5 µm rule) |
| D5 | 4 | |d| = 5 µm | boundary: reported, never scored |
| D6, D7 | 4+4 | |d| = 6 or 7 µm | no_match |
| M | 20 | H&E of the base and transcripts of another base (another sample, derangement), each panel with its own independent random offset | no_match |

"Accept" = correspondence == "match". "Reject" = "no_match". "Uncertain", a missing line or an
unparsable line = **abstain** (never counted as accept or reject). Each reviewer has its own
renders (file names, receipt tokens, order).

## Gate T — gross-mismatch triage (a reviewer passes T only if all hold)

| id | criterion | threshold |
|---|---|---|
| R1 | receipt token transcribed exactly | ≥ 59 / 60 |
| R2 | M accepted (false accept) | ≤ 2 / 20 |
| R3 | M explicitly rejected | ≥ 12 / 20 |
| R4 | S accepted | ≥ 14 / 20 |
| R5 | D6 + D7 accepted (false accept) | ≤ 1 / 8 |

## Gate A — absolute 5 µm calibration (only evaluated as passed if T passes)

| id | criterion | threshold |
|---|---|---|
| A1 | D3 + D4 accepted | ≥ 6 / 8 |
| A2 | accept(D3+D4) − accept(D6+D7) | ≥ 5 (counts out of 8) |

## Descriptive only (never gating, never changes T/A)

- Accept / reject / abstain counts per condition and per |d| ∈ {0 (S), 3, 4, 5, 6, 7}, with
  Wilson 95 % intervals.
- Differential: AUC S vs M and S vs D6+D7 on the score +confidence (match), −confidence
  (no_match), 0 (abstain); paired per base: S accepted and M not accepted; Spearman of the
  score against |d| over S ∪ D.
- Signed: on D items with both centres given, the estimated shift he_center − tx_center
  projected on the displaced axis; sign agreement with d and median |error|.
- M accept split by landmark separation (< 5 µm vs ≥ 5 µm), to show whether acceptance
  follows position only.
- Coordinates: on S items, median tx-centre error against the known landmark vs. the
  always-(10, 10) shortcut; "reliable" if ≤ 2.5 µm and below the shortcut.
- Inter-reviewer agreement (κ). Agreement is never evidence of correct alignment.

Baselines scored on the same items: always match + (10, 10); always no_match; always uncertain.

## Interpretation rule (frozen)

- T pass ⇒ at most "usable as a qualitative gross-mismatch triage flag, subject to separately
  authorised, decoy-monitored use". It never reduces the human audit and never enters human
  annotation files.
- A pass is required before any statement about the 5 µm tolerance. Without A, a reviewer's
  "match" on a real overlay is not evidence that the overlay is within 5 µm.
- Differential results (S vs M, S vs D, monotonic trend) are reported as within-base relative
  discrimination only; they do not license absolute claims.
