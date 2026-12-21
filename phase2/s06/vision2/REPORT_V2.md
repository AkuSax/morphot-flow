# s06 vision v2: corrected, independent replication of the AI-overlay pilot

Category: AI-assisted visual assessment. This is not human validation. v1 files and v1 verdict
are unchanged. No full-scale review was run, and none follows from this result.

## Executive interpretation after independent review

The frozen gates failed. Absolute accuracy remains inconclusive. Unchanged source pairs lack verified correspondence. A known displacement adds to an unknown residual vector. Some rejections can identify real errors. Three shared rejections also show large dominant-blob distances. That test often selects different nuclei. We cannot relabel pairs with its output. Use these conflicts only for targeted review. Keep all original counts. No model qualifies for a registration decision.

## What changed from v1

- **Mismatch items:** M items now take transcripts from another sample with an
  **independently drawn offset** per panel. The instructions say "match" needs the same cells
  (shape and arrangement), not only a nucleus within 5 µm.
- **Base overlays:** 20 new B1 overlays, none of the 40 v1 sources, one per sample. Three
  samples whose automated registration peak was not (0, 0) were excluded before the build.
- **Items:** 60 per reviewer:

| Condition | n | Construction |
|---|---|---|
| S | 20 | same-frame control |
| D | 20 | signed axis shifts of 3, 4, 5, 6 and 7 µm × (±x, ±y) |
| M | 20 | transcripts from another sample, independent offset |

- **Gates:** frozen in `CRITERIA_V2.md` before any judgment.
- **Freeze record:** hashes, seed 20261221, private-key sha256 `c721a40e…`, the packet
  manifests and both reviewer settings are in `machine_judgments/v2/FREEZE.json`.
- **Exact prompts:** `machine_judgments/v2/<rev>/task_prompt.txt`.

## Reviewers

Both reviewers were fresh T3 delegate sessions, blinded, each with its own renders, file names
and order.

| reviewer | settings | lines | receipt tokens exact | raw sha256 |
|---|---|---|---|---|
| haiku-5-5 | claude-haiku-5-5, effort medium | 60 | **60/60** | 456281a1… |
| gpt-6-luna | gpt-6-luna, reasoningEffort high | 60 | **60/60** | 02d54727… |

## Explicit counts: accept / reject / abstain

| | S (0) | D3 | D4 | D5* | D6 | D7 | M |
|---|---|---|---|---|---|---|---|
| expected | match | match | match | boundary | no | no | no |
| haiku-5-5 | 10/3/7 | 1/0/3 | 0/1/3 | 2/1/1 | 2/2/0 | 1/1/2 | 2/7/11 |
| gpt-6-luna | 9/8/3 | 1/3/0 | 1/2/1 | 2/1/1 | 1/2/1 | 0/4/0 | 2/16/2 |

\*D5 is reported only.

## Frozen gates

| | R1 receipt | R2 M acc ≤2 | R3 M rej ≥12 | R4 S acc ≥14 | R5 D6+7 acc ≤1 | **T** | **A** |
|---|---|---|---|---|---|---|---|
| haiku-5-5 | ✓ 60 | ✓ 2 | ✗ 7 | ✗ 10 | ✗ 3 | **FAIL** | FAIL (D3+4 acc 1/8) |
| gpt-6-luna | ✓ 60 | ✓ 2 | ✓ 16 | ✗ 9 | ✓ 1 | **FAIL** | FAIL (D3+4 acc 2/8) |
| always match | ✓ | ✗ | ✗ | ✓ | ✗ | FAIL | FAIL |
| always no_match / uncertain | ✓ | ✓ | ✓ / ✗ | ✗ | ✓ | FAIL | FAIL |

**Verdict is inconclusive because the original pairs have no verified positive labels. Neither reviewer met all operational criteria. Neither is cleared as a gross-mismatch triage flag, and
neither is cleared for the 5 µm absolute calibration (gate A).** The conclusion from v1
stands: AI visual review is a NO-GO as registration evidence.

## Differential results (descriptive, within-base)

| | haiku | luna |
|---|---|---|
| AUC S vs M | 0.72 | 0.72 |
| AUC S vs D6+7 | 0.59 | 0.73 |
| Spearman score vs \|d\| | −0.18 (p 0.28) | −0.30 (p 0.07) |
| S accepted while M not, same base | 9/20 | 8/20 |

- **Signed shifts:** the direction of the estimated shift was correct on 14/15 D items for
  haiku and 16/20 for luna. The median magnitude error was 1.5 and 3.3 µm.
- **Coordinates:** on S items the cluster-centre error was 0.56 and 0.94 µm, against 3.3 and
  3.6 µm for the centre shortcut. Coordinates count as "reliable", so the models do not use
  the centre.
- **M versus landmark distance:** haiku's 2 accepted M items both had the foreign landmark
  within 5 µm (2/5 near, 0/15 far), which is consistent with judging position alone. Luna's 2
  were far items (0/5 near, 2/15 far).
- **Agreement:** the two reviewers agreed on 26/60 items (κ 0.20). They accepted none of the
  same M items.

## Differential vs absolute: what this supports

- **Supported:**
  - Both models really viewed the images (120/120 receipt tokens).
  - Both localise transcript clusters well.
  - Both separate same-frame pairs from mismatch better than chance (AUC about 0.72).
  - Luna mostly rejects explicit mismatch (16/20) and 6–7 µm shifts (1/8 accepted).
- **Not supported:**
  - Any absolute use. Acceptance of S, the genuine positives, is only 45–50 %. Wilson 95 % CIs:
    haiku 0.30–0.70, luna 0.26–0.66.
  - There is no monotonic fall in acceptance from 3–4 µm to 6–7 µm. Haiku accepted more at
    6–7 µm (3/8) than at 3–4 µm (1/8).
  - Neither model distinguishes 3–4 µm from 6–7 µm, so neither can apply a 5 µm tolerance.
  - A "match" from either model on a real overlay is not evidence that it is within 5 µm.
- **The weak differential signal** is the gap between conditions within the same base. It does
  not transfer to single-overlay decisions.

## Caveats

- **S ground truth is assumed, not known.** S is "genuine" only as far as the automated
  registration is right. The per-sample nearest-nucleus surrogate has a median of 1.3–3.7 µm.
  Both reviewers independently gave an explicit no_match on S items V15, V18 and V48 and
  estimated 6–8 µm separations there; V06 and V27 were similar. These could be real local
  misregistration, or landmarks with no visible H&E nucleus, or shared model error. They are
  candidates for the pending human landmark audit, not findings. The frozen verdict was not
  re-scored around them: even excluding them, R4 would still fail for both.
- **Designed shifts add to an unknown per-landmark residual.** The nominal 3–7 µm is therefore
  not the true separation.
- **Repeated tissue:** each base's H&E appears three times per reviewer (S, D and M), and its
  transcripts also appear three times, once as another base's mismatch. Cross-item comparison
  is possible.
- **Small sample:** 4 items per |d| level, so the CIs are wide. The study is powered only to
  rule out a strong reviewer.
- **Project context:** reviewers ran in the project checkout and may have loaded its generic
  agent instructions, which contain no answers or identities. The private key stayed outside
  the repository until all 120 judgments were in. Raw files were copied unmodified.
- **Haiku abstained heavily** (27/60). Uncertain was counted as abstain, never as accept or
  reject.

## Files

- **Code and frozen text:** `phase2/s06/vision2/` contains `build_v2.py`, `score_v2.py`,
  `REVIEWER_PROMPT_V2.md`, `CRITERIA_V2.md` and this report.
- **Machine judgments:** `phase2/s06/machine_judgments/v2/` contains `FREEZE.json`,
  `<rev>/{task_prompt.txt, raw.jsonl, raw.sha256, score.json}`, `baselines.json` and
  `agreement.json`.
- **Local, ignored:** `local/phase2/s06/vision2/` contains the packets and `v2_key.json`.

## Cost

Two model sessions. No external API spend, cloud, uploads, Git or training.


