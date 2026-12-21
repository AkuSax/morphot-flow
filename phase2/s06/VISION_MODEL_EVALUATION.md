# s06 Workstream C — AI visual review of registration overlays

Category: **AI-assisted visual assessment** (category 3). This is not human validation and not expert
pathology. No model judgment was written into any human annotation file.

## Executive update

The corrected [second pilot](vision2/REPORT_V2.md) also missed its operational gates. The absolute accuracy of both reviewers remains unknown. The first pilot confounds position with identity. Its mismatch labels cannot establish displacement accuracy. Neither pilot establishes the H&E location. The transcript-coordinate reliability field measures only a secondary localization task. It never authorizes an alignment judgment.

The first freeze records criteria and generator hashes. It omits the scorer. Its modification time followed the first raw responses. The criteria match the written rules. We cannot certify the original scorer version. We hardened input parsing after the pilot. We independently verified the four raw file hashes, packet manifests, private keys, pixel hashes, unique filenames and 184 receipt tokens. See check_vision.py and vision_counts.json. The second freeze includes its scorer.

## Status at the first pilot

Bounded pilot run; **pilot FAILED under its frozen criteria → no 360-overlay run** (frozen
scaling rule). See "Verdict" below.

## Shortcut found in the existing overlays

`phase2/b1/overlays.py` (and `phase2/s05/prepare_tma5.py`, which calls it) centres every 30 µm window
on the automated landmark, so the spatial target sits at (15, 15) µm. The H&E target can differ in all 360
Xenium overlays. Always answering "match, centre" would report zero displacement on every
genuine overlay. The jittered controls test this shortcut. each item is a 20 µm sub-window at a random offset
(±5 µm per axis), with the old grid inpainted and a new frame drawn.

## Pilot design (frozen before any judgment)

- Code: `phase2/s06/vision/build_pilot.py`, scoring `phase2/s06/vision/score_pilot.py`.
- Prompt: `phase2/s06/vision/REVIEWER_PROMPT.md`. Criteria: `phase2/s06/vision/PILOT_CRITERIA.md`.
- Hashes, seed (20261220), and the private key's sha256: `phase2/s06/machine_judgments/pilot/FREEZE.json`.
- 32 items drawn from 32 distinct B1 overlays: 8 G (jittered genuine), 8 C (centred), 8 D (panels
  displaced 8.2–9.9 µm), 8 M (transcript panel from another sample).
- Each reviewer received its own render of each item, with its own random file name, its own
  visible 5‑character receipt token, and its own order. Files: `local/phase2/s06/vision/pilot/<reviewer>/`.
  No sample, donor, disease, slide, offset, condition, algorithm score or other reviewer's output
  was visible. The key stayed outside the repository until all judgments were in.
- Reviewers were clean sessions with no project context, told to view images with their
  image tool and to run no image-analysis code.

## Reviewers

| reviewer | model / settings | route | image receipt |
|---|---|---|---|
| haiku-5-5 | Claude Haiku 5.5, effort medium | native subagent, Read tool | 32/32 tokens exact |
| gpt-6-luna | GPT‑6 Luna (`gpt-6-luna`), reasoningEffort high | T3 delegate (Codex) | 32/32 tokens exact (used `view_image`) |

Raw judgments: `phase2/s06/machine_judgments/pilot/<reviewer>/raw.jsonl` (sha256 in `raw.sha256`).
Scores: `score.json`. Baselines: `baselines.json`.

## Results (frozen criteria P1–P5)

| | P1 receipt ≥31 | P2 neg false-accept ≤2/16 | P3 pos accept ≥10/16 | P4 D accept ≤1/8 | P5 G accept ≥5/8 | pass | tx coords |
|---|---|---|---|---|---|---|---|
| always match + centre | – | 16 ✗ | 16 ✓ | 8 ✗ | 8 ✓ | ✗ | not reliable (median 3.3 µm) |
| always no_match | – | 0 ✓ | 0 ✗ | 0 ✓ | 0 ✗ | ✗ | – |
| haiku-5-5 | 32 ✓ | **5 ✗** (D 0, M 5) | 10 ✓ | 0 ✓ | 5 ✓ | **✗** | reliable: median 0.42 µm vs centre 3.27 µm (n=7) |
| gpt-6-luna | 32 ✓ | **6 ✗** (D 1, M 5) | **8 ✗** | 1 ✓ | 5 ✓ | **✗** | reliable: median 0.64 µm vs centre 3.76 µm (n=8) |

Haiku per condition (accept / reject / uncertain): G 5/1/2, C 5/1/2, D 0/5/3, M 5/1/2.
Luna per condition: G 5/2/1, C 3/1/4, D 1/6/1, M 5/3/0. Luna was overconfident: its false accepts had confidence 77–89, the same range as its true accepts (79–90).

For Haiku, G and C acceptance were equal, so centring gave no visible advantage. No displaced pair was accepted.

## Confirmed pilot design defect (M condition)

The M items used the **same** offset in both panels. Each source window is centred on a
nucleus-like landmark, so the foreign transcript cluster lands where the H&E panel has its own
landmark nucleus. Under the stated rule ("a nucleus within 5 µm of the cluster"), the correct
answer for an M item is usually *match*. Haiku's M acceptances cite H&E nuclei 1.2–3.5 µm from
the cluster, which is consistent with this. M therefore tests content or morphology
correspondence, which the decision rule never asked for. It does not test positional
misregistration.

The frozen verdict is **not** changed after the fact. Two consequences:

1. The pilot does not show whether either model can detect content mismatch. A corrected pilot
   (v2) needs M items with an independent transcript offset, plus a rule that asks about
   shape correspondence. Its criteria must be frozen anew and drawn from overlays not used in v1.
2. This applies to the original protocol too. A position-only 5 µm landmark check in
   nucleus-dense lung tissue can be passed by unrelated tissue when landmarks are placed on
   nuclei. Per-landmark passes are therefore weak evidence against gross mismatch. This needs
   to go to Workstreams D/E (chance-acceptance rate) and H.

## Verdict (E. AI visual assessment reliability)

**Both reviewers fail the frozen pilot, so there is no 360-overlay run** (frozen scaling rule). Inter-model agreement was 19/32 (κ = 0.37). Both models accepted the same 4 of the 8 M items, which exposes a confounded mismatch test, and agreement is not evidence of alignment.

What the pilot does support (descriptive only, n = 32):
- Both models really received the images (64/64 receipt tokens exact).
- Both locate the transcript-cluster centre well in jittered frames (median error 0.4–0.6 µm, against 3.3–3.8 µm for the centre shortcut). They did not rely on the centre.
- Both mostly reject positional displacement of 8–10 µm (Haiku 0/8 accepted, Luna 1/8).

What it does not support: using either model as a pass/fail registration judge. Its correspondence verdicts and its confidence are not calibrated against content mismatch, and it was not tested near the 5 µm threshold.

**E: NO-GO** for AI visual review as registration evidence. A **CONDITIONAL** role remains open as a qualitative usability or triage flag, and only after a corrected v2 pilot. That pilot would need independent-offset M items, displacements of 3–7 µm near the threshold, fresh overlays, and newly frozen criteria. Human involvement: none for this workstream. The models' roles must not reduce the human audit size until a v2 pilot passes.

Cost: two model sessions (Haiku ~81k subagent tokens, 69 s; Luna 1 Codex session). No external API, no uploads beyond the existing model providers, no donor identifiers, no cloud spend, no Git operations.


