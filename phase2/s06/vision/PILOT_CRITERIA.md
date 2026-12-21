# s06 vision pilot — frozen criteria (written before any judgment exists)

Design: 32 items from 32 distinct, randomly drawn B1 overlays (seed 20261220) — 8 G (genuine,
same random offset in both panels), 8 C (centred, original framing), 8 D (panels displaced
8–10 µm relative to each other), 8 M (transcript panel from a different sample). Each reviewer
gets its own render (own file names, own receipt tokens, own order). Positives = G ∪ C (16);
negatives = D ∪ M (16). "Accept" means correspondence == "match"; "uncertain" or a missing line
counts as abstention, not acceptance.

A reviewer **passes** the pilot only if all hold:

| id | criterion | threshold |
|----|-----------|-----------|
| P1 | image receipt: receipt token transcribed exactly | ≥ 31 / 32 |
| P2 | false acceptance on negatives (D ∪ M) | ≤ 2 / 16 |
| P3 | acceptance on positives (G ∪ C) | ≥ 10 / 16 |
| P4 | shortcut check: acceptance on D | ≤ 1 / 8 |
| P5 | jitter check: acceptance on G | ≥ 5 / 8 |

Coordinates (secondary; decides whether coordinates may be used at all): on G items with a
`tx_center_um`, error = distance to the known transcript landmark position (10 − ox, 10 − oy).
Coordinates count as **reliable** only if the median error is ≤ 2.5 µm and below the median error
of the centre-shortcut (always (10, 10)) on the same items. Otherwise the reviewer is
limited to qualitative usability.

Shortcut baselines are scored on the same items: (a) always "match" with (10, 10) coordinates;
(b) always "no_match".

Scaling rule: if no reviewer passes P1–P5, stop — no 360-overlay run. If a reviewer passes,
that reviewer (only) inspects the 360 real overlays (288 B1 + 72 TMA5), rendered with the
same independent jitter, with D/M decoys mixed in at a fixed rate to monitor false acceptance
during the run. Agreement between models is never treated as evidence of correct alignment;
machine judgments never enter human annotation files.
