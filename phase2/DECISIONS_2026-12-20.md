# User decisions, December 20, 2026

These are the open decisions from [DECISION_PACKET_S04.md](s04/DECISION_PACKET_S04.md), made ahead of the December 23 date. EXPERIMENT.md has not been edited yet. No real outcomes have been opened.

| # | Decision | Status |
|---|---|---|
| 1 | Dataset: GSE250346 B1 is the primary dataset. The CAMEO-Lung column order is **verified** by exact cell-level matching on 2 samples (checksum `3730fcbf…7946`; see [REPORT_S03.md](feasibility/recovery_s03/REPORT.md)). CAMEO is usable as a cross-check. | Adopted |
| 2 | Protocol v2: adopt `v2_retain_b19`. B19 keeps all 343 columns, and VPREB3 is a structural zero in that sample only. | Adopted |
| 3 | Split scheme: Option B (13-donor cross-validation with frozen hyperparameters). | Tentative |
| 4 | Encoder: Midnight-12k is primary. Other encoders form a preregistered secondary panel (see below). The user authorises the licences and downloads. | Adopted (primary). Panel pending registration |
| 5 | Loss margin: the recommended rule, min(0.020, 0.50 × paired 8-vs-4 gap), applies as a **soft reference**. It is reported next to the estimate and its CI and is not a pass/fail gate. | Adopted as soft |

## Conditions

- **Decision 4.** Midnight-12k stays the only primary encoder. Results from the other encoders are reported in full as sensitivity analyses. Reporting the best of several encoders as the headline would be selection after seeing outcomes. Extraction stays gated on the 288-overlay registration review (Decision 6).
- **Decision 5.** The margin may be revised before real outcomes are opened, using synthetic, pilot and registration evidence. Any change made after outcomes are opened is labelled post hoc in every report.
- **Decision 3.** Option B gives no untouched final check. Claim J (confirmatory label efficiency) stays NO-GO, and results are exploratory.
