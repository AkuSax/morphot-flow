# Summary: `registration-s03`

- **Status:** `partial` (production blinded review tooling, spatial sensitivity diagnostics, and local 288-overlay review sheet are complete and verified; actual human review of `0/288` real overlays remains pending).
- **Headline:** Eliminated the `alignment-s02` deterministic positions `1..72 == TMA1` inference leak (`max P(TMA1|pos) = 1.0`, `NMI = 1.0`) via uniform full randomization (`max P = 0.2825` empirical / `0.25` analytical, `NMI = 0.000502`), with an optional weighted `mixed_early` alternative (`max P = 0.367`, `NMI = 0.034049`). Built a resumable, non-overwriting CLI, human review instructions, and `±2/±4 µm` spatial sensitivity diagnostics with hard RNA-offset-selection guards.
- **Test count:** `14/14` passing under `-W error` using synthetic offline 288-overlay fixtures (`phase2/production/registration/test_registration_s03.py`).
- **Remaining limitations:** Manual human marking of all `288` overlays (`24` samples x `12`) has not been performed and was never fabricated. Read-only original overlays (`local/phase2/b1-s01/vm/overlays/`) remain untouched (`0/288` marked).
- **Next dependency:** Human reviewer completes `local/phase2/registration-s03/blinded_review_sheet.csv` via `phase2.production.registration.cli`, followed by coordinator scoring against `overlay_key.json`.
