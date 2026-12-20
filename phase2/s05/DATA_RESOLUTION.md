# s05 data resolution

This note gives the current status of each open data question. It uses only repository files and local outputs under `local/phase2/s05/`. It reads no expression values. TMA5 samples are labelled extra0 to extra5 here. The sample-to-accession keys stay in local files.

Status date: 2026-12-20. Two checks were rerun locally. The rest were read from saved outputs.

## 1. TMA5 crop matching

Six candidates have registered H&E crops and new diagnoses: four IPF and two controls ([origins/REPORT.md](origins/REPORT.md)). The diagnosis for each extraN label is not recorded in the local files reviewed here.

Method:

- Each crop origin was fitted by cross-correlating a stain map of the H&E crop with binned nuclear coordinates from the Xenium transcript file. Code: `phase2/s05/translation.py`. Output: `local/phase2/s05/coord_probe/candidate_translations.json`.
- Two unseen coordinate bands were checked against each fitted origin without refitting. Code: `phase2/s05/validate_translation.py`. The maximum axis error was 0.0 µm in 9 of 12 band checks and 1.7 µm in 3. The limit in the check code is 4 µm.
- A whole-crop residual check used the fixed origins. Code: `phase2/s05/whole_check.py`. Output: `local/phase2/s05/coord_probe/whole_check.json`. Residuals were 0.0 µm in both axes for 5 samples. extra2 had -1.7 µm in x and 0.0 µm in y.
- No per-core transform, landmark table or BigWarp output exists in the public release ([TMA5.md](TMA5.md)). No deformation was fitted.

Per-sample status: all six are `candidate_only` in `local/phase2/s05/coord_probe/provenance.json`. Rerunning `phase2/s05/check_transforms.py` on 2026-12-20 printed "Verified six candidate records and 72 review images".

## 2. TMA5 blinded review set

- Overlays prepared: 72 (6 samples x 12 landmarks). Each sample had 60 candidate landmarks before selection (`local/phase2/s05/tma5_review/part0.json` to `part5.json`).
- Files: 72 PNGs in `local/phase2/s05/tma5_review/overlays/`. The key is `overlay_key.json`.
- Human review: pending. `review.csv` has 72 rows. Zero rows have a usable mark or a note.
- `phase2/s05/review_status.py` on 2026-12-20 reported the expansion package as 0 of 72 complete and not passed.
- The original 24-sample package (288 overlays) also reported 0 of 288 complete, not passed. [REPORT.md](REPORT.md) lists this as parallel work.

## 3. Swedish S-BSST1410 checks

Source: `phase2/s05/sweden/summary.json` unless noted.

- Records: 25. Total spots: 124,800.
- Gene check: 336 of 336 target genes matched by symbol and by ID in every record. Gene check passed in 25 of 25 records. All records share one feature list of 36,601 features.
- Alignment check: passed in 25 of 25 records. Each record had 4,992 spots, all matched, with tissue flags agreeing on all 4,992. The largest residual was 0.5135 px (record 23), against a 2.0 px tolerance.
- Bounds: all 124,800 spot centres and their circles fit inside the JPEG frames ([REPORT.md](REPORT.md); `phase2/s05/sweden_bounds.py`).
- `local/phase2/s05/sweden/run.log` lists only records 00 to 03, all passing. It is partial. `summary.json` is the full record.

Still open for this dataset: landmark overlays, gene list use beyond symbol presence, and donor provenance ([REPORT.md](REPORT.md)).

## 4. Atlas independence

Source: [independence/REPORT.md](independence/REPORT.md) and `local/phase2/s05/independence/eligibility_summary.json`.

| Pairing | Status |
|---|---|
| GSE136831 (Adams) vs GSE250346 (Vannan) | Not shown. Donor overlap cannot be excluded. |
| GSE128033 (Morse) vs GSE250346 | No named overlap found. |
| GSE132771 (Tsukui) vs GSE136831 | Unknown. Sensitivity analysis only. |
| GSE135893 vs GSE250346 | High risk. Excluded. |
| GSE122960 (Reyfman) | Candidate reference only. |

Eligibility: GSE136831 has 78 samples. 60 are eligible (32 IPF, 28 control). 18 COPD samples are excluded by protocol. The training exclusion rule stays in place.

## 5. Rutgers (GSE248082)

Source: [rutgers/REPORT.md](rutgers/REPORT.md) and `phase2/s05/rutgers/outputs/checks_output.txt`. Not rerun.

- Records: 17. Two same-capture pairs: ordinals 7/16 and 5/15.
- Pair 7/16 is identical in barcodes, features and matrix size. Record 16 is excluded.
- Pair 5/15 differs. Record 15 is excluded because its barcode list does not match the in-tissue calls.
- Retained: 15 records (10 IPF, 5 control).
- Donor count: 9 to 10 IPF donors and at most 5 controls.
- Decision: deferred. Rutgers stays outside training and model selection.

## 6. Still unresolved

- TMA5 human review of 72 overlays. Zero marks so far.
- TMA5 crop origins are candidates only. No source transform confirms them.
- TMA5 run labels: 7 title and characteristics run fields disagree. Acquisition order is not inferred ([TMA5.md](TMA5.md); `local/phase2/s05/batch/batch_summary.json`).
- VUILD105MA1 exclusion files: unresolved. See `local/phase2/s05/batch/vuild105ma1_exclusion_status.md`.
- Sweden: landmark overlays and donor provenance not checked.
- Atlas independence: Adams vs Vannan not closed. Tsukui relation unknown.
- Rutgers: donor identity and block mapping unknown. Author questions in [STUDY_QUESTIONS.md](STUDY_QUESTIONS.md) are unsent.
- Hainan (PMC11233624) cached but not reviewed.
