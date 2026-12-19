# Human Landmark Review Instructions (Blinded, 288 Overlays)

These instructions let a human reviewer complete the 288-overlay manual registration check directly without writing code or viewing any slide, donor, sample, batch, or automated-offset metadata.

## 1. Files Used

- **Read-only PNG overlays:** `local/phase2/b1-s01/vm/overlays/<code>.png` (288 images, `880 x 440` px). Do not rename, edit, or delete these files or the original `review.csv` / `overlay_key.json`.
- **Active blinded review sheet:** `local/phase2/registration-s03/blinded_review_sheet.csv` (uniformly randomized order across all 288 codes; zero slide/donor/sample/batch/offset labels).
- **Automatic safety files created on edit:**
  - `blinded_review_sheet.csv.bak` (backup of previous version before each write)
  - `blinded_review_sheet.csv.history.jsonl` (append-only edit/amendment log)

## 2. How to Inspect Each Overlay

Each PNG shows two panels on the same `30.0 µm x 30.0 µm` axes (origin `(0, 0)` at top-left, grid lines every `5 µm`):

1. **Left panel (`H&E (µm)`):** Registered H&E histology crop.
2. **Right panel (`nuclear transcripts (µm)`):** Nuclear transcript cloud for the same region.

For each overlay:

- If you can clearly identify the **same nucleus centre** in both panels, mark it **usable (`y`)** and record its `(x, y)` coordinates in µm on both panels (`0.0` to `30.0`).
- If the nucleus is ambiguous, clipped, out of focus, or cannot be matched reliably, mark it **unusable (`n`)** with a short factual note (e.g., `ambiguous`, `edge_cut`, `blank_he`). Leave coordinates blank for `n`.

## 3. Operating the Resumable CLI (From Repository Root)

### Check progress

```powershell
.\run.ps1 python -m phase2.production.registration.cli status --csv local/phase2/registration-s03/blinded_review_sheet.csv
```

### See the next 10 unreviewed overlays (with PNG paths)

```powershell
.\run.ps1 python -m phase2.production.registration.cli next --csv local/phase2/registration-s03/blinded_review_sheet.csv --overlays-dir local/phase2/b1-s01/vm/overlays --limit 10
```

### Record a usable landmark (`y`)

```powershell
.\run.ps1 python -m phase2.production.registration.cli record --csv local/phase2/registration-s03/blinded_review_sheet.csv --code <CODE> --usable y --he-x 14.8 --he-y 15.2 --tx-x 15.1 --tx-y 15.0
```

### Record an unusable overlay (`n`)

```powershell
.\run.ps1 python -m phase2.production.registration.cli record --csv local/phase2/registration-s03/blinded_review_sheet.csv --code <CODE> --usable n --note "ambiguous nucleus"
```

### Correct an already-completed row (protected against accidental overwrite)

Omitting `--allow-amend-reason` is **rejected**. To intentionally amend a prior mark:

```powershell
.\run.ps1 python -m phase2.production.registration.cli record --csv local/phase2/registration-s03/blinded_review_sheet.csv --code <CODE> --usable y --he-x 14.9 --he-y 15.1 --tx-x 15.0 --tx-y 15.0 --allow-amend-reason "re-centered after zoom check"
```

### Merge marks from a spreadsheet export

```powershell
.\run.ps1 python -m phase2.production.registration.cli import-csv --csv local/phase2/registration-s03/blinded_review_sheet.csv --incoming path/to/filled_rows.csv
```

### Validate before handoff

```powershell
.\run.ps1 python -m phase2.production.registration.cli validate --csv local/phase2/registration-s03/blinded_review_sheet.csv
```

### Coordinator-only scoring (after review is complete)

```powershell
.\run.ps1 python -m phase2.production.registration.cli score --csv local/phase2/registration-s03/blinded_review_sheet.csv --key-path local/phase2/b1-s01/vm/overlay_key.json
```

## 4. Acceptance Criteria & Blinding Rules

- **Do not open** `overlay_key.json` while reviewing.
- **Complete accounting:** all `288` overlays (`24` samples × `12`).
- **Pass threshold (per sample):** at least `10` usable landmarks with Euclidean error `<= 5.0 µm`.
- **Separate completion:** a sample or cohort reaching `pass` early is **not** marked `review_complete` until `n_unreviewed == 0` and `n_invalid == 0`.
- **No fabricated marks:** leave any unreviewed overlay blank.
