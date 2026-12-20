# Blinded Registration Review UI — Operating Instructions (`s04`)

This graphical tool lets a human reviewer inspect the `288` blinded landmark overlays and record nucleus center coordinates in both panels (`H&E` left, `nuclear transcripts` right) without seeing any sample, slide, donor, TMA, automated offset, expected answer, or pass/fail status.

## 1. Launch the Reviewer UI

From the repository root (`morphot_flow`):

```powershell
.\run.ps1 python -m phase2.production.registration.gui
```

Optional flags:

```powershell
.\run.ps1 python -m phase2.production.registration.gui `
  --csv local/phase2/registration-s03/blinded_review_sheet.csv `
  --overlays-dir local/phase2/b1-s01/vm/overlays
```

Read-only panel geometry self-check (does not open a window or modify any file):

```powershell
.\run.ps1 python -m phase2.production.registration.gui --verify-geometry-only
```

The UI **refuses** to load `overlay_key.json` or any CSV containing forbidden metadata columns.

## 2. How to Annotate an Overlay

1. On launch, the tool automatically resumes at the **first incomplete (blank) row**.
2. Click the center of the target nucleus in the **left panel (`H&E`)** — a green crosshair marks `(he_x_um, he_y_um)`.
3. Click the corresponding nucleus center in the **right panel (`nuclear transcripts`)** — a red/orange crosshair marks `(tx_x_um, tx_y_um)`.
   - Panels may be clicked in either order; re-clicking a panel replaces its pending mark.
   - Clicks outside either panel boundary are rejected cleanly with a status message.
4. Press **`Enter`** (or **`S`** / **Save & Next**) to save atomically and advance to the next unreviewed overlay.
5. If an overlay cannot be annotated reliably (e.g., blank tissue, ambiguous cluster), press **`U`** (**Mark Unusable**) and enter a mandatory short reason.

## 3. Controls & Keyboard Shortcuts

| Action | Shortcut / Mouse |
|---|---|
| Mark H&E or Transcript nucleus center | Left-click inside panel |
| Zoom in / out | `+` / `-` or Mouse wheel |
| Pan zoomed view | Middle-drag or `Shift` + Left-drag |
| Reset zoom & pan | `0` |
| Undo last click | `Ctrl+Z` or `Backspace` |
| Clear pending marks | `Esc` |
| Save & jump to next unreviewed | `Enter` or `S` |
| Mark unusable (reason required) | `U` |
| Previous / Next overlay | `Left`/`P` or `Right`/`N` |
| Jump to next unreviewed | `J` |

## 4. Safety, Backup & Amendments

- Every save is routed through `blinded_review.record_review_mark`:
  - Writes atomically via temp-file swap.
  - Preserves a `.bak` backup beside the CSV.
  - Appends an audit entry to `<csv>.history.jsonl`.
- Already-completed rows **cannot** be overwritten without an explicit amendment reason.
- Original PNGs in `local/phase2/b1-s01/vm/overlays/` are never modified.

## 5. Separate Coordinator Scoring Command

Scoring is strictly separate from the reviewer UI and run only by the coordinator:

```powershell
.\run.ps1 python -m phase2.production.registration.cli score `
  --csv local/phase2/registration-s03/blinded_review_sheet.csv `
  --key-path local/phase2/b1-s01/vm/overlay_key.json
```

Scoring preserves exact protocol thresholds:
- Landmark pass threshold: Euclidean distance `<= 5.0 um`.
- Sample pass threshold: `>= 10` passing landmarks per sample.
- Completion (`review_complete`) is tracked separately from `threshold_attained`.
