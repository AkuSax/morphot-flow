# Phase 2 validity audit evidence index

- **Contract:** `phase2/validity/CONTRACT.md`
- **Baseline commit:** `8a93d0c`
- **Plan commit:** `3bfc975`
- **Full Phase 2 suite:** `.\run.ps1 python -W error -m tools.suite phase2` -> **271 tests OK** (5.973s)
- **Feasibility receipt audit:** `.\run.ps1 python -m phase2.b1.receipt_audit` -> 6/6 pass (`ec5bcec`, `e0b91f1`)

## Cached data & compute inventory (verified before reuse)

- `local/phase2/b1-s01/inputs/`: 24 sample directories present; 20 have >= 2 raw files locally (31 of 48 files recorded in `fetch.jsonl`).
- `local/phase2/b1-s01/vm/run1/` and `vm/run2/`: all 24 sample output directories present locally.
- `local/phase2/b1-s01/vm/overlays/`: 288 blinded overlays and `review.csv` (0/288 marked) present locally.
- `local/phase2/b1-s01/encoders/midnight/model.safetensors`: local file is 259,911,680 bytes (SHA-256 `d8107a22...`), NOT the full 4.55 GB Hub LFS checkpoint (`52c14f20...`). Not reused.
- GCP project `agrosbio`: all 17 instances `TERMINATED` before and after audit; $0.00 cloud spend.

## Role runs

| Wave | Role | Run ID | Status | Tests | Receipt |
|---|---|---|---|---|---|
| 1 | panel | `panel-s01` | `partial` | 16 | `phase2/validity/receipts/panel-s01.json` |
| 1 | design | `design-s01` | `complete` | 8 | `phase2/validity/receipts/design-s01.json` |
| 1 | provenance | `provenance-s01` | `partial` | 12 | `phase2/validity/receipts/provenance-s01.json` |
| 2 | alignment | `alignment-s01` | `partial` | 30 | `phase2/validity/receipts/alignment-s01.json` |
| 2 | encoder | `encoder-s01` | `partial` | 16 | `phase2/validity/receipts/encoder-s01.json` |
| 2 | external | `external-s01` | `partial` | 12 | `phase2/validity/receipts/external-s01.json` |
