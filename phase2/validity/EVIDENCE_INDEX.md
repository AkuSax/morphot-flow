# Phase 2 validity audit evidence index

- **Contract:** `phase2/validity/CONTRACT.md`
- **Baseline commit:** `8a93d0c`
- **Baseline tests:** `.\run.ps1 python -W error -m tools.suite phase2` -> 174 tests OK (3.004s)
- **Baseline receipt audit:** `.\run.ps1 python -m phase2.b1.receipt_audit` -> 6/6 feasibility receipts pass (`ec5bcec`, `e0b91f1`)

## Cached data & compute inventory (verified before reuse)

- `local/phase2/b1-s01/inputs/`: 24 sample directories present; 20 have >= 2 raw files locally (31 of 48 files recorded in `fetch.jsonl`). Remaining 4 samples' raw files were fetched on VM during `b1-s01`.
- `local/phase2/b1-s01/vm/run1/` and `vm/run2/`: all 24 sample output directories present locally.
- `local/phase2/b1-s01/vm/overlays/`: blinded overlays and `review.csv` present locally.
- `local/phase2/b1-s01/encoders/midnight/model.safetensors`: local file is 259,911,680 bytes (SHA-256 `d8107a22...`), NOT the full 4.54 GB Hub LFS checkpoint (`52c14f20...`). Do not reuse local partial weight file without re-fetching.
- GCP project `agrosbio`: all 17 instances `TERMINATED` at audit start (`unico-cpu-20261021` n2d-highcpu-80, `igv-gpu` a2-ultragpu-1g A100-80GB, `cpgpt-a100-40-20261021` a2-highgpu-1g A100-40GB, `qcfm-repair-ablation-20261027` n1-standard-4 T4).

## Role runs

| Wave | Role | Run ID | Status | Receipt |
|---|---|---|---|---|
| 1 | panel | `panel-s01` | pending | — |
| 1 | design | `design-s01` | pending | — |
| 1 | provenance | `provenance-s01` | pending | — |
| 2 | alignment | `alignment-s01` | pending | — |
| 2 | encoder | `encoder-s01` | pending | — |
| 2 | external | `external-s01` | pending | — |
