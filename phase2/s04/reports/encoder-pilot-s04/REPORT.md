# Encoder Qualification and GCP Pilot Preparation (`encoder-pilot-s04`)

Status: **partial**. `Midnight-12k` (`kaiko-ai/midnight`) is treated strictly as a **candidate** frozen pathology encoder pending protocol approval. No `4.55 GB` weight download was executed in Wave 1, no new license was accepted, no GPU instances were provisioned, and no real RNA counts, donor outcomes, or private identifiers were accessed or emitted.

## Question

Is the repository ready to download, verify, benchmark, and qualify the candidate frozen encoder (`Midnight-12k`, MIT, ungated) on real image-only B1 tiles across `TMA1`–`TMA4` with deterministic PyTorch inference, resumable checkpointing, cost-bounded GCP projections, and zero RNA/outcome leakage?

## Evidence inventory

| Artifact | Class | Note |
|---|---|---|
| `local/phase2/b1-s01/encoders/hf_meta.json` | documented | Pinned revision `adc6b15679c981cce6f9b018bbad09d16eeeda9f`, `4,546,005,432` B, SHA-256 `52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1`, MIT, ungated |
| `local/phase2/b1-s01/encoders/kaiko-ai_midnight.README.md` | documented | `224x224` input, mean/std `(0.5, 0.5, 0.5)`, `[CLS, mean patch tokens]` pooling (`3,072-d`), `arXiv:2504.05186` |
| `local/phase2/b1-s01/encoders/midnight/config.json` | documented | `Dinov2Model`, `hidden_size=1536`, `num_hidden_layers=40`, `num_attention_heads=24`, `patch_size=14`, `transformers_version=4.43.4` |
| `local/phase2/b1-s01/encoders/midnight/model.safetensors` | measured | Read-only check: `259,911,680` B (`5.7174%`), SHA-256 `d8107a227f455b7665932169d322a13cd2c18a8d9ffc8574110ce81591993215` (partial) |
| `phase2/validity/encoder/encoder-s01/REPORT.md` | measured | Prior VM CPU benchmark (`2.066 tiles/s` at 80 threads, fp32) and multi-scale `2, 1, 0.5, 0.25 um/px` documentation |
| `local/phase2/encoder-pilot-s04/synthetic_benchmark.json` | measured | Full Wave 1 local benchmark bundle (env, dry-run download plan, mock & tiny PyTorch gates, cost projections) |
| `local/phase2/encoder-pilot-s04/real_image_pilot_public_summary.json` | measured | Anonymized B1 real-image availability across `TMA1`–`TMA4` (`64` deterministic tiles, zero RNA, zero private IDs) |

## Assessment

### 1. Authoritative candidate encoder metadata & local checkpoint check

- **Repository & pinned revision:** `kaiko-ai/midnight` at `adc6b15679c981cce6f9b018bbad09d16eeeda9f`.
- **Checkpoint:** `model.safetensors`, expected `4,546,005,432` bytes (`4.55 GB`), SHA-256 `52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1`.
- **License & access:** Public, ungated, **MIT** (`requires_new_license_acceptance = false`).
- **Preprocessing & physical scale:** Native B1 tiles are `256 x 256 px` at `0.2125 um/px` (`54.4 um` FOV). Pure resize `256 -> 224` (`fov_preserving_resize_224`) retains `100%` of the RNA footprint at `0.242857 um/px` (`-2.86%` vs Midnight's finest `0.25 um/px` training scale), normalized with mean/std `(0.5, 0.5, 0.5)`. Center-cropping to `224 px` shrinks FOV to `47.6 um` and discards `23.44%` of boundary tissue. Pooling concatenates `[CLS, mean patch tokens]` to produce `3,072-d` embeddings. Training scales documented in `arXiv:2504.05186` are `2, 1, 0.5, 0.25 um/px`.
- **Local checkpoint status (`measured`, read-only):** `model.safetensors` is **partial** (`259,911,680 / 4,546,005,432` bytes, `5.7174%`), SHA-256 `d8107a227f455b7665932169d322a13cd2c18a8d9ffc8574110ce81591993215`. No download was triggered during Wave 1.

### 2. Local runtime environment & real-image pilot coverage

- **Runtime (`validate_inference_environment`):** `passed = true`. Python `3.12.15`, `Windows-11-10.0.26300-SP0`, `16` CPU threads, `numpy 2.5.4`, `torch 2.14.1+cpu`, `torchvision 0.29.1+cpu`, `transformers 5.20.2`, `huggingface_hub 1.33.0`, `safetensors 0.8.0`, `PIL 13.0.0`, `psutil 7.2.2`, `cuda_available = false`.
- **Compatibility warnings:**
  1. Installed `transformers 5.20.2` is a newer major version than checkpoint `config.json` (`4.43.4`); verify `AutoModel` load parity during the Wave 2 real-weight pilot.
  2. `tifffile` is not installed locally; install `tifffile` (or use verified PIL/openslide reader) before reading real H&E TIFF crops locally.
- **Real-image-only B1 pilot availability (zero RNA, zero private IDs):** `all_four_tmas_covered = true`. Across all 24 manifest entries, `21/24` H&E TIFFs and `15/24` `row_ids.txt` files exist locally, giving `15` ready samples spanning all four slides (`TMA1`: 4 ready, `TMA2`: 5 ready, `TMA3`: 2 ready, `TMA4`: 4 ready). `build_real_image_pilot_manifest` selected `64` deterministic tiles (`16` per TMA, `plan_sha256 = ad2ad1f272ec834f39f9a5825dad78cd4655f344b9f1933023c377ee6fd3e439`).

### 3. Synthetic qualification benchmark results (`local/phase2/encoder-pilot-s04/synthetic_benchmark.json`)

Both `DeterministicMockEncoder` and `TinyPyTorchFrozenEncoder` (exercising the real `MidnightFrozenEncoder` path: `eval()`, `requires_grad_(False)`, `torch.inference_mode()`, deterministic flags, `[CLS, mean patch tokens]` pooling) passed **all** qualification gates on 32 synthetic `256x256x3` tiles across 4 slides and 8 donors:

| Encoder | `batch=4` (tiles/s) | `batch=16` (tiles/s) | Repeat repro | Batch invariance | Resume check | Collapse/integrity | All gates |
|---|---:|---:|---|---|---|---|---|
| `DeterministicMockEncoder` | `42.387` | `50.236` | passed | passed | passed | passed | **true** |
| `TinyPyTorchFrozenEncoder` | `40.574` | `60.608` | passed | passed | passed | passed | **true** |

### 4. Cost & runtime projections (primary `28,517` / all `56,707` tiles)

| Profile | Rate (tiles/s) | Basis | Pilot `512` (min) | Primary `28,517` (hr / USD) | All `56,707` (hr / USD) |
|---|---:|---|---:|---:|---:|
| Local `16`-thread CPU | `0.413` | scaled assumption from VM80 | `20.66` | `19.18` / `$0.00` | `38.14` / `$0.00` |
| GCP `n2-standard-80` (CPU) | `2.066` | measured extrapolation (`encoder-s01`) | `4.13` | `3.834` / `$14.88` | `7.624` / `$29.58` |
| GCP `c2-standard-60` (CPU) | `1.756` | scaled assumption from VM80 | `4.86` | `4.511` / `$14.12` | `8.970` / `$28.08` |
| GCP `n1-standard-4 + 1x T4` | `22.0` | assumption pending pilot | `0.39` | `0.360` / `$0.19` | `0.716` / `$0.39` |
| GCP `g2-standard-4 + 1x L4` | `45.0` | assumption pending pilot | `0.19` | `0.176` / `$0.12` | `0.350` / `$0.25` |
| GCP `a2-highgpu-1g + 1x A100` | `110.0` | assumption pending pilot | `0.08` | `0.072` / `$0.26` | `0.143` / `$0.53` |

## Utilities and tests

- [midnight_pilot.py](../../../production/features/midnight_pilot.py): Pinned candidate spec (`MIDNIGHT_CANDIDATE_SPEC`), `verify_checkpoint_integrity`, `download_midnight_checkpoint` (explicit call only, supports `dry_run=True`), `validate_inference_environment`, `MidnightFrozenEncoder` (with `from_model`), `TinyPyTorchFrozenEncoder`, `select_batch_size`, `run_encoder_qualification_benchmark`, `project_extraction_costs`, `build_real_image_pilot_manifest`, and `write_pilot_plan_to_scratch`.
- [test_encoder_pilot_s04.py](../../../production/features/test_encoder_pilot_s04.py): 9 new deterministic stdlib `unittest` tests covering metadata, integrity states, dry-run download plan, runtime env check, frozen PyTorch determinism & batch invariance, batch-size selection, end-to-end qualification benchmark (mock + tiny PyTorch), cost projections, and public/private pilot manifest separation.
- Existing [test_features_s03.py](../../../production/features/test_features_s03.py): all 11 tests preserved passing unchanged.

Executable verification commands:
```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/production/features -p "test_*.py" -v
.\run.ps1 python local/phase2/encoder-pilot-s04/run_s04_checks.py
.\run.ps1 python -m phase2.s04.handoff_s04 check encoder-pilot-s04
```

Wave 2 explicit download command (NOT executed in Wave 1; requires coordinator authorization):
```powershell
.\run.ps1 python -c "from phase2.production.features.midnight_pilot import download_midnight_checkpoint; import json; print(json.dumps(download_midnight_checkpoint('local/phase2/b1-s01/encoders/midnight', dry_run=False), indent=2))"
```

## Unresolved dependencies

- Full `Midnight-12k` checkpoint (`4.55 GB`) not yet downloaded; only `5.7174%` exists locally (owner: `coordinator`, blocking: `true`).
- Final encoder protocol approval (`Midnight-12k` candidate vs alternatives requiring new licenses) (owner: `user`, blocking: `true`).
- Real-weight `transformers 5.20.2` load parity vs `config.json` `4.43.4` and measured GPU throughput on the `64`-tile or `512`-tile cross-TMA real-image-only pilot (owner: `coordinator`, blocking: `true`).
- `tifffile` package missing locally for direct TIFF tile crop reading (owner: `coordinator`, blocking: `false`).

## Recommendation

Authorize a Wave 2 **real-image-only** pilot (zero RNA) on a single low-cost GCP GPU (`n1-standard-4 + 1x T4` or `g2-standard-4 + 1x L4`, `< $1` estimated) using the pinned MIT `kaiko-ai/midnight` checkpoint (`adc6b15679c981cce6f9b018bbad09d16eeeda9f`) and `fov_preserving_resize_224` (`54.4 um` FOV, `(0.5, 0.5, 0.5)` normalization). Run `run_encoder_qualification_benchmark` on real `TMA1`–`TMA4` crops first to replace GPU throughput assumptions with measured numbers and verify `transformers` parity, batch-size invariance, reproducibility, and feature-collapse gates before approving full extraction (`28,517` primary or `56,707` total tiles).
