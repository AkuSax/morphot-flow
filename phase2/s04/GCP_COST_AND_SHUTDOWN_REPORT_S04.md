# GCP Compute Accountability, Cost, and Resource Shutdown Report (`s04`)

- **GCP Project:** `agrosbio` (account: `as22836@nyu.edu`)
- **Authorized Incremental Spending Ceiling:** USD `$50.00`
- **Audit Date:** December 20, 2026

> **Billing Disclaimer:** Cost figures below are **estimated incremental expenditure** calculated from measured VM wall-clock runtimes and approximate GCP `us-central1` on-demand list rates (`n1-standard-4 + 1x NVIDIA T4 ≈ $0.54/hr`, `pd-balanced ≈ $0.10/GB-month`). Final billed cost is established exclusively by GCP billing records.

---

## 1. Compute Placement Decisions (Measured)

1. **Full Protocol-Equivalent Synthetic Qualification (`Option A` + `Option B` double runs; `343/336` genes, rank-`16` PCA, `100`-cell mixtures, `13` methods, `MLPRegressor`):**
   - **Placement:** Local 16-CPU workstation (`n_workers=10`), **$0.00 GCP spend**.
   - **Justification:** `sklearn.neural_network.MLPRegressor` (`lbfgs`) is strictly CPU-only (GPUs provide zero acceleration). Local parallel wall time was `13.25 min` total for all four full runs (`Option A run1: 216.0s`, `run2: 179.7s`; `Option B run1: 188.8s`, `run2: 194.4s`), avoiding cloud upload/download overhead.
2. **Bounded Real-Image-Only `Midnight-12k` GPU Pilot (`128` real H&E tiles across `TMA1`–`TMA4`, `8` primary donors, zero RNA):**
   - **Placement:** Ephemeral GCP GPU VM `morphot-s04-pilot` (`n1-standard-4 + 1x NVIDIA Tesla T4 15,360 MiB`, `us-central1-f`, `100 GB` auto-delete `pd-balanced` disk, `pytorch-2-9-cu129-ubuntu-2204-nvidia-580`, automatic `shutdown -h +35` startup safeguard).
   - **Justification:** `g2-standard-4` (L4) experienced a `us-central1-a` stockout; `n1-standard-4 + 1x T4` (`~$0.54/hr`) was the lowest-cost available CUDA GPU (`4.4×` cheaper per hour than `n2d-highcpu-80`), verified actual PyTorch CUDA execution, fetched the `4.55 GB` MIT checkpoint in `43.2 s` (vs `75–150 min` locally), and fetched `8` public GEO H&E `.tif.gz` files (`3.16 GB`) directly from NCBI GEO in `73.7 s` with **zero local biological dataset uploads** and **zero RNA files ever downloaded**.

---

## 2. Cloud Resource Start/Stop Ledger & Measured Runtimes

| Attempt | Resource Name | Zone | Machine / GPU | Start UTC | Stop / Delete UTC | Measured Wall Time | Outcome | Est. Incremental Cost (USD) |
|---:|---|---|---|---|---|---:|---|---:|
| 1 | `morphot-s04-pilot` | `us-central1-f` | `n1-standard-4` + `1x T4` (`100 GB` auto-delete) | `2026-12-20T16:47:36Z` | `2026-12-20T16:48:39Z` | `63 s` (`1.05 min`) | SSH + T4 verified; Windows `pscp` rejected `~/` path; deleted cleanly by `finally` block | `~$0.010` |
| 2 | `morphot-s04-pilot` | `us-central1-f` | `n1-standard-4` + `1x T4` (`100 GB` auto-delete) | `2026-12-20T16:50:33Z` | `2026-12-20T16:56:52Z` | `379 s` (`6.32 min`) | Checkpoint verified (`42.6s`) & 128 tiles cropped; `transformers` hit broken system `torchaudio` ABI; deleted cleanly by `finally` block | `~$0.058` |
| 3 | `morphot-s04-pilot` | `us-central1-f` | `n1-standard-4` + `1x T4` (`100 GB` auto-delete) | `2026-12-20T16:58:24Z` | `2026-12-20T17:06:47Z` | `503 s` (`8.38 min`) | **COMPLETE (`all_gates_passed=True`)**; `12 KB` JSON pulled; deleted cleanly by `finally` block | `~$0.077` |
| **Total** | **Ephemeral only** | `us-central1-f` | `1x NVIDIA T4` | `16:47:36Z` | `17:06:47Z` | **`945 s` (`15.75 min`)** | **Deleted; 0 running VMs, 0 new disks** | **`~$0.15 USD`** |

- **Storage & egress:** Ephemeral auto-delete `100 GB pd-balanced` disk (`< $0.004`), outbound egress `12 KB` JSON (`$0.000`).
- **Remaining spending headroom:** `~$49.85` of `$50.00` ceiling (`< 0.3%` utilized).

---

## 3. Real-Image-Only `Midnight-12k` T4 GPU Pilot Measurements (`engineering_check_only=True`, `uses_rna=False`)

- **Checkpoint:** `kaiko-ai/midnight` rev `adc6b15679c981cce6f9b018bbad09d16eeeda9f` (MIT, ungated, `4,546,005,432 B`, exact SHA-256 `52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1`).
- **Tiles:** `128` real `256×256×3` H&E tiles (`32` per TMA across `TMA1`–`TMA4`, `8` primary donors, `0` RNA files).
- **Determinism & integrity:**
  - Repeated inference (`batch=4`): `bitwise_identical=True`, `max_abs_diff=0.0`, `min_cosine_sim=1.0`.
  - Crash-resumable extraction: `bitwise_identical=True`, `max_abs_diff=0.0`.
  - Batch-size invariance (`batch=4` vs `batch=16`): `max_abs_diff=9.75e-5`, `min_cosine_sim=0.9999999972`, `passed=True`.
  - Feature collapse check (`128 × 3072`): `0` non-finite, `0` dead dims, `effective_rank=32.46`, `mean_pairwise_cosine=0.4877`, `passed=True`.
  - Scale sensitivity (`fov_preserving_resize_224` `54.4 µm` vs `center_crop_224` `47.6 µm`): `mean_cosine=0.8664`, `min_cosine=0.5058`, `max_abs_diff=1.3167`.
  - Donor-disjoint slide probe (`4` TMAs, `8` donors, `49` permutations): `donor_balanced_accuracy=0.125` (chance `0.25`, `p=0.58`).
- **Measured T4 GPU fp32 throughput & full-extraction projections:**
  - Measured throughput: `4.45–4.93 tiles/s` fp32 (`4,667 MB` peak VRAM at batch `16`, `6,755 MB` at batch `32`).
  - Projected full primary extraction (`28,517` tiles, T4 fp32): `~106.7 min` (`~$0.96 USD` est.).
  - Projected full B1 extraction (`56,707` tiles, T4 fp32): `~212.2 min` (`~$1.91 USD` est.).

---

## 4. Verified Shutdown & Zero Remaining Billable Infrastructure

Verified post-deletion via `gcloud compute instances list --project=agrosbio` and `gcloud compute disks list --project=agrosbio` at `2026-12-20T17:08Z`:
- **Running instances created during `s04`:** `0` (`morphot-s04-pilot` deleted).
- **Pre-existing user instances:** `17 / 17` remain `TERMINATED` and untouched.
- **Newly created persistent disks remaining:** `0` (`18 / 18` pre-existing user-owned disks preserved untouched).
- **Remaining billable resources created during `s04`:** **None.**
