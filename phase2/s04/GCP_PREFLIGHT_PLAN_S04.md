# GCP Pre-Provisioning Inventory, Cost Comparison, and Compute Placement Plan (`s04`)

- **GCP Project:** `agrosbio` (account: `as22836@nyu.edu`)
- **Authorized Spending Ceiling:** USD `$50.00` incremental (ceiling, not target)
- **Inventory Timestamp:** 2026-12-20T16:38Z

## 1. Pre-Existing Resource Inventory (`agrosbio`)

- **Compute instances:** `17 / 17` pre-existing instances are `TERMINATED` (`0` running).
  - Prior MorphOT `b1-s01` CPU VM: `unico-cpu-20261021` (`us-central1-c`, `n2d-highcpu-80`, `TERMINATED`, `40 GB` `pd-balanced`).
  - All other 16 instances belong to unrelated user projects (`appsearch`, `igv`, `p1c`, `qcfm`, `cpgpt`, `icl`) and will **not** be started, modified, or deleted.
- **Persistent disks:** `18` existing user-owned disks (`READY`), all preserved untouched.
- **Cloud Storage buckets:** `gs://agrosbio-icl-runs/`, `gs://agrosbio-ig-artifacts/` (unrelated projects, untouched).
- **Available `us-central1` quotas (`usage / limit`):**
  - `CPUS`: `0 / 200`, `N2D_CPUS`: `0 / 200`, `N2_CPUS`: `0 / 200`, `C2_CPUS`: `0 / 100`
  - `NVIDIA_T4_GPUS`: `0 / 4`, `NVIDIA_L4_GPUS`: `0 / 8`, `NVIDIA_A100_GPUS`: `0 / 1`, `NVIDIA_A100_80GB_GPUS`: `0 / 1`
  - `INSTANCES`: `11 / 720`, `SSD_TOTAL_GB`: `2,520 / 20,480`

## 2. Workload Placement Comparison (Local CPU vs. GCP CPU vs. GCP GPU)

| Workload | Hardware Suitability | Local 16-CPU (Est.) | GCP CPU (`n2d-highcpu-80`, ~$2.40/hr) | GCP GPU (`n1-standard-4 + 1x T4` ~$0.54/hr or `g2-standard-4 + 1x L4` ~$0.71/hr) | Selected Placement |
|---|---|---:|---:|---:|---|
| **Full Protocol-Equivalent Synthetic Qualification** (Option A double run = 60 fold-draws + Option B double run = 70 fold-draws; 343/336 genes, rank-16 PCA, 100-cell mixtures, 13 methods, sklearn `MLPRegressor`) | **CPU-only** (`sklearn` L-BFGS does **not** use GPU) | **~5–6 min** parallel (`12` workers), **`$0.00`** | ~3.5 min incl. VM boot/transfer, ~$0.15 | GPU unused (slower on 4 vCPUs) | **Local 16-CPU parallel** (`$0.00`, zero transfer overhead) |
| **Bounded Real-Image-Only `Midnight-12k` Encoder Pilot** (64 tiles across `TMA1`–`TMA4`, `256->224` resize, `batch=4` vs `16`, 2-pass reproducibility, collapse, scale sensitivity, donor-disjoint slide probe; **zero RNA**, public MIT weights + 4 public GEO H&E `.tif.gz` fetched directly on VM) | **PyTorch CUDA GPU-accelerated** (1.14B-param ViT-g/14 DINOv2) | ~2–3 hours (4.55 GB HF download at 0.5–1 MB/s + slow CPU ViT-g) | ~12 min CPU (4.55 GB download + ~2.07 tiles/s; no GPU measurement), ~$0.48 | **~8–12 min total**, **~$0.10–$0.15**, measures real GPU throughput & VRAM | **Ephemeral GCP GPU VM** (`g2-standard-4` L4 or `n1-standard-4 + T4` in `us-central1`) |

## 3. Bounded Runtime & Automatic Shutdown Safeguards

- **VM Name:** `morphot-s04-pilot` (ephemeral, `--boot-disk-auto-delete`, Deep Learning / Ubuntu PyTorch GPU image, `us-central1`).
- **Hard Maximum Runtime:** `30 minutes` (`sudo shutdown -h +30` scheduled immediately upon SSH startup).
- **Maximum Cost Exposure (30-min cap):** `< $0.36 USD` (expected actual runtime `~10 min` = `~$0.12 USD`, `< 0.3%` of `$50.00` ceiling).
- **Data & Scientific Boundaries:**
  - Zero local biological datasets transferred to GCP (4 public GEO H&E-only `.tif.gz` files downloaded directly from NCBI GEO; zero Xenium transcript/RNA files ever downloaded or opened).
  - Public ungated MIT `kaiko-ai/midnight` weights (`adc6b15679c981cce6f9b018bbad09d16eeeda9f`) downloaded directly from HuggingFace with SHA-256 verification (`52c14f20386ca17c2af8a7bf32c31c352668a8fbf6aefc88d86be6eaa0c72ca1`).
  - Zero real RNA, zero donor outcomes, zero model fitting, zero private donor identifiers.
- **Shutdown & Cleanup Procedure:** Immediately after pulling back the compact JSON benchmark report (`< 50 KB`), delete `morphot-s04-pilot` via `gcloud compute instances delete morphot-s04-pilot --zone=<zone> --project=agrosbio --quiet` and verify via `gcloud compute instances list --project=agrosbio` and `gcloud compute disks list --project=agrosbio` that zero running instances and zero newly created disks remain.
