# GCP Cost Reduction & Launch Guide (`hande-519404` & `agrosbio`)

*Updated: 2026-12-31*

This guide documents the December 2026 GCP spend audit and the concrete rules for keeping GPU and storage costs low going forward.

---

## 1. Project Separation: Use `hande-519404` for New H&E / MorphOT Runs

Per board decision `X20261231-2d6974`:

- **All new Akul (`AkuSax` / `as22836@nyu.edu`) H&E and MorphOT VM launches MUST use `--project=hande-519404`** (display name `HandE`, `$500/month` budget cap).
- **Shared data bucket stays the same:** `1055931643914-compute@developer.gserviceaccount.com` already has `roles/storage.objectAdmin` on `gs://agrosbio-morphot-data`. Running in **`us-central1`** gives **$0 GCS egress**.
- **`agrosbio`** is reserved for Bowman's runs once existing `morphot-d016-*` workers finish.

---

## 2. December 2026 Spend Audit Summary (Why Costs Spiked)

Reconstructed from December 2026 GCE Cloud Audit Logs + GCP list pricing (`us-central1` baseline):

- **Total Dec 2026 estimated compute:** ~$1,711 across `agrosbio` (concentrated in Dec 26–31: Dec 30 ~$468, Dec 31 ~$426).
  - `morphot-d016-*`: ~$685 (20 VMs; 431h Spot A100 + **48h on-demand STANDARD A100s** `morphot-d016-20`/`21` at ~$210 alone).
  - `liver-*`: ~$404 (168h, mostly `g4-standard-48` Flex-Start).
  - `morphot-icml-*`: ~$161; `morphot-d015-*`: ~$73; other `morphot-*`: ~$251.
- **Persistent disk waste:**
  - 14 × 850 GB `pd-ssd` boot disks on `morphot-d016-*` = **~$65/day** ($1,964/mo run rate).
  - 15 old `TERMINATED` Oct–Dec VMs + 1 unattached 200 GB `pd-ssd` were burning **~$452/month** while idle (cleaned up on 2026-12-31).

---

## 3. Mandatory Cost-Cutting Rules for All New VMs

### A. Always use Spot, and do NOT use 80 GB A100 (`a2-ultragpu-*`) unless absolutely needed
- **A100-40GB (`a2-highgpu-1g`):** Spot ~$1.10/hr vs On-Demand ~$3.67/hr (**70% cheaper**).
- **A100-80GB (`a2-ultragpu-1g`):** Spot ~$1.52/hr vs On-Demand ~$5.07/hr (~38% pricier than 40 GB A100 even on Spot, and **4.6× pricier** on-demand vs Spot 40 GB).
- **No 80 GB A100s unless strictly required:** Default to `a2-highgpu-1g` (40 GB A100) or L4 (`g2-standard-*`). Only use `a2-ultragpu-1g` (80 GB A100) if a workload demonstrably OOMs on 40 GB after batching/mixed-precision/streaming optimizations, and with explicit owner approval.
- **Checkpoint to GCS every 15–30 minutes** so Spot preemptions lose negligible work.
- Do **not** silently fall back to `STANDARD` on Spot stockout without explicit owner approval.

### B. Do NOT provision large persistent disks or `pd-ssd` per worker
You almost never need an 850 GB persistent disk on each GPU worker when the dataset already lives in `gs://agrosbio-morphot-data` in `us-central1` (**$0 same-region egress**):

| Disk / Storage Option | Rate (`us-central1`) | 850 GB / worker | 150 GB / worker |
|---|---:|---:|---:|
| **`pd-ssd`** *(avoid for batch workers)* | $0.17 / GB-mo | **$144.50/mo** ($65/day for 14 workers) | $25.50/mo |
| **`pd-balanced`** *(default choice)* | $0.10 / GB-mo | $85.00/mo | **$15.00/mo** (90% cheaper than 850 GB `pd-ssd`) |
| **`pd-standard`** *(light I/O / CPU VMs)* | $0.04 / GB-mo | $34.00/mo | **$6.00/mo** |
| **GCS Standard** (`us-central1`) | $0.02 / GB-mo | $17.00/mo (shared once, not ×14) | — |
| **Disk Snapshot** *(archiving stopped VMs)* | ~$0.026 / GB-mo | ~$22/mo (compressed) | ~$4/mo |

**Disk hygiene rules:**
- **Size boot disks to 100–200 GB `pd-balanced`** (or `pd-standard` for CPU jobs). Only copy the current fold/shard to local disk and clean it up between folds — do not mirror the entire multi-hundred-GB dataset onto every worker's `pd-ssd`.
- **Use Local SSD for heavy scratch**, not `pd-ssd`, if a job genuinely needs high-IOPS temp space.
- **Always set `--boot-disk-auto-delete`** so deleting a VM never leaves orphaned disks billing silently.
- **Don't keep `TERMINATED` VMs with large disks for >48 hours:** Persistent disks bill 24/7 even while the VM is stopped. If you need to keep a stopped VM's environment, take a snapshot (~85% cheaper than `pd-ssd`) and delete the VM + disk.
- **Audit unattached disks weekly:** `gcloud compute disks list --project=<PROJECT> --filter="-users:*"`.

### C. Always set a hard TTL + auto-delete on batch VMs
- Always pass:
  - `--boot-disk-auto-delete` (so deleting a VM never leaves orphaned disks behind)
  - `--max-run-duration=<Xh>` and `--instance-termination-action=DELETE` (so finished or hung workers self-delete instead of billing GPU/SSD indefinitely)
- Never leave `TERMINATED` VMs sitting with large attached disks. If you need to preserve state, take a snapshot (~$0.026/GB-mo — **85% cheaper** than `pd-ssd`) and delete the VM + disk.

### D. Cap concurrency & verify before scaling
- Run a **1–2 worker timing gate** first and compute projected total dollars before fanning out.
- Stay within the **`$500/month`** cap on `hande-519404` (budget alerts fire at `$250`, `$450`, `$500` — note GCP budgets alert only and do **not** auto-stop VMs).

---

## 4. Recommended `gcloud` Launch Template (`hande-519404`)

```bash
gcloud compute instances create WORKER_NAME \
  --project=hande-519404 \
  --zone=us-central1-f \
  --machine-type=a2-highgpu-1g \
  --accelerator=type=nvidia-tesla-a100,count=1 \
  --provisioning-model=SPOT \
  --instance-termination-action=DELETE \
  --max-run-duration=12h \
  --maintenance-policy=TERMINATE \
  --boot-disk-size=150GB \
  --boot-disk-type=pd-balanced \
  --boot-disk-auto-delete \
  --scopes=storage-rw \
  --labels=board-person=akusax,board-question=QID
```

---

## 5. Additional Owner-Level Guardrails (GCP Console)
1. **GPU Quotas on `hande-519404` & `agrosbio`:** Cap on-demand A100 quota at `0`–`1` and Spot A100 quota at `4`–`8` so runaway fan-outs are blocked at the API level.
2. **BigQuery Billing Export:** Enable standard usage export under Billing → Billing export for exact SKU- and label-level spend tracking.
