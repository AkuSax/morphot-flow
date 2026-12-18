# GCP run: frozen Phikon and untrained control

Status: complete. 24 of 24 slide-encoder outputs verified (metadata hashes, patch barcodes, shape, dtype, finiteness). No failures.

## Times (UTC, 2026-12-16)
- VM start 15:37. Guest shutdown timer scheduled 15:37:52 for 18:07:52 (150 min). An earlier start (15:35) was stopped after SSH was refused.
- Upload (13 resumable parts) about 7 min; setup about 6 min.
- Run 15:55:48 to 16:12:48 (1015 s wall).
- Cleanup began 16:14:38. VM stopped about 16:15:50. Status TERMINATED at 16:17:39.

## Throughput
- Layout: 5 blocks of 8 physical cores (with SMT siblings), 2 processes per block, 8 threads each. Each TENX70 job had an exclusive block.
- Tuning (random pixels): 5x8 39.8, 10x8 50.9 (chosen), 10x4 48.9 images/s.
- Whole run: 55,846 images, 55.0 images/s.
- Per encoder, images per summed job-second: Phikon 7.1, untrained 8.2.
- Mean CPU busy during extraction: 64.4%.

## Versions and hashes
- Python 3.12.16, torch 2.14.1+cpu, transformers 5.20.2, numpy 2.5.4, h5py 3.16.0. VM: Ubuntu 22.04.5, 80 vCPU.
- Phikon weights d01642bf (verify PINNED OK). Untrained init digest on the VM, used for all 12 slides: f14d9a54 (corrected by the coordinator from the output metadata). The same seed on the Windows laptop gives 9b73d524, so this control must be reused from the saved embeddings, not regenerated on another platform.
- Code bundle 66cd557f (contains frozen lock). Patch tar f6613a6c (checked). Output transfer 9956aab2.

## Portability (ZEN45, 328 rows, local CPU)
- Max absolute difference 6.0e-06. Minimum per-spot cosine 0.99999999999988. Barcode order identical.

## Cost
- About 41 min of instance time. At $2.495 to $2.79/h (aggregator figures, unverified against the official page), about $1.7 to $1.9. Disk negligible.

## Cleanup
- ~/morphot_job removed on the VM. VM TERMINATED at 16:17:39.
