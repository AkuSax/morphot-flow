# Shared contract

Run commands from the root. Use config/plan.json as the shared plan. Python modules may import core.eval and tools.project. Doctor validates the local pilot only. New downloads and large outputs go under ignored local/<stream>/. Read only the inputs named in the assignment. Leave other streams untouched.

## Handoffs

- results/data/cohort.csv — slide_id,organ,study_id,donor_id,identity_status,role,eligible,reason,n_spots. One row per candidate. Blank donor means unknown. Use development or replication for role. Use 1 or 0 for eligibility. Stable canonical study IDs determine splits.
- Per-slide files in local/data/<slide_id>/ use spot_ids.npy (unique Unicode barcodes), xy_um.npy (N by 2), genes.npy (unique Unicode symbols), counts.npz (SciPy CSR), cells.npy (N by 28, pilot ordering). Include metadata.json with physical units, source revision, input and output hashes. Never use pickle. Load existing inputs by path. Thin slices are fine if explicitly labeled.
- local/vision/<encoder>/<slide_id>/ uses spot_ids.npy, embeddings.npy (N by D finite float32), metadata.json with weight and transform hashes, slide ID and row digest. Join by exact barcode and slide ID. Refuse duplicates and report missing keys. Do not silently truncate. Image-only encoding.
- results/<stream>/scores.csv for model runs — organ,study_id,slide_id,panel_sha256,rows_sha256,method,pcc,n_spots,n_genes,n_degenerate,seed. One row per method and slide for the locked primary seed. Keep per-gene predictions, gene IDs and split membership under local/<stream>/. Save training ID and panel hashes in a run manifest. SHA256 for ordered strings uses UTF-8 with one newline after every ID. Reruns use a new run folder and refresh the small summary files after validation.
- Cite raw source URLs or DOIs for literature and metadata claims. Do not redistribute gated data. Include software versions, seeds, exact command, Git revision or source hashes, input digests and any exclusions in evidence.

## Close one assignment

Write results/<stream>/summary.md and any compact evidence. Run your tests. Then run the following, replacing the values.

```powershell
.\run.ps1 python -m tools.receipt data partial --finding "What was measured" --command "Exact rerun command" --limitation "What remains uncertain" --next "Next action"
.\run.ps1 check data
```

The helper hashes every compact file in your results directory except receipt.json. Refresh after any change. Complete means the assigned stage was executed and checked. Partial means useful work remains. Blocked requires a specific failed prerequisite. The coordinator verifies scientific sufficiency separately and records the stage in results/runs.jsonl. A valid receipt alone cannot establish feasibility.
