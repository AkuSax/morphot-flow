# Vision stream summary (P0, partial)

**Status (coordinator update, 2026-12-16): extraction done.** All 24 outputs (12 slides, Phikon and untrained ViT-B/16, 27,923 spots each) were made after the lock and verified by the coordinator. See `gcp_run.md`.

**Development encoder: `owkin/phikon`** (ViT-B/16, 768-d CLS). Revision `057cc029...`; `model.safetensors` 345,579,424 bytes, SHA256 `d01642bf...`. Preprocessing: 224 px, ImageNet mean/std, no crop, so the 224 px 0.5 um/px patches are unchanged.

**Licence (`LICENSE.txt`, read 2026-12-16):** "Non-Commercial" means research by non-profit entities. Producing and sharing Results for Non-Commercial purposes is allowed under the same ShareAlike terms, with attribution to Owkin. Owkin's prior approval is needed only for uses that are not Non-Commercial. Results are defined broadly, so derived embeddings fall under these terms. The user approved non-profit research use and the download on 2026-12-16.

**Control:** `untrained_vitb16` is a seeded (48317) random-init ViT-B/16 with Phikon's config.

**Driver:** `streams/vision/run_slides.py` is lock-gated and resumable. Phikon and control outputs refuse to mix. 32 fixture tests pass.

**Patch audit** (`patch_audit.csv`): 12 slides, 224 px, 0.5 um/px. ST spots without patches: MEND36 1,185; TENX152 173; TENX70 118. A common support mask is required.

Caveat: scoring belongs to the methods stream. The CLS token choice is unverified. Reuse the saved untrained embeddings, since regenerated weights differ by platform.

**ImageNet comparator (2026-12-17):** `facebook/dino-vitb16`, Apache-2.0, 12 slides via `streams/vision/imagenet_dino.py`. Rows and transform match Phikon.

**CellViT Step 0 (2026-12-17):** failed. Best F1 0.63, class agreement 0.69 (`cellvit_step0/`). Retest: TENX152 reproduces exactly with CellViT-256-x40, TENX29 with SAM-H-x40 (../STAGE2A_RETEST.md).
