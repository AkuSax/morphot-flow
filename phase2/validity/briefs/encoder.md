# Brief: encoder (`encoder-s01`)

Read `AGENTS.md`, `phase2/validity/CONTRACT.md`, `phase2/b1/encoder_bench.py`, `phase2/b1/REPORT.md`, and this brief. Own `phase2/validity/encoder/encoder-s01/` and ignored `local/phase2/encoder-s01/`. Do not edit shared files, commit, delegate, or manage cloud resources. Never train an image-to-RNA model or inspect Phase 1 outcomes. Keep real donor/sample IDs out of committed files.

## Tasks

1. **Encoder provenance & transform audit:**
   - Investigate `Midnight-12k` (`kaiko-ai/midnight`) and at least one credible alternative (e.g., `Phikon-v2`, `CTransPath`, `UNI`/`UNI2-h`, `H-optimus-0`/`Prov-GigaPath` — check `local/phase2/b1-s01/encoders/` read-only and public Hugging Face / GitHub / paper sources).
   - Check original papers, model cards, code, weight licenses, and training transforms separately.
   - Cite sources for physical scale, field of view, resize, crop, normalization, output layer, and checkpoint hash.
   - Distinguish documented training scale from an inferred scale. Do not infer training scale from input dimensions.
2. **Physical FOV & geometry:**
   - Calculate the physical field of view from 256 pixels at 0.2125 µm per pixel (`54.4` µm × `54.4` µm).
   - Explain what resizing preserves and what cropping changes. Specify how to keep image and RNA footprints consistent.
   - If scale remains unknown, report the uncertainty and propose a prespecified sensitivity test.
3. **Frozen inference benchmark (small, CPU-safe):**
   - For permitted checkpoints (note: `local/phase2/b1-s01/encoders/midnight/model.safetensors` is partial 259 MB; if a permitted checkpoint is not locally complete, either download a small permitted checkpoint or run a small benchmark only if fast and within local disk/memory, or report exact blocker and test pipeline on deterministic synthetic fixtures + whatever permitted weights are available; do not run full extraction).
   - Check reproducibility, shape, finite values, collapsed features, padding, and throughput across all four slides.
   - Use no RNA to select an encoder.
   - Estimate complete extraction time and storage from measurements. Separate CPU measurements from GPU estimates.
   - Recommend one encoder or state the exact unresolved condition. Defer full extraction until selection.

## Deliverables

- `phase2/validity/encoder/encoder-s01/{__init__.py, SUMMARY.md, REPORT.md, findings.json, test_*.py}`
- Include reproducible commands, limitations, evidence that could reverse your recommendation, and separate `measured`, `documented`, `inferred`, and `unknown` claims.
- Validate with `.\run.ps1 python -m phase2.validity.handoff check encoder-s01`.
