# Encoder validity audit summary (`encoder-s01`)

- **Status:** `partial` (local full-weight inference blocked; VM benchmark audited; full extraction deferred).
- **Headline:** `Midnight-12k` (`kaiko-ai/midnight`, MIT, ungated) remains the only immediately usable permissive encoder, and its paper (`arXiv:2504.05186`) explicitly documents multi-scale pre-training at **2, 1, 0.5, and 0.25 µm/px**—revising `b1-s01`'s "unverified scale" note based on the model card alone. Resizing B1 tiles (`256 px`, `0.2125 µm/px`, `54.4 µm` FOV) to `224 px` preserves the exact `54.4 µm` RNA footprint at `0.2429 µm/px` (`-2.9%` vs `0.25 µm/px`), whereas center-cropping to `224 px` discards `23.4%` of tile area.
- **Tests:** 16 deterministic offline unit tests passing with `-W error`.
- **Main blocker:** Local `model.safetensors` is partial (`259.9 MB` of `4.55 GB`, `5.72%`), and no cross-slide multi-tile extraction or user encoder approval exists yet.
- **Next action:** User confirms `Midnight-12k` (or grants license/access for an alternative) and approves a GPU extraction run with image-only scale sensitivity check before full B1 extraction.
