# Encoder validity audit (`encoder-s01`)

Status: **partial**. No image-to-RNA model was trained, no RNA was used to select an encoder, and full B1 feature extraction remains deferred pending user selection.

## Question

Which frozen pathology foundation encoder is legally and technically valid for GSE250346 B1 (`256 × 256 px` tiles at `0.2125 µm/px`, `56,707` kept tiles across TMA1–4), how does preprocessing affect physical FOV alignment with RNA counts, and what are the measured compute and storage requirements?

## Evidence inventory

| Artifact | Class | Note |
|---|---|---|
| `local/phase2/b1-s01/encoders/hf_meta.json` | measured | Pinned revisions, LFS sizes, and SHA-256 hashes for 12 public/gated checkpoints |
| `local/phase2/b1-s01/encoders/midnight/model.safetensors` | measured | Partial local file: `259,911,680` of `4,546,005,432` bytes (`5.72%`) |
| `local/phase2/b1-s01/encoders/midnight/config.json` & `README.md` | documented | `Dinov2Model`, `hidden_size=1536`, `patch_size=14`, `40` layers, `MIT`, mean/std `(0.5, 0.5, 0.5)` |
| `local/phase2/b1-s01/vm/encoders/bench_t40.json` & `bench_t80.json` | measured | VM CPU (`x86_64`, `torch 2.14.1+cpu`) fp32 benchmarks on 128 tiles, batch 32 |
| `local/phase2/b1-s01/encoders/owkin_phikon-v2.README.md` | documented | `ViT-L/16`, `20×` (`0.5 µm/px`), `224 × 224` px, Owkin non-commercial license |
| `phase2/b1/encoder_bench.py` & `phase2/b1/REPORT.md` | measured | Extraction recipe (`Resize` 256→224, `[CLS, mean patch]`, `3,072-d`) and B1 tile totals |
| Karasikov et al. (2025), `arXiv:2504.05186` | documented | Multi-scale WSI pre-training at `2, 1, 0.5, 0.25 µm/px` on `256 × 256` tiles |

No Phase 1 outcomes or real donor/sample identifiers were accessed or recorded.

## Assessment

### 1. Encoder provenance, license, and training scale

| Encoder | Repo (revision prefix) | Access | Weight license | Code license | Documented scale | Embed dim | Weights |
|---|---|---|---|---|---|---|---|
| **Midnight-12k** | `kaiko-ai/midnight` (`adc6b156`) | Ungated | **MIT** | Apache-2.0 (`transformers`) | `2, 1, 0.5, 0.25 µm/px` (`arXiv:2504.05186`, documented) | 3,072 (`[CLS, mean]`) | 4.55 GB |
| Phikon-v2 | `owkin/phikon-v2` (`2ae989a9`) | Ungated | Owkin non-commercial | Apache-2.0 (`transformers`) | `0.5 µm/px` / 20× (`arXiv:2409.09173`, documented) | 1,024 (`CLS`) | 1.21 GB |
| UNI2-h | `MahmoodLab/UNI2-h` (`d517a8dd`) | Gated (academic) | CC-BY-NC-ND 4.0 | Apache-2.0 (`timm`) | `0.5 µm/px` / 20× (model card, documented) | 1,536 | 2.73 GB |
| CTransPath (port) | `1aurent/swin_tiny...` (`61bba4fa`) | Ungated | GPL-3.0 | GPL-3.0 | Unspecified / unknown in model card | 768 | 0.11 GB |

**Correction to `b1-s01` prior note (`documented`):** `b1-s01` noted that Midnight-12k's Hugging Face model card omits training magnification and therefore treated its scale as unverified. Inspecting the primary paper (`arXiv:2504.05186`, Karasikov et al., 2025) shows that Midnight pre-training explicitly samples `256 × 256` tiles uniformly across **`2, 1, 0.5, and 0.25 µm/px`**. Because the model card snippet lists `Resize(224) → CenterCrop(224) → Normalize((0.5,0.5,0.5),(0.5,0.5,0.5))`, we did *not* infer scale from input dimensions; the scale comes directly from the paper. However, the card does not separate per-variant tables for `Midnight-12k` vs `Midnight-92k`, so confirming exact `Midnight-12k` checkpoint parity against the paper remains an unresolved minor verification item.

### 2. Physical FOV and resize vs crop geometry (`measured` / exact arithmetic)

- Native B1 tile: `256 px × 0.2125 µm/px = 54.4 µm × 54.4 µm`.
- **Resize `256 → 224` (no crop, used in `encoder_bench.py`):** preserves the full **`54.4 µm × 54.4 µm` FOV** (`100%` area retained, exact match to the RNA count tile). Effective pixel size becomes `256 × 0.2125 / 224 = 0.242857 µm/px` (`+14.3%` coarser than native; **`-2.86%`** relative to Midnight's finest `0.25 µm/px` training scale).
- **Center-crop `256 → 224` (no resize):** preserves native `0.2125 µm/px` but shrinks FOV to `47.6 µm × 47.6 µm`, retaining only `(224/256)^2 = 76.56%` of area and discarding **`23.44%`** of boundary tissue whose RNA transcripts remain in the `54.4 µm` tile vector. Center-cropping must *not* be used without re-aggregating RNA counts to the cropped box.
- **Relative to 20× models (`0.5 µm/px`):** `0.2429 µm/px` is **`-51.4%`** (roughly `2×` finer) than Phikon-v2 / UNI2-h training resolution (`112 µm × 112 µm` FOV at `224 px`).
- **Prespecified image-only sensitivity test (`proposed`):** Before full extraction, compare frozen image-only feature cosine stability and effective rank across three physical scales on a deterministic tile subset from all 4 TMAs: (a) resized `54.4 µm` (`0.2429 µm/px`), (b) padded/expanded `64.0 µm` (`0.25 µm/px` native `256 px`), and (c) coarser `112 µm` (`0.5 µm/px`). Use **zero RNA** for this check.

### 3. Frozen inference benchmark and resource estimates

- **Local checkpoint check (`measured`):** `local/phase2/b1-s01/encoders/midnight/model.safetensors` is `259,911,680` bytes vs expected LFS size `4,546,005,432` bytes (`5.72%`, SHA-256 `52c14f20386c...72ca1`). Therefore local weight inference could not be executed without downloading `~4.3 GB` over a slow link.
- **VM CPU benchmark (`measured` on 128 tiles, single sample, fp32, batch 32):**
  - 40 threads: `82.76 s` inference (`1.547 tiles/s`), `read_s = 1.73 s`, `load_s = 0.88 s`, `finite = true`, `embed_dim = 3,072`, `1,136,480,768` params.
  - 80 threads: `61.97 s` inference (`2.066 tiles/s`), `read_s = 1.73 s`, `load_s = 0.93 s`, `finite = true`.
- **Full B1 extraction estimates (separating CPU extrapolations from GPU estimates):**
  - All 24 samples (`56,707` tiles = TMA1 `13,076` + TMA2 `6,204` + TMA3 `22,636` + TMA4 `14,791`):
    - **CPU extrapolation (`inferred` from VM 80-thread rate):** `~7.62 CPU-hours` (40 threads: `~10.18 CPU-hours`).
    - **GPU estimate (`assumption`, not measured here):** `< 15 A100-minutes` (consistent with `b1-s01`).
    - **Storage (exact arithmetic):** `348.4 MB` in fp16 (`6,144 bytes/tile`), `696.8 MB` in fp32.
  - IPF + Control subset only (`28,517` tiles): `~3.83 CPU-hours` (80 threads), `175.2 MB` fp16.
- **Gaps in benchmark (`measured` status):** Reproducibility across two passes, collapsed-feature checks, padding sensitivity, and cross-slide throughput across **all four TMAs** have *not* yet been run on real weights. The utility module implements deterministic checks for these ready for execution once weights are loaded on the VM/GPU.

### 4. Reversal evidence and limitations

- **What would reverse the recommendation:**
  1. Direct confirmation from Kaiko AI authors or code showing `Midnight-12k` specifically excluded `0.25 µm/px` during pre-training.
  2. User granting non-commercial/academic license acceptance for `UNI2-h` or `Phikon-v2` (paired with a documented `0.5 µm/px` wider-FOV extraction design).
  3. Cross-slide real-weight checks revealing non-finite values, collapsed variance, or batch/slide instability in `Midnight-12k`.
- **Limitations:** No real-weight forward pass ran locally (`model.safetensors` is partial). VM benchmarks covered 128 tiles from one sample only, not all 4 TMAs. GPU time is unmeasured.

## Utilities and tests

- [encoder_audit.py](encoder_audit.py): Offline geometry (`fov_um`, `resize_geometry`, `center_crop_geometry`, `scale_mismatch_pct`), license/completeness checks (`is_permissive_ungated`, `checkpoint_completeness`), throughput/storage estimator (`estimate_extraction`), and embedding health/reproducibility checks (`check_embeddings`, `check_reproducibility`).
- [test_encoder_audit.py](test_encoder_audit.py): 16 deterministic stdlib `unittest` tests on synthetic arrays.

Reproducible commands:
```powershell
.\run.ps1 python -W error -m unittest discover -s phase2/validity/encoder/encoder-s01 -p "test_*.py" -v
.\run.ps1 python -m phase2.validity.handoff check encoder-s01
```

## Unresolved dependencies

- Complete `Midnight-12k` checkpoint unavailable locally (`5.72%` downloaded); VM/GPU run needed for real-weight cross-TMA verification (owner: `coordinator`, blocking: `true`).
- User decision on encoder choice and weight license (MIT `Midnight-12k` vs non-commercial `Phikon-v2` / gated `UNI2-h`) (owner: `user`, blocking: `true`).
- Exact confirmation that `Midnight-12k` (TCGA-only) used the identical `2, 1, 0.5, 0.25 µm/px` sampling schedule as `Midnight-92k` (owner: `authors`, blocking: `false`).
- Cross-TMA reproducibility, padding, and collapsed-feature check on real weights (owner: `worker`, blocking: `true`).

## Recommendation

Provisionally retain **`Midnight-12k`** (`kaiko-ai/midnight`, MIT, ungated, revision `adc6b15679c981cce6f9b018bbad09d16eeeda9f`) using pure **resize `256 → 224` (no crop)** and model-card normalization `(0.5, 0.5, 0.5)` to keep the `54.4 µm` image and RNA footprints aligned at `0.2429 µm/px`. Defer full `56,707`-tile extraction until the user selects the encoder and approves a GPU run that first executes cross-TMA reproducibility, collapse, and image-only scale sensitivity checks.
