# Phikon runbook (owkin/phikon, development encoder)

Status: user approved the Owkin licence for non-profit research use and the download on 2026-12-16. The coordinator has placed the weights in `local/vision/weights/phikon`, and `verify` reports PINNED OK. Extraction waits for the frozen lock `config/lock-phikon-dev-v1.json`, which the coordinator writes. Nothing here has been extracted from real weights.

## Pinned artefacts (`streams/vision/phikon.py`)
- Repo `owkin/phikon`, revision `057cc0295895c2df3dd7681a89680da6015cbefe`, anonymous download.
- `model.safetensors`: 345,579,424 bytes, SHA256 `d01642bfeb683c6b039622eca273e0a8e4208065a4595b63edba178c1c4cfa68` (HF LFS metadata).
- `config.json` SHA256 `5348a14c...`; `preprocessor_config.json` SHA256 `c7dd6458...` (raw-file digests, fetched 2026-12-16).
- Preprocessing: size 224, mean (0.485,0.456,0.406), std (0.229,0.224,0.225), no crop key. Our patches are 224 px at 0.5 um/px, so resize is an identity and the field of view does not change. The adapter refuses any other size.
- Embedding: CLS token of `last_hidden_state`, 768-d float32. The README does not name the token, so this is UNVERIFIED against the paper.
- ViT-B/16, 85.8 M parameters (README). Safetensors only, no pickle.

## Licence (Owkin, `LICENSE.txt`, github.com/owkin/HistoSSLscaling, read 2026-12-16)
- "Non-Commercial" means research by non-profit entities. Producing and sharing Results for Non-Commercial purposes is allowed, under the same ShareAlike terms and with attribution to Owkin.
- Owkin's prior approval is needed only for uses that are not Non-Commercial.
- "Results" is defined broadly (any results, discovery or creation from using the Licensed Material, excluding Derivative Works). Derived embeddings are likely Results, so they fall under the Non-Commercial share-alike terms.
- Rights are personal and non-assignable. The user confirmed non-profit status when approving on 2026-12-16.

## Overlap with the 12 bowel slides (`results/data/source_map.csv`)
- No listed source is TCGA. Sources are Bergenstrahle 2022 (MEND33/36), Mirzazadeh 2023 (MEND91/92), COLON MAP (MISC42/52), Oliveira 2024 and 10x public datasets (TENX152/29/49/70), and Valdeolivas 2023 (ZEN38/45).
- Phikon was trained on 40 M TCGA tiles (model card). The ST H&E sections are not TCGA WSIs, so identity overlap is unlikely. Patient-level overlap is UNVERIFIED and would need TCGA barcode matching.

## Commands (Windows PowerShell, repository root)
1. Verify pins (refuses on any mismatch): `.\run.ps1 python -m streams.vision.phikon verify --weights-dir local\vision\weights\phikon`
2. Only if the weights are absent. Anonymous, weights only, pinned revision:
   `$env:HF_HUB_CACHE="local\vision\hf_cache"`
   `.\run.ps1 python -c "from huggingface_hub import snapshot_download as s; s(repo_id='owkin/phikon', revision='057cc0295895c2df3dd7681a89680da6015cbefe', local_dir=r'local\vision\weights\phikon', allow_patterns=['config.json','preprocessor_config.json','model.safetensors'])"`
   `Set-Content -Path "local\vision\weights\phikon\REVISION" -Value "057cc0295895c2df3dd7681a89680da6015cbefe" -NoNewline`
3. After the coordinator writes `config\lock-phikon-dev-v1.json`, extract all 12 slides in one resumable run (batch 8; add `--ids-dir DIR` for frozen barcode lists `<slide>.txt`):
   `.\run.ps1 python -m streams.vision.run_slides --encoder phikon --lock config\lock-phikon-dev-v1.json --weights-dir local\vision\weights\phikon --batch-size 8`
4. Control, same driver: `.\run.ps1 python -m streams.vision.run_slides --encoder untrained_vitb16 --lock config\lock-phikon-dev-v1.json --batch-size 8`. This is the untrained ViT-B/16 with Phikon's config, seed 48317, and its outputs are labelled as a control.
5. Per-slide check: `.\run.ps1 python -m streams.vision.phikon check --slide SLIDE`
Outputs: `local/vision/<encoder>/<slide>/{spot_ids.npy, embeddings.npy, metadata.json}` and `local/vision/<encoder>/progress.txt`. Phikon and untrained outputs live in separate folders and refuse to mix.

## Time, disk, memory (estimates)
- Time: about 1.6 h for 12 slides on this CPU (ViT-B/16, 27,923 patch-covered spots, median 5.0 img/s, random-init timing in `benchmark.csv`). The control costs the same again.
- Memory: fixture ViT-B/16 forward, batch 8, measured peak working set 835 MB. The driver uses batch 8 and stays below 1.5 GB.
- Disk: weights 346 MB, HF cache copy about 346 MB, final embeddings about 86 MB per encoder, transient chunks about 86 MB.

## Verification done without weights
`python -m unittest discover -s streams/vision/tests -t . -p "test_*.py"` runs 32 tests on labelled random-init fixtures. These cover output shape, float32, determinism, the pinned transform, hash and revision refusal, barcode order, resume, fixture refusal to write to `local/vision/phikon`, the untrained digest check, encoder-mix refusal, lock refusal (missing, wrong hash, empty or foreign code entries), and driver resume with corruption refusal.

## Removal
- Remove the weights, cache and outputs: `Remove-Item -Recurse -Force local\vision\weights, local\vision\hf_cache, local\vision\phikon, local\vision\untrained_vitb16 -ErrorAction SilentlyContinue`
- Confirm nothing tracked changed: `git status --short`. Nothing is written outside `local/vision`.
