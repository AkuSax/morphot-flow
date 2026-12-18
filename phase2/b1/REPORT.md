# B1 provisional dataset · b1-s01, December 18, 2026

Status: **partial, provisional.** B1 was built and replayed on all 24 documented samples. One sample fails the
preregistered panel criterion, and the manual landmark check is pending. No model was trained, and no
embedding was extracted for use. The December 23 decision remains open.
Evidence classes follow [the feasibility contract](../feasibility/CONTRACT.md). Real identifiers stay
in ignored `local/phase2/b1-s01/`. Coded data are in [evidence.json](../runs/b1-s01/evidence.json), and
timings in [compute.json](../runs/b1-s01/compute.json).

## 1. Evidence check (measured)

- `.\run.ps1 python -W error -m tools.suite phase2` passed 155 of 155 tests before this run.
- `python -m phase2.b1.receipt_audit` checked all six sealed receipts against the commits that added
  them: s01 against ec5bcec and s02 against e0b91f1. Each receipt is unchanged since sealing. Its
  file set is complete, with none missing or extra. Every file hash and the contract hash at that commit
  match. The live `handoff verify` fails for the s01 receipts, because s02 workers later changed the
  role directories. The contract foresees this, and the sealed files are preserved in the commits.
- The coordinator report has been corrected. One pilot grid peak was (2, 2) µm, a radial distance of
  2.83 µm, so "within 2 µm" held per axis only. The per-axis criterion, |dx| and |dy| ≤ 4 µm, is
  unchanged. Only the reconstruction-s02 sample was replayed in the feasibility work. The four
  coordinator pilots each ran once.

## 2. Compute placement

| Stage | Where | Why (measured) |
|---|---|---|
| Downloads (18.6 GB public) | VM, direct from NCBI | 94 MB/s on the VM against 3.7 MB/s locally |
| Two reconstruction passes | VM, both concurrently | 80 vCPUs; one process per sample; nested BLAS threads 1; per-pass budget 34 GB |
| Blinded overlays | VM | All inputs present; 366 s |
| Cross-machine replay, verification | Local | 15 samples already computed locally; pilot cache local |
| Encoder benchmark | VM CPU | Weights fetched in 30 s on the VM against about 1 MB/s locally. No GPU VM was started |

The VM (n2d-highcpu-80) was TERMINATED with no jobs when inspected. It ran for 41.2 minutes and
was stopped after the results were verified. It was found stopped and left stopped. VM total until both
passes finished was 1,465 s after job start, including about 5 minutes lost to a downloader bug that is
now fixed and tested. Local end-to-end is estimated at 2.0–2.5 h. The cost estimate is about $1.7 at an
assumed list price, not checked against billing. About 63 MB of compact results came back. Code and a
pseudonymous donor map went up. No credentials, gated data or real donor identifiers were transferred.

## 3. Mapping, inputs and reconstruction

- **Mapping (measured).** The documented links give 24 TMA1–4 samples from 19 donors: 7 IPF, 6
  control and 6 other ILD. 14 donors have one sample and 5 have two. TMA counts are 6, 6, 4 and 8.
  TMA5 and the 21 inferred links are excluded. Other ILD stays descriptive.
- **Inputs (measured).** 48 files, 18,605,431,989 bytes. Every size equals the source
  Content-Length. GEO publishes no checksum for these files, so `source_checksum` is null. Local SHA-256
  values are recorded privately in `fetch.jsonl`. The 31 files hashed on both machines are identical.
- **Panel (measured).** The 343 names are sorted, with contract SHA-256
  `ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`. 23 samples match it exactly.
- **Corrected labels (documented, not measurable here).** These are the current GEO files, which the
  GEO README describes as carrying corrected labels. Content alone cannot confirm the label version.
- **Image scale (measured).** TIFF tags give 0.2125 µm per pixel on all 24 samples.

Coded results, pass 1 on the VM. Peaks use a ±40 µm grid in 2 µm steps. The criterion is per axis.

| Code | TMA | Group | Genes | Peak dx, dy µm | Radial µm | Sub-grid µm (radial) | r peak / zero / median | Padding tx | Tiles kept | In kept | Zero tiles | Replay | Cross-machine | Pilot | All automated |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B01 | 1 | Control | 343 | 2, 2 | 2.83 | 1.75, 1.96 (2.63) | 0.432 / 0.421 / 0.121 | 0.0% | 346 of 3,520 | 54% | 0 | yes | yes | yes | yes |
| B02 | 1 | Control | 343 | 0, 0 | 0.0 | 0.54, 0.71 (0.89) | 0.447 / 0.447 / 0.147 | 0.0% | 1,169 of 3,168 | 80% | 0 | yes | yes | — | yes |
| B03 | 1 | IPF | 343 | 0, 0 | 0.0 | 0.11, -0.41 (0.42) | 0.302 / 0.302 / 0.1 | 0.0% | 1,872 of 5,280 | 79% | 0 | yes | yes | — | yes |
| B04 | 1 | IPF | 343 | 0, 0 | 0.0 | -0.12, 0.41 (0.43) | 0.745 / 0.745 / 0.202 | 0.0% | 3,616 of 6,160 | 98% | 0 | yes | yes | — | yes |
| B05 | 1 | Other ILD | 343 | 2, 2 | 2.83 | 2.98, 1.23 (3.22) | 0.353 / 0.347 / 0.178 | 0.0% | 3,607 of 7,392 | 96% | 3 | yes | — | — | yes |
| B06 | 1 | Other ILD | 343 | 2, 4 | 4.47 | 1.37, 3.06 (3.35) | 0.381 / 0.362 / 0.134 | 0.0% | 2,466 of 6,336 | 87% | 0 | yes | — | — | yes |
| B07 | 2 | Control | 343 | 0, 0 | 0.0 | 0.09, 0.54 (0.54) | 0.449 / 0.449 / 0.124 | 0.0% | 807 of 3,520 | 59% | 6 | yes | yes | — | yes |
| B08 | 2 | Control | 343 | 0, 0 | 0.0 | 0.43, 0.5 (0.66) | 0.567 / 0.567 / 0.179 | 2.8% | 341 of 2,640 | 61% | 0 | yes | yes | yes | yes |
| B09 | 2 | Control | 343 | 0, 0 | 0.0 | 0.19, 0.88 (0.9) | 0.458 / 0.458 / 0.085 | 0.0% | 167 of 4,400 | 17% | 10 | yes | yes | — | yes |
| B10 | 2 | IPF | 343 | 0, 0 | 0.0 | -0.17, -0.6 (0.63) | 0.416 / 0.416 / 0.182 | 2.4% | 1,818 of 4,400 | 88% | 0 | yes | yes | — | yes |
| B11 | 2 | IPF | 343 | 0, 0 | 0.0 | 0.2, -0.13 (0.24) | 0.338 / 0.338 / 0.15 | 0.0% | 1,715 of 4,224 | 90% | 47 | yes | yes | yes | yes |
| B12 | 2 | Other ILD | 343 | 0, 0 | 0.0 | 0.18, 0.16 (0.25) | 0.574 / 0.574 / 0.164 | 7.5% | 1,356 of 5,280 | 71% | 0 | yes | — | — | yes |
| B13 | 3 | Control | 343 | 0, 0 | 0.0 | 0.66, -0.4 (0.78) | 0.58 / 0.58 / 0.235 | 0.0% | 2,773 of 11,300 | 85% | 0 | yes | yes | yes | yes |
| B14 | 3 | IPF | 343 | 0, 0 | 0.0 | 0.16, 0.3 (0.34) | 0.347 / 0.347 / 0.217 | 0.0% | 8,005 of 14,319 | 98% | 13 | yes | yes | — | yes |
| B15 | 3 | Other ILD | 343 | 0, 0 | 0.0 | 0.11, 0.22 (0.25) | 0.354 / 0.354 / 0.226 | 0.0% | 5,923 of 12,543 | 90% | 9 | yes | — | — | yes |
| B16 | 3 | Other ILD | 343 | 0, 0 | 0.0 | 0.66, 0.29 (0.72) | 0.404 / 0.404 / 0.216 | 0.0% | 5,935 of 12,900 | 95% | 19 | yes | — | — | yes |
| B17 | 4 | Control | 343 | 0, 0 | 0.0 | 0.49, -0.07 (0.49) | 0.43 / 0.43 / 0.13 | 0.0% | 986 of 4,224 | 66% | 5 | yes | yes | — | yes |
| B18 | 4 | IPF | 343 | 0, 0 | 0.0 | 0.1, 0.46 (0.48) | 0.661 / 0.661 / 0.186 | 0.0% | 1,985 of 4,224 | 91% | 0 | yes | yes | — | yes |
| B19 | 4 | IPF | 342 | 0, 0 | 0.0 | 0.18, -0.0 (0.18) | 0.588 / 0.588 / 0.127 | 0.0% | 2,042 of 4,224 | 90% | 0 | yes | — | — | no |
| B20 | 4 | IPF | 343 | 0, 0 | 0.0 | 0.22, 0.36 (0.42) | 0.634 / 0.634 / 0.076 | 0.0% | 875 of 2,640 | 61% | 0 | yes | — | yes | yes |
| B21 | 4 | Other ILD | 343 | 0, 0 | 0.0 | -0.37, 0.25 (0.45) | 0.614 / 0.614 / 0.139 | 0.0% | 3,027 of 5,280 | 96% | 0 | yes | yes | — | yes |
| B22 | 4 | Other ILD | 343 | 0, 0 | 0.0 | 0.11, 0.57 (0.58) | 0.522 / 0.522 / 0.164 | 0.0% | 1,938 of 4,992 | 86% | 4 | yes | yes | — | yes |
| B23 | 4 | Other ILD | 343 | 0, 0 | 0.0 | 0.13, 0.07 (0.15) | 0.608 / 0.608 / 0.19 | 0.0% | 2,194 of 4,224 | 96% | 0 | yes | — | — | yes |
| B24 | 4 | Other ILD | 343 | 0, 0 | 0.0 | 0.35, 0.25 (0.43) | 0.394 / 0.394 / 0.158 | 0.0% | 1,744 of 4,992 | 89% | 22 | yes | — | — | yes |

**Summary (measured).** 23 of 24 samples pass every automated criterion. Coverage is 100% on all 24.
Counts are conserved exactly and `make_batch` succeeds on all 24. All 24 pass the registration
criterion. B1 keeps 56,707 tiles, 28,517 of them in IPF and control samples.

**Failures and boundary cases. Recorded, not dropped, no thresholds changed.**

1. **B19 (IPF, TMA4) fails the panel criterion.** It has 342 of 343 genes. VPREB3 has 82 raw
   transcripts, and all 82 fall below QV 20. The protocol takes its columns from the genes observed after
   the QV filter, so a fully filtered gene disappears. That gives a 342-column Y. **Proposed** protocol
   v2: take columns from the locked panel and allow all-zero columns, decided before any modelling.
   The donor's other sample, B20, passes, so all 7 IPF donors keep a passing sample.
2. **B06 (other ILD, TMA1) peaks at (2, 4) µm.** That is exactly at the 4 µm per-axis limit, a
   radial distance of 4.47 µm, with sub-grid (1.37, 3.06). It passes as written, at the boundary.
   B01 and B05 peak at (2, 2) µm. Three of six TMA1 samples have nonzero peaks, and no other TMA
   does. This suggests a small TMA1 offset (inferred). The manual landmarks should test it first.
3. The density test cannot see local warp errors smaller than a 4 µm bin.

**Replay (measured).** Pass 2 ran as separate processes on the VM. It reproduced X, Y, row IDs, gene
order and shapes on 24 of 24 samples. Local pass 1 on Windows matched the VM on all 15 samples it
completed. The five cached feasibility pilots match the new run exactly, so there is no regression.
After transfer, all 48 arrays re-hash to their recorded values. X holds placeholder RGB mean and std
features only. It is kept apart from any encoder output.

**Manual landmarks (pending, not waived).** 288 blinded overlays are prepared, 12 per sample for all
24. Each pairs an H&E crop with nuclear transcripts in the same 30 µm frame. Random codes and the
review order hide the sample, diagnosis and automated result. The key and `review.csv` are in
`local/phase2/b1-s01/vm/`. The criterion stays at 10 or more landmarks within 5 µm per sample.

## 4. CAMEO-Lung (blocked)

No existing access: there is no Hugging Face token on this machine and no CAMEO shard in the user's
folders. No request or license acceptance was made. `record_check` was not run. The column order and
label version remain unresolved. The next step is one user-saved shard that contains a documented
sample, then `record_check … --write-order`, then a second sample before generalizing.

## 5. Frozen encoders (provisional)

Public Hugging Face metadata only, read on December 18. Code and weight licenses are listed separately.

| Model | Access | Weight license | Status here |
|---|---|---|---|
| UNI, UNI2-h, CONCH, Virchow2 | Gated | CC-BY-NC-ND 4.0 | Blocked: needs license acceptance |
| H-optimus-0, Prov-GigaPath, Hibou-B/L | Gated | Apache-2.0 | Blocked: gated, needs acceptance |
| H-optimus-1, H0-mini | Gated, manual | CC-BY-NC-ND 4.0 | Blocked |
| Phikon, Phikon-v2 | Ungated | Owkin non-commercial | Not used: needs a license decision by the user |
| CTransPath (third-party port) | Ungated | GPL-3.0 | Not used: port provenance, copyleft |
| **Midnight-12k** (kaiko-ai/midnight) | Ungated | MIT | **Benchmarked** |

Midnight-12k is pinned at revision `adc6b15679c9…`. The `model.safetensors` SHA-256 is
`52c14f20386c…72ca1`, equal to the Hub LFS hash (measured). The code is `transformers` (Apache-2.0)
`Dinov2Model`, with 1.14 B parameters. Preprocessing follows the card: 224 px and mean and std 0.5. The
embedding is [CLS, mean patch], 3,072 dimensions. B1 tiles are 256 px at 0.2125 µm, resized to 224 px
at 0.243 µm. The card states no training magnification, so **the input scale is unverified**.
On 128 tiles, CPU fp32 on the VM ran 2.07 tiles/s with 80 threads and 1.55 with 40 (measured). Full
B1 would take about 7.6 CPU-hours or under 15 A100-minutes (estimate) and about 348 MB in fp16.
The choice stays provisional, and full extraction waits for encoder selection.

## 6. Splits

See [SPLITS.md](SPLITS.md). Nested donor-level CV is the only scheme compared that keeps matched 4-
and 8-donor arms, tests all 13 donors and never tunes on an evaluation donor. It gives up a sealed
cohort, which the user must accept.

## 7. Open checks before any benchmark claim

1. Panel failure B19: adopt protocol v2 or exclude the sample, decided before modelling.
2. Manual landmarks on 24 samples, TMA1 first.
3. Encoder: license choice and input scale.
4. Split scheme, a December 23 user decision.
5. CAMEO column order and label version: needs a shard.
6. GSE136831 independence: unknown.
