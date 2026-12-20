# Secondary encoder panel: preregistration proposal

Status: **proposal, not yet registered.** It has not been approved, no encoder beyond the primary has been run on real data, and this note makes no claims about results. It is written for the review on or after December 23, 2026 and must be frozen before any real outcome is opened.

Basis: [DECISIONS_2026-12-20.md](../../../DECISIONS_2026-12-20.md), Decision 4 (Midnight-12k is the only primary encoder; other encoders are a preregistered secondary panel run as sensitivity analyses) and Decision 5 (the loss margin is a soft reference, not a gate).

## 1. Roles

| Role | Encoder | Why |
|---|---|---|
| Primary | `midnight-12k` (kaiko-ai/midnight, MIT, ungated) | Approved by the user. The only encoder used for the headline estimate and for claim-level statements. |
| Secondary | `phikon-v2`, `uni2-h`, `conch-v1.5`, `h-optimus-1`, `virchow2`, `prov-gigapath` | Sensitivity analyses. Reported in full. None of them can replace or outrank Midnight in the headline. |
| Negative control | `imagenet-vit-b16-control` (google/vit-base-patch16-224, Apache-2.0) | Natural-image ViT. If it matches a pathology encoder, the pathology-specific reading of that result is not supported. |

The panel is defined by the registry in `encoder_panel.py`. Changes to it after this note is frozen are post hoc and must be labelled as such.

## 2. Access and card verification

Each encoder enters the analysis only when both conditions hold:

1. **Access.** Gated repositories (UNI2-h, CONCH v1.5, H-optimus-1, Virchow2, Prov-GigaPath) return "access pending" until the account is approved. A pending encoder is reported as **not run: access pending**. It is never silently dropped, and the count of pending encoders appears in every report.
2. **Card verification.** A field that the card does not state is `unverified` in the registry. An encoder with an unverified field required for inference (revision, checkpoint SHA-256, input size, normalisation, embedding width, pooling) is **blocked from loading**. No value is guessed. The field is filled only from the card or the repository's own config files.

Current registry status (from the model cards and the HF API on 2026-12-20; no encoder has been loaded here except as described in the test report):

| Encoder | Revision pinned | Checkpoint SHA-256 | Input 224 | Normalisation | Embed dim | Pooling | Loadable from card |
|---|---|---|---|---|---|---|---|
| midnight-12k | yes | yes | yes | yes | yes | yes | yes |
| phikon-v2 | yes | yes | yes | yes (preprocessor_config.json) | yes | yes (CLS) | yes |
| uni2-h | yes | yes | yes | yes | yes | yes (CLS) | yes, after access |
| conch-v1.5 | yes | yes | unverified | unverified | unverified | unverified | no |
| h-optimus-1 | yes | yes | yes | yes | yes | unverified | no |
| virchow2 | yes | yes | yes | unverified | yes | yes | no |
| prov-gigapath | yes | yes | yes | yes | yes (slide-encoder input) | unverified | no |
| imagenet-vit-b16-control | yes | yes | yes | yes | yes | yes (CLS) | yes |

Notes on verification:
- The full, field-by-field status is computed by `field_status()` in `encoder_panel.py` and is the source of truth.
- Virchow2's card gives the normalisation only through `timm.data.resolve_data_config`, not as printed values. It stays unverified until the config is read.
- The H-optimus-1 card gives a timm call without an architecture name in its code. Only the pooled output is shown, so pooling stays unverified.

## 3. Identical tiles and preprocessing geometry

The comparison is only meaningful if every encoder sees the same pixels in the same geometry. The rules are:

1. **Same tiles.** Every encoder embeds the same ordered tile IDs from the same frozen manifest. Tile IDs are checked against the cache key (`cache.py`) so that an ordering or membership mismatch cannot pass silently.
2. **Same geometry for all encoders.** The project geometry is `fov_preserving_resize_224`: a 256 px native tile at 0.2125 µm/px (54.4 µm field of view) is resized to 224 px. `center_crop_224` is not used in the primary analysis because it discards 23.4% of the area.
3. **Per-encoder normalisation only.** The mean and standard deviation come from each card. An encoder whose card does not state them is not run.
4. **Card-specified geometry is a labelled variant, not a replacement.** Prov-GigaPath's card uses Resize(256, bicubic) then CenterCrop(224), which changes the field of view. That variant can be run only as a separately labelled sensitivity analysis on the same tiles, and it is reported alongside the project geometry, never in place of it.
5. **Resolution.** Several encoders were trained at 20x (about 0.5 µm/px). Midnight's card does not state a µm/px value. Where the card gives no value, no µm/px is assumed. This is a limitation that is stated in every report, not a fixed correction.
6. **Numerical controls.** Two-pass reproducibility and batch-size invariance (batch 4 vs 32) are checked per encoder before its embeddings are used. Non-finite values and feature collapse are checked too.

## 4. Reporting

1. **All results in full.** Every registered encoder that runs is reported, with every metric and split that is pre-specified, regardless of direction or significance. Encoders that did not run are listed with the reason.
2. **No best-of selection.** The headline is Midnight-12k. No secondary encoder may be promoted to the headline because it scored higher. A reader must be able to see the full panel table in the same place as the headline.
3. **Margin as a soft reference.** The loss margin from Decision 5 (min(0.020, 0.50 x paired 8-vs-4 gap)) is shown next to each encoder's estimate and CI. It is not a pass or fail gate for any encoder.
4. **Exploratory status.** Decision 3 (Option B, 13-donor cross-validation) gives no untouched final check, so every result is labelled exploratory. Claim J stays NO-GO.
5. **Licences.** The UNI2-h, CONCH v1.5, H-optimus-1 and Virchow2 licences are CC-BY-NC-ND 4.0. Derived embeddings may be subject to the same terms. Reports must state this and must not redistribute embeddings from those encoders.

## 5. Multiple comparisons

The panel adds several comparisons to the study, so the handling is fixed in advance:

1. **Primary inference.** One pre-specified comparison: Midnight-12k against the reference, on the pre-specified outcome. No correction is needed for one primary test, but it is still reported as exploratory.
2. **Secondary family.** The six secondary encoders and the control form one family of comparisons against the same reference. Every such result is reported unadjusted, and a Holm-Bonferroni adjusted value is reported beside it. Claims are based on the adjusted values.
3. **Negative control.** The control's result is a check on the method, not a candidate for a claim. If the control is within the margin of any pathology encoder, the report states that the pathology-specific interpretation is not supported.
4. **Pre-specified family size.** The family size is the number of registered encoders that ran. Encoders that were blocked (access pending or unverified) are excluded from the family, and the exclusion is reported.
5. **No post hoc additions.** Any encoder, metric or split added after outcomes are opened is labelled post hoc and reported in a separate table.

## 6. Gating before any extraction

- No feature extraction on real B1 tiles happens until the 288-overlay registration review (Decision 6) has been completed.
- No encoder is downloaded or run on real tiles as part of this proposal. The loader and the registry are tested on synthetic data only, apart from the optional phikon-v2 smoke test, which uses four synthetic tiles.
- Every encoder's checkpoint SHA-256 must match the value pinned from the HF API. A mismatch means the file is not used.

## 7. Open items

- Verify the unverified card fields (listed above) before the corresponding encoder is run.
- Confirm access approvals for the five gated repositories. Until then they are reported as access pending.
- Agree the reference used for the secondary comparisons with the user before the outcomes are opened.
