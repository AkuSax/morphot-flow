# MorphOT Phase 2 s07 • registration investigation

**Keep the supplied registration. Stop further non-expert annotation. Keep full extraction and biological experiments closed.** No production gate or transformation changed. The [decision table](REGISTRATION_DECISION.md) gives twelve verdicts. The [draft amendment](PROPOSED_CONTRACT_AMENDMENT.md) has no effect until approval.

## What the evidence establishes

1. Vannan and colleagues registered the same section after Xenium. They mapped H&E to DAPI with BigWarp and a thin-plate spline. They described about 200 landmarks per pair and manual artifact inspection. The article does not specify the placement mode explicitly. It provides no independent error distribution. [Methods and release checks](executive_sources.tsv)
2. The original H&E path uses the supplied crops at 0.2125 µm per pixel. We found no second warp. The TMA5 path subtracts fitted origins. Eleven of twelve fitted axes lie on an 85 µm grid. This pattern does not prove a crop convention. Do not snap the other axis to the grid. [Coordinate chain](ORIGINAL_REGISTRATION_RECONSTRUCTION.md)
3. We found a historical placement-file listing and public paired morphology views. We recovered a DAPI projection. We did not recover the original landmark tables, warp or placement-file contents. We inspected selected archive prefixes. Some services blocked access. [Public inventory](PUBLIC_DATA_RECOVERY.md)
4. MorphoID uses supplied registration with coordinate checks at 150 µm. UniGeneX uses scaled coordinates for an overlay. InSituPy demonstrates a new SIFT alignment on TMA5. These tasks do not validate the MorphOT crop origins. See the [exact reuse review](DATASET_REUSE_LITERATURE.md).
5. The [38-study review](COMPARABLE_METHODS_REVIEW.md) found nine inherited alignment descriptions and five accounts of new registration. Twenty did not state the alignment source in the inspected text. HEST used additional alignment. DeepSpot excluded two discrepant sections. XFuse perturbed training positions. Silence cannot establish that investigators skipped validation.
6. The internal cross-check preceded the twelve-overlay default. We found no published justification for making those counts universal. A 5 µm warning is useful. Its biological meaning depends on support and tissue structure. A 10% loss budget would permit only about 3.95 µm along a diagonal. No evidence selects that budget. [Standards](REGISTRATION_STANDARDS.md) and [production geometry](PREDICTION_GEOMETRY.md)
7. At 5 µm, a 54.4 µm square keeps 90.81% of its area along an axis and 87.42% diagonally. The 13-donor analysis retained 91.2% and 87.9% of sampled points. At 10 µm it retained 82.1% and 76.5%. Smoothed s06 vectors give 94.0% at nominal amplitude. These values do not establish actual displacement. [Interactive curves](sensitivity.html) and [point results](POINT_RESULTS.md)
8. The geometry study tested all 21 samples. Only B01 completed the amended image-mask analysis. At 5 µm along an axis, 5.9% of its eligible tiles fell below the tissue rule in the shifted-mask experiment. The 95th percentile of pooled point loss was 15.9%. Do not generalize these tails to the cohort. [Pilot and cohort results](GEOMETRIC_SENSITIVITY_RESULTS.md)
9. The [human audit](HUMAN_AUDIT_REASSESSMENT.md) provides qualitative evidence. The reviewer accepted no incorrect control. Both repeat disagreements changed from pass to uncertain. Five failures have a high local vote. One lacks a qualifying window. A [separate DAPI check](DAPI_RESULTS.md) found shifts above 5 µm in 36 of 43 flagged windows and 12 of 178 other windows on one control. Shared texture and the producer target limit independence.
10. Removing all flagged original samples removes every original control sample. The [nested draw analysis](DESIGN_STRESS.md) shows that even balanced draws can differ in technical burden. Adding TMA5 cannot repair this by assumption. The [Swedish cross-check](SWEDEN_REGISTRATION_REVIEW.md) found agreement for 22 sections, conflicts for two and one unusable position file.

## Recommended decision

Use provenance checks, local diagnostics, a prospective independent check and sensitivity analysis together. Keep all original inputs. Do not refit them to these findings. Prioritize unambiguous image identity, crop and scale. Use independent checkpoints if available. Otherwise use trained microscopy adjudication on unresolved regions and fresh controls. A pathologist is necessary only for unresolved tissue interpretation. No personal annotation is necessary. The [competing options](ALTERNATIVE_PROTOCOLS.md) include a possible 18-window pilot. It can test a failure mechanism. It cannot clear every sample.

A skeptical reviewer could defend this investigation as technical evidence. The present data do not support a claim of accurate local registration or fewer required paired donors. Freeze the independent check, exclusions, nested draws, atlas independence checks and uncertainty analysis first. Separate exploratory cross-validation from external scoring. Require new authorization before outcomes. See the [review and responses](ADVERSARIAL_REVIEW.md).

## Manuscript Methods

We used the registered H&E images from GSE250346. We mapped Xenium coordinates to non-overlapping 54.4 µm squares at 0.2125 µm per pixel. We retained complete tiles with at least 50% tissue. We assessed candidate TMA5 crop translations separately. We tested point membership under predefined translations, rotations, scale changes and spatial displacement fields. We summarized retention by donor. We compared technical diagnostics with a blinded non-specialist audit and one public DAPI projection. We used no gene-specific measurements to select registration criteria.

## Limitations

We could not reconstruct the producer warp. The audit sampled isolated nuclei and failed repeatability checks. The direct DAPI comparison covered one sample. TMA5 supplied nuclear positions for the sensitivity analysis. The mask pilot covered one original sample. Geometric overlap cannot establish expression equivalence or prediction accuracy. Registration error could affect the three training arms differently. We did not measure this effect.

## Reproducibility

Read the [contract](CONTRACT_S07.md), [baseline reconciliation](REPOSITORY_RECONCILIATION.md), [frozen geometry protocol](GEOMETRIC_SENSITIVITY_PROTOCOL.md), [amendments](geometry/AMENDMENTS.md) and [verification log](VERIFICATION.md). Use the source tables in each workstream. The executive corrections take precedence over preliminary worker notes. No study author contact, new license, cloud expenditure, upload, new annotation or model training occurred.
