# Independent microscopy and spatial transcriptomics review

Date: 2026-12-21. Scope: the proposed amendment, the frozen geometric sensitivity protocol, and s06 evidence. This review does not assess outcomes or authorize a change.

## Verdict

The amendment is careful about the current limits. It preserves the current decisions and separates the released-coordinate claim from cell-level claims. The protocol can describe how tile support changes under stated perturbations. It cannot validate the native registration, estimate its true error, or support a biological tolerance.

Keep the current no-go decisions. Do not treat s06 fields, the sensitivity curves, or a clean small audit as evidence that registration is accurate.

## Evidence from the source study

Vannan et al. registered same-section H&E to Xenium DAPI with BigWarp. They placed about 200 manual landmarks per image pair and applied a thin-plate-spline warp. They report visual review, but no independent target registration error (TRE) in micrometres ([primary paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/), methods at lines 1257–1259). Therefore, the GEO registered image may already contain a local warp. The original local transform is not available in the current evidence. The s07 B1 transform starts from that image and uses origin zero. It must not be described as a new registration of raw H&E.

The current 10x alignment guide asks reviewers to compare H&E nuclei with DAPI-derived nuclear outlines across the capture area. It calls for landmarks across the area and for extra landmarks in regions of interest ([10x alignment guide](https://www.10xgenomics.com/support/software/xenium-explorer/latest/analysis/image-alignment/xe-image-alignment)). The s06 nucleus vote uses H&E stain and Xenium nuclear-transcript coordinates. These are useful diagnostics. They are not DAPI outlines or independent physical landmarks.

ASHLAR reports a dense optical-flow field as a consistency check. Its authors state that the field has no separate ground truth and measures the algorithm against itself ([ASHLAR paper](https://ccsp.hms.harvard.edu/wp-content/uploads/2022/10/Muhlich-Sorger-2022-Stitching-and-registering-highly-multiplexed-whole-slide-images-of-tissues-and-tumors-using-ASHLAR.pdf)). This supports the s06 warning that agreement or smoothness does not prove physical correspondence. Fitzpatrick et al. also show why fit error does not establish target accuracy ([primary paper](https://rire.insight-journal.org/pubs/ieee_tmi_special.pdf)).

## Major concerns

### P1 — The s06 field cannot serve as a registration error map

The s06 vote field and stain correlation use the same H&E and Xenium nuclear signals. The s06 review found that coherent fields can persist when nucleus pairs do not confirm them. In B05 and B15, only 16% and 18% of pairs were within 2 µm before field correction. Opposite-parity field correction did not improve the median pair error. The report also found that the vote search censors large values near 10 µm in B03, B05, B06, B14, and B15.

The s07 `s06shape` family reuses this field. It tests the geometric consequences of that field shape. It does not test whether the field describes real deformation. Scaling a censored field also cannot recover displacement values that the s06 search omitted. See the [s06 adversarial review](../s06/ADVERSARIAL_REVIEW.md) and [s06 geometry record](../s06/geometry/stress.json).

**Remedy:** Label every s06-derived curve as a diagnostic-field scenario. Do not call it a plausible-error distribution or a correction. Keep independent landmarks or an independent image channel as the only basis for a physical error bound. Report censored s06 values as lower bounds or as unknown beyond the search range.

### P1 — The overlap metrics are geometric proxies

The 54.4 µm square tile IoU assumes uniform area density. Transcript retention and Jaccard use point density, not known homologous pairs. Nucleus metrics use centroids built from nuclear transcripts, not independently segmented H&E and DAPI nucleus pairs. A high score can occur when a shift leaves most points in the same tile even though the points are assigned to the wrong cells. A low score can occur in a dense or sharp density gradient even when tissue landmarks still match.

The image mask metric measures tissue-mask overlap. It does not measure gland, alveolar wall, vessel, airway, or nucleus correspondence. A broad tissue mask can remain stable across a biologically important local mismatch.

**Counterexample:** A coherent 5 µm shift in an alveolar wall can preserve most tile area and transcript count. It can still move thin septa and adjacent cell classes across a tile edge. Conversely, an equal shift across a sparse boundary can remove many transcripts without changing the tissue identity.

**Remedy:** Report the metrics as tile-support proxies only. Add a separate landmark TRE analysis with median, 90th percentile, spatial maps, and errors by tissue and boundary stratum. Include matched nuclear outlines or independent landmarks where available. Do not infer cell-level accuracy from pooled-coordinate overlap.

### P1 — The nonlinear image-side inverse is approximate

For image bins, the protocol assigns the inverse with `p − u(p)`. The protocol correctly says this is exact for translations. It is not exact for rotations, scale, smooth fields, or the s06 field. At large displacement or high field gradient, the approximation can misassign image bins. Some generated fields can also fold or become non-invertible.

**Counterexample:** A smooth field can move one side of a narrow strip right and the other side left. The forward map can fold a strip while the first-order inverse still assigns each pixel to a tile. Reported mask coverage then has no valid one-to-one geometric interpretation.

**Remedy:** Invert each mapping numerically for image-side metrics. Report inverse residuals and Jacobian determinant maps. Reject or separately flag fields with folds or failed inverse points. Define valid image support before summarizing coverage.

### P1 — The support budget has no biological basis

The amendment asks for a maximum support loss before confirmation. This is a good safeguard. It does not define the claim, biological unit, or acceptable error cost. The 10% example gives 3.95 µm for a diagonal translation on a 54.4 µm square. That number is an area calculation. It does not show that 10% loss preserves a cell type, niche, or disease contrast.

The reported mean can also hide a local failure. A tile with almost complete overlap can dominate a sparse edge tile. Cohort-level donor bootstrap intervals do not remove this problem. The independent unit is the donor, and there are few donors. Tiles within one sample share the same transform and are spatially dependent.

**Remedy:** Keep the 10% value illustrative. Before any biological analysis, define the claim and its support unit. Report full loss curves, worst and lower-tail tile metrics, sample-level maps, and donor-level summaries. State the small donor count and do not treat tiles as independent biological replicates.

### P1 — Human evidence is too small to validate local registration

The amendment correctly says that six targeted failures can falsify a pairing but cannot certify the rest. It also requests fresh blocks from each intended sample. However, it does not lock the number of blocks, their spatial spacing, the reader qualification, the duplicate rate, or an acceptance rule for reader disagreement. A second reader only for disagreements cannot measure ordinary inter-reader error. A random duplicate subset is needed for that estimate.

The s06 audit covers two selected overlays per sample at its first stage. Its own [audit design](../s06/HUMAN_AUDIT_DESIGN.md) says those candidates do not represent all tissue, and local errors cluster. Two clean overlays cannot establish a sample-level gate. The s06 review also found that the reviewer shared the account that could access key files. The records do not prove that the reader saw only the blinded app.

**Remedy:** Freeze a new independent audit before showing any new evidence. Use a trained microscopy reader and a second independent reader on a random duplicate subset. Keep keys and diagnostics outside both reader environments. Sample spatially separated interior, edge, sparse, dense, and flagged regions in each sample. Record abstentions. Report TRE and reader agreement separately. Refer tissue-identity disputes to a pathologist. Do not use pathology review to certify micrometre registration.

### P1 — Registration reuse and provenance remain unresolved

The amendment asks for source, donor, section, scale, orientation, origin, crop bounds, and image identity checks. This is necessary. The source paper reports a thin-plate-spline warp, while the B1 protocol treats the GEO registered image as the production H&E image with origin zero. The s06 audit says that the local source warp cannot be reconstructed. A global frame check cannot establish local accuracy after that warp.

For TMA5, the [s06 registration decision](../s06/REGISTRATION_DECISION.md) says the origins remain provisional and the source crop transform does not confirm the fitted translations. The s07 protocol keeps those candidates and does not resolve that provenance gap.

**Remedy:** Keep B1 and TMA5 separate. Recover and verify each source image transform, or mark the local mapping unknown. Use source landmarks that did not fit the original warp. If the source transform cannot be recovered, limit the claim to the released coordinate frame and exclude local accuracy claims.

## Flexibility and analysis control

The amendment proposes strong controls: lock rules before new evidence, preserve source transforms, separate fitting and confirmation locations, keep eligibility fixed, report all scenarios, and keep outcomes closed. Retain these controls.

The frozen protocol still contains many perturbation families, 14 magnitudes, several strata, several percentiles, and multiple breakpoints. Although it calls the breakpoints descriptive, this breadth leaves room for selective emphasis after results appear. The phrase “averaged over directions or seeds, and also the worst direction” permits more than one summary. The protocol also lets slide and diagnosis labels define strata. These choices must not be used to choose a favorable error model or cohort.

**Remedy:** Name one primary geometry summary and one primary stratum before running. Treat all other outputs as exploratory and publish them in full. State that s06 shape scenarios are not calibrated error scenarios. Keep diagnosis labels out of model or perturbation selection. Keep any later outcome-linked analysis closed until a separate authorization and frozen design exist.

## Final assessment

The amendment is suitable as a cautious plan for prospective evidence collection. The sensitivity protocol is suitable for descriptive tile-support analysis after its inverse-map issue is fixed. Neither document currently supplies independent local TRE, a validated deformation field, a biological support margin, or adequate human confirmation. Keep all current registration and outcome gates closed.
