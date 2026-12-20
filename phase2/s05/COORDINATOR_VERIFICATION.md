# Coordinator verification of s05 data

## Decision

Keep 13 primary donors until human review. Six additional donors now have usable candidate crop positions. Both controls and four IPF donors could raise the total to 19. The [release map](TMA5.md) identifies all six. Keep Sweden outside training and model selection. Defer Rutgers. This review changes no production or scientific approvals.

## TMA5

The [GEO release](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346) provides registered images. I estimated a translation from the pooled nuclear coordinates to each registered crop. For each axis, subtract the estimated origin in micrometres from the Xenium coordinate. Divide by 0.2125 to obtain the crop pixel coordinate. No additional deformation was fitted.

I selected the six samples by diagnosis and image availability. I used the first 8 MiB of each compressed coordinate file to identify the peak correlation with stain density. The grid spacing was 1.7 µm. I fixed each translation before checking two other windows near 40% and 80% of the compressed stream. Nine checks gave the same peak. Three differed by one grid step. A whole-image check used 9,456,501 nuclear points. All points fell within the binned images. Five images gave zero residual shift. One gave a horizontal residual of −1.7 µm. This check reuses fitting data. It does not measure absolute landmark error.

The files contained RNA records. The analysis retained geometry and anonymous cell groups. It used quality values and technical-control filtering for review preparation. It did not calculate gene-specific outcomes or train models. The two additional windows are independent of the fit by file position. They are not independent patients.

The first 128 MiB of the 47.8 GB instrument archive included field-of-view metadata. I did not scan the entire archive. The public sources checked did not provide a verified crop transform. The empirical estimates remain provisional. All 17 TMA5 sample names match the public annotation folder names. The full archive inventory corrects the initial header-only result.

## Release exclusions and batch

The two exclusion supplements contain 931 distinct nucleus identifiers and five coordinate rows defining a closed quadrilateral. In the current split file, no excluded identifier matched after removing the sample prefix. The file contains 22,604 identifiers with compatible formatting. No point fell in the polygon in the supplied units. Do not remove further points on this evidence. The check cannot establish processing history or the polygon frame. The affected TMA2 sample is outside the documented primary subset. Keep both samples from its donor together.

Seven of 45 records have inconsistent run fields. These occur on TMA1 to TMA3. All 17 TMA5 records agree on Run1 but lack filename dates. Use [batch flags](batch/rules.py) to preserve conflicts. Do not infer failed runs or acquisition order.

## Other cohorts

- [Sweden](sweden/REPORT.md) has eight donors and 25 sections. Every section covers all 336 genes by both symbol and Ensembl ID. All 124,800 positions match their records. The largest reported per-axis coordinate discrepancy was 0.51 pixels. A second check tested green-channel darkness against tissue flags. Native orientation scored higher than horizontal, vertical and double flips on all 25 sections. Median area under the ROC curve was 0.884. The range was 0.742 to 0.969. This screen cannot establish precise alignment. The 150 review crops use a separate Visium sheet. Do not apply the Xenium scoring rule to them.
- [Atlas eligibility](independence/REPORT.md) now uses the correct spatial donor map. [Morse Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8025672/) links 10 libraries to six donors. All three IPF donors have paired lobes. Six additional lung libraries and two lavage libraries remain outside that comparison. Neither institutional affiliations nor a common tissue source prove shared donors. We still lack documentary exclusion of overlap between GSE136831 and GSE250346.
- [Rutgers](rutgers/REPORT.md) has 15 distinct image layouts after excluding two repeated uploads. Ten IPF layouts do not establish ten donors. The nine-to-ten estimate assumes the original nine records correspond to the nine distinct patients described in the study design. No patient-level split is justified.
- Keep the claim about performance beyond cell composition closed. [Bigpicture lung tissue](https://datasets.bp.nbis.se/datasets/aa-dataset-gxvdz8-eqgyck.html) lacks annotations. [Zenodo lung microscopy](https://zenodo.org/records/10669918) uses other imaging modalities. Neither establishes the required cell-type accuracy on IPF H&E. Use stain and nuclear density as limited comparisons.

## Human review

All 288 original entries and 72 expansion entries were blank at verification. Each Xenium sample needs 12 reviewed landmarks. At least 10 must fall within 5 µm. Run each review separately from the repository root.

    .\phase2\s05\review.ps1 -Cohort original
    .\phase2\s05\review.ps1 -Cohort expansion

The coordinator can run the following read-only checks. They require the local cache. The hash check covers the six candidate images, coordinate samples, nuclear geometry, peak records, key and 72 PNGs. It excludes the editable CSV.

    .\run.ps1 python -B -W error -m phase2.s05.check_transforms
    .\run.ps1 python -B -W error -m phase2.s05.review_status
    .\run.ps1 python -B -W error -m phase2.s05.sweden.orientation
    .\run.ps1 python -B -W error -m unittest phase2.s05.test_translations phase2.s05.test_release_map phase2.s05.check_review phase2.s05.tma5_test_headers phase2.s05.rutgers_check_test phase2.s05.batch.test_rules phase2.s05.independence.test_independence_maps phase2.s05.rutgers.test_checks phase2.s05.origins.test_probe phase2.s05.sweden.test_overlays

All 51 tests passed. The review controller reported both Xenium packages incomplete. No reviewer marks were generated. The [author questions](STUDY_QUESTIONS.md) remain unsent.
