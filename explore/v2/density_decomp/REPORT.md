# Gene identity and tissue density at 112 µm

## Main result

Five-draw MoLF retains 74.5% of its raw correlation under unrestricted wrong-gene assignment. Matching expression and prevalence raises this share to 77.8%. The correct gene still improves the H&E-adjusted residual contribution by 0.0604. This advantage remains between 0.0583 and 0.0608 across the four interior masks. The H&E density advantage over five-draw MoLF is uncertain (+0.0133, p = 0.5781).

| Predictor | Raw r | Unrestricted shuffle | Expression and prevalence | Expression and spatial variability | H&E residual | H&E partial r | CP100 r |
|---|---:|---:|---:|---:|---:|---:|---:|
| MoLF, five draws | 0.3375 | 0.2514 | 0.2626 | 0.2656 | 0.1514 | 0.2004 | 0.1034 |
| MoLF, one draw | 0.3210 | 0.2389 | 0.2499 | 0.2527 | 0.1434 | 0.1874 | 0.0983 |
| MoLF, composition | 0.1452 | 0.0394 | 0.0534 | 0.0584 | 0.1082 | 0.1287 | 0.1204 |
| Strict public ridge | 0.4307 | 0.3363 | 0.3510 | 0.3538 | 0.2161 | 0.3027 | 0.1468 |
| Fixed ridge | 0.4280 | 0.3291 | 0.3454 | 0.3480 | 0.2129 | 0.2990 | 0.1390 |
| Same-section ridge | 0.5264 | 0.3399 | 0.3641 | 0.3655 | 0.3046 | 0.4195 | 0.2717 |
| H&E density | 0.3508 | 0.3508 | 0.3508 | 0.3508 | -0.0000 | 0.0000 | 0.0379 |
| Tissue fraction | 0.0984 | 0.0984 | 0.0984 | 0.0984 | 0.0381 | 0.0468 | -0.0050 |
| RNA-centroid cells | 0.4369 | 0.4369 | 0.4369 | 0.4369 | 0.1905 | 0.2870 | 0.0935 |

All eight outer fits selected √10 for raw counts and 10 for CP100. The public ridge exceeds five-draw MoLF by 0.09315 on raw counts (p = 0.02344). The shared cell contribution accounts for 0.07560 of this difference (81.2%, p = 0.01563). The remaining contribution is 0.01756 (p = 0.29688). The partial correlation difference is 0.05400 (p = 0.04688). These two measures use different denominators.

## Interior controls

All rows retain 78 halves, 39 sections, 26 blocks and 8 studies. The final three columns use five-draw MoLF. The last two columns use expression and prevalence matching after H&E adjustment.

| Mask | Spots | H&E r | Tissue r | Public ridge r | Five-draw r | Joint residual | Δ_id_res | Partial lift |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ≥ 0.50 | 97,726 | 0.3508 | 0.0984 | 0.4307 | 0.3375 | 0.1418 | 0.0604 | 0.0756 |
| ≥ 0.90 | 71,654 | 0.3484 | -0.0009 | 0.4114 | 0.3271 | 0.1406 | 0.0608 | 0.0753 |
| ≥ 0.95 | 60,807 | 0.3502 | -0.0133 | 0.4008 | 0.3276 | 0.1372 | 0.0605 | 0.0759 |
| Grid4 | 82,280 | 0.3417 | 0.0482 | 0.4131 | 0.3208 | 0.1412 | 0.0601 | 0.0741 |
| Grid8 | 76,893 | 0.3345 | 0.0329 | 0.4025 | 0.3071 | 0.1338 | 0.0583 | 0.0716 |

Five-draw MoLF has residual lifts of 0.06806, 0.06041 and 0.05866 for unrestricted, prevalence-matched and spatially matched assignments. The corresponding partial lifts are 0.08545, 0.07563 and 0.07324. For abundant genes the raw score is 0.39548. The unrestricted shuffle inside this subset scores 0.31131. See [all tables](tables.md) for the paired comparisons and [study estimates](results.json) for each metric.

## Evaluation design

The analysis includes 101,968 eligible spots. The 200 µm gap removes 4,242 spots. The baseline scores use 97,726 spots in 78 halves, 39 sections, 26 donor or slide blocks and 8 studies. Each study has equal weight. Within each study, each block has equal weight. Within each block, each section has equal weight. Each section averages its available halves. Each half averages its genes. The study bootstrap uses 10,000 draws. The exact two-sided sign-flip test flips study differences in all 256 combinations. All tests are exploratory. We did not adjust for multiple comparisons.

We use the original 100 µm spot grid and 112 µm H&E patches at 0.50 µm per pixel. Each patch has 224 × 224 pixels. The image encoder used the original pixels. The mask and stain measurements used a section white point. The estimator samples 4,000 blocks of 32 × 32 pixels with seed 0. Their physical size varies. It excludes padding and takes the median of the brightest 2% by RGB sum. The earlier analysis introduced this correction after the pilot because beige glass affected bone marrow. The archived files cannot establish the timing independently. New checks reject fewer than 50 valid blocks or a reference channel below 100. These checks do not alter the saved measurements. Pale tissue can still bias the estimate when a slide has little glass.

The mask requires a channel range above 15 in at least half of 196 blocks. The assay rectangle comes from transcript coordinates. Each RNA square spans 100 µm. The saved tissue fraction covers the 112 µm patch. No pixel masks remain for the RNA square or a 56 µm pixel erosion. Grid4 requires all four cardinal neighbors on the eligible grid. Grid8 also requires the four diagonal neighbors. Grid spacing is 100 µm. We calculate spot-grid interior erosion before the split. Both rules still depend on the original mask. We apply each mask to the original test halves without moving the split or changing any prediction. We retain a sensitivity half with at least two spots and two genes. Thresholds of 0.90 and 0.95 can select dense tissue.

The raw target is log(1 + count). CP100 uses log(1 + 100 × count / max(full total, 1)). The full total includes all qualifying gene transcripts before gene selection. The build uses observed genes with Q ≥ 20 across the whole section. It excludes controls. A panel gene with no qualifying transcript disappears. The scoring list intersects this list with the 1,386 MoLF genes and genes observed in another study. This list can depend on both halves. A constant column scores zero. No further test-half reliability filter applies.

The cell count uses the mean location of each cell's qualifying RNA transcripts. Cells without qualifying RNA disappear. The evaluated gene can move a centroid. We use log(1 + cell count) as a retrospective diagnostic. The archive contains no independent segmentation centroids. H&E density measures the nuclear pixel fraction with a section Otsu threshold. Joint adjustment uses this fraction and tissue fraction.

## Prediction and controls

Five-draw MoLF averages splits 0 and 1 and seeds 2025 through 2029. The one-draw reference uses seed 2025. The archived code used Euler integration with two steps and guidance 2. It reused seeds across sections and checkpoints. The composition transform converts the one-draw mean to nonnegative counts and normalizes over the entire predicted vocabulary before gene selection. MoLF learned raw targets. The ridge fits each target separately.

The public ridge uses 1,536 UNI2-h features. For each outer test study, the fit uses only the seven other studies. Each inner fit excludes one more study. It calculates its own training mean and root mean within-section variance scale. Section intercepts remove section means from the training slopes. Inference subtracts the training mean. Training targets use section z scores. For each gene, available studies have equal weight. Sections within a study have equal weight. Validation averages whole-section gene correlations within each study and then averages the seven studies. The candidate penalties are 1, √10 and 10. The fixed sensitivity uses 1. This CPU run reuses the archived same-section ridge maps. Those maps use the opposite spatial half. The public ridge has Xenium supervision. No matched native HEST features exist in this archive. These comparisons cannot isolate architecture effects.

The primary decomposition uses linear projection with an intercept. Shared and residual contributions divide covariance by the original standard deviations. Partial correlation uses residual standard deviations. The original spline analysis is a sensitivity check only. Its cross terms can be nonzero. The archived one-draw MoLF mean errors were −0.00434 for H&E and −0.01383 for cells.

For each target gene we average over all other prediction maps in its group. This equals the expectation over permutations without fixed points. The unrestricted control uses one group. The matched controls use training data from the seven other studies. We average section statistics within studies and then across available studies. We split mean count ranks into up to five groups. Within each group we split prevalence or spatial variability ranks into up to four groups. Each group contains at least two genes. Prevalence measures the fraction of spots with a positive count. Spatial variability measures the fraction of log-count variance between 500 µm grid blocks. The scoring gene list still has the observed-gene limitation above. For the abundant sensitivity we select genes with mean count ≥ 1 in the opposite half. We then rebuild all groups and exclude all other prediction maps.

Δ_id_res equals the correct residual contribution minus the shuffled residual contribution after H&E adjustment. The partial lift applies the same subtraction to partial correlations. Shared biology can contribute to wrong-gene scores. These scores do not establish how MoLF uses density internally.

## Section inspection

ND08 has 3,097 eligible spots. All 92 zero-RNA spots form one connected region under cardinal adjacency. Their median nuclear fraction is 0.564. The other 3,005 spots have a median of 0.372. The zero-RNA region also has zero RNA-centroid cells. Removing this region changes the nuclear fraction correlation with log cell count from −0.033 to +0.777. The correlation with log total RNA changes from −0.210 to +0.635. The 0.95 mask retains 52 zero-RNA spots. The cell correlation there is −0.325.

NH04 has 212 zero-RNA spots out of 838 eligible spots (25.30%). One connected region contains 210 of them. The other two form a second region. Median tissue fraction is 0.862 in zero-RNA spots and 0.939 elsewhere. Grid8 retains 94 zero-RNA spots. A tissue threshold of 0.95 retains 34. These regions contain visible stain. The rectangular assay bounds can include unmeasured tissue. The saved data cannot distinguish incomplete assay coverage, local detection failure or registration error. The archived displacement checks peak at zero in all 39 sections. They test only 100 µm increments.

## Reproduction

The CPU run uses the original GCS prefix gs://agrosbio-morphot-data/experiments/density_decomp/ and writes compact outputs under v2_fixed/. Use cpu_start.sh on a fresh Debian 12 CPU VM with storage access. It reads the vocabulary from MoLF commit a59ed24c67f91d7dd1ac912b634f18a6152f2167. The run used NumPy 2.4.6, SciPy 1.17.1 and PyYAML 6.0.5. The compressed half scores contain the training curves and input hashes. The hashes record the current files. They cannot establish whether the original extraction reused stale pixels. No GPU extraction ran.

Run python summarize.py beside halves.json.gz to generate results.json and tables.md. Run python -m pytest -q test_density_decomp.py with the original local score cache and spot files. The original checks use archive_v1.json for regression tests only. Its public ridge and abundant shuffle are obsolete. The corrected results use results.json.

The CPU rerun used morphot-p1fix-cpu in us-central1-c. All 31 tests passed without skips. We verified the input hashes for all 39 sections. We deleted the VM and its disks. The final checks returned zero matching instances and disks.
