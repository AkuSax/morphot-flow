# Fixed-frame local tests

## Dominant blobs

The script verify.py estimates one position independently in each panel. It uses a hematoxylin optical density projection and a scale-normalized Laplacian of Gaussian in H&E. It smooths the dark dot field in the spatial panel. It never searches around the predicted center. It rejects weak peaks and peaks near the border. The score is the smaller relative peak separation outside 4 µm. It is not a probability. The two selected objects can differ. The residual includes object selection error.

The fixed threshold of 0.20 resolved 125/360 pairs. It left 235 unresolved. Only 81/125 resolved distances fell within 5 µm. Conditional mean, median, p90, p95 and maximum were 4.50, 3.00, 11.24, 12.85 and 16.80 µm. The fractions within 2, 4, 5 and 10 µm were 36%, 60.8%, 64.8% and 87.2%. This method fails the coverage rule before any challenge interpretation.

The resolved subset contained 42/50 IPF distances within 5 µm versus 20/39 control and 19/36 other ILD. These counts mix arrays and include TMA5. Reviewer selection, tissue morphology and donor clustering can affect these differences. Do not infer a disease effect. Do not exclude samples on these results.

## Within-sample mismatches

A second descriptive test compares the red optical density field with spatial dot density. Both use approximately 0.9 µm Gaussian smoothing. Compare each pair with all 11 incorrect spatial panels from the same sample. This retains the center bias in both groups. Repeat outside a 6 µm central disk. The native panel wins 3,089/3,960 comparisons across the full window and 3,138/3,960 outside the disk. The mean correlation advantage rises from 0.144 to 0.228. The native mean exceeds the mismatched mean for 29/30 samples in both tests. B15 has other ILD. Its outer mean is 0.002 versus 0.009 for mismatches. It needs targeted review despite its zero whole-image peak.

These comparisons reuse the same panels. They do not give 3,960 independent trials. The test supports localized image dependence. It does not give landmark accuracy. It shares the selected regions and the stain signal with the other checks. See screen.json, specificity.json and status.json. The last file records the baseline before any human review.

## Independent stress test of point matching

Run stress.py with seed 62026. Each simulation uses a 12 by 12 grid of 100 µm windows. Each field has a mean of 20, 50 or 100 uniformly random points per window. Matched points have independent 1 µm Gaussian jitter on each axis. This idealization removes segmentation errors. It tests the matching rule in isolation.

At density 50, the local vote recovered 3, 5, 6 and 8 µm horizontal injections to within 0.013 µm in median x. At 5 µm only 67/144 estimated magnitudes met the cutoff. At 15 µm the algorithm returned 134 high-contrast windows. Their median x was 0.55 µm. The true shift exceeded the search radius. On independent random fields, 133/144 windows met the contrast rule. Of those, 27 had magnitudes within 5 µm. Reciprocal matching put 1,978/3,461 unrelated pairs within 5 µm.

Thus contrast alone cannot establish confidence. A small signed median can conceal a large failure. Require coverage, magnitude tails, broad search and mismatched controls together. Even these checks cannot establish a true correspondence. These stress tests apply to the geometry method. The separate image challenge tests the dominant-blob method.

The independent review shifted all spatial panels. At 0, 5, 7 and 10 µm the native mean exceeded the mismatch mean in 29, 26, 23 and 19 samples. The corresponding win counts were 3,089, 2,449, 2,261 and 2,074 of 3,960. The status field coarse_dependence describes this weak property only. It never qualifies a sample. The fixed H&E projection uses coefficients (1.88, −0.07, −1.14). This heuristic suppresses eosin more than the standard stain matrix. We retained the frozen projection.
