# Geometric sensitivity of 54.4 µm tiles

The point analysis covered 15 primary samples and six TMA5 candidates. At a 5 µm axis shift, mean retention was 91.2% for primary pooled transcripts and 91.0% for TMA5 nuclear transcripts. At a 5 µm diagonal shift, retention fell to 87.9% and 87.8%. The B01 pilot measured tissue-mask coverage and nucleus-centroid overlap on the same tile lattice. B01 provides the only completed image-mask run after A5.

## Point retention across samples

The point analysis ran 308 scenarios per sample. The primary cohort had 13 donors. TMA5 had six donors. The analysis sampled up to 120,000 points per point set and used equal donor weights. Retention is the fraction of points in kept tiles at baseline that stay in the same tile. Nuclear transcripts are points inside nuclei. The B01 nucleus-centroid analysis uses one estimated centroid per nucleus. [Point protocol](POINT_PROTOCOL.md) · [Sample metrics](point_samples.csv) · [Donor retention and 95% bootstrap intervals](point_donors.csv)

| Shift | Primary pooled | Primary nuclear | TMA5 nuclear |
|---|---:|---:|---:|
| 3 µm axis | 94.7% | 94.8% | 94.6% |
| 5 µm axis | 91.2% | 91.2% | 91.0% |
| 5 µm diagonal | 87.9% | 88.0% | 87.8% |
| 10 µm axis | 82.1% | 82.2% | 81.9% |
| 10 µm diagonal | 76.5% | 76.6% | 76.2% |

At 5 µm, the primary pooled mean retention was 89.4% for rotation, 89.5% for scale, 88.4% for each Gaussian field family, and 88.0% for the rescaled s06 vote field. With the s06 vote field at its estimated amplitude, mean retention was 94.0% in the primary cohort and 97.9% in TMA5. Those fields give displacement scenarios. They do not measure true registration error. [Donor results](point_donors.csv)

The selected s06 reciprocal-pair centroids gave 5 µm axis retention of 91.2% in the primary cohort and 91.0% in TMA5. With the estimated vote vectors, retention was 92.1% and 97.4% within confident windows. Selection limits this check to matched centroids. [Matched-centroid protocol](PAIR_PROTOCOL.md) · [Donor results](pair_donors.csv)

At a 5 µm axis shift, the tile-fraction bounds allowed flip-out for 9.1% of primary tiles and 6.8% of TMA5 tiles across directions. The bounds required no flip-outs at that shift. Among tiles with baseline tissue fraction from 0.50 to less than 0.75, possible flip-out rose to 32.3% and 30.7%. TMA5 point retention was 88.3% in the sparse stratum and 91.3% in the dense stratum. The density strata use reciprocal-pair counts. The bounds use baseline tile fractions. Actual mask changes across the cohorts remain unmeasured. [Stratum results](strata_summary.csv)

## B01 tissue mask and nucleus centroids

B01 had 346 kept tiles and 12,763 nucleus centroids before tile selection. The A5 run used the H&E tissue mask in 3.4 µm bins, 1,192,778 area points, and 120,147 sampled pooled transcripts. The first four numeric columns give the mean of the tile medians across directions or seeds. The loss column gives the 95th percentile across tile and variant pairs. The last column gives the mean percentage of kept tiles that fell below 50% tissue. [B01 summaries by scenario and stratum](geometry/results/cohort_summary.csv) · [B01 summaries by variant](geometry/results/per_sample_all_tiles.csv)

| Scenario | Area IoU | Pooled Jaccard | Nucleus Jaccard | Mask coverage | P95 pooled loss | Flip-out |
|---|---:|---:|---:|---:|---:|---:|
| 3 µm axis | 0.895 | 0.908 | 0.913 | 0.949 | 10.3% | 3.2% |
| 5 µm axis | 0.831 | 0.850 | 0.852 | 0.913 | 15.9% | 5.9% |
| 5 µm diagonal | 0.776 | 0.798 | 0.807 | 0.886 | 19.6% | 5.7% |
| 5 µm smooth | 0.796 | 0.820 | 0.830 | 0.900 | 25.6% | 6.6% |
| 5 µm correlated | 0.794 | 0.819 | 0.819 | 0.902 | 29.5% | 7.4% |
| 10 µm axis | 0.689 | 0.717 | 0.717 | 0.823 | 30.5% | 12.1% |

At a 5 µm axis shift, a mean of 24 tiles flipped in within the analysis region. Flip-out was 6.4% at tile edges and 0% in the interior. The B01 pooled Jaccard curve crossed 0.90 at 3.27 µm for axis shifts and 2.33 µm for diagonal shifts. The B01 tile-level fifth percentile crossed 0.80 at 4.17 µm and 3.23 µm. These are descriptive crossings for one sample. [Strata](geometry/results/cohort_summary.csv) · [Breakpoints](geometry/results/breakpoints.csv)

The pre-A5 pilot had 600,079 sampled pooled transcripts. For 5 µm axis shifts, its pooled median across tile and variant pairs was 0.849 for pooled Jaccard, 0.857 for nucleus Jaccard, and 0.913 for mask coverage. The A5 rerun gave 0.850, 0.857, and 0.913 with the same summary. The independent B01 point analysis gave 0.850 Jaccard at 5 µm and 0.718 at 10 µm for axis shifts. It weights points within each direction. The B01 pilot weights tiles in its summaries. [Run receipt](geometry/results/RUN_RECEIPT.md) · [Independent point results](point_samples.csv)

## Checks and limits

- The pre-A5 pilot failed the identity check. A5 corrected the tissue-fraction estimate. The amended run passed the recorded C0–C5 flags. C5 verified H&E and coordinate hashes. It recorded the s06 tile hash without comparing it with a reference hash. The 16 focused tests passed. [Run receipt](geometry/results/RUN_RECEIPT.md) · [Amendments](geometry/AMENDMENTS.md)
- Ten B01 scenarios exceeded the 0.5 µm inverse-residual limit. The summaries omit their mask and flip metrics. The point metrics use the forward map. The finite analysis region can truncate gross-control area and mask estimates. Flip-in counts apply only inside that region. [Variant checks](geometry/results/per_sample_all_tiles.csv)
- The image-mask results cover one sample, one donor, and one slide. The B01 tables therefore have no donor bootstrap interval. The cohort point results include control probes on primary pooled coordinates and use nuclear transcripts for TMA5. They give point retention under geometric perturbations. They cannot establish cohort mask or nucleus-centroid behavior, molecular concordance, or a registration threshold. [Frozen protocol](GEOMETRIC_SENSITIVITY_PROTOCOL.md)
