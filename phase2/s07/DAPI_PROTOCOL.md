# Independent image-channel check

Freeze this supplemental experiment before computing correlations. It follows the audit and the s06 vote results. The LungMAP example with paired accessible headers defines the sample (B08). Its s06 flag is known. Do not select a second sample from the results.

Use the LungMAP morphology maximum intensity projection and the original registered GEO H&E. Confirm dimensions and input hashes. Compare all confident s06 vote windows with a complete field of view. Use the 100 µm vote grid and a central 85 µm square. Pool 4 × 4 pixels to 0.85 µm. Subtract Gaussian smooths at 1 and 4 bins. Compute local normalized cross-correlation with ±20 bins per axis and subpixel peak refinement. Use H&E minus DAPI. Report all windows, edge hits, peak correlation, magnitude and vector disagreement. Use no agreement-based exclusions.

Compare to a cyclic half-list mismatch of DAPI windows. Test a +5-bin H&E search-center shift. The estimated x component should decrease by 4.25 µm if the match stays within range. Split results by the pre-existing P2 5 µm warning. Compare a subset with correlation above the mismatch 95th percentile descriptively. This is a falsification check. DAPI was the producer target. It is independent of transcript localization but cannot serve as held-out ground truth. No fit, correction or release.
