# Partition F image eligibility amendment V1

This amendment fixes the image rules before extraction. Keep RNA sealed.
Use the original gate report and the section register in eligibility_amendment.json.
The register preserves the original gate flags and dimension errors.
Quarantine each unresolved exception. Do not change the original gate results.

## F1. GSE335979. PROVEN_DISJOINT

Use only the 10 primary rows on HD2, HD3, HD4, HD6, HD7 and HD8.
Use the six low-resolution rows only for sensitivity analysis.
Use identity and native pitch. Require dimension, axis and NCC passes.
Ignore only shrink gains on full capture. Shrink moves boundary bins inward.
Keep the original drop and exclude flags in the audit.
Use complete 6 × 6 units. Require tf ≥ 0.50 and ctr ≤ 2 px.
Six primary slides give a minimum two-sided sign-flip p of 0.03125.

## F2. GSE268014. NO_MATCHING_IDENTIFIER_FOUND

Exclude Visium1 rows GSM8283916 and GSM8283918.
Use identity except on Visium2. Transpose GSM8283917 and GSM8283919 once.
Their original dimension errors are 0.02617 and 0.05374.
Verify dimensions, corners and overlays after the transpose.
Keep both rows in quarantine until all checks pass.
Require dimension, axis and NCC passes. Require tf ≥ 0.50.
Use mpp_pitch. Divide 100 µm by the measured pitch in pixels.
The rounded range is 0.4263–0.4274 µm/px.
Reject the 55 µm diameter estimate near 0.362 µm/px.

Retain GSM8283904 under the shrink exception. Keep identity and native pitch.
The original gate gave a drop result despite NCC 0.998 and Dice 0.920.
GSM8283912 has NCC 0.996 and Dice 0.668. The original mask gate gave a drop result.
Retain this row only after a documented image review supports the mask exception.
Keep this row in quarantine until that review. Repeat the analysis without it.

Use at most 23 donors on seven slides.
Seven slides give a minimum two-sided sign-flip p of 0.015625.
For both cohorts, nest donors within slides. Report slide-level sensitivity.
Recalculate the minimum p if the slide count changes. Never count spots as independent replicates.
