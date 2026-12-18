# Data stream summary (P0)

**Status: partial.** Cohort, effective sample sizes, the 12-slide adapter and acquisition costing are done and tested. Identity checks needing file access remain open.

## Headline
- 177 HEST Visium candidates; 166 pass design eligibility (Bowel 72/73, Kidney 55/62, Brain 39/42). Exclusions: organoids, targeted panels, a probable duplicate, identity or metadata conflicts.
- Eligible study groups (at least 2 slides in brackets): Bowel 9 (5), Kidney 4 (3), Brain 6 (4).
- Known donors (HEST patient column, namespaced by study): Bowel 9 (19 slides), Kidney 46 (47), Brain 11 (14).
- Slide-weighted effective group count: Bowel 2.7, Kidney 2.6, Brain 3.8.
- Confounding: COLON MAP is 41 of 73 bowel slides (FFPE, tumour). All 24 Kidney TLS slides are tumour. The 11 healthy bowel slides come from three studies.

## Verified versus metadata-only
- Verified from local files (12 bowel slides): exact barcode joins, no duplicates, xy in micrometres on the Visium 100 um pitch (median nearest neighbour 99.3 to 100.0 um), counts equal source, and the 28 descriptors reproduce the pilot exactly.
- Metadata-only: other counts, donors, panels. Patch and CellViT availability is from the public listing.
- Unverified: MEND48/49/54 versus organoid identity, NCBI599 versus NCBI714, spatialLIBD donor mapping, COLON MAP specimen keys.

## Caveats and next
Donor-unit lower bounds: Bowel 15, Kidney 48, Brain 16. HEST downloads are gated (401 on resolve URLs); nothing was downloaded. Next: coordinator authorises identity checks and the smallest kidney and brain batch before the lock. Files: results/data/*.csv.
