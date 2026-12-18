# data-s01

Partial. All 12 tests passed with synthetic rows and simulated metadata responses.
The adapter checks row IDs, donor mappings, panel uniqueness, dimensions and exact counts.
Changes to labels left image features and IDs unchanged.

The public release card confirms UNI with 1,024 features and 343 niche counts.
The schema request returned HTTP 401.
GSE136831 lists gene IDs and donor metadata.
The header confirms donor and disease fields.

Real experiments require the sample-to-patient map, ordered panel, encoder record, compatible diagnoses and evidence of donor independence.
Obtain the release manifest first.
Check cell overlap before cell analysis.
See phase2/data/README.md for sources and checks.
