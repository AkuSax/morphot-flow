# reconstruction-s01 · Original dataset reconstruction feasibility

Question: can GSE250346 (Vannan et al., Nat Genet 2025, Xenium lung, reported 45
samples from 35 donors) support a reproducible image-to-expression benchmark, as the
primary source or as a fallback to theislab/CAMEO-Lung?

## Known context

- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346 ; supplementary
  listing under https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/
- Paper: https://doi.org/10.1038/s41588-025-02080-x ; LungMAP record:
  https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411
- The public inventory reportedly includes a corrected Seurat object, histology images,
  annotations and raw spatial data. Verify each claim.
- The benchmark consumes `phase2.data.make_batch(rows, donors, genes)`: rows have
  `name`, `row_id`, `img_embed` [D], `spot_gexp` [G] integer counts. Read
  `phase2/CONTRACT.md`, `phase2/data/README.md` and `phase2/EXPERIMENT.md`.

## Investigate

1. File inventory: names, sizes, formats, per-sample vs bundled, access requirements
   (GEO, LungMAP, Zenodo, 10x, other mirrors). Use listings, HEAD and range requests only.
2. Named expression features: is the 343-gene panel (or another count) published with
   names and a stable order? Where?
3. Sample and donor identifiers: are sample→donor links and diagnoses published
   (GEO sample characteristics, supplementary tables)? Report counts only.
4. Image registration: H&E vs Xenium DAPI/morphology; coordinate systems (µm, pixels),
   pixel size, alignment matrices, whether H&E is on the same section.
5. Transformation and alignment metadata availability per sample.
6. Whether a subset supports a reproducible benchmark; which samples are smallest.
7. Advantages over CAMEO-Lung: donor count, named features, cell-level data, control
   of patching and encoder, diagnoses.

## Implement (phase2/feasibility/reconstruction/)

Offline utilities with synthetic fixtures. Expose at least:

- `apply_affine(points, matrix)` and `check_alignment(points_a, points_b, matrix, tol_um)`
  → residual statistics and pass/fail for 2x3 or 3x3 transforms.
- `aggregate_patches(cell_xy_um, cell_counts, patch_origin_um, patch_size_um)` → integer
  niche counts per patch, deterministic cell-to-patch assignment by centroid, documented
  boundary rule.
- `check_features(names, expected_count)` and `check_samples(sample_to_donor, expected_samples)`.
- `to_rows(sample, row_ids, embeddings, counts)` → rows accepted by `phase2.data.make_batch`
  (test this with the real function).

Tests: known transforms recover points; misregistration beyond tolerance fails; boundary
cells assigned once; patch sums equal cell sums; panel order preserved; missing or
duplicate samples rejected; round trip through make_batch.

## Deliver

Per `phase2/feasibility/CONTRACT.md`: SUMMARY.md, REPORT.md, findings.json, tests.
In REPORT.md also include: file inventory table, reconstruction feasibility assessment,
the smallest single-sample reconstruction test (inputs, steps, pass criteria),
storage/RAM/CPU/GPU estimates with stated assumptions, and a recommendation (primary,
fallback, or neither). Do not download images, counts or objects.
