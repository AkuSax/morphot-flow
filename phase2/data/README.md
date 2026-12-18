# Niche data

Call `phase2.data.make_batch(rows, donors, genes)` with one row per patch.
Supply an ordered panel and a verified sample-to-patient map.
The adapter preserves the input order.
It checks each count vector against the panel length.
It cannot detect a permutation of an unlabeled count vector.
It checks row ID uniqueness within each batch.
Check uniqueness across batches before a split.

## Metadata evidence

Run `.\run.ps1 python -m phase2.data.probe` separately.
The probe uses the existing Hugging Face session for a schema HEAD request.
It does not follow redirects or print credentials.
It reads the public file lists and the pinned release card.
It requests the first 1,024 compressed bytes of the GEO metadata file.
It decodes only the header.

The [pinned CAMEO-Lung card](https://huggingface.co/datasets/theislab/CAMEO-Lung/blob/5cfbe431d628efa1086b680627bea5b9913530c8/README.md)
identifies img_embed as UNI with 1,024 features.
It gives spot_gexp a shape of [1, 343].
The card describes 71,309 patches from 23 samples and 19 patients.
The card does not establish the encoder checkpoint or the preprocessing parameters.
Obtain the release extraction record before a real experiment.

The [GSE136831 record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831)
lists gene IDs, cell barcodes, cell metadata and a sparse count matrix.
The [public file list](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136831/suppl/) confirms all four files.
The header includes Subject_Identity, Disease_Identity, Library_Identity and CellBarcode_Identity.
These fields support a donor audit within the atlas.
They do not prove independence from the spatial cohort.

## Checks before real experiments

1. Pin the revision from the report. Verify the Arrow shard order against state.json.
   Record each shard checksum. Form row_id from the revision, split, shard path and zero-based row offset.
   Assign this ID before filtering or shuffling. Never use RNA, masks or cell coordinates for IDs.
2. Obtain the ordered 343-gene panel from the release export record.
   Check the axis against the original Xenium export. Record a checksum of the ordered list.
   Align atlas gene IDs to unique panel IDs. Resolve aliases and duplicates before selection.
   Keep the panel order. Exclude unmatched genes from both matrices.
   Check atlas barcode order against matrix columns and cell metadata.
3. Obtain the release sample manifest. Join each sample to an explicit donor in the
   [source study](https://doi.org/10.1038/s41588-025-02080-x)
   or its [sample and donor table](https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411).
   Require one donor per sample. Verify the totals. Never parse sample names to infer donor IDs.
   Group all samples from each donor in one split.
4. Verify donor independence with a trusted cross-study donor map or cohort records.
   Different IDs alone cannot exclude overlap. Verify compatible diagnoses before pooling.
   [GSE136831](https://www.ncbi.nlm.nih.gov/gds/?term=PRJNA563828) includes IPF, COPD and controls.
   Do not equate all pulmonary fibrosis with IPF. Do not use COPD as a control.
   Keep atlas cell labels separate from patch annotations.
5. Before cell analysis, compare original cell IDs across patches within each sample.
   Whole cells can cross patch boundaries. Integer centroids cannot establish cell identity.
   Resolve duplicates before a cell split. Stop if the original IDs remain unavailable.
