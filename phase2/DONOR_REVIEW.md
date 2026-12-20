See the [completed s05 review](s05/REPORT.md) for the current decision. The notes below record earlier checks. The final review resolves the Swedish image bounds and the SELENOS identifier. The [release audit](s05/TMA5.md) supersedes earlier uncertainty about the TMA5 donor map.

# MorphOT donor review

## Decision

Keep the primary analysis exploratory. Keep the current 7 IPF and 6 control donors until the extra sample links and coordinates pass review. Keep all external spatial cohorts separate from training and model selection.

## Atlas independence

I compared [Adams Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC7439502.1/aba1983_SM.pdf) with Supplementary Table 1 from [Vannan](https://www.nature.com/articles/s41588-025-02080-x). The atlas lists 32 IPF, 28 control and 18 COPD donors. Exclude COPD. The primary spatial cohort uses TMA1–4. I counted all possible pairs with equal diagnosis, reported age and sex. I skipped missing fields. I did not infer identities.

| Group | Spatial records with age and sex | Candidate pairs at equal age | Candidate pairs within 1 year |
|---|---:|---:|---:|
| IPF | 7/7 | 8 | 28 |
| Control | 5/6 | 0 | 4 |

These counts measure ambiguity. They do not show shared donors. One control lacks both fields. Study labels differ. Author affiliations do not establish procurement sites. Ask both study teams for a study-level statement on shared tissue sources and any overlap exclusions. Do not request personal identifiers. Keep independence unknown until documented. Do not remove donors on demographic similarity alone.

Keep GSE135893 out. The prior project audit found three matching labels with matching diagnoses. A second option is the [Hainan study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11233624/) with 5 IPF and 3 control lungs. The authors require a request. Verify donor metadata, tissue sources, control definition, raw counts, permission and panel coverage before a separate replication. The [UK lung atlas](https://5locationslung.cellgeni.sanger.ac.uk/) can support a healthy tissue sensitivity test. Replacing only controls with UK samples would confound study and diagnosis.

## Spatial cohorts

1. [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346). The study includes 12 IPF and 9 control donors. The project found usable image candidates for 11 IPF and 8 controls if inferred links hold. Verify the TMA5 sample map against author records. Request image origins or transforms. Check alignment and repeat donors. Test whether slide or run predicts diagnosis. Freeze new splits before scoring. Do not count the six other ILD donors as IPF. Do not count CAMEO or matched Visium data as extra donors.
2. [Swedish study](https://www.nature.com/articles/s41588-024-01819-2). Grouping [metadata](https://www.ebi.ac.uk/biostudies/files/S-BSST1410/hs_visium_metadata.tsv) by condition and subject_alias gives 19 IPF sections from 4 donors and 6 control sections from 4 donors. The [repository](https://www.ebi.ac.uk/biostudies/studies/S-BSST1410) lists 757,472,562 bytes for H&E and 1,093,092,912 bytes for Space Ranger. Use these files instead of the precomputed cell composition estimates. Verify scale, coordinates, tissue coverage and shared genes without inspecting expression values. Lock a separate Visium evaluation before scoring. The assay and tissue preparation differ from Xenium. A poor result cannot isolate the effect of donor transfer.
3. [GSE248082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248082). The GEO sample export has 12 IPF and 5 normal records with image and matrix files. The series design specifies 9 distinct IPF patients. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12140907/) reports 12 IPF and 5 control lungs and names NDRI and IIAM as tissue sources. Verify the map, full image resolution, tissue selection and source overlap before use.
4. [GSE285246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE285246). Nine sections from three IPF patients cannot provide a balanced test.

Additional donors do not establish a validated lung cell composition baseline. Validate predicted fractions against separate lung annotations before claiming an effect beyond composition. Avoid RNA-derived fractions as input to the image-only model.

This review used public records and local metadata. It did not inspect real expression outcomes, contact authors, change the protocol or run models.

## Independent file check

Run `python -B -W error phase2/verify_swedish_links.py` from the repository root. The check reads the public sample table and the last 131,072 bytes of each ZIP archive. It ignores macOS resource files. It reads directory entries only inside each ZIP.

Both live and cached checks passed. All 25 sample keys match individual JPEG files and Space Ranger directories. Each directory lists a position table, a scale file, a high-resolution PNG and a filtered matrix. The 19 IPF sections cover 12 tissue blocks from 4 donors. The 6 control sections cover 4 blocks from 4 donors. Count donors once. File names cannot establish image alignment, gene coverage or donor independence.

The 19-donor primary design has an important constraint. Reserving 2 IPF and 2 controls for each of two separate evaluation sets leaves 7 IPF and 4 controls. Every balanced 8-donor training draw must use all 4 remaining controls. There are 35 distinct balanced 8-donor sets. Repeated draws do not supply independent evidence. Recalculate these counts if any candidate fails review.

## Review of partial Carbon Medium results

Carbon stopped at its quota. I reviewed its cached records and corrected its analysis. These checks supersede the scratch output. Use the local cache in this workspace. Run both commands from the repository root.

    python -B -W error phase2/s05/review_metadata.py
    python -B -W error -m unittest phase2.s05.check_review -v

### Primary cohort

All 21 inferred sample links agree with the unique remaining metadata candidates. The check uses the tissue array, diagnosis, sex, age, ethnicity and smoking history. It accounts for 24 documented links and repeated samples. Missing fields can agree by absence. This check cannot prove identity. Keep the additional 4 IPF and 2 control candidates outside the primary cohort until the study team confirms the map and we verify TMA5 coordinates. Atlas independence remains unknown.

### External validation

The [Swedish archive](https://www.ebi.ac.uk/biostudies/studies/S-BSST1410) has 25 matching alignment files with 101,907 spots marked as tissue. The files omit image width and height. The earlier result of 0/25 measured missing dimensions. We cannot assess bounds from these files alone. Check JPEG dimensions and inspect overlays before scoring.

I checked all 17 [Rutgers](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248082) gene lists separately. Five cover 336 of 336 primary genes. Twelve cover 321. All 17 share 321. Use a separate prespecified 321-gene comparison if we qualify this cohort. Keep the 336-gene primary analysis. A feature list cannot establish detection or donor identity.

### Alternative atlas checks

The draft selected an untreated mouse sample in a mixed-species study. I corrected the selector and checked the human [control](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3891621) and [IPF](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3891627) gene lists. Each covers 335 of 336 primary genes. The [GSE128033 control list](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3660641) gives the same result. Each lacks the exact symbol SELENOS. Verify all libraries and gene identifiers before deciding on a common panel.

[GSE128033](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128033) and [GSE132771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132771) each report 3 IPF and 3 control lungs. Prioritize GSE128033 for a sensitivity analysis. Keep upper and lower lobes from each donor together. GSE132771 includes sorted cell fractions. Do not count these as separate donors. Neither dataset adds paired image donors or resolves overlap in the existing atlas. No validated lung composition model emerged from this review.

