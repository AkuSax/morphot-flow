# TMA5 release audit

The [follow-up](DATA_RESOLUTION.md) estimates all six crop positions from image and coordinate data. It supersedes the initial header checks below.

## Donor grouping

The public release supports grouping by donor. The [GEO design and corrections](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346) define the donor code and replicate suffixes. The [family SOFT file](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/soft/GSE250346_family.soft.gz) links accessions to files. The [paper](https://www.nature.com/articles/s41588-025-02080-x) supplies donor codes in Supplementary Table 1 and sample names in Table 6. Table 1 alone does not contain a GSM crosswalk.

I matched each corrected transcript filename to one Table 6 name. I retained the site, disease code and entire patient number. I removed only recognized region and replicate suffixes. I checked the result against the title, donor table, TMA membership, 24 existing LungMAP links and 21 prior inferred links. All 45 samples agree. They represent 35 donors. The remaining 21 links now have support from the published naming rule. They are still derived links. No production eligibility flag changed.

TMA5 comprises GSM8505448 through GSM8505464. All 17 sample fields in the cached header checks agree with the corrected filenames. Fourteen differ from their legacy fields. The [release README](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_RDS_README.txt) retains old names for compatibility. On May 8, 2025, GEO distinguished GSM7990534 and GSM8505453 as TILD117MA1 and TILD117MA2. Their H&E filenames still share the old sample stem. Join images by GSM. Group both records under the same donor. The one cross-array donor has another ILD diagnosis.

Fourteen TMA5 samples have registered H&E files. Six add distinct eligible diagnoses beyond the existing cohort. Four have IPF and two are controls. These candidates still require registration review. They would increase the primary cohort from 13 to 19. The [parent series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276945) adds no donors.

## Run and exclusion records

Keep title run, characteristics run and instrument timestamp separate. Seven run fields disagree. Eight records disagree on run or punch size. TMA1 and TMA2 filenames show March 8, 2023. TMA3 and TMA4 show March 13. TMA3 has three Run2 titles and one Run1 title. All eight TMA4 titles say Run2. All 17 TMA5 titles and run fields say Run1. Their processed transcript filenames lack an instrument timestamp. Do not infer the acquisition order or a failed run from these labels.

The series also lists separate coordinate and nucleus exclusions for VUILD105MA1. Check the release version before applying exclusions. GEO records a June 6, 2025 processed-data update. The README documents a gene label correction. Never mix releases.

## Image geometry

The [paper methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/) describe approximately 200 landmarks per image pair. BigWarp used H&E as the moving image and DAPI as the target. A thin plate spline deformed the image. A single affine matrix cannot reproduce this transformation.

The registered TMA5 TIFF headers specify 0.2125 µm per pixel. The first whole-slide directory specifies 39,600 × 24,915 pixels and 0.5029 µm per pixel. These scales do not give crop origins. The released H&E crops already include the warp. We need the mapping from each crop to the Xenium coordinate frame. We do not need to repeat the warp if we can verify that mapping.

I checked all 12 files at [Spatial_PF revision 99da8d1](https://github.com/Banovich-Lab/Spatial_PF/tree/99da8d1954e0c2680f0b87a672ac5eda9f438178). The partition script uses zero origin defaults. The preprocessing script shifts TMA5 x by 20,000 and reverses y for a combined plot. Neither step supplies per-core registration. I found no exported BigWarp landmarks or per-core transform table there.

The [GEO file manifest](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/filelist.txt) lists no separate alignment file or experiment.xenium. The TMA5 raw output is a separate 47.8 GB gzip archive. The coordinator inspected its first 128 MiB and found 66 member headers including instrument fields of view. Its full contents remain unknown. A raw instrument file would still need evidence linking its coordinate frame to each registered H&E crop. The [HEST v1.1.0 CSV](https://github.com/mahmoodlab/HEST/blob/main/assets/HEST_v1_1_0.csv) has 20 matching records with 19 patient labels. It lists scale estimates of 0.2125 µm per pixel. It lacks per-core transforms and an explicit TMA5 accession map.

## Reproduction

Run from the repository root with the local metadata cache. The first command writes the private 17-row CSV under local/phase2/s05. The second command uses offline tests. The final command reads a bounded range of the whole-slide file.

    python -B -W error phase2/s05/release_map.py
    python -B -W error -m unittest phase2.s05.test_release_map -v
    python -B -W error phase2/s05/tma5_slide.py
