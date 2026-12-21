# s07 A: public registration artifact recovery

Run s07-recovery-A. Date 2026-12-21. Question: does any public source keep the original H&E-to-Xenium registration of GSE250346 and GSE276945 (Vannan et al. 2025)? We need BigWarp landmarks, transforms, alignment CSV files, crop origins or core placements.

## Verdict

We found no original landmarks, transforms, alignment CSV files or per-core crop origins in the inspected material. One placement file was public in March 2025. GEO removed it later. We did not locate an archived copy.

## Method

- The lead read GEO, SRA, BioProject, the Wayback Machine, LungMAP, GitHub and InSituPy.
- Three Claude Haiku 5.5 workers (medium effort) searched literature, code hosts and data portals. Their areas did not overlap.
- We used only read-only requests. We read metadata and small files only. For large files we used HEAD requests and range reads of at most 32 MiB.
- We did not log in. We accepted no license. We did not download any large file. We did not upload anything or contact anyone.
- Machine-readable records:
  - [recovery/inventory.json](recovery/inventory.json): 20 lead items, 61 worker items and the worker gaps. Items carry URLs, sizes, hashes and dates.
  - [recovery/search_log.tsv](recovery/search_log.tsv): 201 access and search rows.

## Key evidence

| ID | Source | Finding |
|---|---|---|
| L10 | [Wayback 2025-03-18 GEO page](https://web.archive.org/web/20250318085112id_/https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346) | The page lists `GSE250346_HE_TMA_sample_placements.txt.gz` (319 b) and `GSE250346_README.txt` (1.9 Kb). The current release has neither file. |
| L11, L12 | GEO FTP and `/geo/download` | Both removed files return 404. The Wayback CDX has no capture of either file. Their content is unknown. |
| L10 | Same snapshot | Old whole-slide names give the Xenium slide for each TMA: TMA1 0003817, TMA2 0003789, TMA3 0003392, TMA4 0003400, TMA5 Xen0024909 (scan 2024-05-22). The current IPFTMA1–5 `.svs.tiff.gz` files have the same sizes. |
| L04 | Current README | The README says that sample assignments are in "accompanying powerpoint slides". No observed release contains these slides. |
| L01–L03 | Current GEO manifest and SOFT | These files are identical to the 2026-12-18 cache. The manifest has no alignment, landmark, transform or placement file. |
| L13, L14 | Per-sample and series Xenium bundles (32 MiB prefixes) | Each bundle is a Xenium Ranger 1.7.0.2 `relabel` run from 2024-05-14. Its `_filelist` shows only standard outputs. It has no H&E, alignment or transform file. `experiment.xenium` gives 0.2125 µm/px and one region per sample. |
| L08 | GSE276934 (GSM8509590) | This is a Visium HD fiducial registration JSON with 3×3 transforms. It maps a post-Xenium TMA5 H&E to the Visium HD slide, for 4 cores only. It does not give the Xenium frame. |
| L09 | SRA and BioProject | GSE250346 has no SRA runs. The only run is Visium HD SRR30635153. |
| L15, L16 | [LungMAP LMEX0000004411](https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411) | There are 24 Vitessce configurations for TMA1–4. Each pairs a pyramidal DAPI MIP with a "Registered HE" image, about 190 MB each. The configurations contain no transform. These are derived images in the same frame, not the registration itself. |
| L17, L18 | Spatial_PF (main, `tniche`, tag `Publication`), Wayback 2023-12, Zenodo 14538392 | We grepped 44 files and got no registration terms. Software Heritage has no origin for this repository. |
| L19 | InSituPy tutorial (PMID 41692967) | A third party registered 6 hand-drawn TMA5 regions again with SIFT. The tutorial states: "we were not able to find the TMA layout". The outputs were not deposited. |
| Workers | Paper, 5 supplements, bioRxiv v2, DataCite, Zenodo, Figshare, Dryad, OSF, BioStudies, CELLxGENE, Hugging Face, GitLab | All of these were negative for registration artifacts. HEST and CAMEO are gated. We read their metadata only. |

## Gaps

1. The content of the removed placement file and the old README is unknown. We found no working download. This needs outside contact, which this task did not allow.
2. We did not stream the full member lists of the 25 sample bundles, `IPFTMA5.tar.gz` (47.8 GB) or RAW.tar. Files that the depositors added outside the pipeline output stay possible.
3. No public code search was available: GitHub code search needs a login, and grep.app returned 429. We did not inspect the 7 Spatial_PF forks.
4. Not covered: Synapse, IDR, HCA, Mendeley, 10x, AWS/GCP open data, STOmics/SODB, omero.lungmap.net.
5. Of about 100 citing papers, we screened 4. We could not fetch bioRxiv v1 or the JoVE NICHES text.
6. We did not test whether the Visium HD H&E TIFF and the TMA5 whole slide come from the same scan.
7. Worker items are unverified unless they are repeated as lead items. The lead re-verified the branches, the tag, the Software Heritage result and the Zenodo record.
8. The local cache file `PMC11906353.xml` from 2026-12-18 is an error page, not the article text.

## Next actions

- Coordinator: decide whether to ask GEO or the authors for `GSE250346_HE_TMA_sample_placements.txt.gz`, the old README, the PowerPoint slides and the BigWarp landmark files.
- The executive completed a direct [LungMAP projection check](DAPI_RESULTS.md) after this inventory.
