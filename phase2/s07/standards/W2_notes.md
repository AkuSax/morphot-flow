# W2 notes: spatial resolution and geometry of molecular measurement and histology-to-expression units

Worker W2, s07 Workstream E. Date 2026-12-21. Records in W2_citations.jsonl (25 records: 21 verified, 4 metadata_only). Search log in W2_search_log.jsonl.

Geometry is written as µm and px with units. Where a number is derived by us rather than stated by a source, it is marked "derived".

## 1. 10x Visium: spot, pitch, capture area, tissue fraction, fiducials

- Spot diameter 55 µm, centre-to-centre pitch 100 µm, hexagonal layout: W2-01 (10x/Illumina Visium technical note M-GL-00177 v1.0, p.3 Fig 2). Confirmed again in the iStar simulation methods, W2-12.
- Capture area 6.5 x 6.5 mm, about 5000 barcoded spots, fiducial frame 8 x 8 mm, four capture areas per slide: W2-02 (same note, p.3).
- Uncaptured fraction: not stated by any primary read. The note's Table 1 footnote assumes an average 50% of each capture area is covered by tissue, a sequencing-budget assumption: W2-03 (p.4). A search snippet gave about 28% tissue area captured for classic Visium, from a comparison table; this was not opened. Derived: a 55 µm circle on a 100 µm hexagonal grid covers pi x 27.5^2 / (sqrt(3)/2 x 100^2) = about 27% of the area. That is spot-area coverage, not tissue captured.
- Visium HD bins: 2 x 2 µm bins, and the authors aggregate 4 x 4 of them to 8 x 8 µm bins: W2-04 (Haney et al. 2026, PMC13740319). The 16 µm bin size is not verified (the 16 µm in that paper is a neighbourhood distance, not a bin).
- Space Ranger fiducial alignment accuracy: not found. The Space Ranger Visium HD Loupe alignment page (which describes automated fiducial detection with a manual fallback, per a search snippet) was not read because it returned HTTP 429. HEST-1k states that 3 of 4 corner fiducials are needed (W2-19), and that no error is quantified.

Not found after searching 10x support pages (rate-limited), Europe PMC and arXiv: a documented fiducial registration accuracy in µm, and a verified Visium HD 16 µm bin spec.

## 2. 10x Xenium: pixel size, localisation, section thickness, expansion, diffusion

- Morphology image pixel size 0.2125 µm/px: W2-05 (Xenium documentation, cf.10xgenomics.com). Rounded to about 0.2 µm/px in the iStar benchmark (W2-12).
- Nucleus-expansion default: the Xenium documentation read states "up to 15 µm, or until the expanded boundary hit another cell": W2-06. Janesick et al. 2023 used the same 15 µm maximum: W2-08. A search snippet for the 10x XOA segmentation pages says 15 µm in XOA 1.0-1.9 and 5 µm from 2.0 onward: W2-07, metadata_only. This is unresolved. The version history is not confirmed by a page read.
- Section thickness: 5 µm FFPE sections on Xenium slides: W2-09 (Janesick 2023, Fig 1 legend).
- Transcript localisation precision: not found after searching Europe PMC for localisation precision and diffusion. Not recorded.
- Lateral transcript diffusion or displacement estimates: not found.

## 3. Patch and tile geometry of histology-to-expression methods

- HEST-Benchmark: 224 x 224 px patches at 20x equal 112 x 112 µm (0.5 µm/px implied; not stated directly): W2-15. Patches are centred on each spot (Table A11, W2-17). The spot itself is 55 µm (Appendix B.2, W2-17). The text does not say whether expression supervision matches the 112 µm patch or the spot footprint.
- HEST stored patches: 224 x 224 px at 20x (20x = 0.8 to 0.4 µm/px); images above 1.15 µm/px discarded: W2-16.
- HEST Xenium pseudo-Visium: 55 x 55 µm patches, no spacing, 2.1 million valid patches: W2-18. The 112 µm benchmark patch and 55 µm pseudo-spot are not reconciled in the text.
- iStar: rescales to 0.5 µm/px; a 16 x 16 px tile (superpixel) is 8 x 8 µm: W2-11. Predicted expression is per superpixel, trained against spot-level totals via spot masks: W2-13. Benchmark ground truth superpixels are 8, 16, 32 and 64 µm, with simulated Visium spots of 55 µm and 100 µm pitch from Xenium: W2-12.
- BLEEP: 224 x 224 px patch centred on each Visium spot, roughly 55 µm per side. Implied resolution about 0.25 µm/px, not stated by the paper: W2-20 (arXiv 2306.01859 HTML). So BLEEP's patch is about 55 µm, while HEST's benchmark patch is 112 µm. The two are not interchangeable.
- ST-Net (He et al. 2020): full text not reachable (publisher login). Patch size not established: W2-24, metadata_only.
- Hist2ST (Zeng et al. 2022): no open full text in Europe PMC; patch geometry not established: W2-23, metadata_only.
- HisToGene: not located on Europe PMC or arXiv by title. Not found after searching title queries on arXiv and Europe PMC.
- A 2026 benchmark (Xie et al., Bioinformatics Advances) describes Visium spots of 55 to 100 µm and similar method rankings at both resolutions. It gives no patch size or border rules in the text read: W2-21.
- Xenium-based patch-level prediction study: iStar's Xenium-derived pseudo-Visium benchmark (W2-12) and HEST's Xenium processing (W2-18). No separate Xenium patch-level prediction paper was opened.

## 4. Spot and tile boundary effects

- iStar excludes superpixels outside spot masks (between-spot gaps and background) from training. Each spot's expression is modelled as the sum over covered superpixels: W2-13. No quantitative effect of partial-spot coverage is reported in the text read.
- HEST excludes images above 1.15 µm/px (W2-16). It does not describe a tissue-fraction threshold for spots. It filters genes (non-zero counts in at least 10% of spots) rather than border spots (W2-17). Its "valid patches" are not defined.
- Janesick et al. 2023 reports that the H&E registration gives a common Visium-Xenium capture area of 78% of the full Visium dataset: W2-10. This is an area overlap, not an alignment error.
- Not found after searching Europe PMC for spill-over across spot borders, partial coverage at edges and border-tile exclusion rules. The searches returned only unrelated 2026 papers.

## 5. Sensitivity to misalignment or jitter

- Not found. Europe PMC searches for deliberate misalignment, jitter or shift sensitivity of expression prediction or spot-level measurements returned no relevant paper.
- Related but not sensitivity analyses: iStar states it can bypass registration for multi-section annotation (W2-14, qualitative); HEST states alignment quality can be low without giving a number (W2-19); Xenium-Align automates keypoints for Xenium Explorer and reports no µm error (W2-22).
- STalign (Clifton et al., 2023) reports manual-landmark RMSE of 113 to 266 µm on MERFISH. This comes from an s06 lead and was not re-verified in this session, so it is not recorded here. It is a lead for the registration workstream, not a sensitivity result.

## Unresolved access restrictions

- 10x support and product pages (XOA algorithms overview, Visium HD Loupe alignment, Visium HD product page) returned HTTP 429 on every try this session.
- CG000686 Visium HD Performance technical note: PDF exceeds the 10 MB fetch limit.
- ST-Net (Nature Biomedical Engineering): publisher login (HTTP 303/302); no PMC copy.
- iStar (Nature Biotechnology): the PMC HTML was read, so the full text is available. The bioRxiv preprint returned HTTP 429 and was not used.
- Janesick 2023: the Nature page is a login redirect; the Europe PMC XML was read instead.
- HEST-1k: read via web-fetch subagent; quotes need re-checking (flagged in W2-15 to W2-19).
- Hist2ST and TESLA: no open full text in Europe PMC; metadata only.
- Not found after searching Europe PMC and arXiv (OpenAlex was not searched this session): HisToGene full text; Xenium localisation precision; Xenium transcript diffusion; border-spill analyses; misalignment sensitivity studies.
