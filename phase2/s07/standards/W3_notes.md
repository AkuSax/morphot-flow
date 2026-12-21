# W3 notes: nuclear/cell dimensions, density and processing effects in human lung sections

Worker W3, s07 Workstream E. Date 2026-12-21. Records: `W3_citations.jsonl` (20). Searches: `W3_search_log.jsonl` (27 entries).

Only two lung-morphometry primaries were found, and both are abstract-only. No record gives nuclei/mm² in normal or fibrotic lung sections. No record gives a human nuclear diameter for lymphocytes, fibroblasts, endothelium or airway epithelium.

## 1. Nuclear diameter / area of main lung cell types
- Answer: Crapo et al. 1982 (8 normal adult lungs, ages 19-40) report mean nuclear diameters of 5 major parenchymal cell types of 7.54-8.77 µm, with little variation between types. Per-type values are not in the abstract. (W3-01, abstract_only)
- Stone et al. 1992 report up to 6-fold size differences between lung cell types within one species, from 3-D nuclear reconstructions in nine mammalian species. Human values are not stated in the abstract. (W3-04, abstract_only)
- Not found: nuclear diameter or area for lymphocytes, fibroblasts/myofibroblasts, endothelium, airway epithelium, or AT1/AT2 individually in human lung sections. Searched Europe PMC (about 12 queries), PubMed efetch, WebSearch (5). The NuInsSeg dataset (W3-15) gives counts only, not nuclear size.
- Alveolar macrophage size from bronchoalveolar lavage (BAL), not tissue: sarcoidosis cell area 368.2 ± 169.3 µm² vs controls 281.4 ± 90.9 µm² (W3-19). Not a tissue-section value.

## 2. Cell diameter / volume
- Crapo 1982: AT1 mean volume 1,764 µm³, surface covered 5,098 µm²; AT1 are 8% of cells. AT2 are 16% of alveolar cells with mean volume half that of AT1 (7% of alveolar surface). Endothelial cells are 30% and interstitial cells 37% of lung cells. Macrophages range 3-19% of alveolar cells. (W3-02, W3-03, abstract_only)
- Not found: AT2 volume in µm³ or diameter in µm. Stone 1992 abstract gives no absolute values.

## 3. Nuclei or cells per mm² in lung sections (normal vs fibrotic)
- Not found. Vannan et al. 2025 (45 Xenium lung TMA cores, 1,630,319 nuclei) report total counts only, not per mm². (W3-06)
- Vannan et al. state that 2-D segmentation of 3-D tissue leaves contamination inside the nuclear boundary. (W3-08)
- Xenium resource (Bilous et al. 2026): default cell boundary is a 5-µm radius expansion around each nucleus; nucleus-only segmentation still shows contamination. Tumour, not fibrotic. (W3-16, W3-17)
- COAST (Manzato et al. 2026): about 250,000 cells per consecutive Xenium lung adenocarcinoma section. Tumour, not fibrotic. (W3-18)
- NuInsSeg H&E: 28.9 nuclei per 512×512 px image on average for the human lung subset (318 nuclei, 11 images). The physical pixel size is not in the text read, so this cannot be converted to nuclei/mm². (W3-15)
- Not found after searching Europe PMC (about 9 density-specific queries) and WebSearch. The Vannan GEO data (GSE250346) was not downloaded, per brief.

## 4. Effect of processing on tissue dimensions
- Lum and Mitzner 1985 (eleven mammal species, lung): linear dimensions after fixation are 0.8-1.3 times the pre-fixation value. Histologic processing gives a ratio of 0.6-0.7 (i.e., about 30-40% linear reduction, my arithmetic). Abstract only. (W3-09)
- Kansu et al. 2017 cite lung linear shrinkage of 24-36% from Lum and Mitzner. This does not match the 30-40% arithmetic above. The two are not reconciled because the full text of Lum and Mitzner is not open. (W3-10)
- Burns and Lee: parenchymal organs (lung included) about 16.9% average shrinkage. This figure came only from search-result text; the PDF was unreadable. Not usable as verified. (W3-12, metadata_only, value null)
- Sheep nasal mucosa: shrinkage significant between resection and fixation (no percent read). Non-lung. (W3-11)
- Contradiction to keep in view: the lung range 24-36% (review) and 30-40% (abstract arithmetic) disagree. Use the primary Lum and Mitzner full text before quoting a number.

## 5. Section thickness and nuclear appearance between stains
- Xenium FFPE: recommended section thickness 5 µm (10x CG000578 Rev F handbook, p.25 "Section Thickness"). (W3-13, vendor_doc, verified)
- Vannan et al.: Xenium sections of 5 µm; H&E on a separate 5-µm section of the same block. (W3-05)
- H&E lung sets: NuInsSeg lists lung among tissues cut at 4-5 µm (W3-14). Lung-specific H&E thickness is not separately stated.
- Implication (my inference, not from a source): two stains on the same physical section show the same nuclear profiles, so no shrink or cut-depth difference arises. A 5-µm section from an adjacent cut samples a different 5-µm slab. Nuclei of about 8 µm diameter (W3-01) are therefore cut at different planes, and nuclear profile size and count can differ between the two. Alignment then depends on the 2-D landmark or nuclear-matching approach, as COAST (W3-18) does for serial Xenium sections.

## Unresolved access restrictions
- Crapo 1982 (PMID 7103258; 7091881): not open access. Abstract only.
- Stone 1992 (PMID 1540387): not open access. Abstract only.
- Lum and Mitzner 1985 (PMID 4062038): not open access. Abstract only.
- Burns and Lee: RCVS PDF returned HTTP 404 and a damaged-file error; journal copy not located.
- 10x support web pages returned HTTP 429 (rate limit) to curl. The PDF of CG000578 was readable.
- PubMed esearch returned no output twice; no zero-hit claim is made from it.
- Europe PMC fullTextXML returned 503 once; PMC efetch XML worked.
- CellPrior-net (PMC13636067) full text returned an 87-byte error; not read.
- Stone 1992 author list not extracted; citation uses "Stone et al." as in the brief.
- Author initials were not extracted for Bilous, Manzato and Ishida; surnames only are given.
