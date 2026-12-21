# W2 worker log: contrastive, retrieval, generative and foundation-model H&E to spatial expression

Date: 2026-12-21. Protocol: PROTOCOL.md (same folder). Scope: registration practice only. No performance numbers extracted.
Output: W2_contrastive_foundation.jsonl (9 rows, all parsed OK with python).

Caveat on quotes: the WebFetch tool returns a model-summarised page, so most quotes below came through that tool and must be checked against the primary text before they are cited in a report. Quotes marked (XML grep) came from the Europe PMC full-text XML of STPath, read by text search.

## 1. Search log

| Date | Engine | Exact query (abridged) | Hits seen | Screened | Included |
|---|---|---|---|---|---|
| 2026-12-21 | WebSearch | BLEEP Bimodal Embedding Predicting spatial gene expression H&E contrastive Xie NeurIPS 2023 arXiv | arXiv 2306.01859 (v1, v2), NeurIPS poster and proceedings | 1 | 1 |
| 2026-12-21 | WebSearch | mclSTExp multi-modal contrastive learning spatial transcriptomics H&E Briefings in Bioinformatics 2024 | arXiv 2407.08216, PMC11952928, PMC11907906 | 1 | 1 |
| 2026-12-21 | WebSearch | Loki OmiCLIP Nature Methods 2025 visual-omics foundation model | PMC12240810, PMC12047990, Research Square rs-5183775, Sciety | 1 | 1 |
| 2026-12-21 | WebSearch | Stem diffusion model spatial transcriptomics histology ICLR 2025 Zhu | arXiv 2501.15598, iclr.cc poster 30320 | 1 | 1 |
| 2026-12-21 | WebSearch | STPath foundation model spatial gene expression whole slide H&E 2025 arXiv | bioRxiv 2025.04.19.649665; no arXiv version; several 2026 look-alikes | 1 main + 6 look-alikes | 1 |
| 2026-12-21 | WebSearch | DeepSpot Nonchev 2025 spatial gene expression histology H&E | medRxiv 2025.02.09.25321567; github ratschlab/DeepSpot; DeepSpot2Cell; DeepSpot-M | 4 | 2 |
| 2026-12-21 | WebSearch | STPath GitHub / alignment spot coordinates | HF model card tlhuang/STPath; npj Digit Med version | 1 | 0 extra |
| 2026-12-21 | WebSearch | contrastive pretraining histology spatial transcriptomics registration Visium HD Xenium 2025 arXiv | HESCAPE 2508.01490, SIGMMA 2511.15464, CellSymphony 2508.10232, HistoTx 2611.02681 | 4 | 1 (SIGMMA) |
| 2026-12-21 | WebSearch | ST-Align OR MERGE contrastive histology | ST-Align 2411.16793; ICLR 2026 version; HECLIP PMC12362354; CarHE / bioRxiv 2025.06.15.659438; CHRep 2604.21573; ATAT PMC10723486 | 6 | 2 (ST-Align) |
| 2026-12-21 | Europe PMC REST | STPath spatial transcriptomics whole slide | PMC12618518 (npj Digit Med); PMID 42847771 review | 5 | 1 |
| 2026-12-21 | Europe PMC REST | DeepSpot spatial gene expression H&E | PPR977124 (DeepSpot preprint); PPR1257229 DeepSpot-M; PPR1390241 HERO-ST; PMC12917206 | 5 | 1 (DeepSpot) |
| 2026-12-21 | Crossref | 10.1038/s41467-026-68487-0 | Title: "Robust and interpretable prediction of gene markers and cell types from spatial transcriptomics data" (Tan X et al.) | 1 | 0 |

MERGE: no paper found under this name in the search results. Not confirmed to exist.

Records screened: about 40 unique candidates from snippets. Records included: 9.

## 2. Screening log

| Candidate | Source | Decision | Reason |
|---|---|---|---|
| BLEEP, NeurIPS 2023 / arXiv 2306.01859 | anchor | include (W2-S1) | Anchor; contrastive H&E-expression |
| mclSTExp, arXiv 2407.08216 / BiB 2024 | anchor | include (W2-S2) | Anchor |
| OmiCLIP / Loki, Nat Methods 2025, DOI 10.1038/s41592-025-02707-1 | anchor | include (W2-S3) | Anchor |
| Stem, arXiv 2501.15598 / ICLR 2025 | anchor | include (W2-S4) | Anchor; diffusion |
| STPath, npj Digit Med 2025, DOI 10.1038/s41746-025-02020-3 | anchor | include (W2-S5) | Anchor; full text read |
| DeepSpot, medRxiv 2025.02.09.25321567 | anchor | include (W2-S6), evidence Metadata | Anchor; full text blocked (403, 429) |
| DeepSpot2Cell, bioRxiv 2025.09.23.678121 | anchor-adjacent (Nonchev 2025) | include (W2-S7), evidence Abstract | Nonchev 2025; cell-level; full text blocked (429) |
| ST-Align, arXiv 2411.16793 | suggested | include (W2-S8) | Spot and niche contrastive; full text read |
| SIGMMA, arXiv 2511.15464 | search | include (W2-S9) | Cell-level (Xenium) contrastive H&E-ST with own registration; full text read |
| HECLIP, PMC12362354 | search | reserve, not in JSONL | Read. Target was 7–9; 9 already included. Would be Verified. Registration: spot coordinates used; coordinate source NR. Code URL https://github.com/QSong-github/HECLIP (alignment code NR). |
| CellSymphony, arXiv 2508.10232 | search | exclude | Read. Xenium cell-level H&E patches centred on nucleus, but no registration method, landmarks or validation reported. Task is cross-modal embedding, not expression prediction. Context only. |
| HESCAPE, arXiv 2508.01490 | search | deferred to W4 | Platform-benchmark family owned by W4 |
| HistoTx, arXiv 2611.02681 | search | not fetched | Seen in snippet only (HEST-1k based). Gap. |
| CarHE / bioRxiv 2025.06.15.659438 "Predicting Spatial Transcriptomics from H&E Image by Pretrained Contrastive Alignment Learning" | search | not fetched | Seen in snippet only. Gap. |
| CHRep, arXiv 2604.21573 | search | not fetched | Seen in snippet only. Gap. |
| DeepSpot-M, Europe PMC PPR1257229 (2026) | search | not fetched | 2026 preprint, outside target window of the anchors. Gap. |
| HERO-ST, bioRxiv 2026 (PPR1390241) | search | not fetched | 2026 preprint. Gap. |
| ST2HE, arXiv 2510.12840 | search | exclude | Direction is ST to H&E (virtual histology), not H&E to expression |
| ATAT, PMC10723486 | search | exclude | ST-to-ST alignment tool; context only |
| Tan X et al., Nat Commun 2026, s41467-026-68487-0 (PMC12917206) | search | not fetched; exclude pending check | Title does not mention H&E; the Nature page redirected to login. Gap. |
| STimage-1K4M, HEST-1k, Visium HD / Xenium platform studies | other workers | deferred to W4 | Listed in protocol |
| ST-Net, HisToGene, Hist2ST, TRIPLEX, DeepSpaCE and similar | other workers | deferred to W1 | Listed in protocol |
| iStar, XFuse, TESLA, STimage, GHIST, Hist2Cell, sCellST | other workers | deferred to W3 | Listed in protocol |
| UNI / CONCH linear-probe papers | — | not searched | Gap (see section 6) |

## 3. Access log

| URL | Result | What was read |
|---|---|---|
| https://arxiv.org/html/2306.01859 | OK | Section 3.1 (BLEEP) |
| https://arxiv.org/html/2407.08216v1 | OK | Sections 2.3, 2.5, 3.1 (mclSTExp) |
| https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12240810/ | 301 redirect | Redirect to pmc.ncbi.nlm.nih.gov |
| https://pmc.ncbi.nlm.nih.gov/articles/PMC12240810/ | OK | Results (Loki), Methods (training dataset curation, OmiCLIP training, fine-tuning). First 100000 of 164881 chars. |
| https://arxiv.org/html/2501.15598v1 | OK | Sections 1, 5.1, 5.2, Appendix D.1, D.2. First 100000 of 105320 chars. |
| https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12618518/fullTextXML | OK | STPath full-text XML, read by grep (XML grep) |
| https://www.ebi.ac.uk/europepmc/webservices/rest/PPR977124/fullTextXML | HTTP 500 | Nothing |
| https://www.biorxiv.org/content/10.1101/2025.04.19.649665.full.pdf | HTTP 429 | Nothing (STPath preprint, not needed; publisher version used) |
| https://www.biorxiv.org/content/10.1101/2025.04.19.649665v1.full | HTTP 429 | Nothing |
| https://www.medrxiv.org/content/10.1101/2025.02.09.25321567v1.full.txt | HTTP 403 (twice) | Nothing |
| https://www.medrxiv.org/content/10.1101/2025.02.09.25321567.full.pdf | HTTP 403 | Nothing |
| https://www.medrxiv.org/content/10.1101/2025.02.09.25321567v1.full | HTTP 403 | Nothing |
| https://github.com/ratschlab/DeepSpot | OK | README (code documentation) |
| https://github.com/ratschlab/DeepSpot2Cell | OK | README (code documentation) |
| https://www.biorxiv.org/content/10.1101/2025.09.23.678121.full.pdf | HTTP 429 | Nothing; abstract from search snippet only |
| https://arxiv.org/html/2411.16793 | OK | Sections 2.3, 3.1, 3.2, 4.1 (ST-Align) |
| https://arxiv.org/html/2511.15464v3 | OK | Appendix A.2 and Section 6 (SIGMMA). First 100000 of 111188 chars. |
| https://arxiv.org/html/2508.10232v1 | OK | Sections 2.1, 3.1 (CellSymphony, excluded) |
| https://pmc.ncbi.nlm.nih.gov/articles/PMC12362354/ | OK | Methods (HECLIP, reserve) |
| https://www.nature.com/articles/s41467-026-68487-0 | Redirect to login (303) | Nothing |
| https://api.crossref.org/works/10.1038/s41467-026-68487-0 | OK | Title and date only |
| https://www.medrxiv.org/content/10.1101/2025.02.09.25321567v1.full (duplicate attempt) | HTTP 403 | Nothing |
| https://huggingface.co/tlhuang/STPath | Not fetched | Snippet only |

## 4. Per-study notes (evidence and key quotes)

Full quotes are in the JSONL rows. Short notes here.

**W2-S1 BLEEP (Verified).** Section 3.1: 224x224 patch "centered around each spot roughly 55μm each side". No alignment, registration or QC reason described. Spot count after QC given only.

**W2-S2 mclSTExp (Verified, arXiv v1).** Section 2.3: "We segment 224 × 224 pixel image patches from H&E images based on the positions of spots." Source of spot coordinates and datasets' alignment: NR. Journal version not read.

**W2-S3 OmiCLIP / Loki (Verified).** Results: "segmenting it into image patches matching Visium spot size". Methods: "H&E images were cropped to match ST spot sizes"; H&E under 2,000 x 2,000 px excluded (image QC). Space Ranger named only for fine-tuning data. No registration method for the pretraining set.

**W2-S4 Stem (Verified, appendix partly read).** "An image patch of 224×224 pixels is cropped centered around each spot." (Section 5.1). Datasets from Lake 2023, Andersson 2021, Erickson 2022, Vicari 2024. HEST-1k used only for a held-out slide ID. Registration not described.

**W2-S5 STPath (Verified, XML grep).** Coordinates are inputs: "STPath receives a sequence of spot representations along with their corresponding coordinates in WSI as input". Inherited alignment: both HEST-1K and STImage-1k4m "implement preprocessing pipelines to harmonize resolution across platforms". Patch 256 x 256 px at 10x for weakly supervised classification only.

**W2-S6 DeepSpot (Metadata).** Study text blocked. README: tile per spot; tiles with mean RGB > 200 discarded. Registration fields NC.

**W2-S7 DeepSpot2Cell (Abstract).** README: "the full spot tile covering containing the cell (55μm)". Cell crops from segmentation masks. Registration fields NC.

**W2-S8 ST-Align (Verified).** Spots tessellated "based on the coordinates of the spatial transcriptome sequencing points"; data from STimage-1K4M; spot image 28x28 px; niche 224x224 px. No alignment step.

**W2-S9 SIGMMA (Verified).** Own registration: "Image registration was performed using the DAPI (IF) and green (HE) channels." Palom; "Coarse affine alignment was initialized using 4,000 keypoints, followed by local shift refinement"; "blockwise affine transformation". HEST1k pre-registered. No validation or sensitivity reported. Tile 256x256 px at 0.5 µm/px (about 128 µm, calculated). Title and authors not captured this run.

## 5. Cross-study pattern for registration (within this family)

- Most studies (BLEEP, mclSTExp, Stem, OmiCLIP, ST-Align) assume given spot coordinates and do not describe alignment. Source is the public dataset.
- Patch rule: 224 px centred on spot is common. Spot size stated in µm in some (BLEEP 55 µm; DeepSpot2Cell 55 µm tile).
- Only SIGMMA (Xenium cell level) states its own H&E registration method (Palom, DAPI-to-H&E channels, affine plus local shift). None reports a validation landmark or misalignment sensitivity test.
- Exclusions for image reasons: OmiCLIP (<2,000 px H&E), DeepSpot README (near-white tiles). Spot QC: BLEEP and OmiCLIP (genes per spot).

## 6. Gaps

1. Study text blocked for DeepSpot (medRxiv 403) and DeepSpot2Cell (bioRxiv 429). Registration fields for both are NC. Retry later or use author supplement.
2. STPath: the Europe PMC XML read gave registration facts, but the section numbers were not recorded. Recheck the section names before citing.
3. Quotes from WebFetch summaries (BLEEP, mclSTExp, OmiCLIP, Stem, ST-Align, SIGMMA, HECLIP) need checking against the primary text before citation.
4. Last author for mclSTExp, OmiCLIP, ST-Align, SIGMMA, and the exact SIGMMA title and author list: NC.
5. Journal-version text for mclSTExp (BiB) and Stem (ICLR camera-ready) not compared with the preprint read.
6. Not searched: UNI / CONCH linear-probe papers. Not included because they do not describe spot registration in the snippets seen.
7. Reserve candidates not fetched: HistoTx, CarHE, CHRep, DeepSpot-M (2026), HERO-ST (2026). One of these could replace a weak entry if the coordinator wants a larger family.
8. Stem, OmiCLIP and STPath use HEST-1k, STimage-1K4M or other public sets. Their registration is inherited. The upstream alignment (W4 scope) was not checked.
9. Performance numbers were not extracted, as required.
