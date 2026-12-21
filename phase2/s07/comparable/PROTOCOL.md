# s07 D protocol: comparable methods review

Date: 2026-12-21. Coordinator: s07 D. Public sources only.
Question: How do histology-to-spatial-expression prediction studies register H&E to spatial expression data, and how do they report it?
Scope: registration practice only. Do not extract model performance outcomes (PCC, MSE, AUC, rank).

## Rules

- Write only in `phase2/s07/comparable/`, and only to your own worker files.
- No uploads, payments, account sign-ins, license acceptance, data downloads beyond HTML/PDF/XML text, or Git operations.
- Do not edit any other file in the repository.
- Use short, direct sentences (Simplified Technical English).
- A field you did not find in the text you read is `NR` (not reported). A field you could not check, because the text was blocked or not read, is `NC` (not checked). Never guess.
- Quote the source text for each registration claim. Give the section or page.

## Evidence levels

- `Verified`: you read the claim in the primary full text (publisher, PMC, Europe PMC, arXiv HTML/PDF, bioRxiv full text).
- `Abstract`: you read it only in the abstract.
- `Metadata`: the DOI or arXiv ID resolves and the title, first author and year match, but you did not read the claim.
- `Snippet`: search snippet only. Do not use for any field value.

## Inclusion

- Include: a primary study that predicts or maps spatial gene expression from H&E (or other histology), or that builds or benchmarks a dataset for that task. Data are spot (Visium, legacy ST), bin (Visium HD) or cell (Xenium, CosMx, MERSCOPE) level.
- Include: a primary platform-benchmark study only if it reports how it registered H&E to the spatial data.
- Exclude: reviews, surveys, editorials, bulk RNA prediction (no spatial data), ST-to-ST alignment tools without histology prediction (log them as context only).

## Row schema (one JSON object per line in `Wn_<family>.jsonl`)

| Field | Content |
|---|---|
| id | `Wn-Sk` |
| family | worker family |
| authors | first author et al., plus last author |
| year | publication year (first public version) |
| title | exact title |
| doi | DOI, or `NR` |
| arxiv_or_preprint | arXiv ID or bioRxiv DOI, or `NR` |
| venue | journal or conference |
| source_location | URL plus section/figure/supplement where the registration text is |
| dataset | datasets used (accession or name) |
| tissue | tissue types |
| task | e.g. spot regression, super-resolution, contrastive retrieval, dataset, benchmark |
| physical_support | measurement unit and size (e.g. Visium spot 55 µm, 100 µm pitch; HD 2/8/16 µm bin; Xenium cell) |
| registration_source | who made the H&E-to-ST alignment: platform pipeline (Space Ranger, Xenium Onboard), original data authors, this study, or NR |
| registration_method | e.g. fiducial auto-detect, Loupe manual, BigWarp TPS, VALIS, affine on keypoints, none (assumes given coords) |
| validation | how alignment was checked (visual, landmark TRE, none) |
| landmarks | count and who placed them, or NR |
| thresholds | numeric acceptance gates for alignment (µm/px), or NR |
| exclusions | spots/samples removed for alignment or image QC reasons, and the rule |
| sensitivity | any analysis of prediction vs misalignment, jitter, patch size or offset |
| patch_size | image patch size around each spot/cell, in px and µm if given |
| code | code URL, and whether it contains alignment code |
| applicability | 1–2 sentences on relevance to MorphOT (H&E to Xenium lung, same section, cell level) |
| evidence_level | Verified / Abstract / Metadata / Snippet (for registration fields) |
| quotes | list of short verbatim quotes with location |
| not_reported | list of schema fields that are `NR` |
| not_checked | list of schema fields that are `NC` |

## Worker note (`Wn_<family>.md`)

1. Search log: date, engine or index, exact query, hits seen, records screened, records included.
2. Screening log: every candidate seen, with decision and reason (include / exclude / deferred to other family).
3. Access log: every URL opened, with result (OK, HTTP 403, 429, paywall, timeout) and what you read.
4. Per-study notes with quotes.
5. Gaps.
