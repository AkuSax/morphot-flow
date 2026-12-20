# s05 atlas donor independence

Scope: public study-level sourcing text, cached GEO sample metadata, and the existing local metadata cache. No expression values, no full dataset downloads, no author contact, no cloud. Donor-level records are pseudonymised; accession-level rows stay in local scratch.

## Decision

| Question | Result | Limit |
|---|---|---|
| Is GSE136831 (Adams) independent of GSE250346 (Vannan)? | **Not shown.** No named site, procurement source or donor set appears in both public texts. | Adams names no procurement site in its cached text. Raredon's human donors came from BWH or NDRI, and Vannan does not name NDRI. Donor overlap cannot be excluded. Keep the training exclusion rule. |
| Does GSE128033 (Morse) share named sources with Vannan? | **No named overlap.** Pittsburgh is the only named source. | Controls are "rejected candidate donors" under a Pittsburgh protocol. Table 1 supplies the donor groups. |
| Does GSE132771 (Tsukui) share sources with Adams? | **Unknown.** Shared authors cannot show donor reuse. | Tsukui identifies the Northern California Transplant Donor Network for controls. Use only as a sensitivity analysis. |
| Is GSE135893 independent of Vannan? | **High risk.** GEO sample source names Vanderbilt and NTI, the same sites Vannan names. | Excluded. |
| Is GSE122960 (Reyfman) a candidate paired RNA-only reference? | **Candidate only.** No named site overlaps Vannan, Adams or Morse in the cached main text. | Procurement site is not named in the cached main text. Only 4 IPF explants versus 8 donor controls. |

## Sourcing evidence

- **Adams, GSE136831** ([PMC7439502](https://pmc.ncbi.nlm.nih.gov/articles/PMC7439502/)): 11 of 28 control lungs were "included in another dataset we recently published" (reference 4). The cached text has no institution or procurement paragraph for the atlas. I checked Adams Table S1. It lists demographics without a cross-study key.
- **Raredon, reference 4** ([PMC6892628](https://pmc.ncbi.nlm.nih.gov/articles/PMC6892628/)): human explants came from "rejected donor lung organs that underwent lung transplantation at the Brigham and Women's Hospital or donor organs provided by the National Disease Research Interchange (NDRI)".
- **Vannan, GSE250346** ([PMC11906353](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/)): PF lungs came from transplant surgery at Vanderbilt (VUMC) or Norton Thoracic Institute. Controls were "lungs declined for organ donation". Sample prefixes label Vanderbilt ("VU") and TGen ("T"). NDRI and BWH are not named.
- **Morse, GSE128033** ([PMC8025672](https://pmc.ncbi.nlm.nih.gov/articles/PMC8025672/)): IPF tissue from transplant surgery under a Pittsburgh IRB protocol. Controls were "rejected as candidate donors for transplant" under a Pittsburgh protocol.
- **Tsukui, GSE132771** ([PMC7174390](https://pmc.ncbi.nlm.nih.gov/articles/PMC7174390/)): normal lungs "collected from rejected lung transplant donors". The methods name the Northern California Transplant Donor Network for controls.
- **Reyfman, GSE122960** ([PMC6580683](https://pmc.ncbi.nlm.nih.gov/articles/PMC6580683/)): donor and explant lungs at transplant. Authors are Northwestern and UChicago. No procurement site is named in the cached main text.
- **GSE135893** (cached GEO metadata): `Sample_Source` values are Vanderbilt (20 samples), NTI (7) and DNA (3). Vanderbilt and NTI are the Vannan sites.
- **E-MTAB-14121 and GSE276934**: the Visium description matches S-BSST1410 (16 blocks, 25 sections), and GSE276934 is the Vannan Visium series. Neither adds donors.

## Eligibility maps (pseudonymised, from cached metadata)

Full counts are in `eligibility_summary.json`. Accession-level rows are in `local/phase2/s05/independence/eligibility_local.json` (gitignored).

| Series | Samples | Included | Excluded | Donor count status |
|---|---:|---|---|---|
| GSE136831 | 78 | 32 IPF, 28 control | 18 COPD (protocol) | 1 sample per donor (78 = 32+28+18). 11 controls reused in Raredon; identities not in metadata. |
| GSE128033 | 18 | 6 IPF and 4 control libraries | 2 BAL and 6 other libraries | [Morse Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC8025672/#T1) identifies 3 IPF and 3 control donors. Group both lobes together. |
| GSE132771 | 16 human (+8 mouse) | 3 IPF all-cell, 3 control all-cell | 2 scleroderma donors, lineage-negative fraction, mouse | Donor-level: one all-cell library per donor (6 donors). Sensitivity only. |
| GSE122960 | 17 | 8 donor controls, 4 IPF explants | 1 IPF cryobiopsy, 4 non-IPF ILD | 12 donors, one sample each. |
| GSE250346 | 45 | 16 IPF samples, 10 control samples | 19 non-IPF ILD | The release map gives 12 IPF and 9 control donors before image filtering. Other ILD accounts for 14 donors. |

## Limits

1. Adams Table S1 cannot resolve tissue provenance. Raredon's sourcing narrows the 11 controls only to BWH or NDRI.
2. The Adams and Vannan independence question cannot be closed from public text. Donor-level procurement records would be needed.
3. The main GSE128033 study now has a donor map. The other libraries remain excluded. Use the GSE250346 release map for spatial donors.
4. The [Reyfman supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC6580683.1/rccm.201712-2410OC_reyfman_data_supplement.pdf) names the Northwestern and University of Chicago review boards. The approval sites do not establish organ procurement sites.
5. Hainan, PMC11233624, is cached but not reviewed here. Prior notes say access requires a request.

## Reproduce

    python -B -W error phase2/s05/independence/build_maps.py
    python -B -W error -m unittest phase2.s05.independence.test_independence_maps -v

Inputs are the cached GEO family files under `local/phase2/s05/cache/geo`, `local/phase2/reference-s01/gse_gsm.txt` and `local/phase2/reference-s01/GSE135893_IPF_metadata.csv.gz`. The Raredon, Morse, Tsukui and Reyfman passages were read from PMC and Europe PMC text on 2026-12-20 and are not cached in the repository.

The local input morse_table.xml contains Table 1 from the [PMC XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC8025672.1/PMC8025672.1.xml). Match the single-cell library code to the GEO title and use the sample column row spans for grouping.
