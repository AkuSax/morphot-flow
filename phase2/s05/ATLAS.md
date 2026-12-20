# Atlas independence and cell composition

## Decision

Retain [GSE136831](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831) as the candidate primary reference. It includes 32 IPF, 28 control and 18 COPD donors. Exclude COPD. Keep donor independence unknown. The current protocol requires exclusion of evaluation patients from training sources. Obtain source confirmation before treating that requirement as satisfied.

[Adams et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7439502/#R4) identify the source of the 11 reused control lungs in reference 4. It is [Raredon et al.](https://doi.org/10.1126/sciadv.aaw3851). Do not count that reference as independent evidence. This citation gives no evidence of reuse in GSE128033 or the spatial study. It does not exclude other overlap.

[Vannan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906353/) report transplant surgery at Vanderbilt or Norton Thoracic Institute. Controls came from lungs declined for donation. The GEO labels refer to Vanderbilt and TGen. These labels cannot establish procurement history. Age and sex cannot identify shared donors. The donor review records the aggregate comparison.

## Alternative references

I matched the 336 primary genes by Ensembl ID. Every human library in both series has exactly one entry per reference ID. In 33 libraries the symbol VIMP replaces SELENOS. One library uses SELENOS. Keep the original 336-gene panel. Test a separate identifier mapping before any alternate reference analysis. Gene lists do not measure expression quality.

- [GSE128033](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE128033) has 18 human libraries. Prioritize the comparison of 3 IPF and 3 control lungs. Keep both lobes of each IPF lung together. Exclude lavage samples and the 3 additional composition lungs from that comparison. The [Table 1 audit](independence/REPORT.md) links 10 libraries to six donors. Check for overlap with the spatial donors.
- [GSE132771](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132771) has 16 human libraries from 3 IPF, 3 control and 2 scleroderma lungs. Exclude mouse libraries, scleroderma and the lineage-negative fraction. The all-cell fraction also excludes CD235a-positive cells. Use it only for a separate sensitivity analysis.

Neither series supplies additional paired image donors. Avoid pooling references. Keep diagnosis balanced within each reference. Record differences in tissue sampling, cell sorting and chemistry.

## Image composition

I counted 712 GeoJSON files in 45 parent folders and one CSV in the [public annotation archive](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_HE_annotations.tar.gz). I read the archive inventory only. Region annotations can test regional morphology. They cannot establish cell fractions.

Keep stain and nuclear density as the initial image baseline. A separate validation could compare image predictions against blinded lung cell counts on held-out donors. Specify classes and agreement criteria before review. Use separate development donors for tuning. Count any donors used for supervised training against the label budget. RNA-derived labels can support a later sensitivity analysis only after authorization. Never use evaluation RNA as image input. Keep the claim of benefit beyond cell composition closed.

## Reproduce

Run from the repository root. The atlas check uses local metadata. Add --fetch to retrieve missing public gene lists. The archive check streams the 28 MB public archive without extracting files.

    python -B -W error phase2/s05/atlas_lists.py
    python -B -W error phase2/s05/annotation_inventory.py
