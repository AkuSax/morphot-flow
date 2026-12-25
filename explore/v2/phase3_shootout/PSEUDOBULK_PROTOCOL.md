# Phase 3B · One-day HEST pseudo-bulk gate

**Metadata freeze on 2026-12-25.** This audit did not measure model performance.
Test whether correctly paired section RNA totals improve spatial predictions on another development study.
Limit execution to one development day (24 hours). Use the two fixed splits below.
A pass permits consideration of a small TCGA pilot only.

## Metadata audit

The clean human ledger contains 629 sections. Filter for Visium and exclude 10x demos.
Join all 389 remaining section IDs to the frozen manifest.
Use the manifest study, donor, component and fold assignments.
Folds 0, 1 and 2 contain 138, 79 and 85 sections.
Folds 3 and 4 contain 32 and 55 sections. Use those folds only for this metadata audit.

Each D/H column gives development and holdout counts.
Studies and components have identical counts after the COLON MAP merge.
Use the component as the site proxy. The inputs give no physical site ID.
K counts development components with known donors. Missing counts sections without donor IDs.
Read preservation counts as Fresh Frozen, FFPE, PFA, PFA fixed and unspecified, in that order.
Spots show aligned manifest rows first and ledger spots under tissue second.
The metadata cannot establish the count of positive panel rows.

| Organ | Total | Sections D/H | Studies = components D/H | Donors D/H | K | Missing | Preservation | Spots |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| Bladder | 6 | 4/2 | 1/1 | 4/2 | 1 | 0 | 0/2/0/0/4 | 6,132 / 6,217 |
| Bowel | 64 | 64/0 | 4/0 | 8/0 | 2 | 46 | 19/41/0/0/4 | 159,768 / 162,133 |
| Brain | 37 | 23/14 | 3/1 | 0/11 | 0 | 23 | 23/0/0/0/14 | 112,798 / 113,377 |
| Breast | 1 | 0/1 | 0/1 | 0/0 | 0 | 1 | 1/0/0/0/0 | 4,973 / 4,992 |
| Cervix | 4 | 0/4 | 0/1 | 0/0 | 0 | 4 | 0/0/0/0/4 | 4,148 / 4,983 |
| Eye | 6 | 1/5 | 1/1 | 0/0 | 0 | 6 | 5/1/0/0/0 | 8,100 / 8,302 |
| Heart | 41 | 41/0 | 1/0 | 0/0 | 0 | 41 | 38/3/0/0/0 | 99,097 / 100,593 |
| Kidney | 61 | 61/0 | 5/0 | 46/0 | 2 | 14 | 30/0/3/3/25 | 114,084 / 115,270 |
| Liver | 14 | 4/10 | 1/2 | 0/2 | 0 | 12 | 10/0/0/0/4 | 37,168 / 64,152 |
| Lung | 35 | 35/0 | 3/0 | 0/0 | 0 | 35 | 22/5/4/4/0 | 54,762 / 59,590 |
| Lymph node | 4 | 0/4 | 0/1 | 0/4 | 0 | 0 | 4/0/0/0/0 | 18,582 / 19,964 |
| Pancreas | 4 | 0/4 | 0/1 | 0/0 | 0 | 4 | 4/0/0/0/0 | 12,990 / 13,001 |
| Prostate | 32 | 4/28 | 1/2 | 0/2 | 0 | 9 | 27/0/0/0/5 | 97,776 / 98,260 |
| Skin | 63 | 63/0 | 2/0 | 1/0 | 1 | 59 | 59/4/0/0/0 | 62,394 / 63,178 |
| Uterus | 17 | 2/15 | 1/1 | 0/0 | 0 | 17 | 15/0/0/0/2 | 20,254 / 21,434 |
| **All** | **389** | **302/87** | **19/12** | **59/21** | **6** | **271** | **257/56/7/7/62** | **813,026 / 855,446** |

Count shared studies once in the total. The ledger has 32 raw study keys.
Two COLON MAP keys form one study. Some studies cover multiple organs.
The JSON gives separate preservation counts and spot counts for each partition.
All 389 sections use Visium. All 389 lack a CytAssist or standard Visium designation.
Keep chemistry null. Gene counts and preservation cannot establish chemistry.

## Selection and independence

Require a known donor for every selected section.
Require two development components in the target organ with known donors.
Require at least two different bag donors per shuffle stratum.
Keep section IDs, study keys, merged studies, donors and components disjoint across roles.
A shared fold number does not imply a shared component.
Use the manifest donor ID, which combines the study and local patient label.
The manifest has no global donor overrides or site links.
These checks cannot detect an unrecorded donor or site link across studies.

Only Bowel and Kidney meet the criteria. Neither organ has holdout sections.
Neither has three development components with known donors.
Thus neither supports a same-organ base plus bags and query.
Neither supports two bag components plus a separate query.
Use all known development donors outside both targets for one shared cross-organ base.
Do not reuse a target as a source for the other target.

Bladder has one eligible development study. Its other study belongs to fold 3.
Skin has one known donor. Its other 59 sections lack donor IDs.
Brain, Liver and Prostate have donor IDs only in holdout studies.
Lung, Heart, Eye and Uterus lack donor IDs despite development coverage.
Breast, Cervix, Lymph node and Pancreas have no development sections.
Do not use holdout sections to increase sample size.

### Exact splits

Use the records in `pseudobulk_splits.json`. Each record contains the exact study and component string.
The study and component strings coincide in these splits.
Patient numbers below use the local prefix `Patient `. Ranges include both ends.

| Role | Study or component reference | Fold | Sections and patient numbers | Preservation | Aligned spots |
|---|---|---:|---|---|---:|
| Shared base, Bladder | Title beginning “a new epithelial cell subpopulation” | 0 | NCBI600–603 → 4, 3, 2, 1 | unspecified | 4,005 |
| Shared base, Skin | PMC7391009 | 1 | MEND37–40 → 1 | FFPE | 10,337 |
| Bowel bags | bioRxiv 2023.01.23.525135v2 | 2 | ZEN39, 40, 41, 42, 44, 47, 48 → 4, 7, 6, 5, 3, 2, 1 | Fresh Frozen | 11,974 |
| Bowel query | PMID 34845373 | 0 | MEND33–36 → 1 | unspecified | 11,825 |
| Kidney bags | PMID 35231421 | 1 | INT1–24 → 24 down to 1 | unspecified | 73,813 |
| Kidney query | PMC10356613 | 0 | NCBI692–701 → 22 down to 13. NCBI702–714 → 13 down to 1. | Fresh Frozen | 25,796 |

Use one complete bag section per donor as required by `learning_curves.gate`.
Choose the section with the most aligned spots. Break ties by ascending section ID.
Exclude ZEN36–38, ZEN43, ZEN45, ZEN46 and ZEN49 from all roles.
Use every query section. Average NCBI701 and NCBI702 within patient 13.

Bowel has seven bag donors and one query donor.
The bags cover colorectal cancer and healthy tissue. The query covers healthy ileum.
The reverse split would give a singleton shuffle stratum.
Kidney has 24 cancer bag donors and 22 healthy or diseased query donors.
This direction gives the larger bag bank and a query with recorded preservation.
The kidney bags have two gene counts. Twelve report 36,601 genes. Twelve report 17,943.
Keep the common 1,321-gene panel. Do not infer assay equivalence.
A reverse Kidney split could support shuffles. Exclude it to keep the same design in both organs.
Each estimate describes one transfer direction. Neither estimate supports inference across sites.

## Training protocol for a future run

Check all hashes first. Fix the manifest panel order and frozen UNI2-h features.
Use all aligned image rows in manifest ID order and original row order within each section.
Use float32 features. Use no query normalization, calibration, selection or checkpoint reuse.
Store predictions before scoring query RNA. Never form a query bag.
Keep raw bag counts outside the optimizer except for the full spatial control.
Form one training target per section before training. For gene g use

    B_g = sum_i C_ig / sum_ih C_ih

Here C contains integer counts for the common panel. Abort on an empty bag.
This gives a mass-weighted mean of linear fractions. Do not average log fractions.
Use all bag images for pooling. Do not pass spot masses to the bag model.

Follow the `learning_curves.gate` architecture. Use a 1,536-to-128 linear layer and GELU.
Use separate linear spatial and bag heads with 1,321 logits each.
Use mean hidden features for the bag head. Use only the spatial head at inference.
For each seed in [0, 1, 2], reset initialization and replay identical sampling across arms.
Use 2,000 AdamW updates with learning rate 0.002, betas (0.9, 0.999), epsilon 1e-8 and weight decay 0.01.
Sample 256 base rows uniformly with replacement per update.
Cycle through bag sections in lexical ID order from step 0.
Use the same images and updates in all five arms.
For spatial training use mean cross-entropy against each row's panel fractions.
A zero-mass row contributes zero loss and remains in the training mean.
Add the indicated extra loss with coefficient 1.

| Arm | Extra loss |
|---|---|
| base | Compute bag features. Apply no extra loss. |
| true | Use cross-entropy between B and the bag head prediction. |
| within_tissue | Use another donor's entire B from the same organ. |
| within_site | Use another donor's entire B from the same organ and component. |
| spatial | Use mean spatial cross-entropy on all rows of the same bag section. |

Use the frozen maps under `shuffles[seed]`. Each key identifies the image section.
Each value identifies the RNA section. Keep the map fixed across updates.
The builder cycles a seeded random order within each stratum.
It rejects any second map that repeats a first-map assignment.
Check for a bijection, no fixed donor and no singleton stratum.

**Site limitation.** Each organ has only one bag component.
Both shuffles preserve that component. They test the same null with different assignments.
They cannot isolate a cross-site effect. Do not count them as independent evidence.
The live helper returns only one shuffle. Calling it twice with the same seed repeats the map.
A future runner must apply both frozen maps while keeping the training seed fixed.
Do not use the live four-arm decision helper as the final decision.

## Endpoints and decision

Score each query section separately in float64. Use only rows with positive observed panel mass.
Abort if any query section lacks two such rows. Keep all 1,321 genes.
Use spatial softmax probabilities at temperature 1. Replace nonpositive entries with 0.001.
Renormalize each row to obtain q. Do not floor positive probabilities.
Use a shared base-only reference p with a pseudocount of 0.5 per gene.

    p_g = (sum_base C_ig + 0.5) / (sum_base,genes C_ig + 0.5 × 1321)
    G = sum_ig C_ig log(q_ig / p_g) / sum_ig C_ig
    X_ig = log1p(10000 q_ig)
    Y_ig = log1p(10000 C_ig / sum_h C_ih)
    panel = mean_g Pearson_i(X_ig, Y_ig)
    delta_G_spatial = G(q) − G(q with spot rows permuted)

Use natural logarithms and the reference functions in `metrics.py`.
Use the first value from `gain`. Use `pearson` for panel-fraction CP10K r.
A centered column with norm at most 1e-9 times the square root of the row count contributes zero correlation.
Use `numpy.random.default_rng(seed).permutation(q)` per section. Share the permutation across arms.
This spot permutation differs from both bag shuffles.

Use `metrics.covariance` on X and Y. Check B_cell, cadherin, collagen, contractile, cyclin,
epithelium, interferon, replication and vascular.
Use every unordered pair within each program.
Use a tenth group named `near_identical` for COL4A1/COL4A2, CD79A/CD79B and MCM5/MCM6.
Use the exact manifest indices. Center each gene across spots.
For each group, average the centered products over spots and pairs for covariance.
Average the squared differences of centered values for contrast.
For each section and group compute

    E = |covariance(X) − covariance(Y)| + |contrast(X) − contrast(Y)|

Aggregate each score and each E by equal sections per donor, equal donors per component and equal components per organ.
Keep each seed separate. Require 405 unique records (27 query sections × 5 arms × 3 seeds).
Use `build_pseudobulk_splits.passes_gate` on the complete records and the verified lock.
Require all conditions below for **each of six organ and seed combinations**.

1. True minus base must reach +0.001 G and +0.005 panel r.
2. True must exceed each shuffle separately on both G and panel r. A tie fails.
3. Spatial must exceed base on both G and panel r.
4. True and spatial must each have positive `delta_G_spatial`.
5. True E minus base E must be at most 0.0 for each of the ten groups.

Do not pool seeds to rescue a failure. Report all arm scores and paired differences.
If any condition fails, stop TCGA escalation. Report the negative HEST decision and each failed condition.
If the spatial control fails, report insufficient sensitivity.
If data, hashes, pairings, finite scores or the time budget fail, stop and report an incomplete screen.
Do not substitute another organ, seed, section or threshold.
A pass supports only a separate small BRCA and LUAD linkage pilot.
The strategic review suggests about 100 verified cases per organ if available.
A pass cannot establish transfer to TCGA or authorize a 1,000–1,500-slide run.

## Offline verification

Run `python -B build_pseudobulk_splits.py --check` from this directory.
Run `python -m pytest -p no:dash -v test_pseudobulk_protocol.py`.
The tests verify the live five-file hash, manifest, ledger, exact split bytes and synthetic decisions.
They use the 389-ID allowlist, the 20 excluded IDs and the ledger's empty P1/P2 overlap report.
The metadata supplies no independent Partition F roster.
The tests exclude foreign IDs by construction. They cannot verify undisclosed aliases.
Keep Partition F, GSE250346, P1 and P2 outside the experiment.
