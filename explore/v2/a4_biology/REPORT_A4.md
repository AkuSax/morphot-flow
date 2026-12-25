# A4: does closing the transfer gap restore tissue biology? | 23 December 2026

**Yes, for expression inside cell compartments and for spatial maps. No, for immune-cell and endothelial markers, which public models already predict as well as a model from the same section.**

Data: 39 new sections, 8 studies, 78 halves. HEST (60 sections, 15 units) is a second look. Rules were written before any biological score was read ([PLAN.md](PLAN.md)). The average scores of the 39 sections were already known from H19 to H24, so **this is exploratory, not a new confirmation**. HEST penalties and gains were tuned on HEST.

Arms: public model; four random regions; four V-optimal regions (prior-free rule, residual ridge, 300 cells in both); in-section reference (the whole other half). Rescue is the share of the gap between public and reference that is closed. p is an exact one-sided sign flip over 8 studies; the smallest possible value is 0.0039.

## Gate A3 verdict

**Main text: E2 (within-compartment recovery) and E4a (spatial maps of variable genes).** Both have all 8 studies, a clear gap, and gains over the public model and over random regions in 8 of 8 studies. Both repeat on HEST.

| Endpoint | Public | Random 4 | V-optimal 4 | Reference | Rescue, V-optimal (95%) | Rescue, random | V-opt > public | V-opt > random | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| **E2** within compartment | 0.132 | 0.175 | 0.191 | 0.214 | **72%** (61 to 84) | 53% | 8/8 | 8/8 | main text |
| **E4a** spatial maps, 200 um | 0.379 | 0.482 | 0.514 | 0.532 | **88%** (79 to 108) | 68% | 8/8 | 8/8 | main text |
| E1 all genes (known from H22) | 0.190 | 0.237 | 0.252 | 0.275 | 73% (62 to 84) | 55% | 8/8 | 8/8 | context; categories in one small panel |
| E3 signatures, cells | 0.401 | 0.422 | 0.430 | 0.433 | not readable, gap 0.032 (-0.001 to 0.072) | | 8/8 | 8/8 | appendix |
| E4b niches, ARI, k = 6 | 0.310 | 0.327 | 0.334 | 0.341 | 78% (37 to 450) | 55% | 7/8 | 6/8 | appendix |

All ten primary tests have Holm p of 0.039 to 0.043. With 8 studies that is close to the best possible value, so read effect sizes and not p. Leaving out any one study, rescue stays at 67 to 75% (E2) and 83 to 90% (E4a). On HEST: E2 75%, E4a 89%.

## E2: inside compartments

Cells are assigned to parenchyma, immune or stroma/vessel by marker genes. No marker is ever scored (median 313 scored genes per half). Compartment means are removed from prediction and truth.

- **86% of the gap survives** (0.082 of 0.095 on the same cells and genes). The gap is not mainly about finding tumor against stroma.
- Every compartment gains in 8 of 8 studies. Rescue: parenchyma 73% (0.111 to 0.214), immune 75% (0.120 to 0.174), stroma/vessel 74% (0.175 to 0.223).
- Harder control: ten expression clusters from one half of the genes, scored on the other half. Rescue 63% (55 to 75), 8/8.
- **Local control, post hoc:** means of each compartment within its own 500 um block are removed, so large tumor regions cannot explain the result. 72% of the gap is still there, and rescue is 73% (60 to 85), 8/8 studies (37 sections). HEST: 74%, 14/14 units.

Limits: 49% of cells have no clear compartment and are left out (the cluster control uses nearly all cells). Compartments are coarse. "Within compartment" includes unresolved subtypes and neighboring transcripts, so write "within-compartment expression", not "cell state". Within-compartment scores stay low: 0.19 of a possible 1.

## E4a: maps

The 50 genes with the highest Moran's I in count half B, scored in 200 um bins against half C at the same place.

- 0.379 to 0.514; corrected for noise 0.463 to 0.639 (reference 0.665).
- Smoothness earns nothing: against the mirrored map every arm scores -0.06 to -0.08. Public maps are already smooth (Moran's I 0.46, V-optimal 0.52) and still wrong in place.
- Most of the gain comes from having any four regions (+0.104). Choosing them adds +0.031.

## E1: which programs lose most

| Category | Studies | Genes scored | Public | V-optimal | Reference | Gap | Rescue |
|---|---|---|---|---|---|---|---|
| Tissue-specific | 8 | 52 | 0.205 | 0.306 | 0.337 | **0.131** | 76% |
| ECM, fibrosis, EMT | 8 | 57 | 0.285 | 0.346 | 0.371 | 0.085 | 72% |
| Immune activation, cytokines | 8 | 69 | 0.131 | 0.160 | 0.179 | 0.048 | 60% |
| Lineage markers | 8 | 178 | 0.309 | 0.332 | 0.335 | 0.026 | not readable |
| ... epithelial | 8 | 28 | 0.389 | 0.463 | 0.496 | 0.106 | 69% |
| ... myeloid | 8 | 39 | 0.206 | 0.227 | 0.237 | 0.031 | 70% |
| ... T/NK | 8 | 31 | 0.183 | 0.186 | 0.169 | **-0.014** | no gap |
| ... endothelial | 8 | 30 | 0.429 | 0.440 | 0.428 | **-0.001** | no gap |
| Proliferation | 7 | 42 | 0.155 | 0.170 | 0.179 | 0.023 | not readable |
| Not in the ontology | 8 | 4,737 | 0.168 | 0.241 | 0.269 | 0.101 | 72% |
| 1-5 HEST titles | 6 | 106 | 0.227 | 0.314 | 0.335 | 0.108 | not readable |
| 6-15 | 8 | 4,730 | 0.179 | 0.250 | 0.276 | 0.096 | 73% |
| 16 or more | 8 | 297 | 0.256 | 0.282 | 0.285 | 0.029 | 89% (59 to 477) |

Lineage markers have a smaller gap than the other genes of the same section in 8 of 8 studies. Coverage explains part of it. At equal coverage, reliability and expression the difference is still -0.044 (8/8; HEST -0.068, 15/15). Tissue-specific genes stay above (+0.027, 6/8). The tissue-specific group mixes six organs; single organs rest on 2 to 6 studies and 4 to 18 genes, so they are not ranked here.

Coverage before filtering is in [audit.json](audit.json): 5,704 genes in the new sections, 5,316 of them also in HEST. Every group outside the tissue-specific one was measured with 3 genes or more in 7 or 8 studies.

## Named genes

Ordered by gain on HEST, values from the new studies, so the numbers are not picked on themselves. 741 genes qualify. The first 20 gain 0.083 on the new studies, against 0.032 for all; 19 of 20 go up. Gains on HEST and on the new studies correlate at 0.40.

| Gene | Studies up | Public | V-optimal | Reference |
|---|---|---|---|---|
| BACE2 | 4/4 | 0.186 | 0.409 | 0.508 |
| CD44 | 5/5 | 0.091 | 0.308 | 0.398 |
| FSCN1 | 4/4 | 0.216 | 0.380 | 0.406 |
| MME (CD10) | 5/6 | 0.091 | 0.256 | 0.304 |
| NDRG1 | 4/5 | 0.190 | 0.347 | 0.364 |
| TNFSF10 (TRAIL) | 5/6 | 0.192 | 0.267 | 0.318 |

- Also in the HEST order: MITF (-0.017 to 0.097, 4/4), ESR1 (0.007 to 0.056, 5/5), IFIT3 (0.024 to 0.106, 5/6), TGFB2 (0.060 to 0.152, 5/7). LEF1 and FHL2 rank high on HEST and gain almost nothing here.
- Looked up by name, not by the rule: POSTN (0.244 to 0.359, 7/7) and SULF1 (0.274 to 0.355, 6/6).
- **No gain:** CD3E (0.314 to 0.319), CD8A (0.182 to 0.180), MS4A1 (0.186 to 0.186), FOXP3 (0.074 to 0.072), ICOS (0.094 to 0.092), PECAM1 (0.557 to 0.565).

## Do not claim

- That calibration restores immune infiltration, checkpoint biology or vessels. T/NK and endothelial signatures have no gap (-0.005 and -0.008), and V-optimal regions do not beat random ones for T/NK (2 of 8 studies).
- That signatures or niches carry the paper. The signature gap is 0.03 (HEST 0.01, interval includes 0). ARI moves from 0.31 to 0.33, and on HEST V-optimal is not reliably better than random (p = 0.09).
- That all studies gain alike. Kidney, brain, head and neck, and diabetic skin carry most of it. In lung E2 moves from 0.141 to 0.154.
- That the gap is all biology. Reference and calibration share the section's technical effects.

## Figure 4

The rule in PLAN.md uses no arm's accuracy to pick marker genes. Organs are ranked by gap, not by gain. Exports are in `showcase/`: one row per cell, H&E pixel and um coordinates, counts, truth, count halves, all four arms, and the labeled regions. Each half is predicted without its own RNA.

| Section | Role | Marker genes | Typical gene (post hoc rule: median gain) |
|---|---|---|---|
| ND05 brain tumor | showcase | SULF1, VIM, CLDN1 | SEMA3A |
| NH04 kidney | showcase | UMOD, CXCL9, SLC4A1 | CALB1 |
| NG08 head and neck | showcase | DES, TNC, COL17A1 | VCAN |
| NI03 diabetic skin | showcase | DSC3, KRT2, COL1A1 | MYL9 |
| NC08 lung | weak case | POSTN, CCL19, CTSG | MZB1 |

Map correlations, public to V-optimal, one value per half:

- **ND05 is the strongest panel:** SULF1 -0.34 to 0.64 and -0.35 to 0.73; VIM -0.23 to 0.70 and 0.09 to 0.68.
- **NH04:** CALB1 0.03 to 0.56 and 0.21 to 0.45. CXCL9 fails in every arm. SLC4A1 sits in the ontology's marrow group but marks intercalated cells in kidney.
- **NG08 and NI03 are modest.** COL17A1 falls in one half of NG08 (0.48 to 0.42), COL1A1 in one half of NI03 (0.86 to 0.84). Show them, or say that they were left out.

For Phase C: predictions vary much less than measured values. On one shared scale the public maps look flat. That is real, but state it in the caption. The exported random arm is the first of ten designs. The H&E images are not in this folder.

## Checks

- E1 repeats the frozen H22 scores of all four arms, gene by gene, in all 99 sections (largest difference 1.6e-8).
- E1, E2, E3, E4a, the compartments, Moran's I and the bins were computed again with separate code in ND07, NE08 and TENX105 (one half each). Differences are at the rounding of stored digits (5e-5 or less).
- V-optimal choices were derived again from the images in 3 sections (NG01, ND04, TENX111): identical. Count split and halves equal `confirm.new_section`.
- With RNA shuffled over cells (ND07, NG03) every arm falls to about zero.
- Not recomputed by separate code: E4b, the cluster and local controls of E2, and the aggregation. E4b averages 3 of the 10 random designs.
- GSE250346 is not in the data. Nothing outside `explore/v2/a4_biology/` was changed.

## Rebuild (repository root, one thread per process, about 1 GB each)

```
.\run.ps1 python explore/v2/a4_biology/run_bio.py prep 0 1
.\run.ps1 python explore/v2/a4_biology/run_bio.py run new 0 1        # then: run hest, local new, local hest; PART N splits the work
.\run.ps1 python explore/v2/a4_biology/check_bio.py numpy ND07       # also: design ID ..., sham ID
.\run.ps1 python explore/v2/a4_biology/report_bio.py results         # also: audit, showcase
.\run.ps1 python explore/v2/a4_biology/preview.py ND05
```

`cache/regions/` holds the frozen H22 designs from `local/explore/runs23dec/method_runs.tgz` (folders `r_new` and `r6`). `cache/` is not in Git.
