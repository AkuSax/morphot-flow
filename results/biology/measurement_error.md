# Measurement error in H&E-derived composition: contribution, reliability and attribution (biology stream)

Status: exploratory assessment. Several key sources could not be opened (see section 5). Nothing here estimates a reliability for our composition measure.

## 0. Our result that this note addresses

From `results/methods/real/measurement_error_summary.json` and `streams/methods/bowel_stage2.py`: E is set equal to true nuclear fractions F, and C_hat = F + sigma * noise. At reliability 1/(1+sigma^2) of 0.92, 0.74 and 0.50 (sigma 0.3, 0.6, 1.0), the paired gain TB minus C_hat is +0.003, +0.015 and +0.034 (5 seeds, sd about 0.001). The primary real-data gain is +0.0045. So an embedding that carries perfect composition information produces a gain of the same size as the observed one whenever composition is measured with reliability near 0.9. Methods results on composition controls: shuffle +0.0002, full shuffle -0.0001, torus +0.0001, Gaussian -0.0005. These controls do not cover this artefact, because they break the link between E and the spots. They do not separate "better composition" from "biology".

## 1. Could this be a central research contribution?

**What is textbook.** Classical error in a confounder leaves residual confounding. Ignoring it can inflate type I error (Miles et al. 2016, arXiv:1610.05005, opened). Misclassified confounders can bias effects, and the sign of the bias may be constrained in some settings (Nab 2019, arXiv:1912.05800, opened: "the bias will always be equal in sign", for MSM-IPW). Regression calibration and SIMEX are standard remedies. Negative controls detect confounding but are "a sensitive, but blunt, tool" (Lipsitch et al. 2010, PMC3053408, opened). Sensitivity analysis via E-values addresses unmeasured confounding only, not measurement error (Mathur et al. 2018, Epidemiology 10.1097/EDE.0000000000000864, opened). So the general idea (a mismeasured covariate leaves residual confounding, and a sensitivity bound is needed) is not new.

**What might be new here, and needs verification.**
- Shared-source errors. The "improved" predictor E and the proxy C_hat are both computed from the same image, so their errors are plausibly correlated. Classical nondifferential error results do not directly apply. We found no source treating this case in computational pathology (search only, not exhaustive).
- Direct demonstration in the target setting. Taking E equal to true composition gives a gain as large as the observed one, at reliability about 0.9. A reported tipping point (the reliability at which the artefact reaches the observed gain) is a concrete, checkable statement.
- Application to published claims. Several 2026 preprints report expression gains from image models without a composition control. STORM (arXiv:2604.03630, opened) reports median PCC gains (e.g. colorectal 0.633 vs DeepPT 0.304) against baselines that contain no nuclear composition. Whether those gains exceed the artefact range cannot be assessed without the composition-controlled reanalysis, so "published gains inside the artefact range" is a hypothesis, not a finding.

**Hostile reviewer, likely objections.**
1. The simulation gives E the true composition, so the "artefact" is real information. Calling it an artefact only holds if the target is biology beyond composition. That needs an independent truth, which this stream does not have.
2. Reliability values 0.5 to 0.92 are chosen, not estimated. No independent CellViT reliability was measured.
3. Eight groups, one tissue, twelve slides: the sensitivity analysis cannot be shown generalizable.
4. The claim reduces to "measurement error matters", a known fact.

**Venue fit.** As it stands, a careful methods note or sensitivity analysis (statistics or medical informatics, or a workshop paper). It becomes a central ML or computational biology contribution only if it comes with (i) empirical reliability from independent composition measurements and (ii) a published-claim reanalysis showing gains falling inside the range. Novelty is not established until the closest competitor (H&Enium, section 5) has been read.

## 2. Accuracy of CellViT and similar nuclear classification

Opened source: CellViT, arXiv:2306.15350 v2 (preprint). On PanNuke, CellViT-SAM-H with the HoVer-Net decoder (averaged over three splits), per-class F1: neoplastic 0.71, epithelial 0.73, inflammatory 0.58, connective 0.53, dead 0.36. Binary detection F1 0.83 (precision 0.84, recall 0.81). Per-class panoptic quality: neoplastic 0.581, epithelial 0.583, inflammatory 0.417, connective 0.423, dead 0.149. PanNuke spans 19 tissue types, so these are not colon-specific. The paper reports no confusion matrix among the four main classes and no accuracy on colon or on an independent cohort. CoNSeP and Lizard colon labels exist (search only, not opened) and could provide colon-specific checks.

**Does this place our reliability between 0.5 and 0.92?** Not established. Detection F1 measures nuclei found and labelled correctly as a pair. Reliability of a per-spot fraction is the share of spot-to-spot variance in the fraction that is true signal, not noise. Those quantities differ. Converting F1 into a reliability needs a stated model of the nuclei per spot, class-specific confusion (which is systematic, not random), and segmentation misses. We do not supply that conversion. The class F1 values above are at least consistent with substantial error in the minor classes (connective, inflammatory, dead) and less error in the major classes. Our reliability is therefore an unknown inside the grid, and the grid should stay a sensitivity range.

## 3. Independent measurements of true composition

Ranked by feasibility. Error sources are given for each.

1. **Pathologist-labelled nuclei on colon H&E (CoNSeP, Lizard), search only, not opened.** Measures classifier error against human labels on the same H&E modality. Independent of the Visium RNA. It is not independent of H&E, so it measures CellViT-type error, not biology. Cheapest route to class-specific misclassification rates on colon. Lizard licence and download terms unverified.
2. **Protein imaging on serial sections (CODEX, mIF, IMC).** Protein truth is independent of H&E and of RNA. Cell typing by protein is also an error source (antibody specificity, segmentation). No public colon dataset pairing CODEX or IMC with Visium on the same or adjacent section was found in a single search (gap). Would require new data.
3. **Xenium or CosMx on the same or adjacent section (Oliveira et al.).** Opened: Zenodo code record 10.5281/zenodo.15042463 (CC BY 4.0, does not describe samples). Nature Genetics 2025 (DOI 10.1038/s41588-025-02193-3) and bioRxiv 10.1101/2024.06.04.597233 could not be opened (paywall, rate limits). Per the search snippet of the abstract, the study used n = 5 FFPE CRC samples (unverified). HEST inventory (local metadata only, not expression): Xenium records TENX147 (P5), TENX148 (P2), TENX149 (P1); Visium HD TENX153 (P3, normal), TENX154 (P5), TENX155 (P2), TENX156 (P1); Visium CytAssist TENX152 (P2). All carry CC BY licence in the inventory. Whether Xenium and Visium HD sit on the same or serial sections is **unverified**. Xenium cell types come from RNA clustering, so they are not independent of the RNA target. They are an independent assay, but with the same biology. Visium HD bins are not cells. Same-section Xenium therefore helps less than protein truth for biology attribution.
4. **Post-Xenium Visium (HEST TENX89 to TENX92).** Inventory: four Visium CytAssist records, colon, COAD, CC BY 4.0. TENX91 and TENX92 are "Post-Xenium" replicates 2 and 1; TENX89 and TENX90 are controls. Patient field is blank. OpenProblems describes the design as comparing post-Xenium samples to controls on 5 micrometre FFPE serial sections (opened). The 10x page (rate limited) reportedly states Avaden-sourced samples and two Xenium-processed replicates. The Xenium data for these replicates is not in HEST and was not downloaded. Donor count: not stated (probably one donor, unverified). Same-section status: **unverified**, and the serial wording suggests the Visium section is not the Xenium section.
5. **RNA deconvolution against a single-cell reference (cell2location, opened GitHub README; Nature Biotechnology paper not opened).** Circular when the target is the same Visium RNA: the spot counts used to fit composition are the counts we predict. Any association between the estimated composition and predicted expression would partly reflect shared counts. Reject for attribution. It can serve only as a descriptive proxy.

**Independence summary.** Protein truth and pathologist labels are independent of Visium RNA. Xenium-derived labels are independent in assay but not in biology. Deconvolution is not independent.

## 4. Smallest design that separates measurement from biology

Design (realistic, to be costed before any request): 4 to 5 donors from a colon cohort, each with an H&E section, a serial Visium section and a serial protein section (CODEX or mIF). Estimate reliability of C_hat against protein truth per class, using the same nuclear classes. Then test three predictors on the same spots: C_hat, E, and C_protein (composition from protein). The attribution claim needs E to gain beyond C_protein. If the gain over C_hat vanishes when C_protein replaces it, the signal is measurement. If it persists, biology beyond composition is supported, still subject to protein-cell typing error.

Power: four or five donors give wide intervals. The design can exclude only large effects (about 0.03 or more), and that is not the 0.003 to 0.015 range of the artefact. It is therefore a feasibility design, not a confirmation.

## 5. Sources and status

| # | Source | Status | Use |
|---|---|---|---|
| 1 | Miles et al. 2016, arXiv:1610.05005 | Preprint, opened | Classical confounder error, type I error |
| 2 | Nab 2019, arXiv:1912.05800 | Preprint, opened | Misclassified confounder, bias sign |
| 3 | Lipsitch et al. 2010, Epidemiology, PMC3053408 | Peer reviewed, opened | Negative controls and their limits |
| 4 | Mathur et al. 2018, Epidemiology, 10.1097/EDE.0000000000000864 (PMC6066405) | Peer reviewed, opened | E-value; does not address measurement error. The PMC6066405 record returned this paper, not VanderWeele and Ding 2017, which was not opened |
| 5 | CellViT, arXiv:2306.15350 v2 | Preprint, opened | Per-class F1 and PQ on PanNuke |
| 6 | OpenProblems, 10x post-Xenium colon dataset (openproblems.bio/datasets/tenx_visium-post_xenium-human_colon_cancer) | Secondary, opened; 10x page rate limited | Design: post-Xenium vs control, serial sections |
| 7 | Oliveira et al., Zenodo 10.5281/zenodo.15042463 | Code record, opened; paper not opened | Licence; no sample detail |
| 8 | cell2location, GitHub README (BayraktarLab/cell2location) | Software documentation, opened; Nat Biotech 10.1038/s41587-021-01139-4 not opened | Inputs and limits of deconvolution |
| 9 | STORM, arXiv:2604.03630 v1 (4 Apr 2026) | Preprint, opened (first 100k characters) | Baselines contain no composition; slide-level 80/20 splits for expression |
| 10 | HEST-1k inventory, local CSV (metadata only) | Local file | Record IDs, licences, patient labels for TENX89 to TENX92 and Oliveira records |

**Not opened (novelty not established):**
- **H&Enium, bioRxiv 10.1101/2025.07.22.665986.** The bioRxiv full text returned repeated HTTP 429; the landing page and Europe PMC (503) could not be read; no published version found. Its baseline composition, within-slide evaluation, split unit and handling of composition error are all unknown. The coordinator's reported ">10 percent" gain is unverified.
- **STORM full text beyond 100k characters** was not read. Its composition handling in the unread part is unknown. The first 100k characters contain no composition-control baseline.
- **Xenium segmentation documentation** (10x support page): 403 and 429. Segmentation-error rates are not established here.
- **CoNSeP and Lizard accuracy numbers**: search results only.

Because H&Enium is not opened, we cannot say whether it already contains a composition-controlled analysis. Novelty of the shared-source and tipping-point framing is therefore **not established**.

## 6. Recommended next step

1. Obtain H&Enium's text, via bioRxiv after the rate limit resets, or a published version, and record its baseline and split.
2. Open CoNSeP or Lizard colon accuracy numbers (licence check first) to bound CellViT class error on colon.
3. Confirm whether HEST post-Xenium and Oliveira Xenium/Visium HD pairs share sections, from the 10x and Nature Genetics methods.
4. Do not treat composition reliability as estimated until one of items 2 or 3 supplies an independent truth.

No download, cloud use or new data acquisition was performed.
