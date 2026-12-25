# Phase 4 Prospective Composition-Transfer Protocol, V2

Design lock V2, 2026-12-25. **UNSIGNED. AUTHORIZES NO ACCESS.** Keep Partition F and GSE250346 sealed.
No catalog read and no count release is authorized here.
Use [the machine protocol](phase4_protocol_v2.json) for every setting. Its design digest is
`72c9ce574c1f89441b52caeec8d09323deb7e95eb63a6962219936bb85bee2fc`.

V2 adds one comparator and one test family. It does not edit, replace or reinterpret V1.

## 1. Preserve V1

| Pinned object | SHA-256 |
|---|---|
| PHASE4_PROTOCOL.md | `5c5732f8ce6e8b9cf8b2cd4e61926c36324183cb7c85dea8c60e7c5d22734a9f` |
| phase4_protocol.json, winners unbound | `af22a65951c6face7fe951ebf88426771665bef91f6eaf0f441927d16da25fd9` |
| test_phase4_protocol.py | `59d9636bde4aad1db1d1d3d9b70315a1d52d7ca8daf3a8be7bf7a86f3fe16e7d` |
| V1 machine design | `38f7696f0ca7e44a97c8c62c5d20ce5d89a100c648acbf48db2e8182568e8231` |
| Phase 3 code_hash | `249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd` |
| selection.json, canonical | `85fa984697dec468b51171657281fee1eaba41367cd8faecf7e42b1d4233d7fc` |
| selection.json, bytes | `e8940549c041f28a94f1afb0e808bfb9c412121db6a9c1973d0036e11ab94623` |
| inputs.json, canonical | `29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2` |
| inputs.json, bytes | `8c55d8f9072be64f0d80f4ac54fd69e8f363f7e8dc5a755aab641aaf44199e67` |
| MANIFEST_V1.json, canonical | `b3d4059f51ee4ca95187fb9df4e0a76775e7cfd9f5751fc6c0010118ae034f79` |
| MANIFEST_V1.json, bytes | `c9ea4cd8ac96dc12090dc0cc6856155783b9be93a097fcf4f3047a31ce497f4a` |

**V1 outcome.** Rule A selected `ridge_centered_0.5`. Rule B found no eligible challenger and fell back
to the same arm. `advance = false`. Every B minus A difference is zero with p = 1 on complete support.
V1 cannot show a selection reversal. Report this result even if nobody runs the redundant fits.
Bind the two V1 winner fields only in a release copy.

**Disclosure.** We inspected all HEST outcomes before specifying the external contrast. The original rule selected centered ridge twice and did not advance a challenger. We retained the two development thresholds and removed the program veto for a new external hypothesis. We selected one comparator from development scores.
Add this sentence only when the access log and the signed record support it:
"We registered it before any external catalog or count access."
HEST is development evidence for V2. Only Partition F can give prospective evidence.

## 2. Lock one comparator

Let A = `ridge_centered_0.5` and C = `challenge_False_positive`. B equals A and shares its prediction.
C is a registered comparator. Never call C the Rule B winner.

Use only the archived `selection_only` vectors, which cover folds 0 to 2.

1. Keep candidates with G ≥ G(A) + 0.001 and panel r ≥ panel r(A) + 0.005.
2. Choose the largest G. Break exact ties by lexical arm ID.
3. Abort if no candidate remains or the result is not `challenge_False_positive`.

| Arm | Development raw r | Development G | Development panel r |
|---|---|---|---|
| `ridge_centered_0.5` | 0.126309 | 0.066321 | 0.033548 |
| `challenge_False_positive` | 0.116061 | 0.228924 | 0.043239 |
| `ridge_cp_0.5` | 0.055757 | 0.165884 | 0.039765 |

The rule drops only the V1 program veto. Add no reserve comparator. Do not reselect C after the source repair.

Use exactly eight logical slots, in this order: `rule_A_winner`, `rule_B_winner`, `composition_comparator`, `separable`, `hematoxylin`, `tissue`, `molf`, `stpath`.
A and B share one fit and one prediction, so seven slots are distinct.
Predict 49 grids × 8 slots × 3 seeds = 1,176 logical keys.

## 3. Correct the HEST source

Eight pairs of HEST sections have identical H5AD digests. One pair crosses folds 0 and 2.
Keep a known donor first, then the lexically first ID.

| Dropped | Retained | Folds | H5AD SHA-256 |
|---|---|---|---|
| NCBI599 | NCBI714 | 2 / 0 | `84069922b54e71d818c805846e9ef73a458a8bcedde878e536d55d3f21743494` |
| NCBI534 | MEND47 | 0 / 0 | `d7216781de0ef75679792ec29bef498dc863769795d6e064c31b424e5da78ae4` |
| NCBI535 | MEND41 | 0 / 0 | `044bb67f0b8fc15595a3162af19aa512d766fda9aa019e5d72fd8b187efbade6` |
| NCBI536 | MEND45 | 0 / 0 | `05b1b334608d07cef644153b87cb9c21ee05c7ded74c1dc548ed360123630eb2` |
| NCBI537 | MEND51 | 0 / 0 | `0ded7b062fbd0370a7c80495404ef8eb88ca680c990d1b2fe4aa74c17d4ce664` |
| NCBI538 | MEND54 | 0 / 0 | `87817668ac4a2868aa0ccefe9b71733f2e645419ebe7702615ceb34c45110b76` |
| NCBI539 | MEND48 | 0 / 0 | `13b9c373785b69d50ff4c29a2d82e0f07b7b7c6e51c66895e5d5bd8392dc69c6` |
| NCBI540 | MEND49 | 0 / 0 | `aebbbc0942165dce5b8ac3709681cc4da0e4afe9bed42b657b6c35ec3d33f535` |

This leaves 381 sections in 30 components. Folds 0 to 4 hold 131, 79, 84, 32, 55 sections.
Every retained section keeps its fold. The corrected manifest digest is
`21bf61b52f35d894cd350e263ee63620b86e3e7d6ce2966fb6e38a1d71d37cf6`.
The corrected input digest is `3bad9dca0b4c3dba6b04cee4bceee72dde188d1787bd30ceb6ee2f80493b9552`.

- Before the fits, check provenance, patient links, barcodes, aligned count rows and image aliases. Stop on a conflict.
- Keep the 389-section V1 replay, with its original prediction hashes, as separate evidence.
- Recompute A and C on 381 sections. Never train a calibration fit on folds 3 or 4.
- Use all five validation folds for one T per recipe on the V1 grid. Weight components equally.
  Take the lowest T within 1e-12 of the maximum. Folds 3 and 4 are no longer a holdout.
- Refit on all 381 sections. Pool their counts, add 0.5 per gene, and restrict and normalize per panel for p_ref.
- Do not expect V1 prediction hashes from changed training rows. Never use F for a fit, T or p_ref.

## 4. Test one sequence across both cohorts

V1 §§1–4 fix the cohorts, units, panels, scores, weights, sign-flip test and bootstrap. Keep them.
Family α is 0.05 across all four stages. Never pool cohorts.

| Stage | Cohort | Provenance | Contrast | Endpoint | Pass |
|---|---|---|---|---|---|
| 1 | F1 GSE335979 | PROVEN_DISJOINT | C − A | G_s | mean > 0 and exact two-sided p ≤ 0.05 |
| 2 | F1 GSE335979 | PROVEN_DISJOINT | C − A | panel_r | mean > 0 and exact two-sided p ≤ 0.05 |
| 3 | F2 GSE268014 | NO_MATCHING_IDENTIFIER_FOUND | C − A | G_s | mean > 0 and exact two-sided p ≤ 0.05 |
| 4 | F2 GSE268014 | NO_MATCHING_IDENTIFIER_FOUND | C − A | panel_r | mean > 0 and exact two-sided p ≤ 0.05 |

Report the running maximum of the reached p values. Stop confirmation at the first failure.
Label every later stage descriptive, whatever its p value. Always show both cohorts.
Stop confirmation if primary support is missing or the test assumptions fail.

- Stage 1 alone supports only a relative log-score claim in F1.
- Stages 1 and 2 support joint superiority in F1. All four support joint replication.
- Report the practical flags, +0.001 in G_s and +0.005 in panel r, separately. They decide nothing.
- F1 needs six positive slides at each stage. F2 has a minimum p of 0.015625.
- The F2 identifier search cannot prove STPath training independence.

**Secondary diagnostics.** Per cohort, apply Holm across six tests: raw A minus C, raw separable minus C,
and H1 and H2 for MoLF and STPath. The smallest adjusted p is 0.1875 in F1 and 0.09375 in F2, so none
can reject. Flag a raw reversal only if the raw contrast and both C minus A composition gains are positive.

**Sensitivities.** Keep every V1 sensitivity and both F2 repeats without GSM8283912. None can rescue a stage.

## 5. Report spatial specificity

For A and C report absolute G_s, G at T = 1 and three diagnostics on the V1 positive-panel mask.

- G_const replaces each unit composition with the unweighted section mean of the unit compositions.
- Local = G_s − G_const.
- Spatial = G_s − G_shuffled. Shuffle the masked rows once per seed with
  `numpy.random.default_rng(seed).permutation`, in ascending unit key order.

Report the C minus A difference of each value with slide signs. These results are descriptive.
The four stages do not support a local claim. A positive difference does not show a positive absolute G_s.

**Totals.** Exchange predicted totals across the six unordered pairs of A, C, MoLF and STPath.
Hold T fixed. Never refloor. Require G_s and panel r to stay within 1e-12.

**Programs.** Report all ten moment pairs and error changes. Report whether the V1 zero-tolerance check
would pass. It is a counterfactual and cannot veto V2. Make no program preservation claim.

## 6. Draft catalog amendment, Option B

**DRAFT — UNSIGNED — GRANTS NO READ ACCESS.** `catalog_access_authorized = false` and `count_release_authorized = false`.
The `catalog_amendment` section of the machine protocol lists the exact 39 sections: 16 in F1 and 23 in F2.
The V1.1 draft cannot authorize a V2 catalog read, and this draft cannot authorize a V1 one.

| Cohort | GEO record SHA-256 | Pipeline | Reference | Catalog file |
|---|---|---|---|---|
| F1 GSE335979 | `316ba88e9c74083d5c92fa22c2893e9323ea415aef6d59cfc1d52e831a858593` | 10x Genomics Space Ranger HD | GRCh38-2020-A | features.tsv.gz: gene annotation table |
| F2 GSE268014 | `ea296628d6f34033098d7c9b745a56d76dd1f756b0bb16d80fb46665a9e470a3` | 10x Genomics Space Ranger | custom genome: GRCh38 with high-risk HPV genotypes HPV16, 18, 31, 33 and 35 | features.tsv.gz: list of gene IDs |

F1 used the Visium Human Transcriptome Probe Set v2, so its catalog can be smaller than the whole reference.
Neither GEO record describes an expression-based gene filter. Neither states outright that none was used.
The coordinator must attest to this for each cohort before signature.

These rules were fixed before any catalog read.

1. Gene IDs are unique across the whole catalog, after removing the `GRCh38` prefix and the version.
2. F1 accepts only `ENSG` IDs. F2 also accepts IDs of HPV16, 18, 31, 33 and 35, the genotypes in its declared reference.
3. Log each viral row as `non_human_viral_rows`. No viral row can match a panel gene. Stop on a viral row with a panel symbol.
4. Distinct genes may share a symbol only off the panel. Log every such row.
   Stop if the symbol, or any gene that carries it, is among the 1,321 panel genes.
5. Keep every V1.1 rejection: headers, extra columns, numeric vectors, barcodes, controls, spike-ins,
   other feature types and unknown ID formats. Permit `/` in V2 human gene symbols (`[A-Za-z0-9][A-Za-z0-9._/-]{0,63}`)
   for official HGNC readthrough symbols in 10x `GRCh38-2020-A` (e.g., non-panel `GRCh38_THRA1/BTR` encountered at
   F2 row 29,344 during Milestone 1 attempt 1 on 2026-12-25 UTC with zero count or barcode access). Stop at the first anomaly.

The signed file must also cite the pinned GEO records and a record of zero prior catalog and count access.

## 7. Two signed milestones

1. While everything is sealed, sign and date this design, the source plan, the code and the separate catalog
   permission. A custodian first verifies the record of zero prior access. Only then may an authorized
   custodian read the 39 catalogs.
2. Before count access, freeze every unit, grid, prediction, reference, T, assay map and external weight.
   Use the lists in `freeze` of the machine protocol. Sign the exact bytes of FREEZE.sha256.
   Require `verify_production_release(..., version=2)` to pass. Counts need their own authorization.

Early access invalidates the affected prospective claim. A passing test never grants access.
