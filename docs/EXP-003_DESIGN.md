# EXP-003 design · DRAFT, not locked, nothing authorised

Three priorities, set by the user on 2026-12-16: independent composition validation, nonlinear baselines, untouched replication. They run in this order because each can stop the next. No OT, flow, GNN or GPU training.

## Stage 1 · Nonlinear baselines, 12 cached bowel slides, no new expression data

Question: does Phikon still help when composition gets a strong learner?

- Baseline learners on the same 52 `combined` columns: ridge, histogram gradient-boosted trees, and kernel ridge by random features. Choose one per outer fold by inner leave-one-study-out on training studies.
- Phikon arm: ridge on out-of-fold residuals of that chosen baseline. Primary contrast: baseline plus Phikon, minus baseline.
- Comparator arms through the same path: untrained ViT-B/16 (saved embeddings), 42 handcrafted features, and one ImageNet-trained ViT-B/16. The last separates pathology training from ordinary image training. Its weights need a licence check and the user's approval.
- Report every study, with and without BOW_TENX152, BOW_ILEUM and slide MISC52.
- **Go on if** the mean gain is at least 0.03, at least 6 of 8 studies are positive, it stays positive without any one study, and it beats the ImageNet network on average. **Otherwise stop** and keep replication data closed.

## Stage 2 · Independent composition validation

Question: how wrong is the CellViT composition, and is the error shared across regions?

- 2a, cheapest: score CellViT on pathologist-labelled colon nuclei (CoNSeP or Lizard, licences unverified). Report class confusion with intervals, and whether errors cluster by image region. Carry it through to spot-level reliability. This measures classifier error only. It says nothing about cell types missing from the five classes.
- 2b: BOW_10X_POSTXENIUM_2023 (4 slides, 25,771 spots, donor not stated). First confirm from the 10x methods that Xenium and Visium used the same section and that the Xenium output is obtainable. Xenium labels come from RNA, so this is an independent assay, not independent biology. Using it here removes this study from replication.
- 2c, decisive for H2: protein imaging on the same or serial section as Visium, with plasma, T, B, macrophage, goblet, enterocyte, stromal and endothelial classes. No public paired colon set was found. Four or five donors can detect only large effects, so seek more through a collaborator.
- **H2 rule:** biology beyond composition is supported only if Phikon improves prediction over protein-measured composition across donors. RNA-derived composition cannot decide it. H2 does not block Stage 3, which tests prediction only.

## Stage 3 · Untouched replication of H1

- **Studies:** kidney 4, and brain 5 after excluding BR_DEGRADED_MIRZAZADEH2023, which shares a publication with development. Nine studies, 234,079 spots, all unopened.
- **Frozen first:** learner, all penalties fixed from bowel (no tuning on replication), encoder, panel rule, exclusions, donor grouping, code and input hashes, in a new lock.
- **Primary test:** leave one study out within organ, equal weight per study, one pooled two-sided sign-flip test over nine studies. The smallest possible p is 0.0039. Organ results are descriptive: kidney alone cannot go below 0.125, brain below 0.0625. Folds within an organ share training slides, so the test is approximate.
- **Success:** p at most 0.05, mean gain at least 0.03, and positive means in both organs. Report donor-level results where donors are known.
- **Power, nine studies, study SD 0.07 as in development:** 66% if the true gain is 0.064, 19% if it is 0.03. Resampling the eight development gains gives 93%, which is optimistic. A null result would therefore not rule out a gain near 0.03. Add independent studies first if that matters.

## Resources

| Item | Basis | Estimate |
|---|---|---|
| Stage 1 | CPU, existing laptop | hours; one 12-slide embedding pass at 55 images/s is about 9 minutes on the VM or 1.6 hours locally |
| Stage 3 download | HEST listing, all eligible slides, both organs | at most 42.5 GiB, less after the brain exclusion |
| Stage 3 embedding | 234,079 spots x 3 networks at the measured 55 images/s | about 3.5 hours on the same 80-core VM |
| Stage 3 VM cost | about $2 per 41 minutes, price unverified | about $10 to $15 plus storage |

No GPU is needed. Cleanup as before: shutdown timer, delete the job folder, confirm TERMINATED. Each download, licence and VM start needs the user's approval. Phikon is limited to non-commercial use, so a publication or product may need a permissively licensed encoder, tested in Stage 1 before the lock.
