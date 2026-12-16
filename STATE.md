# Handoff · 2026-12-16

**Phase P0** — Pilot replay verified. Next run the first wave in COORDINATE.md. No agents currently assigned. P0-draft has not been preregistered.

- HEST v1.3.0 human Visium inventory has 73 bowel, 62 kidney and 42 brain slides. Of 177 records, 97 lack patient labels. Dataset titles are provisional groups.
- Exploratory bowel pilot, 11 slides in seven groups, training-fold 100-gene panels, equal group means. Fraction ridge 0.21862, all nuclear features 0.20664, handcrafted patches 0.15013, nuclear plus patches 0.19644. Standalone extra slide TENX70 yielded 0.41027 with fractions. All 12 slides count as development.
- MEND33 and MEND36 share a patient label in the same source. The matched gap is sensitive to this pair. CellViT features are estimated from H&E. Scanner effects, compositional invariance and cell state have not been established.
- Available evidence lives in pilot/. The local paths file resolves prior caches. No cloud run or data download is queued. Option B is parked.
- Next decision — verify independent cohorts, freeze the analysis, then compare frozen embeddings with a strong composition baseline. Preserve Kidney and Brain as replication until locked.
- Coordinator replaces this page at handoff, keeping it below 300 words. Record decisions in docs/DECISIONS.md and run history in results/runs.jsonl.
