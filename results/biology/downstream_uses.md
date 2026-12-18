# Ranked downstream uses, conditional on incremental signal

Ranked by value if the composition-controlled gain survives. Each item names the independent evidence needed. None is established.

1. **Retrospective state maps for slides without RNA.** Estimate a hypoxia-like or niche program from H&E for archival cohorts. Validation: paired spatial transcriptomics or Xenium on held-out slides, scored against blind CA9 or VEGFA immunohistochemistry on serial sections, with composition-only comparison.
2. **Patient or slide stratification.** Use the image-derived program as a biomarker. Validation: an independent outcome cohort with prespecified endpoints, adjusted for composition, and an incremental AUC or hazard gain over the composition model. Patient-level independence is required.
3. **Spatial interface and niche localization.** Localize epithelial–immune or tumour–stroma interfaces beyond composition, as the protocol's example endpoint. Validation: blinded pathologist annotation or multiplex immunofluorescence on independent sections.
4. **Developmental or regenerative state (bowel, exploratory only).** Use the Wnt or crypt program to annotate stem-niche regions. Validation: an in-situ stem marker such as LGR5 on serial sections and independent replication. Development data cannot count as replication.
5. **Virtual spatial transcriptomics for augmentation.** Lowest priority. STP-BENCH reports that most models fail to beat a linear probe, so this use needs its own benchmark against that probe. Validation: downstream task gain on untouched cohorts, not gene correlation alone.

Not recommended until item 1 or 2 is supported: single-cell virtual expression (sCellST and Tsang report low sparse-gene correlation) and cross-modal retrieval.
