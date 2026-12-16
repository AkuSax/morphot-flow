# Bowel Visium pilot audit

This is a local, exploratory reanalysis of the 11 original bowel slides grouped by HEST dataset_title, with TENX70 as a separate twelfth check. Treat these as dataset groups. Patient information is incomplete. In particular, MEND33 and MEND36 are both labeled Patient 1 in the same study. No OT, flow, or foundation embeddings were evaluated.

## Reproduce

Run python audit_bowel.py "PATH_TO_NEON_SCRATCH" in a fresh working directory. The input directory must contain HEST_v1_3_0.csv and gatekeeper_option_a/{st,patches,cellvit_seg} from the pilot, including the three cached files for TENX70. Requires numpy, scipy, pandas, pyarrow, h5py. The script writes reusable intermediate arrays and CSVs in morph_a_review_68793860 under the working directory. Use a fresh directory if the inputs change. The archive excludes all HEST data. The image features reuse the original pilot formulas with smaller batches.

## Interpretation

- global_panel_reproduction.csv uses a top-100 panel ranked from all 11 slides for comparison to the original report.
- training_panel_by_slide.csv selects the top 100 genes by average within-slide variance using only the other studies in each fold. The candidate list is the shared 17,000-gene assay intersection. The metric is per-gene Pearson correlation across spots averaged within each slide. A degenerate correlation contributes zero, matching the pilot.
- training_panel_by_study.csv averages slides within each group. Average its rows equally for the main comparison. Ridge fitting weights spots equally and uses penalty 100 unless specified. The fractions model and alternative penalties are exploratory.
- within_study_matched_panel.csv tests each of eight paired slides using its study mate. The gene panel is the same one used by the corresponding cross-study fold, selected outside the pair. Compare to the same eight rows of training_panel_by_slide.csv. Training sizes still differ. The six-slide sensitivity calculation excludes MEND33 and MEND36 from scoring only.
- extra_slide.csv trains on all original slides and evaluates TENX70 separately. No H&E patch features were extracted for this check. It is a post hoc test.
- all_raw uses training-wide feature scaling with uncentered RNA. ycenter centers training RNA per slide. xcenter additionally centers features per slide before training-wide scaling. The z models use per-slide feature standardization and per-slide centered training RNA. Test-slide normalization uses image features only. Both raw and centered RNA yield the same within-slide Pearson score for a fixed prediction.
- Fractions use five CellViT predicted nuclear classes at two radii (35 and 150 micrometers). All uses the 28 nuclear descriptors. Patch uses 42 handcrafted features. Combined concatenates all and patch. None of these inferred classes has been validated as invariant to stain or scanner.
- The comparisons are descriptive, with overlapping training data. No corrected inferential claims or generalization beyond these cohorts are intended.
