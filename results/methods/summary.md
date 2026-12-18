# methods · Stage 2a, composition validated against protein

Does Stage 1's +0.054 survive scrutiny of its composition baseline? Evidence in
`results/STAGE2A.md`; decisions D033-D041.

**Two pre-registration failures, recorded before any result.** The locked registration criterion
was met by 1 of 12 patients and was unsatisfiable as written: chance matching at 6 um is itself
0.25 to 0.84 and scales with density. Two patients lost the epithelial panel.

**P2a reliability.** CellViT composition against AF-corrected protein gating: mean r2 **0.424**
(SAM-H-x40) and **0.289** (256-x40), weighted 0.39; immune and stromal 0.10 to 0.44; error
correlated to a median 300 um.

**P2b checkpoint dependence.** Same pixels, different checkpoint: r2 0.21 at 35 um and 0.31 at
150 um on TENX152, the finest slide, so not an upsampling artefact. The cohort mixes both
checkpoints, 6/8 and 2/8 by study weight.

**P1.** Phikon predicts protein composition beyond CellViT composition by +0.0349 (LCB +0.0107);
ImageNet +0.0133, shuffled 0.0000. Trees chosen in 7 of 10 folds leave it at +0.0351. The
registration-restricted subset fails.

**P2c.** The tested error model did not reproduce the paired gain: Phikon-minus-ImageNet -0.0014 in
5 of 5 seeds at matched target difficulty, about -0.001 at every reliability the model can express.
One error model only; class-confusion and morphology-aligned error untested.

**What holds.** The paired contrast, stable at +0.0165 to +0.0217 across all three forced baseline
families. **What does not.** The single-arm "beyond composition" claim: +0.0230 to +0.0359, smallest
under the best-fitting baseline. CRC37's outlier gain was a baseline-fitting artefact.
