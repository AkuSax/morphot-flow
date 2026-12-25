# s09 | Does misregistration damage nucleus-level H&E-to-RNA models?

Written 2026-12-21 before any expression value was read for this question. Exploratory.

**Authorization.** On 2026-12-21 the user approved opening RNA outcomes for the well-aligned samples, for exploratory work only. This run does not use the earlier registration gate, because misregistration is the variable under test. Every other gate in phase2/STATE.md stays in force.

**Samples.** The nine that passed the s06 flags: B04, B18, B20, B23, extra0, extra1, extra2, extra3, extra5. Nine donors, one sample each. No other sample's RNA is opened. Displacement vectors (geometry only) come from the B1 samples that failed the s06 flags.

**Units.** H&E nuclei from the s06 detector. Xenium cells with at least 8 nuclear transcripts (qv >= 20, controls removed) and at least 20 transcripts in total. Label: log1p of counts scaled to the 1,000 per cell. Pairing: mutual nearest neighbours within 5 um, the rule used by published nucleus-level work. Up to 1,500 clean-paired nuclei per sample, seed 0.

**Features.** Frozen Phikon (ViT-B/16). 224 px crop at 0.2125 um/px centred on the H&E nucleus. CLS joined to the mean of the central 4 x 4 patch tokens (13.6 um).

**Model.** Leave one donor out. Standardize on training donors. Ridge is primary, with its penalty chosen by inner leave-one-donor-out using the training labels of that arm. A one-hidden-layer MLP is secondary with fixed settings. Genes: the 100 with highest mean detection across training donors, chosen from clean labels in each fold.

**Arms.**
1. Clean labels.
2. Measured displacement: a field from a failed sample, at a random tile offset, added to the H&E positions before re-pairing. Five seeds.
3. Uniform shifts of 2, 5 and 8 um in random directions, one direction per sample and seed. Five seeds.
4. Positive control: labels permuted within sample.

**Score.** Pearson r per gene across nuclei within the held-out sample, averaged over genes, then donors equally weighted. Seeds are averaged within donor. Constant predictions score 0.
- A, training damage: train displaced, test clean, against train clean, test clean.
- B, apparent damage: train displaced, test displaced, against clean and clean.

**Decision rule (ridge, arm 2).**
- B is meaningful if the mean relative loss is at least 10% and at least 7 of 9 donors lose.
- Displacement-tolerant training is worth building only if A is at least 5% and at least 7 of 9 donors lose.
- Otherwise stop that branch and report it.

**Known limits.** Nine donors, five on one slide. TMA5 origins are inferred. "Clean" pairs still carry about 1 um of error. Displacements are estimates, some of them search noise. Leaving donors out does not leave slides out.
