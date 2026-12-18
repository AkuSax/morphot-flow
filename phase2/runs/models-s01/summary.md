# Synthetic niche baselines

All 10 tests passed with synthetic image features and two RNA targets.
Tests checked shapes, one gene, repeatability, query batch invariance, invalid inputs and empty batches.
The mean uses each training gene column.
Ridge and MLP standardize image features with training statistics.
All methods preserve the target scale.
None supports zero paired rows.
These tests cannot establish biological performance.

## Next experiment

Share one image encoder across three methods.
Train direct regression on paired niches.
For AtlasMix, estimate cell fractions from images and sample 100 independent atlas cells per niche by fraction.
Align genes to the shared Xenium panel before summing cell counts.
Normalize both assays to 10,000 panel counts per niche and apply log1p.
For VOICE-inspired PairMix, retrieve only paired training images.
Encode their RNA and AtlasMix profiles with one RNA encoder.
Regress niche RNA from these embeddings and the query image.
