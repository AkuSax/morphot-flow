# Trust gate: plan, written before any score on the external studies was computed here (24 December 2026)

Average scores of the external studies were already known from H19 to H24 and A4, so this is exploratory. The rules below are fixed anyway.

- **Unit of decision:** one (section, gene) map from the frozen public ridge (UNI2-h, penalty 1e6). All genes on the panel that HEST also measured are kept, whatever their counts; a map with undefined correlation scores 0.
- **Outcome:** the two far halves of a section, averaged. Raw = Pearson r with all counts. Corrected = mean r with the two count halves over root reliability, for genes with reliability >= 0.10.
- **Training:** HEST only, 60 sections, 15 merged units. Every feature of a HEST section in unit u comes from models, histories and distances that leave u out (nested leave-one-unit-out).
- **Model:** ridge regression of raw r on all pre-RNA features, or boosted trees with fixed settings. The one with the higher HEST leave-one-unit-out area under the accuracy-coverage curve is "combined". The ridge penalty comes from the same HEST procedure. No choice uses an external score.
- **Primary metric:** area under the accuracy-coverage curve (AUAC, mean accuracy over coverage 5%, 10%, ... 100%) on raw r, genes ranked inside each section. Averages: genes, sections, donor/glass-slide blocks, studies (equal weight). AURC = 1 - AUAC.
- **Primary comparisons, one-sided exact sign flip over 8 studies:** (1) combined against coverage only; (2) combined against historical mean only; (3) combined against the same model without any target-slide feature.
- **Wrong-slide control:** the target-slide features are replaced by those of a slide from another study. If the score stays the same, the H&E features carry gene-level and not slide-level information.
- **"Slide-specific H&E beats history"** requires p < 0.05 and at least 7 of 8 studies in (3), and a lower score with the wrong slide.
- **Fixed settings:** single-unit ridge penalty 1e5 (the frozen in-section penalty); 500 target and 300 reference cells per section for nearest neighbours; 8 neighbours for the smoothness of predicted maps.
- **Labels:** raw r >= 0.15; corrected r >= 0.30; high gap = corrected in-section r minus corrected public r >= 0.10.
