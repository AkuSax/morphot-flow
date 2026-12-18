# Phase 2 · 2026-12-18

**Ready for the first dispatch.** No Phase 2 data access, training or model result yet. The user reports NYU access to CAMEO-Lung. Verify local authorization and donor mapping separately.

- Primary question: how much paired supervision does an independent atlas save on new patients? Use CAMEO-Lung and GSE136831 as candidates. Start at niche scale. Keep cell-level evaluation conditional on valid image-only localization.
- Next command: `.\run.ps1 python -m tools.handoff status`. Follow START.md. Accepted runs: none.
- Dec 24 target: adapter, participant mapping audit, synthetic donor splits, baselines and logging. Jan 20 decision: does the atlas help on matched draws against tuned paired-only and retrieval baselines? Record uncertainty. Avoid selecting models on the final test patients.
- [MICCAI 2027](https://miccai.org/2026/12/01/call-for-papers-for-miccai-2027/) requires abstract and reviewer registration by Feb 11. Paper deadline is Feb 25.
- Next research stage: compare k = 0, 1, 2, 4, 8 and all. Count all paired labels used for tuning. Keep unpaired patients disjoint from test patients. Separate zero-pair runs from paired training. Test spatial context before transport, composition shift, and retrieval with matched inputs. Distinguish training-only transport from inference with a frozen atlas. Defer flow matching.
- Freeze outcome access, exclusions, transforms, splits, metrics and model selection before confirmatory evaluation. Preserve the Phase 1 tag. Keep this file below 300 words.
