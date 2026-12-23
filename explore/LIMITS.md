# The limits paper: what a slide is worth | updated 22 December 2026

**Question.** H&E models predict RNA. How much accuracy is lost on a new slide, what sets the loss, and what buys it back?

**Data.** Development: 60 public human Xenium sections of HEST (without GSE250346), 31 titles, merged to 15 units because 53 sections are 10x demonstration data. Confirmation: 39 sections of 8 new studies. Ridge on frozen UNI2-h features. Scores are noise-corrected correlations averaged over genes, halves, sections, patients and units. Test cells are always the far half of a section.

## The cards

| Card | We bet | We got | Verdict |
|---|---|---|---|
| H11 | The section's own RNA beats same-organ (1.25) and all public data (1.10) | 1.28 and 1.18 with titles as units | passed (after a scoring bug, see below) |
| H12 | No image correction helps, 300 spread cells close half of the gap | best −5%, 69% | passed |
| H13 | Accuracy inside a cell type is at most half, and travels worse | 62%, travels equally well | failed |
| H14 | A patch of 2,000 cells closes under half | 55% | failed |
| H15 | 300 cells gain 1.5 times the last doubling of studies | 1.27 | failed |
| H16 | Spread cells beat a large patch at equal distance | they do not (−12 points); 65% of the gap survives 1 mm | failed on 1 of 3 |
| H17 | Variance components predict the studies-by-cells table | error 0.19, worse than simple rules | failed |
| H18 | The gap survives stronger public models | see `results/H18.json` | see the card |
| **H19** | **The confirmation: 1.10, 50%, 25%, p < 0.05 on new studies** | **1.44, 63%, −3%, p = 0.004** | **passed** |
| H20 | The theory with each slide's own covariance | 3 of 4 rules met; closed share off by 0.27 | failed |

Same numbers with 15 units on HEST: ratio 1.26 (1.19 to 1.35), 300 cells close 67% (58 to 79).

## Found later, not frozen

- **Gene coverage.** The gap depends on how many public studies measured a gene: 1.86 for 1 or 2 studies, 1.14 for 16 or more. New sections: 1.77 and 1.11 (the last with p = 0.07). For the same genes, fewer public studies lower accuracy in the same way.
- Nearness on the new sections: 82% of the gap survives 1 mm, and a patch of 2,000 cells does as well as 300 spread ones.

## Do not claim

That more public data stops helping. That the gap is all biology. That 300 spread cells can be bought: they are a way to sample labels, not an assay. That the theory gives a budget rule.

## Known problems

1. The first H11 run had a scoring bug (centring over penalties) and failed. The corrected run passed. Both are in `results/H11.json`.
2. Part of the gap is nearness and technical effects that a section shares with itself.
3. The new studies differ in tissue, panel and pixel size. Brain, kidney, and head and neck give two thirds of the mean gap; the other five studies have a ratio of 1.22.
4. "Same patient" rests on 4 titles. Donors are not stated for two of the new studies.
5. The kidney deposit has two image files swapped. We used the file that fits. Evidence: `local/explore/new/evidence/`.

The paper is in [paper/tex](paper/tex), the plan in [PAPER.md](PAPER.md), scripts in [vm/README.md](vm/README.md). Private data: `local/explore/`.
