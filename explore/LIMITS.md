# The limits paper: what a slide is worth | 22 December 2026

**Question.** H&E models predict RNA. How much accuracy is lost on a new slide, and what buys it back?

**Data.** 60 public human Xenium sections, 31 studies, 14 organs (HEST, without GSE250346). 595,086 cells. Ridge on frozen encoder features. Scores are noise-corrected correlations averaged over genes, then sections, patients and studies. Test cells are always the far half of a section.

## What held

| Card | Result (UNI2-h) | Verdict |
|---|---|---|
| H11 ladder | Accuracy kept against same-section training: same patient 96% (4 studies), same study 87% (5), same organ 78% (25), other organ 64%, all public data 85% (31) | passed |
| H12 fix | Five ways to align images without RNA close none of the gap (best -5%). 300 spread cells close 69% on average and help in 31 of 31 studies | passed |

The same-section lead over all public data is 1.18 to 1.30 times in eight feature sets, and 1.22 (1.15 to 1.31) with 13 organs as the unit (the bone study counts once, as lymphoid). H12 repeats with Virchow2 (55%) and H-optimus-1 (65%). Shuffled RNA scores 0.

## What failed, and what it teaches

| Card | We bet | We got |
|---|---|---|
| H13 | Accuracy inside a cell type is at most half of the total, and travels worse | 62% of the total, and it travels equally well (86% kept). Types from sparse counts are imperfect, so 62% is an upper bound |
| H14 | One patch of 2,000 cells closes under half of the gap | 55% (45% with Virchow2). But 300 spread cells beat 2,000 patch cells, and eight small spots nearly match full spread. That comparison was not frozen |
| H15 | 300 cells beat the last doubling of public studies by 1.5 times | 1.27 times. Each doubling still adds about 0.02, with no plateau. **Do not claim that more public data stops helping** |

## Weak points

1. Part of the lead is nearness. With training and test cells in opposite outer thirds it falls to 1.22 (organ) and 1.09 (all public), just under our limits. See [H11.skeptic.md](results/H11.skeptic.md).
2. Linear probes only. A fine-tuned model could transfer better.
3. The first H11 run had a scoring bug and failed the rule. The fixed run passed. Both are in `results/H11.json`.
4. All 60 sections are now used up for confirmation. A claim needs new sections.
5. "Same patient" rests on 4 studies, and many sections have no patient label.
6. The noise correction is large. The median gene used has a split reliability of 0.21, so raw correlations are about half the corrected ones.
7. The five image-only methods work on features. Stain normalization on pixels was not tried.
8. In H14 the patch and the spread cells were not matched for distance to the test cells.

What to do next is in [PAPER.md](PAPER.md). Figure: [results/ladder.html](results/ladder.html). Raw outputs and compact features: `local/explore/h11/` (private, HEST licence CC BY-NC-SA 4.0). Scripts: [vm/README.md](vm/README.md).
