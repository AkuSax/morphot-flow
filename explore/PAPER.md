# Paper status | 23 December 2026

"What Is a Slide Worth? Measuring and Closing the Transfer Gap in Predicting Expression from H&E", for ICML 2027. Results: [LIMITS.md](LIMITS.md). Machines and scripts: [vm/README.md](vm/README.md). What only the user can do: [paper/SUBMIT.md](paper/SUBMIT.md). Yes or no on ICML: [paper/DECISION.md](paper/DECISION.md).

| | Work | State |
|---|---|---|
| W0 | Branch `limits-paper`, local only | done |
| W1 | Literature, closest papers in full text | done; repeat in the week of 14 January (ICLR 2027 submissions on OpenReview unread) |
| W2 | Prospective test on new studies (H19) | passed, recomputed by another AI system |
| W3 | Stronger public models (H18) | passed: the gap remains |
| W4 | Nearness (H16) | failed on 1 of 3 criteria, reported |
| W5 | Theory (H17, H20) | both failed, in the appendix |
| W6 | Statistics, one protocol for every number | done (`vm/final.py`) |
| New | Learned prior (H21), choice of regions (H22), labels from another slide (H23) | all passed on the new studies; H21 and H22 recomputed by another AI system |
| New | Fine-tuned public model on the new studies (H24) | failed on 1 of 5 criteria (p = 0.051 for 300 cells with ridge); the gap remains (89%) |
| W7, W8 | Figures, tables, text | `paper/make.py`, `paper/tex` |
| W9 | Anonymous package | `paper/pack.py` |
| W10 | Hostile review, two reviewers | both said reject as written; all their main points are answered in the text or by new analyses. See DECISION.md |

## Dates

ICML 2027, read on icml.cc on 22 December: site opens 8 January, abstract 14 January, paper and supplement 22 January (11:59 PM AoE), $20 fee by 28 January. 8 pages plus references, impact statement, AI disclosure statement and appendix.

## Do not claim

- That more public data stops helping. It still helps.
- That the gap is all biology. Part is nearness and technical effects that a slide shares with itself.
- That the learned prior is needed to choose regions. With Gamma = I the choice is as good on the new studies.
- That the prior helps with 100 cells. On the new studies it does not do so reliably.
- That labeled cells or regions are a protocol for an instrument.
- That the prior helps on top of a fine-tuned encoder at the frozen scale. It does not (54% with and without it).
- That one other section of a study is enough, or that cancer differs from other tissue in this respect.
- That the theory works.

## Rebuild

```
export PATH="$HOME/anaconda3/envs/cpgpt:$HOME/anaconda3/envs/cpgpt/Library/bin:$PATH"
cd explore/paper; python -B make.py collect      # only after private results in local/ changed
python -B make.py                                # numbers, tables, figures
cd tex; pdflatex main; bibtex main; pdflatex main; pdflatex main
python -B ../pack.py supplement.zip NAME ...     # NAME: words that must not occur
```

## Traps

- The compact features are already scaled. Use `vm/home.py` and `confirm.new_section`, never `ladder.load`.
- A scoring bug gave a wrong H11 verdict, and shuffled RNA did not reveal it. Every scorer gets a plain NumPy check before its result is read.
- Freeze the card before the run. The digest of H21 and H22 covers `shift.py`, `region.py`, `final.py`, `confirm.py`, `home.py`, `ladder.py` and `stats.py`: an edit to any of them breaks the match with the cards.
- 10x "studies" of one organ can share donors. Units are organs for vendor data.
- GSE250346 stays sealed.
- Private data and raw outputs are in `local/explore/`.
