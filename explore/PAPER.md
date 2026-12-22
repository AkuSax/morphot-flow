# Paper plan | written 22 December 2026

Start here. Results so far are in [LIMITS.md](LIMITS.md), checks in [results/H11.skeptic.md](results/H11.skeptic.md), machines in [vm/README.md](vm/README.md), the lab we want to interest in [LAB.md](LAB.md). Old chats and Phase 1 and 2 reports are not needed.

**Working title.** What is a slide worth? Local RNA against public atlases for predicting expression from H&E.

**The claim we can defend today.** On 60 public Xenium sections, a linear model on frozen features trained on all other public studies trails one trained in the test section. Five feature-space alignments without RNA do not help. RNA from 300 spread cells recovers more than half of the loss (55 to 69% across three encoders). With UNI2-h that is worth about 1.3 doublings of public studies.

**Do not claim.** That more public data stops helping. That the gap is all biology (part is nearness). That "stain normalization fails" (only feature-space alignment was tried). That it holds for fine-tuned models. That any of it is confirmed.

## Venue

ICML 2027, checked on icml.cc on 22 December: abstract 14 January, paper 22 January (both 11:59 PM AoE), supplement due with the paper. 8 pages plus references, impact statement and appendix. $20 fee by 28 January or desk rejection. An **AI Disclosure Statement** is required for substantive use, and this project is one: name the tools and how outputs were verified. AI cannot be an author. An author group with no eligible past publication may submit one paper. Preprints are allowed, but not advertised as an ICML submission.

**Decide on 8 January.** Submit only if W1, W2 and W3 are done and the claim still stands. Otherwise take the next venue (NeurIPS 2027 or MICCAI 2027, dates not yet announced when checked). A late strong paper beats a rushed one.

## Work left

| | Work | Done when |
|---|---|---|
| W0 | Save the work | `explore/`, the agents, the skill and `AGENTS.md` are committed on a new branch. Nothing from `local/` |
| W1 | Novelty, in full text | Closest 10 papers read. For each: split, equal cells, few-cell calibration, noise ceiling. Any paper that already has our H11 and H12 stops the plan and goes to the user |
| W2 | **Confirmation on new sections** | See below. Pass or fail, it is reported |
| W3 | Stronger baselines | (a) stain normalization on pixels before the encoder, (b) a small nonlinear head, (c) one encoder fine-tuned on public RNA, each tested on held-out studies. Question: does the gap shrink? |
| W4 | Nearness | Accuracy against distance to the training cells. Patch and spread cells compared at matched distance to the test cells, since H14 did not control this |
| W5 | Theory | A random-effects model (study, slide, cell noise) that predicts the H14 and H15 curves and says how to split a budget between local cells and public studies. Fit on some studies, tested on others |
| W6 | Statistics | Same-donor 10x datasets merged by default. Bootstrap over studies. Results at reliability cut-offs 0.05 to 0.30, because the median gene used is only 0.21. Raw scores next to corrected ones |
| W7 | Figures and tables | At most 4 figures. Every number in the text comes from a results file through one script |
| W8 | Manuscript | ICML template, impact and AI statements, limits section that names the failed bets H13, H14 and H15 and the H11 bug |
| W9 | Release package | Anonymous code, frozen cards, licence note. HEST is CC BY-NC-SA 4.0: check before sharing anything derived from it |
| W10 | Hostile review | A fresh reviewer that did not write the paper checks claims, numbers and code. All serious points fixed or stated |

Order: W0, then W1 and the W2 search together. W4, W5 and W6 run on this PC meanwhile. W3 and W2 share one GPU session. Writing starts once W2 is read.

## W2, the confirmation

1. List human Xenium sections with a same-section H&E image that are **not** in HEST v1.3: newer HEST versions, 10x datasets, GEO, BioStudies, Zenodo, CELLxGENE, recent papers. Record licence, donor, study, panel, size and link. Drop any donor or tissue block that HEST already has.
2. Aim for 8 independent studies, at least 6. Resampling our 31 studies says all three rules below pass 91% of the time with 6 and 95% with 8, if the effect is as large as in HEST.
3. Before opening any RNA result, freeze a card with these rules (UNI2-h, 56 um, all choices fixed on HEST: component basis in `features/uni2h_56/basis.npz`, penalties, cut-offs, study merging):
   - same section over all public at least 1.10
   - 300 spread cells close at least 50% of the gap
   - the best image-only arm on HEST (`diag`) closes at most 25%
   - 300 spread cells beat public alone, one-sided sign-flip test over studies, p below 0.05
4. `prep.py` reads the HEST layout only. New sections need a loader and their own H&E alignment file. Alignment check first (`qc.py`, blind to accuracy). Exclude only by rules written on the card.
5. Run once. If it fails, say so and stop for the user. Do not switch rules, encoder or sections.

If fewer than 6 studies exist, freeze with what there is, call it a replication, and tell the user the power. Other platforms (CosMx, MERSCOPE) are a separate secondary test. The sealed lung study GSE250346 stays sealed unless the user says otherwise.

## Working on this PC

16 GB of memory, no GPU, about 30 GB of free disk. `explore/vm/home.py` works one section at a time and matches the GPU results to 0.00002 in every section checked:

```
P=~/anaconda3/envs/cpgpt/python.exe; export PATH="$HOME/anaconda3/envs/cpgpt:$HOME/anaconda3/envs/cpgpt/Library/bin:$PATH"
cd explore/vm; $P -B home.py check uni2h_56 10
```

`local/explore/h11/` (private, not in Git, 5.7 GB): `features/ENCODER/ID.npy` (512 components, 10,000 cells, 8 feature sets), `features/x/` (counts, positions, metadata), `sums/uni2h_56/` (all that a ridge on whole sections needs), `runs/` (raw GPU outputs, one score per gene and penalty). Crops were deleted with the VMs, so W3 needs `prep.py` again.

## Traps we already hit

- The compact features are already scaled. `ladder.load` would scale them again and change every result. Use `home.py`.
- A scoring bug gave a wrong H11 verdict, and shuffled RNA did not reveal it. Every new scorer gets a plain NumPy check before its result is read.
- Freeze the card before the run. Keep failed bets.
- Penalties are chosen on other studies, never on test cells.
- 10x "studies" of one organ can share donors. Many sections have no patient label; never count those as different patients.
- H13's cell types come from sparse counts, so its 62% is an upper bound.
