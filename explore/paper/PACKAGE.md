# Code and results: What Is a Slide Worth?

Anonymous supplement. It holds code, frozen cards and averages per study. It holds no images, counts, features or predictions per cell.

## Check the paper in one minute

```
pip install -r requirements.txt
python explore/paper/make.py
```

This reads `explore/results` and writes every number, table and figure of the paper to `explore/paper/tex`. `make.py` stops if a statement such as "in all units" is not true in the data.

## What is where

| Path | Content |
|---|---|
| `explore/cards/H11.json` to `H20.json` | The frozen cards: claim, procedure, pass rules, hash, verdict. Failed cards are included. |
| `explore/swarm.py` | Freezes a card and applies its rules. |
| `explore/results/` | Result of each card, and `paper/` with averages for the later analyses. |
| `explore/vm/prep.py`, `newsec.py`, `gate.py`, `qc*.py` | Raw data to cells, counts and crops. Alignment and exclusion rules for new sections. |
| `explore/vm/embed.py`, `stain.py`, `export.py` | Features of the frozen encoders, with and without stain normalization. |
| `explore/vm/ladder.py`, `gap.py`, `near.py`, `patch.py`, `scaling.py`, `skeptic.py` | H11 to H16 as they were frozen, with 31 titles as units. |
| `explore/vm/stats.py`, `merged.py`, `robust.py`, `strata.py` | The same with 15 units, the sensitivity analyses, and gene coverage. |
| `explore/vm/confirm.py` | H19, the confirmation. |
| `explore/vm/deep.py`, `baselines.py` | H18, stronger public models. |
| `explore/vm/theory.py`, `theory2.py`, `surface.py` | H17 and H20, the variance-components account. |
| `explore/vm/test_*.py` and the `test`, `check` and `numpy` commands | Comparison with plain NumPy, and planted-truth tests. |

Every script states its commands in its first lines.

## Run it again

1. Get access to HEST v1.3 and UNI2-h on Hugging Face. Both need an accepted licence. New sections: GEO, BioStudies and Zenodo records listed in the appendix.
2. `prep.py` for HEST, `newsec.py` for the new sections, then `embed.py ... uni2h:56` on a GPU, then `export.py`.
3. The analyses run on a CPU with 16 GB of memory or more. `deep.py lora` needs a GPU with 40 GB and about three hours per fold.

One lung study in HEST is refused by `prep.py`. We keep it unused for other work.
