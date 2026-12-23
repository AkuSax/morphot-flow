# Code and results: What Is a Slide Worth?

Anonymous supplement. It holds code, frozen tests and averages per study. It holds no counts, features or predictions per cell, and one small image: the H&E section of Figure 3 at 3 µm per pixel (Zenodo 17508360, CC BY 4.0).

## Check the paper in one minute

```
pip install -r requirements.txt
python explore/paper/make.py
```

This reads `explore/results` and writes every number, table and figure of the paper to `explore/paper/tex`. `make.py` stops if a statement such as "in all units" is not true in the data.

## Use the method

`explore/method.py` is the method in 100 lines of NumPy: learn the feature prior from past studies, correct public weights with a few labeled cells, choose regions from the image. `python explore/method.py` runs it on simulated slides.

## What is where

| Path | Content |
|---|---|
| `explore/cards/H11.json` to `H22.json` | The frozen tests: claim, procedure, criteria, hash, verdict. Failed ones are included. |
| `explore/swarm.py` | Freezes a test and applies its criteria. |
| `explore/results/` | Result of each test, and `paper/` with averages for the later analyses. |
| `explore/vm/prep.py`, `newsec.py`, `gate.py`, `qc*.py` | Raw data to cells, counts and crops. Alignment and exclusion rules for new sections. |
| `explore/vm/embed.py`, `stain.py`, `export.py` | Features of the frozen encoders, with and without stain normalization. |
| `explore/vm/ladder.py`, `gap.py`, `near.py`, `patch.py`, `scaling.py`, `skeptic.py` | H11 to H16 as they were frozen, with 31 titles as units. |
| `explore/vm/final.py` | Every ridge number of the paper under one protocol: gap, sensitivity, gene coverage, placement. |
| `explore/vm/stats.py`, `merged.py`, `robust.py`, `strata.py` | Earlier versions with 15 units, and the variants of the targets. |
| `explore/vm/confirm.py` | H19, the prospective test of the gap. |
| `explore/vm/shift.py`, `region.py` | H21 and H22, the learned prior and the choice of regions. |
| `explore/vm/encoders.py`, `other_encoders.py`, `pooling.py` | Two other encoders, and weighted pooling as a rival of the correction. |
| `explore/vm/deep.py`, `baselines.py` | H18, stronger public models. |
| `explore/vm/theory.py`, `theory2.py`, `surface.py` | H17 and H20, the variance-components account. |
| `explore/vm/test_*.py` and the `test`, `check` and `numpy` commands | Comparison with plain NumPy, and planted-truth tests. |

Every script states its commands in its first lines.

## Run it again

1. Get access to HEST v1.3 and UNI2-h on Hugging Face. Both need an accepted licence. New sections: GEO, BioStudies and Zenodo records listed in the appendix.
2. `prep.py` for HEST, `newsec.py` for the new sections, then `embed.py ... uni2h:56` on a GPU, then `export.py`.
3. The analyses run on a CPU with 16 GB of memory or more. `deep.py lora` needs a GPU with 40 GB and about three hours per fold.

One lung study in HEST is refused by `prep.py`. We keep it unused for other work.
