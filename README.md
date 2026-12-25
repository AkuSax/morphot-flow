# MorphOT

Research on predicting spatial gene expression from H&E pathology slides: how much accuracy is lost on a new slide, what sets that loss, and what buys it back.

**This repository is private and unpublished. Please don't share it further.**

## Where to start

1. [explore/LIMITS.md](explore/LIMITS.md): the main results, including the hypotheses that failed.
2. [explore/PAPER.md](explore/PAPER.md): status of the paper "What Is a Slide Worth?" (ICML 2027 draft), with claims we must not make.
3. [explore/paper/tex](explore/paper/tex): the draft itself ([PDF](explore/paper/tex/main.pdf)).

## Layout

| Path | Contents |
|---|---|
| [explore/](explore) | Current work: the hypothesis funnel, the limits paper, and its figures and numbers |
| [explore/cards/](explore/cards), [explore/results/](explore/results) | Each hypothesis with its frozen pass rule, and the outcome |
| [explore/v2/](explore/v2) | Follow-up studies. Most folders have a `REPORT.md` |
| [phase2/](phase2) | Earlier lung benchmark: dataset builds, registration checks and first models |
| [pilot/](pilot), [streams/](streams), [results/](results), [core/](core), [config/](config) | Phase 1 feasibility work (archived) |
| [tools/](tools), [tests/](tests) | Project commands and tests |
| [DATA_STORAGE.md](DATA_STORAGE.md) | Where the data and features live |
| [docs/](docs) | Protocols and decisions. [PHASE1.md](docs/PHASE1.md) has the old setup notes |

`AGENTS.md`, `START.md`, `COORDINATE.md`, `briefs/` and `.claude/` are instructions for the AI agents that did much of the work. You can skip them.

Folders are left where they are because frozen protocols refer to files by path and hash.

## What you can run

The code and compact result files are here. Raw data, features and model weights are not: they sit in a private cloud bucket and an untracked `local/` folder. So you can read everything and rerun unit tests, but most analyses will not rerun from a fresh clone.

Python 3.12; see [requirements.txt](requirements.txt).

```
python -m unittest discover -s tests
```

## Data terms

The work uses public datasets (HEST and others) and pretrained pathology models, several of which are licensed for non-commercial use only or need their own access request. Follow each source's terms.
