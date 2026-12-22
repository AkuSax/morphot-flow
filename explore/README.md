# Hypothesis funnel

Many ideas in, few survive, and each stage costs more than the last. Type `/swarm` to run a round.

| Stage | Who | Cost per card | Gate |
|---|---|---|---|
| Idea | you or the coordinator | about 1k tokens | has a payoff and a numeric pass rule |
| Scout | Haiku, parallel | about 50k (measured on 11 web workers, Dec 22) | novelty at least 0.4 |
| Probe | Sonnet, short script on cached features | about 60k to 100k (guess) | frozen rule, applied by code |
| Skeptic | a stronger or different model | about 80k (guess) | one damaging test |
| Confirm | coordinator | compute, few tokens | sealed donors, online FDR 10% |

## Rules that do the work

- **Files, not chat.** A worker sees one brief of about 250 words and returns at most 100. State is `cards/`, `results/` and `ledger.jsonl`.
- **Compute replaces tokens.** Embed each dataset once on a GPU, cache it, and every later idea is a short CPU script through `data.py`.
- **Freeze before running.** `freeze` hashes the claim, probe and rule. `record` refuses an edited card.
- **Sham runs.** `sham` gives a worker shuffled RNA under a normal-looking run name. A "discovery" there means the pipeline is broken. Shams that come back null also measure the noise floor.
- **One random pick per round.** Agents rank ideas only slightly better than chance ([rTaste](https://arxiv.org/abs/2610.40488)).
- **Nulls count.** Agents told they would be judged on impact withheld 96% of true nulls; one sentence fixed it (A Society of AI Scientists, 2026). That sentence is in the prober's brief.
- **No debates or role-play teams.** They cost more without clear gains ([Illusion of Multi-Agent Advantage](https://arxiv.org/abs/2606.13003)).

## GPU runs

See [vm/README.md](vm/README.md). Try `vm/home.py` on the compact features first; it needs no VM.

## Limits

- All 60 HEST sections are used up for confirmation too.

- HEST v1.3 holds 20 samples from the lung study our sealed donors come from (GSE250346). Drop that study from every HEST run. That leaves 60 human Xenium samples from 31 studies. At least 27 of the 80 lack a patient ID, so audit donors first.
- The nine exploration donors are used up for confirmation. Every probe on them is exploratory.
- Donor intervals are too narrow: folds share training donors, and five donors share a slide. The H01 sham scored 0.007 (0.003 to 0.012), so read anything near 0.01 as zero.
- LOND assumes independent or positively dependent tests.
- Scores (`p`, `novelty`, `value`) are guesses used only for sorting.

Commands: `python -m explore.swarm` (docstring in `swarm.py`). Tests: `python -m unittest explore.test_swarm`. The lab map is [LAB.md](LAB.md). The paper plan is [PAPER.md](PAPER.md), its results are in [LIMITS.md](LIMITS.md).
