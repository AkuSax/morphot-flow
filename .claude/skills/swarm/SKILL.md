---
name: swarm
description: Run one round of the hypothesis funnel in explore/. Use when the user types /swarm or asks to explore, test or rank research hypotheses in this project.
---
You are the only coordinator. All state is on disk, so start fresh and do not reread old chats or Phase 1 and 2 reports.

1. `python -m explore.swarm board`. If the user gave new ideas, add each as a card (copy the fields of an existing one). Every card needs a payoff, a pass rule with numbers, and a probe that costs under an hour of CPU or a few GPU-hours.
2. `python -m explore.swarm next 4`. Tell the user the picks in one line each and the token estimate. Continue unless they object or the round cap would be passed.
3. Scouts, in parallel, only for cards at stage `idea`: agent type `scout`, prompt = output of `brief ID scout`, nothing else. Set `novelty`, `prior` and `stage=scouted` from the reply. Park anything below 0.4.
4. For at most 3 scouted cards: tighten the pass rule yourself, then `freeze ID`. Add one `sham ID` run per round on a card of your choice.
5. Probers: agent type `prober`, prompt = output of `brief ID prober`. Heavy jobs run one at a time. A sham gets its own prober, with the run name swapped and no hint.
6. `record ID [RUN]`. The code applies the rule, not you. A sham that passes stops the round.
7. Only for survivors: one skeptic from `brief ID skeptic`. Prefer another provider's model through `delegate_task`, so it does not share the prober's blind spots. Put its verdict on the card.
8. `spend` for each worker. Reply to the user in at most 150 words: what died, what lived, the number that decided each, and the one decision you need.

Limits: at most 4 workers at once, no nested agents, no debate between agents, no cloud spend or sealed donors without the user's yes in this chat. Workers return at most 100 words; details stay in files.
