# Repository audit · 2026-12-18

Phase 1 snapshot: 96e949c, tag phase1-feasibility-audit. The archive contains source, compact evidence and protocols. It excludes private caches, raw assays and weights.

| Check | Observation | Action |
|---|---|---|
| Handoffs | Six top-level receipts passed in an isolated checkout of the staged files. They check the plan and listed files only. They omit source revisions and allow extra files. | Use separate run IDs. Check exact evidence inventories and source hashes on acceptance. |
| Provenance | All 28 ledger lines parse. 27 cite the same initial Git revision. One omits it. Some commands describe analyses in prose. | Keep exact commands, hashes and environment details for every attempt. The handoff tool covers assignments. The integration brief covers scientific runs. |
| Byte fidelity | Git normalization would change 198 result files, 25 source files and one lock addendum. | Preserve these bytes through .gitattributes. Confirm hashes in a clean checkout. |
| Locked sources | Two tracked files differ from the Stage 2a Orion v4 files map. They are streams/methods/orion_eval.py and streams/methods/tests/test_orion_eval.py. | Keep the original lock. The current snapshot cannot prove exact v4 replay. D039 and D040 describe later analyses. Do not infer which edits produced the drift. |
| Tests | The original test entry point runs 22 tests. It skips 17 stream test modules. | Use tools.suite phase2 for fast work. Use tools.suite all for integration with legacy data and dependencies. |
| Dispatch | The old coordinator starts Phase 1 experiments and prescribes one provider. | START.md now launches three independent roles. Only the coordinator writes shared state. |
| Validation | The pilot doctor validates local Phase 1 inputs. | Check the lung cohort separately. Reject a missing patient mapping. Keep all private rows and split membership local. |

## Verification

The three test groups passed separately. The original suite ran 22 tests. The 17 worker modules ran 179 tests. Phase 2 ran five handoff tests. The combined loader found all 206 tests after adding a local tests package marker. A temporary checkout accepted three simultaneous synthetic handoffs and rejected a duplicate writer. The smoke test created no real run records.

## Operating rules

Treat the receipt as a record of the worker's report. A passing digest check cannot validate biology. The source check covers Python under the assigned role, its brief and the shared contract. It does not cover arbitrary dependencies. Store other input digests with experiment records. Receipt creation needs local hard-link support. A Git commit preserves the accepted evidence. Do not rewrite a prior attempt.

Give each worker one question and a small output. Read the receipt first. Read full reports only for discrepancies or integration. Use a separate checkout for changes that require overlapping edits. Keep the coordinator as the only writer of the experiment index. Generate summaries from per-run records as needed.

This design follows [OpenAI guidance on parallel tasks](https://developers.openai.com/api/docs/guides/agents-api/multi-agent) and [MLflow tracking conventions](https://www.mlflow.org/docs/latest/tracking/). It requires no tracking server.
