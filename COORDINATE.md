# Phase 1 coordinator runbook only

Use START.md for Phase 2. Do not dispatch the feasibility worker for the lung benchmark.

You own integration, design decisions and any user communication. Read STATE.md, docs/PROTOCOL.md and docs/CONTRACT.md once. Use the project feasibility-worker agent configured for Haiku. If unavailable, use general-purpose subagents with model haiku explicitly selected. Disclose any model or concurrency limitation. Never silently switch workers to a more expensive model. Do not launch nested coordinators.

## 0 · Resume and verify

From the repository root run git status --short, .\run.ps1 status, .\run.ps1 doctor and .\run.ps1 test. Run .\run.ps1 replay once per changed pilot environment. Fix a failed check before relying on its output. If data are absent, proceed with independent code, synthetic checks and literature. Verify read access to existing inputs only. Never copy raw data into worker prompts. Log summary and command in results/runs.jsonl. Ensure prior work belongs to the current stage, inputs, code and lock. Preserve receipts and compact results under results/history/<run-id>/<stream>/ before rerunning a completed assignment. Preserve user edits.

## 1 · Dispatch

Use one Agent invocation per stream and send independent invocations together. Work in the shared tree. Maximum three workers, with a single high-memory reader or inference job at a time. Use small, bounded batches. Never send the entire transcript, other agents' logs or raw matrices. Give each worker this assignment with values filled in.

> Own <stream> for stage <stage>. Read AGENTS.md if absent, docs/CONTRACT.md and briefs/<stream>.md only, plus <specific dependencies>. Deliver <stage output>. Write only your namespace. Run tests, create the receipt, and return ≤100 words. Stop before <boundary>. Your compute slot is <lightweight or exclusive>. Do not delegate.

- Wave 1 concurrently — data audits identities and adapts cached inputs, vision checks real encoder access and builds a small extractor, biology checks novelty and freezes proposed programs. Data gets the heavy slot first. Vision can run a tiny extraction when available. No replication expression inspection.
- Wave 2 concurrently — baseline runs EXP-001 on audited development IDs, methods builds paired tests and leakage controls using fixtures, vision continues the approved development slice if weights exist. Serialize heavy work. Verify the handoffs before methods uses real features. Then resume methods for development EXP-002/003. If blocked on weights, still execute available composition and handcrafted controls and report limitations.
- Check .\run.ps1 check <stream>, run the worker's tests, inspect summary and a representative evidence row. Return a specific failed check to the original worker for repair. A valid receipt only checks integrity. Keep updates to STATE.md brief, including active owners, blockers and next command.

## 2 · Lock and replicate

Use the development results and biology proposal to specify one primary comparator, encoder, fusion strategy, thresholds, controls and fixed programs. Record cohort IDs, folds, pretraining overlap risk, outcome-blind exclusions, panel and scoring rules, software and seed, sensitivity and power in config/lock-v1.json. Include SHA256 of plan, protocol, cohort, program sets and code. Store the digest in the ledger before any replication labels are opened. Require human-readable deviations and a new version for changes. Never overwrite a lock or relabel an inspected cohort as untouched.

Release replication work only when feasible under the existing authorization. Data prepares the locked inputs. Baseline and vision can proceed independently once inputs are ready. Methods scores only after both handoffs. Reuse the frozen recipe for each organ. Avoid duplicating downloads. If data, access or compute are insufficient, finish the remaining local work, state the exact blocker, and quantify the smallest enabling step. Do not launch cloud jobs, purchase access, retrain a foundation model or change permissions. Treat alignment and spatial modeling as optional follow-ups subject to the protocol.

## 3 · Challenge and decide

Dispatch a fresh review worker after the evidence is available, even for partial results. Ask it to disprove the strongest claim. Independently check one calculation and resolve scientific objections before decision. Keep unresolvable issues explicit. Run the complete test suite, worker tests and receipt checks. Report failed checks and missing controls.

Write results/VERDICT.md (≤700 words) with decision, observed scope, per-organ paired gains and uncertainty, comparator, negative controls, exclusions, strongest contrary evidence, limitations, novelty, cost used and the smallest justified next experiment. Separate pilot, synthetic and locked evidence. Do not manufacture a score if an experiment did not run. Update STATE.md, docs/DECISIONS.md and results/runs.jsonl. Summarize the outcome for Akul in ≤250 words with paths to evidence. No push or publication.
