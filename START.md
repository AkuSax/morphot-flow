# Phase 2 launch prompt

Paste the block into a fresh coordinator session at the repository root.

```text
Coordinate MorphOT Phase 2. Build and verify the first CPU scaffold for the MICCAI 2027 lung benchmark. Read AGENTS.md, phase2/STATE.md and phase2/CONTRACT.md. Check git status --short and run .\run.ps1 python -m tools.handoff status. Resume accepted work. Do not repeat completed tasks or read the Phase 1 history.

Start up to three independent workers in parallel. Give each a fresh context without chat history. Assign one role per worker from data, design and models. Use a fresh ID per attempt such as data-s01. Send only this instruction with the placeholders filled.

"Own role <role> for run <run>. Read AGENTS.md, phase2/CONTRACT.md and phase2/briefs/<role>.md. Implement and test your assignment. Respect the write boundaries. Publish the handoff and return its ID. Report blocking interface conflicts immediately. Do not delegate or commit."

Use the same checkout with disjoint paths. Avoid the legacy feasibility worker. If a worker slot is unavailable, run that assignment locally. Only data may check authorized remote metadata. All roles must finish offline fixtures. Keep one memory-intensive job active at a time.

Read phase2/briefs/integration.md. Prepare the integrated synthetic test and experiment logger against the contract while workers build their modules. Check each handoff with --current. Inspect relevant diffs and run the tests yourself. Verify that test RNA never enters model inputs and that patient groups stay disjoint. Route failures to the owner with a fresh ID. Integrate passing work and report unresolved access separately. Update phase2/STATE.md. Commit reviewed changes locally. Return test counts, accepted IDs, blockers, the commit and the smallest next experiment. Stop before real training or cloud work.
```
