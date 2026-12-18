# Coordinator integration

After all three handoffs, check each receipt with --current. Review only the assigned diff, summary and failing checks. Route corrections to the owner with a fresh ID. Do not change a worker's files before accepting its receipt.

Add phase2/integration/ with a reproducible synthetic end-to-end test using the three public functions. Include at least two samples for one patient. Use log1p counts for the fixture. Hold patients out before fitting. Test disjoint groups, ordered keys, identical draws, a shuffled control and deterministic replay. Run the full Phase 2 suite. Test the CLI in a fresh checkout. Do not infer performance from synthetic scores.

Implement one writer per experiment under local/phase2/<run>/. Use exclusive run IDs and reject nonfinite metrics. Store a versioned manifest with status, UTC start/end, command, source revision and patch digest, package versions, hardware, duration, seeds, dataset revision, encoder, preprocessing, panel and split hashes, k, draw, method, parameters, metrics, exclusions and artifact hashes. Record failures. Ensure both dataset and code revisions can be recovered before real training. Never include credentials. Keep private split membership and predictions local. Publish only reviewed aggregate outputs in phase2/runs/<run>/. Test replay, collisions, failure logging and malformed records.

Seal integration evidence per CONTRACT.md. Update phase2/STATE.md with accepted IDs, checks, blockers and next command. Commit reviewed Phase 2 files only. Do not push.
