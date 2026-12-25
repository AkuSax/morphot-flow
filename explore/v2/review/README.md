# Local review harness

Use PowerShell from the repository root. Use a new directory for each snapshot.
The harness writes local files. T3 starts the reviewers separately.

```powershell
./run.ps1 python -m explore.v2.review.harness snapshot local/review/example
./run.ps1 python -m explore.v2.review.harness audit local/review/b1
./run.ps1 python -m explore.v2.review.harness decide local/review/b1
./run.ps1 python -m explore.v2.review.benchmark local/review/example-pairs
./run.ps1 python -m unittest explore.v2.review.test_review
```

## Review cycle

1. Update claims.json and the explicit source ranges in harness.py for the draft.
   Check every excerpt. Use --draft PATH for an approved text file.
   Snapshot hashes cover the draft, evidence, claims, role briefs and internal venue profile.
   The current profile covers a plan rehearsal. Recheck venue rules before submission.
   The missing-input list applies to this rehearsal.
2. Give each T3 reviewer only its role file. Use separate contexts.
   A file restriction in a prompt does not isolate the filesystem.
   Keep private data and the answer key outside reviewer access.
   Do not start a model with unapproved material.
3. Request ROLE.response.json in the same directory. Copy version and role.
   Require model, effort, date, access and summary as strings.
   Require a concerns array with at most five entries.
   Each entry needs claim (exact ID), location, evidence, counterevidence, effect and check.
   Audit the responses. Inspect the source for each material concern.
   The validator checks structure and version consistency. A human must check evidence.
4. Record decisions.json as an array. See local/review/b1/decisions.json.
   Group duplicate issues for one claim. Use each issue ID once.
   Set action to fix, test, narrow, defer or dismiss. Record reason, verification and response.
   Set immediate and closed as booleans. Select at most three immediate actions.
   Closure needs closure_evidence and closure_type (source, test or author decision).
   Keep disputed scientific decisions open for the authors.
5. Allow one edit for approved changes only. Record AI use.
   Snapshot the revision separately. Give a fresh reader both drafts.
   Record regressions. Stop after that pass unless an error changes a conclusion.

## First rehearsal

The b1 directory holds the plan review and decisions. The b2 directory holds the
proposed addendum. A fresh Sol 6.2 reader found one misleading implication.
The b3 addendum clarifies that timing checks cannot change retrospective status.
The coordinator requested high effort for each model. The statistics reviewer
could not observe that setting. Two reviewers used Sol 6.2.
Their agreement does not supply independent evidence.

## Paired test

The six pairs need author verification. Keep cases.json and key.json private.
Give a.json and b.json to separate contexts. Use equal evidence and comparable
cost for one general reviewer and the specialist panel. Use a separate answer
file for each approach. Map each token to error (boolean), source (exact path),
unsupported_edits and regressions (counts), author_minutes and cost (same currency).
Verify each cited passage manually before scoring. Use the original directory.

```powershell
./run.ps1 python -m explore.v2.review.benchmark local/review/pairs1 --answers local/review/general.json
```

Record each missed critical error. Six pairs cannot establish general performance.
