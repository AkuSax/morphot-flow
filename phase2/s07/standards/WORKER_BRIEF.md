# s07 Workstream E — worker brief (common rules)

Coordinator: s07 E (registration standards and prediction geometry). Date 2026-12-21.

## Rules
- Write ONLY your own files, named in your task: `phase2/s07/standards/<W>_notes.md`, `<W>_citations.jsonl`, `<W>_search_log.jsonl`. Touch nothing else in the repo. No git commands that change state (no add, commit, stash, checkout).
- Public sources only. No uploads, payments, logins, license acceptance, contacting authors. No gene expression data or biological outcomes.
- Primary sources first: paper full text (PMC, arXiv, publisher open access), supplementary methods, official vendor documentation. Reviews only to find primaries.
- Never fabricate a reference, DOI, number or quote. If you cannot open the full text, say so and label the record `abstract_only` or `metadata_only`.
- Every number needs its unit and the exact location (section, page, table, figure, or doc URL anchor).
- Prior s06 notes exist at `phase2/s06/lit/W1..W6_*.md` and `phase2/s06/LITERATURE_REVIEW.md`. You may use them as leads, but re-verify each claim you reuse against the primary source and record it as your own record.

## citations.jsonl — one JSON object per line
```
{"id":"<W>-NN","topic":"<short tag>","claim":"<one sentence>","value":"<number or range or null>","unit":"<µm|px|µm/px|cells/mm2|...|null>",
 "title":"...","authors":"First A, Second B, ... (or 'First A et al.')","year":2020,"venue":"...","doi":"10.x/... or null","url":"stable URL",
 "location":"Methods §2.3 / Table 2 / Fig 3b / p.5","quote":"<= 40 words verbatim, or null if not seen","access":"full_text|abstract|vendor_doc|metadata",
 "verification":"verified|abstract_only|metadata_only","tissue_or_context":"...","limitations":"...","accessed":"2026-12-21"}
```

## search_log.jsonl — one JSON object per search
```
{"worker":"<W>","date":"2026-12-21","service":"Europe PMC|PubMed|arXiv|OpenAlex|Google|10x docs|...","query":"...","hits":N_or_null,"screened":N,"included":["<W>-03",...],"note":"..."}
```

## notes.md
Short. Per question: answer, citations by id, what you could not find (state "not found after searching X, Y" — not "does not exist"). End with a list of unresolved access restrictions.

## Final reply
A 10-line summary: files written, record counts, the 5 most important verified numbers with ids, and gaps.
