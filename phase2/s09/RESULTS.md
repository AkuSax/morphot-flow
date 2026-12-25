# s09 results | 21 December 2026 | exploratory

**The stopping rule is met. Do not build displacement-tolerant training.** Rule and arms: [PROTOCOL.md](PROTOCOL.md), hash f9a2b362, written before any expression was read. Numbers: [summary.json](summary.json). 9 donors, 13,500 nuclei, 100 genes per fold, 234 fits per model.

| Ridge (primary) | Wrong cell | Pairs kept | r, clean test | A: training damage | B: apparent damage |
|---|---:|---:|---:|---:|---:|
| Clean | 0% | 100% | 0.232 | | |
| Measured fields | 26% | 74% | 0.223 | 4.2%, 8/9 donors | 8.5%, 9/9 |
| Uniform 2 um | 6% | 97% | 0.231 | 0.4%, 9/9 | 1.1%, 9/9 |
| Uniform 5 um | 43% | 62% | 0.220 | 5.8%, 9/9 | 11.3%, 9/9 |
| Uniform 8 um | 97% | 38% | 0.198 | 15.6%, 9/9 | 24.2%, 9/9 |
| Permuted | 100% | 100% | 0.019 | 91.9%, 9/9 | 100.4%, 9/9 |

A and B are means of donor relative losses. Thresholds were A at least 5% and B at least 10%. Ridge misses both. The secondary MLP (r 0.237) sits just above both (A 5.3%, B 10.2%, 9/9 donors). The primary model decides.

**Post hoc lead, not a finding.** With 8 um shifts 97% of retained labels belong to another cell, yet the model keeps about 85% of its clean accuracy. Much of the nucleus-level score may come from local context that neighbouring cells share. Not separated here: shared cell type between neighbours, and 47.6 um crops that contain the neighbours.

**Limits.** Five donors share one slide. Clean pairs carry 1 to 2 um of error. The 5 um matching rule discards many displaced pairs, which limits the damage. One encoder, frozen. Fields were drawn at random from 20 failed samples, so the worst samples may lose more.

**Deviations.** Training was parallelized and moved to a VM. No arm, score or threshold changed. The first VM launch failed at setup and trained nothing.
