# recovery-s01 summary

**Status:** partial. The utilities and tests are complete. The column order is not recovered.

**Headline:** No public source gives the ordered 343-feature list for CAMEO-Lung
revision `5cfbe43`, so the mapping status is `unresolved`. The GEO README confirms that
exactly 343 genes remain after control removal (documented). It also documents a decoding
error that permuted 35 gene labels in pre-publication data. All four deviating genes named
in discussion 8 belong to that set (inferred hazard). So the alphabetical-order guess is
unusable, and even an author-supplied list must state its decoding version. The release
stores exact per-cell counts, so an exact record-level check can reach `verified` without
author help (proposed).

**Tests:** 24 synthetic unit tests, 0 failures (`compare_names`, `match_columns`, `checksum`,
`row_signatures`).

**Main blocker:** The release is gated (every data and schema file returns 401). The
authors have not answered discussion 8.

**Next action:** The coordinator decides whether to send the draft author request in
REPORT.md. With user approval, run the record-level check on one sample, using one gated
release shard and one public GEO transcripts file.
