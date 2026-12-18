# panel-s01 Summary

- **Status:** `partial`
- **Headline:** Independent stdlib CSV recount confirms B19's 342-gene v1 output is caused solely by all 82 raw `VPREB3` transcripts falling below QV 20 (min 3.69, max 18.45, 0 surviving). Candidate protocol v2 (`protocol_v2.py`) locks the sorted 343-gene panel (`ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158`), verifies raw targets pre-QV without silent zero-filling, and reproduces B19 (`v1 + zero column` at index 332), B08, and B20 identically across `Y`, `X`, `row_ids`, and tile totals.
- **Test count:** 16/16 passing (`-W error`, 0.948s).
- **Main blocker:** 4 samples lack raw inputs locally (B06, B12, B23 both; B24 transcripts), and only 3 of 20 locally available samples (B08, B19, B20) received full raw v2 rebuilds; all 24 cached v1 outputs were audited (56,707 tiles, 19 donors, 24/24 replay-identical).
- **Next action:** User decides between adopting candidate protocol v2 (retaining B19 with flagged zero-retained `VPREB3`) vs excluding B19 (drops 2,042 tiles, keeps 19 donors). If protocol v2 is adopted, run full raw v2 rebuilds for the remaining 21 samples (including fetching the 4 VM-only raw inputs).
