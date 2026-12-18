# panel-s02 summary

**Status:** `partial` (20/24 locally available samples independently reconstructed from raw inputs and verified exact; 4 Other-ILD samples lack local raw inputs).

**Headline:** Candidate protocol v2 passed serial raw-to-artifact reconstruction and bit-for-bit verification against `v1` (`local/phase2/b1-s01/vm/run1/`) on **20/24** samples (`15/15` primary IPF+Control + `5/9` Other ILD; `0` failures, `0` unexpected targets, `0` missing targets). `19` passing samples match `v1` identically across ordered genes (locked SHA-256 `ae3a7df6...`), row IDs, tile coordinates, image features `X`, counts `Y`, per-tile totals, conservation, and registration peaks; `B19` matches `v1 + zero VPREB3 column` identically (`82` raw `VPREB3` records, `0` at `QV >= 20`). Four Other-ILD samples (`B06`, `B12`, `B23`, `B24`) remain explicitly unresolved due to absent local raw files (no downloads performed).

**Tests:** 11/11 deterministic unit tests passing with `-W error` (`test_panel_s02.py`).

**Main blocker:** Local raw files unavailable for `B06`, `B12`, `B23` (both files) and `B24` (transcripts); user decision pending on adopting protocol v2 vs excluding `B19`.

**Next action:** User decides protocol v2 vs `B19` exclusion; if all-24 raw v2 verification is required, fetch the 7 missing public files for `B06`, `B12`, `B23`, `B24` and run `verify_panel_s02.py`.
