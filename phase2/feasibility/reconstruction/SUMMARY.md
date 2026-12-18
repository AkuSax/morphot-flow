# reconstruction-s01 summary

**Status:** complete. This covers feasibility only; no data has been reconstructed yet.

**Headline:** GSE250346 can be reconstructed into a benchmark we control.
- **Files.** Every sample has its own public transcripts file (45/45). 42 have a registered H&E image at 0.2125 µm/px, on the same section as the Xenium run [measured].
- **Panel.** The 343 gene names are published as a set, with no stable order. The 2025 files carry corrected gene labels [documented].
- **Donors.** LungMAP documents sample→donor links for 24 samples (19 donors). The other 21 links are inferred, giving 35 donors [measured/inferred].
- **Registration.** The warp is a thin-plate spline without published landmarks [documented]. TMA5 images need unpublished per-sample origins [inferred].

**Tests:** 16 synthetic unittest cases, 0 failures, including a `phase2.data.make_batch` round trip.

**Main blocker:** downloads over 25 MB need approval. The smallest test sample needs 0.18 GB, the documented subset 18.6 GB.

**Recommendation:** GSE250346 as primary if the single-sample test passes, CAMEO-Lung as fallback. Start with the documented 24-sample subset, which supports only 3 distinct balanced training draws.

**Next action:** the coordinator approves the 0.18 GB download, then the worker runs the single-sample reconstruction test in scratch.
