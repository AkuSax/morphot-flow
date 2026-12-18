# reconstruction-s02 summary

**Status:** partial. All automated pass criteria pass. The manual landmark cross-check was not run as written, because it needs a person.

**Headline:** The preregistered single-sample test, run on the smallest documented control core, passed [measured]:
- **Panel:** 343/343 names equal Table 8.
- **Coverage:** 100.00% inside the H&E extent.
- **Registration:** peak at (0, 0) µm on a ±40 µm, 2 µm grid, with r = 0.567 against a median of 0.179.
- **Counts:** conserved exactly (919,778 + 598,230 = 1,518,008).
- **Batch:** `make_batch` succeeded.
- **Reproducibility:** two runs gave identical Y and row_id hashes.

Each run took about 80 s with a 0.73 GB peak. Only 341 of 2,640 tiles are ≥ 50% tissue. 26% of the image is warp padding, which had to be excluded from the haematoxylin map.

**Tests:** 26 synthetic tests, 0 failures.

**Main blocker:** the 18.6 GB documented-subset download needs approval. The manual landmarks are pending.

**Recommendation:** keep GSE250346 as primary and CAMEO-Lung as fallback. Expect far fewer patches than estimated in s01.

**Next action:** a person places ≥ 10 landmarks, or the coordinator waives them. Then approve the 24-sample download.
