# Phase 2 s08 | DAPI confirmation

Read [the protocol](PROTOCOL.md) and [the report](REPORT_S08.md). Commit 9c197ee fixed the comparison before the new measurements. The analysis uses the [LungMAP viewer](https://www.lungmap.net/dataset/?experiment_id=LMEX0000004411) for [GSE250346](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE250346). It requires the existing local B1 inventory, GEO H&E files, s06 vote arrays and the s07 pilot projection. It reads no expression table.

Run these commands from the repository root. Use one image process at a time.

```powershell
.\run.ps1 python -m phase2.s08.fetch
.\run.ps1 python -m phase2.s08.compare
.\run.ps1 python -m phase2.s08.pilot
.\run.ps1 python -m phase2.s08.report
.\run.ps1 python -m unittest phase2.s08.test_s08
```

The fetch command selects each configuration from the public image name. It checks both image names. It checks the OME DAPI channel, pixel size, native dimensions and pyramid dimensions. It requests the TIFF header, the tail and the fourfold level by byte range. It rewrites TIFF pointers in the local copy. It keeps the original compressed tiles. It records the config, byte ranges, ETag, timestamps, hashes and errors. It retries unsuccessful downloads. B21 has a separate alias check. Never add B21 to the prespecified comparison.

The compare command verifies H&E and DAPI hashes. It reads the original H&E in bands. It applies the s07 stain filter and averages 4 × 4 pixels. It uses the fourfold level directly for DAPI. It applies the same bandpass filter to both images. It reads only vote arrays from each s06 technical archive. A positive horizontal displacement places the H&E feature to the right of DAPI. Positive vertical displacement places it below DAPI. The displaced search adds five bins to the H&E search origin. Its expected change is −4.25 µm on the horizontal axis.

The commands reuse successful downloads and existing window arrays in ignored local/phase2/s08. For a clean replication use a fresh local s08 directory. Keep private configuration links, mappings, images and per-window results local. Compare hashes with [the receipt](receipt.json) before combining runs. The timestamps will change. The public links may expire.

[The sample table](samples.csv) gives counts, fractions, peak correlations and displacement statistics. Distances use µm. The wrong columns describe mismatched windows. Error means the length of the difference between two estimated displacement vectors. Injection means the length of the residual after the known search shift. The direction count omits zero vectors. A blank difference means one group has no windows. [The group results](results.json) separate pooled window counts from donor averages. Only the primary all-window contrast tests the main hypothesis. The exploratory section shows missing-data bounds, leave-one-donor results and the effect of sparse groups. [The pilot check](pilot.json) compares the same B08 windows at both resolutions.
