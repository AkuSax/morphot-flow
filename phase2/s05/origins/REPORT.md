# s05 TMA5 crop origins: status

**Historical header-only check.** The subsequent [image matching review](../DATA_RESOLUTION.md) supersedes this result. No registered crop origin was resolved for the six eligible TMA5 samples. Public metadata gives no transform from each H&E crop to the Xenium frame, and the cached heads cannot support geometric matching.

Samples are labelled E1–E6 here. The sample-to-label key stays in local/phase2/s05/origins/probe_summary.json.

## Checks run

1. **Eligibility.** Six samples have registered H&E and new IPF or control diagnoses: four IPF, two controls. This matches [TMA5.md](../TMA5.md).
2. **Registered crop headers.** I parsed the first TIFF directory of each cached 64 KiB head. The six complete TIFF files use big-endian encoding. Widths are 17,600–21,200 px and heights are 13,012–22,400 px. The heads carry no MPP tag. At the stated 0.2125 µm/px the crops span about 2.8–4.8 mm. The field may include margins around the 3 mm core.
3. **H&E annotation archive head.** The 256 KiB head holds 15 GeoJSON members, 14 of them complete. Each holds one feature, with 50,944 polygon vertices spanning x 356–18,184 and y 0–19,402 in a pixel-like frame. The prefix alone did not cover all cores. The coordinator checked all 712 GeoJSON entries. Parent folder names match all 17 TMA5 sample keys, including the six candidates. I used geometry only. I did not use region label values as inputs or outcomes.
4. **Coordinate heads.** The cached Xenium heads cover 508-row windows of 40–360 µm in x and y. These windows are too small to locate a crop within its core.
5. **Raw TMA5 archive head.** The 512 KiB head lists 8 members. None is a cell table or cell boundary file in the head. I read names only. I did not open the clustering output.
6. **Previously documented sources.** The [Spatial_PF](../TMA5.md) scripts and the GEO manifest carry no per-core transform, landmark table, or alignment file.

## Follow-up

The coordinator subsequently matched complete registered crops to pooled nuclear coordinates. See the [image matching review](../DATA_RESOLUTION.md). No new deformation was fitted.

## Files

- [probe.py](probe.py) — bounded probe of cached heads
- [test_probe.py](test_probe.py) — 6 offline tests (synthetic bytes), all passing
- local/phase2/s05/origins/probe_summary.json — private per-sample summary

Commands: `python -B -W error phase2/s05/origins/probe.py` and `python -B -W error -m unittest phase2.s05.origins.test_probe`.
