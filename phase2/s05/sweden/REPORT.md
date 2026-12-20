# S-BSST1410 gene coverage and image alignment (s05)

Status: complete for all 25 records. Both checks pass for every record. No expression values, matrices, sample keys or donor identifiers appear in this report. Records are indexed 00–24.

## Method

- Code: `phase2/s05/sweden/resolve_sbsst1410.py` (run from the repository root with `local\stage2a\venv\Scripts\python.exe -B -W error phase2\s05\sweden\resolve_sbsst1410.py`; the venv has Python 3.12.15 and h5py 3.16.0, matching `requirements.txt`).
- Inputs: cached ZIP directory tails and cached JPEG headers from `local/phase2/donor-review`; the cached image-alignment JSON (oligo spot coordinates and transform only); and public EBI ZIP member byte ranges.
- Per record, the script fetched the tissue positions table, the scale factors, the hi-res PNG header, and the filtered H5 member. From the H5 it read only `matrix/features/id` and `matrix/features/name`. No matrix dataset was opened. The H5 bytes were held in memory and discarded.
- Each record's result was cached in `local/phase2/s05/sweden/records/` as it completed, so interrupted runs resumed without refetching. Retries cover transient network failures.
- Pre-declared thresholds: affine residual ≤ 2 px; scale-factor relative error ≤ 2%; hi-res scale relative error ≤ 2%; all 4,992 spots matched and tissue flags agreeing; zero spots outside the H&E JPEG bounds; 336/336 primary genes by symbol and by Ensembl ID.

## Gene coverage

- All 25 records share one feature list of 36,601 entries (identical hash).
- The 336 primary-panel genes that the atlas reference covers are present in every record, both by symbol and by Ensembl ID (336/336 each). No primary gene is missing.

## Image alignment

- Spot grid: 4,992 spots per record, all matched one-to-one to the Space Ranger positions table (124,800 spots in total).
- Tissue flags agree on all spots in all records.
- Affine fit from Space Ranger full-resolution pixel positions to alignment image coordinates: maximum residual 0.50–0.51 px in every record, consistent with integer pixel rounding.
- Fitted scale is 1.000 in every record; spot diameters agree with `spot_diameter_fullres` to within 1e-6.
- The alignment JSON's own transform reproduces its image coordinates to within 0.001 px.
- Hi-res PNG width agrees with the H&E JPEG width times `tissue_hires_scalef` to within 0.02%.
- No spot falls outside its H&E JPEG bounds.

## Results

| Check | Records passing | Range across records |
|---|---:|---|
| Gene symbol coverage (336 primary) | 25/25 | 336/336 |
| Gene ID coverage (336 primary) | 25/25 | 336/336 |
| Spot matching and tissue agreement | 25/25 | 4,992/4,992 |
| Affine residual | 25/25 | 0.50–0.51 px |
| Scale and diameter consistency | 25/25 | relative error ≤ 1e-6 |
| Hi-res scale consistency | 25/25 | relative error ≤ 0.02% |
| Spots outside H&E bounds | 25/25 | 0 |

## Caveats

- The alignment check compares the cached alignment JSON with the Space Ranger position tables. It establishes internal consistency, not tissue correspondence. Landmark overlays on the H&E images remain the recommended visual check before scoring, as the s05 report already states.
- Gene coverage is a feature-list check. It does not establish detection or expression.
- Each H5 member was downloaded whole (about 12 MB compressed each) because its deflate stream cannot be read at arbitrary offsets. Only the two gene datasets were read from each file.
- An earlier run mis-read the H5 layout (`features/` instead of `matrix/features/`) and was corrected. An early run also hit network timeouts and was resumed.

## Files

- Code: `phase2/s05/sweden/resolve_sbsst1410.py`
- Public summary (aggregates and per-record ordinal results, no sample keys): `phase2/s05/sweden/summary.json`
- Private, local only: `local/phase2/s05/sweden/private/ord_key.json` (ordinal to sample key), `local/phase2/s05/sweden/records/` (per-record results), `local/phase2/s05/sweden/run.log`

No commits were made.
