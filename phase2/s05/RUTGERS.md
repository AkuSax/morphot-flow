# Rutgers external validation review

Keep [GSE248082](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248082) outside training and model selection. The series design states 9 distinct IPF patients. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12140907/) reports 12 IPF lungs and 5 control lungs. The authors obtained tissues through NDRI and IIAM. These sources do not establish independence.

## Record duplication

GEO lists 12 IPF records and 5 controls. Two IPF pairs share byte-identical spot tables. I downloaded the four corresponding high-resolution PNG files and compared SHA-256 hashes after gzip decompression. Both pairs also share identical PNG bytes. Count at most 10 distinct IPF image layouts and 5 control layouts. Duplicate image files cannot establish donor identity or tell us which RNA measurement belongs to each image.

Ask the authors for a record-to-donor and tissue-block map. Ask which records supersede earlier releases. Do not choose a record based on prediction quality.

## Geometry and selection

All 17 arrays list 4,992 positions each. The estimated full-resolution spot diameter ranges from 16.0 to 183.9 pixels. Thirteen records contain CytAssist registration fields. The other four lack them. The median estimated full-resolution image area is 10.5 megapixels for IPF records and 79.7 for controls. These summaries include repeated records. Preparation and scale could bias a diagnosis comparison. Check physical resolution and restrict comparisons to compatible preparations.

Two controls have 265 and 64 positions outside the estimated image bounds. All 329 have an off-tissue flag. No marked tissue spot failed this check. This check uses the PNG dimensions and scale factors. It cannot establish alignment or original image quality.

Twelve lists cover 321 primary genes. Five cover all 336. Use only the 321 common genes in a separate comparison after qualification.

## Reproduction

Run from the repository root. The last command requests four public PNG files. No command reads counts.

    python -B -W error phase2/s05/rutgers_checks.py
    python -B -W error -m unittest phase2.s05.rutgers_check_test -v
    python -B -W error -m phase2.s05.rutgers_images
