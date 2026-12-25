#!/bin/bash
# The kidney H&E in the bucket is an unfinished download (0060390.tiff.part). Fetch the published zip again; transcripts are complete in raw/src.
set -ex
apt-get install -y -qq aria2 > /dev/null || true
mkdir -p /ssd/kid && cd /ssd/kid
aria2c -q -c -x 8 -s 8 -k 4M --file-allocation=none --max-tries=20 --retry-wait=5 -o he.zip https://zenodo.org/api/records/15789780/files/Xenium_HE.staining.zip/content
python3 - <<'P'
import zipfile, shutil, tifffile, numpy as np
z = zipfile.ZipFile("/ssd/kid/he.zip"); n = [a for a in z.namelist() if a.endswith("0060390.tiff") and "__MACOSX" not in a]; assert len(n) == 1, n
with z.open(n[0]) as a, open("/ssd/kid/he.tiff", "wb") as b: shutil.copyfileobj(a, b, 16 << 20)          # zipfile checks the CRC
a = tifffile.imread("/ssd/kid/he.tiff", series=0, level=0); a = np.moveaxis(a, 0, -1) if a.shape[0] in (3, 4) else a; print(a.shape)
tifffile.imwrite("/ssd/raw/new/img/6711ae4f8e_0060390.tif", a[..., :3], tile=(512, 512), photometric="rgb", compression="deflate", bigtiff=True, maxworkers=6)
P
rm -f he.tiff he.zip; touch /ssd/KIDNEY
