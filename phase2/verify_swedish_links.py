"""Verify Swedish file links without opening matrices or exposing sample IDs.

Run from the repository root with Python 3.10 or later.
Use --cache-dir to read previously downloaded directory tails and metadata.
"""
import argparse
import csv
import io
import json
from pathlib import Path, PurePosixPath
from urllib.request import Request, urlopen
from zipfile import ZipFile

BASE = "https://www.ebi.ac.uk/biostudies/files/S-BSST1410/"
META = "hs_visium_metadata.tsv"
IMAGES = "hs_he_fullrers_images.zip"
SPATIAL = "hs_visium_spaceranger_output.zip"
TAIL = 131072


def fetch(name, cache):
    if cache:
        return (cache / ("sweden.tsv" if name == META else name + ".tail")).read_bytes()
    headers = {} if name == META else {"Range": f"bytes=-{TAIL}"}
    with urlopen(Request(BASE + name, headers=headers), timeout=60) as response:
        if name != META and response.status != 206:
            raise ValueError("Server did not support range requests")
        data = response.read(TAIL + 1)
        if len(data) > TAIL:
            raise ValueError("Response exceeded byte limit")
        return data


def check(cache=None):
    rows = list(csv.DictReader(io.StringIO(fetch(META, cache).decode("utf-8-sig"), newline=None),
                               delimiter="\t"))
    ids = sorted(row["sample_id"] for row in rows)
    if len(set(ids)) != 25 or len(ids) != 25 or not all(ids):
        raise ValueError("Expected 25 unique sample keys")
    with ZipFile(io.BytesIO(fetch(IMAGES, cache))) as archive:
        images = [PurePosixPath(p).stem for p in archive.namelist() if p.endswith(".jpg") and not p.startswith("__MACOSX/")]
        if sorted(images) != ids:
            raise ValueError("Image links differ from metadata")
    with ZipFile(io.BytesIO(fetch(SPATIAL, cache))) as archive:
        names = archive.namelist()
        for suffix in ("spatial/tissue_positions_list.csv", "spatial/scalefactors_json.json",
                       "spatial/tissue_hires_image.png", "filtered_feature_bc_matrix.h5"):
            if sorted(p.split("/")[0] for p in names if p.endswith("/" + suffix)) != ids:
                raise ValueError(f"File links differ for {suffix}")
    result = {}
    for group in ("IPF", "control"):
        subset = [row for row in rows if row["condition"] == group]
        result[group] = dict(sections=len(subset),
                             blocks=len({r["tissue_alias"] for r in subset}),
                             donors=len({r["subject_alias"] for r in subset}))
    if len({r["subject_alias"] for r in rows}) != 8 or sum(
            g["sections"] for g in result.values()) != 25:
        raise ValueError("Check donor and condition records")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path)
    print(json.dumps(check(parser.parse_args().cache_dir), indent=2))


