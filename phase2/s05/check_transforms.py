"""Check that the six private transforms still refer to the images used to fit them."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path("local/phase2/s05")
DATA = ROOT / "coord_probe"


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def manifest():
    with (ROOT / "tma5_release_map.csv").open() as f:
        rows = [r for r in csv.DictReader(f) if r["image"] and r["diagnosis"] in ("IPF","Control")]
    estimates = json.loads((DATA / "candidate_translations.json").read_text())
    checks = json.loads((DATA / "whole_check.json").read_text())
    if len(rows) != 6 or len({r["donor"] for r in rows}) != 6:
        raise ValueError("Cohort mismatch")
    entries = []
    for i,(row, fit, whole) in enumerate(zip(rows,estimates,checks,strict=True)):
        if row["accession"] != fit["accession"]:
            raise ValueError("Changed image order")
        if max(abs(x) for x in whole["residual_um"]) > 4 or any(
                w["max_axis_error_um"] > 4 for w in fit["bands"]):
            raise ValueError("Review inconsistent translation")
        entries.append(dict(code=f"extra{i}", image=row["image"], accession=row["accession"],
                            origin_um=fit["origin_um"], pixel_um=0.2125,
                            files={ext:digest(DATA/f"{i}.{ext}") for ext in
                                   ("tif.gz","npy","bands.npz","nuclear.npz","peaks.json")}))
    return dict(status="candidate_only", entries=entries,
                overlay_key_sha256=digest(ROOT/"tma5_review/overlay_key.json"),
                pngs={p.name:digest(p) for p in sorted((ROOT/"tma5_review/overlays").glob("*.png"))})


if __name__ == "__main__":
    file = DATA/"provenance.json"
    current = manifest()
    if "--initialize" in sys.argv:
        with file.open("x") as output:
            json.dump(current,output,indent=2)
    if json.loads(file.read_text()) != current or len(current["pngs"]) != 72:
        raise ValueError("Changed review package")
    print("Verified six candidate records and 72 review images")
