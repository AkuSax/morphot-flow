"""Read public file metadata (names and byte sizes) for the HEST-1k dataset folders.

No data files are downloaded. The repository is gated for downloads, so this script
only reads the public tree listing endpoint. Writes results/data/hest_file_sizes.csv.
Usage (repository root): python -B -m streams.data.hf_listing
"""
import csv
import json
import re
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "data" / "hest_file_sizes.csv"
BASE = "https://huggingface.co/api/datasets/MahmoodLab/hest/tree/main/{}?expand=true&recursive=false"
FOLDERS = ["st", "patches", "cellvit_seg", "metadata"]


def pages(folder):
    url = BASE.format(folder)
    while url:
        req = urllib.request.Request(url, headers={"User-Agent": "morphot-feasibility-cohort/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            items = json.loads(r.read().decode("utf-8"))
            link = r.headers.get("Link", "")
        for item in items:
            yield item
        m = re.search(r'<([^>]+)>;\s*rel="next"', link)
        url = m.group(1) if m else None


def main():
    rows = []
    for folder in FOLDERS:
        for item in pages(folder):
            if item.get("type") != "file":
                continue
            rows.append({"folder": folder, "path": item["path"], "bytes": item.get("size", 0),
                         "lfs": int("lfs" in item)})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["folder", "path", "bytes", "lfs"])
        w.writeheader()
        w.writerows(rows)
    tmp.replace(OUT)
    totals = {}
    for r in rows:
        totals[r["folder"]] = totals.get(r["folder"], 0) + r["bytes"]
    print("wrote", OUT, len(rows), "files", {k: round(v / 1e9, 2) for k, v in totals.items()}, "GB")


if __name__ == "__main__":
    main()
