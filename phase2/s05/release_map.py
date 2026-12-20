"""Resolve GEO release names against the published donor and pathology tables."""
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCAL = ROOT / "local/phase2"
CACHE = LOCAL / "s05/cache"
BASE = LOCAL / "reconstruction-s01"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def donor(name):
    match = re.fullmatch(r"((?:VU|T)(HD|ILD)[0-9]+)([A-Z0-9]*)", name)
    require(match is not None, "Invalid sample name")
    root, status, suffix = match.groups()
    pattern = r"[AB]?" if status == "HD" else r"(?:MA|LA)[12]?"
    require(re.fullmatch(pattern, suffix), "Unexpected region or replicate")
    return root


def parse():
    soft = gzip.decompress((CACHE / "geo/GSE250346_family.soft.gz").read_bytes()).decode()
    tables = read(BASE / "supp_tables.json")
    patients = {r[0]: r for r in tables["Supplementary Table 1"][2:] if r and r[0]}
    pathology = [r[0] for r in tables["Supplementary Table 6"][2:] if r and r[0]]
    previous = read(BASE / "inferred_sample_to_donor.json")
    direct = read(BASE / "documented_gsm_to_donor_lungmap.json")
    records = read(BASE / "samples_parsed.json")
    heads = read(CACHE / "gse250346_headers/tma5_private_names.json")
    sample_heads = {records[h["ord"]-1]["gsm"]: h for h in heads}
    rows = []
    for block in soft.split("^SAMPLE = ")[1:]:
        gsm = block.split()[0]
        title = re.search(r"!Sample_title = (.+)", block)[1]
        tma, title_run = re.search(r"TMA([1-5])-Run([12])", title).groups()
        char_run = re.search(r"!Sample_characteristics_ch1 = run: ([12])", block)[1]
        require(f"!Sample_characteristics_ch1 = tma: {tma}\n" in block, "TMA conflict")
        files = [line.split("/")[-1] for line in block.splitlines()
                 if line.startswith("!Sample_supplementary_file")]
        tx, = [x for x in files if x.endswith("_transcripts.csv.gz")]
        require(tx.startswith(gsm + "_"), "Incorrect file accession")
        name, = [key for key in pathology if f"_{key}_" in tx]
        root = donor(name)
        require(root == re.match(r"(?:VU|T)(?:HD|ILD)[0-9]+", title)[0], "Title conflict")
        require(root == previous[gsm] and direct.get(gsm, root) == root, "Link conflict")
        require(tma in re.findall(r"[1-5]", str(patients[root][8])), "Donor array conflict")
        images = [x for x in files if x.endswith("_registered_HE.tif.gz")]
        require(len(images) <= 1 and all(x.startswith(gsm + "_") for x in images), "Image conflict")
        head = sample_heads.get(gsm)
        if tma == "5":
            require(head and head["sample_col"] == name, "TMA5 header conflict")
        dates = set(re.findall(r"__(20[0-9]{6})__", tx))
        rows.append(dict(accession=gsm, sample=name, donor=root, diagnosis=patients[root][7],
                         array=tma, title_run=title_run, metadata_run=char_run,
                         filename_date="".join(sorted(dates)), image=next(iter(images), ""),
                         legacy_name=head["old_sample_col"] if head else "",
                         source="LungMAP" if gsm in direct else "GEO naming rule"))
    require(len(rows) == len({r["accession"] for r in rows}) == 45, "Record change")
    require(Counter(r["sample"] for r in rows) == Counter(pathology), "Pathology mismatch")
    require({r["donor"] for r in rows} == set(patients), "Donor mismatch")
    return rows


if __name__ == "__main__":
    rows = parse()
    extra = [r for r in rows if r["array"] == "5"]
    target = LOCAL / "s05/tma5_release_map.csv"
    with target.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(extra)
    print("Samples, donors:", len(rows), len({r["donor"] for r in rows}))
    print("TMA5 records, changed names:", len(extra), sum(r["legacy_name"] != r["sample"] for r in extra))
    print("Run conflicts:", sum(r["title_run"] != r["metadata_run"] for r in rows))
    print("TMA5 image candidates:", Counter(r["diagnosis"] for r in extra if r["image"]))
