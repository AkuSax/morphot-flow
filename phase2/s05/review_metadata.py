"""Review Carbon's cached metadata. No matrix or transcript file access."""
import csv
import gzip
import json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

LOCAL = Path(__file__).resolve().parents[2] / "local/phase2"
CACHE = LOCAL / "s05/cache"
BASE = LOCAL / "reconstruction-s01"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def symbols(path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    rows = list(csv.reader(raw.decode().splitlines(), delimiter="\t"))
    if rows[0][0] == "Ensembl_GeneID":
        rows.pop(0)
    if not rows or any(r[0].startswith("ENSMUSG") for r in rows):
        raise ValueError("Empty or mouse gene list")
    if not any(r[0].startswith("ENSG") for r in rows):
        raise ValueError("Missing human Ensembl IDs")
    return {r[1] for r in rows}


def check_links():
    records = read(BASE / "samples_parsed.json")
    table = read(BASE / "supp_tables.json")["Supplementary Table 1"]
    known = read(BASE / "documented_gsm_to_donor_lungmap.json")
    inferred = read(BASE / "inferred_sample_to_donor.json")
    used = Counter(known.values())

    def norm(x):
        if x is None or str(x).strip() in ("", "NA", "None"):
            return "none"
        return str(x).strip().lower().replace("_", "-").removesuffix(".0")

    def capacity(label):
        if label == "Paired_Less_and_More_Affected_with_Duplicate_More":
            return 3
        if label in {"Unaffected", "Less_Affected", "More_Affected"}:
            return 1
        if label.startswith(("Duplicate_", "Paired_")):
            return 2
        raise ValueError("Unknown sampling scheme")

    donors = {r[0]: r for r in table[2:] if r and r[0]}
    slots = Counter({k: capacity(v[1]) for k, v in donors.items()})
    matches = Counter()
    for sample in records:
        key = sample["gsm"]
        if key in known:
            continue
        ch = sample["ch"]
        vals = [norm(ch.get(k)) for k in
                ("clinical diagnosis", "gender", "age", "ethnicity", "tobacco")]
        vals[1] = {"female": "f", "male": "m"}.get(vals[1], vals[1])
        vals[4] = {"yes": "y", "no": "n", "unknown": "none"}.get(vals[4], vals[4])
        hits = [k for k, r in donors.items() if used[k] < slots[k]
                and norm(ch["tma"]) in [norm(v) for v in str(r[8]).split("&")]
                and vals == [norm(r[i]) for i in (7, 3, 4, 5, 6)]]
        if hits != [inferred[key]]:
            raise ValueError("Unresolved metadata match")
        matches[hits[0]] += 1
    if used + matches != slots:
        raise ValueError("Donor counts differ")
    return sum(matches.values())


def audit():
    panel = set(read(BASE / "panel_T8_sorted.json"))
    shared = panel & symbols(LOCAL / "reference-s01/GSE136831_AllCells.GeneIDs.txt.gz")
    if (len(panel), len(shared)) != (343, 336):
        raise ValueError("Panel changed")
    rutgers = [symbols(CACHE / f"rutgers_gse248082/list{i:02}.tsv.gz")
               for i in range(1, 18)]
    print("Rutgers (343 overlap, 336 overlap):", Counter(
        (len(panel & genes), len(shared & genes)) for genes in rutgers))
    print("Common Rutgers genes on primary panel:", len(shared.intersection(*rutgers)))
    for name in ("GSE128033_genes.tsv", "GSM3891621_NML1_All_genes.tsv.gz",
                 "GSM3891627_IPF1_All_genes.tsv.gz"):
        genes = symbols(CACHE / "alt_atlases" / name)
        print("Atlas coverage:", len(panel & genes), len(shared & genes), sorted(shared - genes))
    print("Consistent inferred links:", check_links())
    with ZipFile(CACHE / "sweden_sbsst1410/hs_image_alignment_jsons.zip") as z:
        items = [p for p in z.namelist() if p.endswith(".json") and not p.startswith("__MACOSX/")]
        keys = {Path(x).stem for x in items}
        with (LOCAL / "donor-review/sweden.tsv").open(encoding="utf-8-sig") as f:
            expected = {r["sample_id"] for r in csv.DictReader(f, delimiter="\t")}
        if len(items) != 25 or keys != expected:
            raise ValueError("Swedish alignment links differ")
        docs = [json.loads(z.read(p)) for p in items]
        print("Swedish alignment records:", len(docs))
        print("Records with width and height:", sum(bool(d.get("width") and d.get("height")) for d in docs))
        print("Tissue flags:", sum(bool(s.get("tissue")) for d in docs for s in d["oligo"]))


if __name__ == "__main__":
    audit()



