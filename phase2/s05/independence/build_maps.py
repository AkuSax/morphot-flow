"""Build deidentified donor-eligibility maps from cached public metadata only.

Reads cached GEO family/SOFT headers and sample characteristics. Reads no
expression matrices, only sample and donor metadata from supplementary tables and no network. Writes:

- local/phase2/s05/independence/eligibility_local.json: accession-level rows for
  local scratch only (never commit; contains GEO sample accessions and titles).
- phase2/s05/independence/eligibility_summary.json: pseudonymised counts only.

Run from the repository root:
    python -B -W error phase2/s05/independence/build_maps.py
"""
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
GEO = REPO / "local/phase2/s05/cache/geo"
REF = REPO / "local/phase2/reference-s01"
SCRATCH = REPO / "local/phase2/s05/independence"
OUT = Path(__file__).resolve().parent


def read_text(path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return raw.decode("utf8", errors="replace")


def parse_soft(path):
    """Return a list of {'gsm': str, 'title': str, 'fields': {key: [values]}}."""
    samples = []
    for block in read_text(path).split("^SAMPLE = ")[1:]:
        lines = block.splitlines()
        rec = {"gsm": lines[0].strip(), "title": "", "fields": defaultdict(list)}
        for line in lines[1:]:
            if not line.startswith("!Sample_") or " = " not in line:
                continue
            key, value = line[1:].split(" = ", 1)
            if key == "Sample_title":
                rec["title"] = value
            elif key == "Sample_characteristics_ch1":
                if ": " in value:
                    k, v = value.split(": ", 1)
                    rec["fields"][k.strip()].append(v.strip())
                else:
                    rec["fields"]["_raw"].append(value.strip())
            else:
                rec["fields"][key].append(value.strip())
        samples.append(rec)
    return samples


def pseudo(series, group, index):
    return f"{series}-{group}-{index:02d}"


def assign(series, rows, group_of, eligible_of, reason_of, donor_of):
    """Attach group, eligibility, reason and pseudonym to each row."""
    counters = Counter()
    for row in sorted(rows, key=lambda r: r["gsm"]):
        group = group_of(row)
        counters[group] += 1
        row["group"] = group
        row["eligible"] = eligible_of(row)
        row["reason"] = reason_of(row)
        row["donor_key"] = donor_of(row)
        row["pseudonym"] = pseudo(series, group, counters[group])
    return rows


def summarize(series, rows):
    groups = Counter(r["group"] for r in rows)
    reasons = Counter((r["eligible"], r["reason"]) for r in rows)
    summary = {
        "series": series,
        "samples": len(rows),
        "groups": dict(sorted(groups.items())),
        "eligible_samples": sum(1 for r in rows if r["eligible"]),
        "rules": sorted({f"{'eligible' if e else 'excluded'}: {reason}" for (e, reason) in reasons}),
        "pseudonyms": sorted({r["pseudonym"] for r in rows if r["eligible"]}),
    }
    return summary


def gse136831():
    rows = []
    for s in parse_soft(REF / "gse_gsm.txt"):
        rows.append({"gsm": s["gsm"], "title": s["title"], "raw": s["fields"]})
    for r in rows:
        r["diag"] = r["raw"].get("disease", [""])[0]
    assign(
        "GSE136831", rows,
        group_of=lambda r: r["diag"],
        eligible_of=lambda r: r["diag"] in {"IPF", "Control"},
        reason_of=lambda r: "COPD excluded by protocol" if r["diag"] == "COPD"
        else "diagnosis eligible; source independence unresolved",
        donor_of=lambda r: r["gsm"],  # 78 GEO samples = 32 IPF + 28 control + 18 COPD donors
    )
    return rows


def gse128033():
    rows = [{"gsm": s["gsm"], "title": s["title"], "raw": s["fields"]}
            for s in parse_soft(GEO / "GSE128033_family.soft.gz")]
    for r in rows:
        r["source"] = r["raw"].get("Sample_source_name_ch1", [""])[0]
        r["subject"] = r["raw"].get("subject status", [""])[0]
        r["portion"] = r["raw"].get("lung section/portion", [""])[0]
        r["is_lavage"] = "lavage" in r["source"].lower()
        r["is_ipf"] = "idiopathic" in r["subject"].lower()
        portion = r["portion"].lower()
        r["lobe"] = ("mixed" if "mix" in portion else
                     "upper" if "upper" in portion else
                     "lower" if "lower" in portion else "other")
    def group(r):
        if r["is_lavage"]:
            return "BAL"
        return ("IPF_lung" if r["is_ipf"] else "control_lung")
    # The article identifies paired lobes via row spans in the first column.
    import xml.etree.ElementTree as ET
    table = ET.parse(SCRATCH / "morse_table.xml")
    lookup = {}
    remaining = 0
    n = 0
    for tr in table.findall(".//tbody/tr"):
        fields = list(tr)
        if remaining == 0:
            n += 1
            remaining = int(fields.pop(0).get("rowspan", 1))
        lib = "".join(fields[0].itertext()).strip()
        if not re.fullmatch(r"SC[0-9]+", lib) or lib in lookup:
            raise ValueError("Unexpected Table 1 library")
        lookup[lib] = f"Morse-{n:02d}"
        remaining -= 1
    for r in rows:
        lib = re.match(r"SC[0-9]+", r["title"])[0]
        r["table_key"] = lookup.get(lib)
    assign(
        "GSE128033", rows, group_of=group,
        eligible_of=lambda r: r["table_key"] is not None and not r["is_lavage"],
        reason_of=lambda r: "Table 1 main study" if r["table_key"] else "outside Table 1",
        donor_of=lambda r: r["table_key"],
    )
    linked = [r for r in rows if r["eligible"]]
    if remaining or n != 6 or len(linked) != len(lookup) or len(linked) != 10:
        raise ValueError("Incomplete Table 1 match")
    by_donor = defaultdict(list)
    for r in linked:
        by_donor[r["donor_key"]].append(r)
    if len(by_donor) != 6 or any(len({r["group"] for r in records}) != 1 for records in by_donor.values()):
        raise ValueError("Unexpected Morse grouping")
    return rows


def gse132771():
    rows = [{"gsm": s["gsm"], "title": s["title"], "raw": s["fields"]}
            for s in parse_soft(GEO / "GSE132771_family.soft.gz")]
    for r in rows:
        r["organism"] = r["raw"].get("Sample_organism", [""])[0]
        r["organism_ch"] = r["raw"].get("Sample_organism_ch1", [""])[0]
    human = [r for r in rows if r["organism_ch"] == "Homo sapiens"]
    rows = human
    for r in rows:
        r["dx"] = r["raw"].get("disease diagnosis", [""])[0]
        r["sort"] = r["raw"].get("sorted cell type", [""])[0]
        r["individual"] = r["raw"].get("individual identifier", [""])[0]
    def group(r):
        base = {"Normal": "control", "Idiopathic pulmonary fibrosis (IPF)": "IPF"}.get(r["dx"], "other")
        return f"{base}_{'all' if r['sort'] == 'All cells' else 'lineage_neg'}"
    assign(
        "GSE132771", rows,
        group_of=group,
        eligible_of=lambda r: group(r) in {"control_all", "IPF_all"},
        reason_of=lambda r: ("all-cell fraction, normal or IPF" if group(r) in {"control_all", "IPF_all"}
                             else ("lineage-negative fraction excluded" if r["sort"] == "Lineage-"
                                   else "scleroderma excluded")),
        donor_of=lambda r: r["individual"],
    )
    return rows


def gse122960():
    rows = [{"gsm": s["gsm"], "title": s["title"], "raw": s["fields"]}
            for s in parse_soft(GEO / "GSE122960_family.soft.gz")]
    for r in rows:
        r["dx"] = r["raw"].get("disease condition", [""])[0]
    def group(r):
        t = r["title"]
        if t.startswith("Donor"):
            return "control_donor"
        if t.startswith("IPF_"):
            return "IPF_explant"
        if t.startswith("Cryobiopsy"):
            return "IPF_cryobiopsy"
        return "other_ILD"
    assign(
        "GSE122960", rows,
        group_of=group,
        eligible_of=lambda r: group(r) in {"control_donor", "IPF_explant"},
        reason_of=lambda r: {
            "control_donor": "transplant-donor control",
            "IPF_explant": "IPF explant",
            "IPF_cryobiopsy": "bronchoscopic cryobiopsy; different tissue type excluded",
            "other_ILD": "non-IPF ILD excluded",
        }[group(r)],
        donor_of=lambda r: r["title"],
    )
    return rows


def gse250346():
    rows = [{"gsm": s["gsm"], "title": s["title"], "raw": s["fields"]}
            for s in parse_soft(GEO / "GSE250346_family.soft.gz")]
    import sys
    sys.path.insert(0, str(REPO))
    try:
        from phase2.s05.release_map import parse
    finally:
        sys.path.pop(0)
    verified = {r["accession"]: r["donor"] for r in parse()}
    for r in rows:
        r["dx"] = r["raw"].get("clinical diagnosis", [""])[0]
        r["tma"] = r["raw"].get("tma", [""])[0]
        r["donor_prefix"] = verified[r["gsm"]]
    def group(r):
        return {"IPF": "IPF", "Control": "control"}.get(r["dx"], "other_ILD")
    assign(
        "GSE250346", rows,
        group_of=group,
        eligible_of=lambda r: group(r) in {"IPF", "control"},
        reason_of=lambda r: ("diagnosis IPF or control" if group(r) != "other_ILD"
                             else f"non-IPF ILD excluded ({r['dx']})"),
        donor_of=lambda r: r["donor_prefix"],
    )
    return rows


def gse135893_sources():
    import csv
    import io
    text = gzip.decompress((REF / "GSE135893_IPF_metadata.csv.gz").read_bytes()).decode("utf8")
    reader = csv.DictReader(io.StringIO(text))
    src = Counter()
    donors = defaultdict(set)
    for row in reader:
        src[(row["Diagnosis"], row["Sample_Source"])] += 1
        donors[row["Sample_Source"]].add(row["Sample_Name"])
    return {"cells_by_diagnosis_source": {f"{d}|{s}": n for (d, s), n in sorted(src.items())},
            "sample_names_by_source": {s: len(v) for s, v in sorted(donors.items())}}


def main():
    SCRATCH.mkdir(parents=True, exist_ok=True)
    series_rows = {
        "GSE136831": gse136831(),
        "GSE128033": gse128033(),
        "GSE132771": gse132771(),
        "GSE122960": gse122960(),
        "GSE250346": gse250346(),
    }
    local = {k: [{"gsm": r["gsm"], "title": r["title"], "group": r["group"], "eligible": r["eligible"],
                  "reason": r["reason"], "donor_key": r["donor_key"], "pseudonym": r["pseudonym"]}
                 for r in v] for k, v in series_rows.items()}
    (SCRATCH / "eligibility_local.json").write_text(json.dumps(local, indent=1), encoding="utf8")
    summary = {k: summarize(k, v) for k, v in series_rows.items()}
    for k, v in summary.items():
        # Distinct donor-key counts show repeats (e.g. multiple samples per donor).
        v["distinct_donor_keys_eligible"] = len({r["donor_key"] for r in series_rows[k] if r["eligible"]})
        by_group = defaultdict(set)
        for r in series_rows[k]:
            if r["eligible"]:
                by_group[r["group"]].add(r["donor_key"])
        v["distinct_donor_keys_by_group"] = {g: len(keys) for g, keys in sorted(by_group.items())}
    lobes = Counter((r["group"], r["lobe"]) for r in series_rows["GSE128033"] if r["eligible"])
    summary["GSE128033"]["lobe_counts_eligible"] = {f"{g}|{l}": n for (g, l), n in sorted(lobes.items())}
    summary["GSE135893_sources_context"] = gse135893_sources()
    # Pseudonyms only: strip titles, GSM ids and donor keys from the committed summary.
    summary = json.loads(json.dumps(summary))
    for k in list(summary):
        if isinstance(summary[k], dict) and "pseudonyms" in summary[k]:
            summary[k]["pseudonyms"] = summary[k]["pseudonyms"]
    (OUT / "eligibility_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf8")
    for k, v in summary.items():
        if isinstance(v, dict) and "samples" in v:
            print(k, v["samples"], v["groups"], "eligible", v["eligible_samples"], "donor keys", v["distinct_donor_keys_eligible"])


if __name__ == "__main__":
    main()
