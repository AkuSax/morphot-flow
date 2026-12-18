"""Look up public citation metadata for the source publications named in HEST metadata.

Writes results/data/citations.csv. Queries Europe PMC only; no data files are downloaded.
Usage (repository root): python -B -m streams.data.citations
"""
import csv
import json
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "data" / "citations.csv"
QUERIES = [
    ("bowel_ileum_MEND33_36", "EXT_ID:34845373 AND SRC:MED"),
    ("bowel_degraded_MEND91_96_brain_MEND63_68", "DOI:10.1038/s41467-023-36071-5"),
    ("kidney_organoid_PFA_MEND48_49_54", "EXT_ID:36776149 AND SRC:MED"),
    ("kidney_papilla_NCBI562_568", "DOI:10.1038/s41467-023-38975-8"),
    ("kidney_INT_TLS_INT1_24", "EXT_ID:35231421 AND SRC:MED"),
    ("brain_PD_MALDI_MISC_NCBI653_657", "DOI:10.1038/s41587-023-01937-y"),
    ("brain_wound_repair_NCBI628_641", "DOI:10.1093/neuonc/noac079.165"),
    ("kidney_atlas_NCBI692_714", "DOI:10.1038/s41586-023-05769-3"),
    ("kidney_integration_NCBI599", "title:\"Integration of spatial and single cell transcriptomics localizes epithelial-immune cross-talk in kidney injury\""),
    ("bowel_TENX152_preprint", "DOI:10.1101/2024.06.04.597233"),
    ("bowel_ZEN_CRC_preprint", "DOI:10.1101/2023.01.23.525135"),
    ("bowel_COLONMAP_cell2023", "title:\"Colon Molecular Atlas\" OR title:\"COLON MAP\""),
    ("brain_spatialLIBD", "DOI:10.1038/s41593-020-00787-0"),
]
FIELDS = ["key", "query", "hits", "title", "authors_head", "journal", "year", "doi", "pmid", "pmcid"]


def lookup(query):
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": query, "format": "json", "pageSize": 1})
    req = urllib.request.Request(url, headers={"User-Agent": "morphot-feasibility-cohort/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))


def main():
    rows = []
    for key, query in QUERIES:
        d = lookup(query)
        hits = d.get("hitCount", 0)
        res = d.get("resultList", {}).get("result", [])
        x = res[0] if res else {}
        rows.append({"key": key, "query": query, "hits": hits,
                     "title": x.get("title", ""), "authors_head": x.get("authorString", "")[:120],
                     "journal": x.get("journalTitle", ""), "year": x.get("pubYear", ""),
                     "doi": x.get("doi", ""), "pmid": x.get("pmid", ""), "pmcid": x.get("pmcid", "")})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    tmp = OUT.with_suffix(".tmp")
    with tmp.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    tmp.replace(OUT)
    print("wrote", OUT, len(rows), "lookups")


if __name__ == "__main__":
    main()
