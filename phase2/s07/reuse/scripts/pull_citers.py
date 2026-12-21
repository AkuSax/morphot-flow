"""Pull works that cite Vannan 2025 (Nat Genet) and its bioRxiv preprint.
Sources: OpenAlex, Europe PMC citations, Semantic Scholar. Writes raw/citers_*.json and raw/citers_merged.json.
Usage: python -I pull_citers.py <raw_dir>
"""
import json, sys, time, urllib.request, urllib.parse
RAW = sys.argv[1]
UA = {"User-Agent": "morphot-s07-literature-screen"}

def get(url):
    for i in range(4):
        try:
            import subprocess
            r = subprocess.run(["curl", "-s", "-f", "-A", UA["User-Agent"], url], capture_output=True, timeout=90)
            if r.returncode: raise RuntimeError("curl rc %d %s" % (r.returncode, url))
            return json.loads(r.stdout)
        except Exception as e:
            time.sleep(3 * (i + 1)); err = e
    raise err

def norm(d):
    return (d or "").lower().replace("https://doi.org/", "").strip() or None

out = {}
# OpenAlex
oa, page = [], 1
while True:
    j = get("https://api.openalex.org/works?filter=cites:W4407107633&per-page=200&page=%d&select=id,doi,display_name,publication_year,type,ids,authorships,primary_location,open_access" % page)
    oa += j["results"]
    if len(j["results"]) < 200: break
    page += 1
json.dump(oa, open(f"{RAW}/citers_openalex.json", "w"), indent=1)
for w in oa:
    k = norm(w.get("doi")) or w["id"]
    out.setdefault(k, {"doi": norm(w.get("doi")), "title": w["display_name"], "year": w["publication_year"], "type": w["type"],
        "first_author": (w["authorships"][0]["author"]["display_name"] if w["authorships"] else None),
        "pmid": (w.get("ids") or {}).get("pmid"), "pmcid": (w.get("ids") or {}).get("pmcid"),
        "oa_url": (w.get("open_access") or {}).get("oa_url"), "found_by": []})["found_by"].append("openalex")
# Europe PMC citations (published + preprint)
epmc = []
for src, ext in [("MED", "39901013")]:
    page = 1
    while True:
        j = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{src}/{ext}/citations?format=json&pageSize=1000&page={page}")
        lst = (j.get("citationList") or {}).get("citation", [])
        epmc += lst
        if len(lst) < 1000: break
        page += 1
json.dump(epmc, open(f"{RAW}/citers_europepmc.json", "w"), indent=1)
for c in epmc:
    # look up DOI via search
    k = None
    try:
        s = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=lite&query=" + urllib.parse.quote(f"EXT_ID:{c['id']} AND SRC:{c['source']}"))
        r = s["resultList"]["result"][0]; k = norm(r.get("doi")); c["doi"] = k; c["pmcid"] = r.get("pmcid")
    except Exception:
        pass
    k = k or f"{c['source']}:{c['id']}"
    e = out.setdefault(k, {"doi": k if "/" in k else None, "title": c.get("title"), "year": c.get("pubYear"), "type": None,
        "first_author": (c.get("authorString") or "").split(",")[0], "pmid": c["id"] if c["source"] == "MED" else None,
        "pmcid": c.get("pmcid"), "oa_url": None, "found_by": []})
    e["found_by"].append("europepmc")
    if not e.get("pmcid") and c.get("pmcid"): e["pmcid"] = c["pmcid"]
# Semantic Scholar
ss = []
for pid in ["DOI:10.1038/s41588-025-02080-x", "DOI:10.1101/2023.12.15.571954"]:
    off = 0
    while off is not None:
        try:
            j = get(f"https://api.semanticscholar.org/graph/v1/paper/{pid}/citations?fields=title,year,externalIds,authors,venue&limit=500&offset={off}")
        except Exception as e:
            print("S2 fail", pid, e); break
        for d in j.get("data", []):
            d["_cites"] = pid; ss.append(d)
        off = j.get("next")
        time.sleep(1.5)
json.dump(ss, open(f"{RAW}/citers_semanticscholar.json", "w"), indent=1)
for d in ss:
    p = d["citingPaper"]; ex = p.get("externalIds") or {}
    k = norm(ex.get("DOI")) or ("arxiv:" + ex["ArXiv"] if ex.get("ArXiv") else None) or "s2:" + (p.get("paperId") or "")
    e = out.setdefault(k, {"doi": norm(ex.get("DOI")), "title": p.get("title"), "year": p.get("year"), "type": None,
        "first_author": (p.get("authors") or [{}])[0].get("name") if p.get("authors") else None,
        "pmid": ex.get("PubMed"), "pmcid": ("PMC" + ex["PubMedCentral"]) if ex.get("PubMedCentral") else None,
        "arxiv": ex.get("ArXiv"), "oa_url": None, "found_by": []})
    e["found_by"].append("s2:" + d["_cites"])
rows = sorted(out.values(), key=lambda r: (str(r.get("title") or "").lower()))
for i, r in enumerate(rows): r["cid"] = f"C{i+1:03d}"
json.dump(rows, open(f"{RAW}/citers_merged.json", "w"), indent=1)
print("openalex", len(oa), "europepmc", len(epmc), "s2", len(ss), "merged", len(rows))
