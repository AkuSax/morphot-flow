"""Union of citers and Europe PMC hits; prefetch OA full text; keyword triage.
Usage: python -I build_pool.py <raw_dir> <out_json>
"""
import json, sys, glob, re, os, subprocess, time
RAW, OUT = sys.argv[1], sys.argv[2]
def norm(d): return (d or "").lower().replace("https://doi.org/", "").strip() or None
pool = {}
for r in json.load(open(f"{RAW}/citers_merged.json", encoding="utf-8")):
    k = r["doi"] or r["cid"]; r["found_by"] = sorted(set(r["found_by"])); r["epmc_queries"] = []; pool[k] = r
for f in sorted(glob.glob(f"{RAW}/epmc_*.json")):
    j = json.load(open(f, encoding="utf-8")); q = j["query"]
    for x in j["results"]:
        k = norm(x.get("doi")) or f"{x['source']}:{x['id']}"
        e = pool.setdefault(k, {"doi": norm(x.get("doi")), "title": x.get("title"), "year": x.get("pubYear"), "type": None,
            "first_author": (x.get("authorString") or "").split(",")[0], "pmid": x.get("pmid"), "pmcid": x.get("pmcid"),
            "oa_url": None, "found_by": [], "epmc_queries": []})
        e["epmc_queries"].append(q)
        if not e.get("pmcid") and x.get("pmcid"): e["pmcid"] = x["pmcid"]
        if not e.get("ppr") and x.get("source") == "PPR": e["ppr"] = x["id"]
        e["epmc_source"] = x.get("source")
rows = list(pool.values())
for r in rows:
    if isinstance(r.get("pmcid"), str) and "pmc/articles/" in r["pmcid"]:
        r["pmcid"] = "PMC" + r["pmcid"].rstrip("/").split("/")[-1].replace("PMC", "")
    if isinstance(r.get("pmid"), str) and "pubmed" in r["pmid"]:
        r["pmid"] = r["pmid"].rstrip("/").split("/")[-1]
os.makedirs(f"{RAW}/fulltext", exist_ok=True)
KW = {"gse250346": r"GSE250346", "gse276945": r"GSE27694[0-9]|GSE276934", "vannan": r"Vannan", "xenium": r"Xenium",
      "he": r"H&(amp;)?E|hematoxylin|haematoxylin", "register": r"regist|align", "spatial_pf": r"Spatial_PF|Banovich"}
for r in rows:
    r["fulltext"] = None; r["kw"] = {}
    if r.get("pmcid"):
        p = f"{RAW}/fulltext/{r['pmcid']}.xml"
        if not os.path.exists(p) or (os.path.getsize(p) < 500 and os.environ.get("REFETCH")):
            subprocess.run(["curl", "-s", "-o", p, f"https://www.ebi.ac.uk/europepmc/webservices/rest/{r['pmcid']}/fullTextXML"], timeout=120); time.sleep(0.2)
        if os.path.exists(p) and os.path.getsize(p) > 2000 and b"<body" in open(p, "rb").read():
            t = open(p, encoding="utf-8", errors="ignore").read()
            r["fulltext"] = f"europepmc:{r['pmcid']}"
            body = t.split("<ref-list")[0]
            r["kw"] = {k: len(re.findall(v, body)) for k, v in KW.items()}
            r["kw"]["vannan_refs_only"] = len(re.findall("Vannan", t)) - r["kw"]["vannan"]
rows.sort(key=lambda r: (-(r["kw"].get("gse250346", 0) + r["kw"].get("gse276945", 0)), str(r.get("title") or "").lower()))
for i, r in enumerate(rows): r["pid"] = f"P{i+1:03d}"
json.dump(rows, open(OUT, "w", encoding="utf-8"), indent=1)
n = len(rows); ft = sum(1 for r in rows if r["fulltext"])
print("pool", n, "epmc fulltext", ft, "gse hits", sum(1 for r in rows if r["kw"].get("gse250346") or r["kw"].get("gse276945")))
