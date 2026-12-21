"""Run logged Europe PMC queries (full text where OA, else abstract/metadata).
Usage: python -I epmc_queries.py <raw_dir>
Writes raw/epmc_<n>.json and appends rows to raw/search_log_epmc.jsonl.
"""
import json, sys, subprocess, urllib.parse, datetime
RAW = sys.argv[1]
Q = [
 '"GSE250346"', '"GSE276945"', '"GSE276934"', '"Spatial_PF"', '"registered_HE"', '"IPFTMA1" OR "IPFTMA5"',
 '"Vannan" AND "Xenium"', '(REF:"Vannan") AND "Xenium" AND (lung OR pulmonary)',
 '"Xenium" AND ("pulmonary fibrosis" OR "interstitial lung disease") AND ("H&E" OR hematoxylin)',
 '"Xenium" AND ("pulmonary fibrosis" OR "idiopathic pulmonary fibrosis") AND (benchmark OR "foundation model" OR "gene expression prediction")',
 'METHODS:"Vannan" AND (lung OR pulmonary)',
]
def get(url):
    r = subprocess.run(["curl", "-s", "-f", url], capture_output=True, timeout=120)
    return json.loads(r.stdout)
log = open(f"{RAW}/search_log_epmc.jsonl", "a", encoding="utf-8")
for i, q in enumerate(Q, 1):
    res, cursor = [], "*"
    while True:
        j = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=lite&pageSize=1000&cursorMark=%s&query=%s" % (urllib.parse.quote(cursor), urllib.parse.quote(q)))
        res += j["resultList"]["result"]
        nc = j.get("nextCursorMark")
        if not nc or nc == cursor or len(res) >= j["hitCount"] or len(res) >= 3000: break
        cursor = nc
    json.dump({"query": q, "hitCount": j["hitCount"], "results": res}, open(f"{RAW}/epmc_{i:02d}.json", "w", encoding="utf-8"), indent=1)
    log.write(json.dumps({"date": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "service": "Europe PMC REST search (core: full text for OA, else metadata/abstract)",
        "query": q, "hits": j["hitCount"], "retrieved": len(res), "file": f"epmc_{i:02d}.json"}) + "\n")
    print(i, j["hitCount"], q)
