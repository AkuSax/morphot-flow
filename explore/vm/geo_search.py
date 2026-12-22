"""List GEO series that mention Xenium, human, with their supplementary files. python geo_search.py OUT.json"""
import json
import re
import sys
import time
import urllib.parse
import urllib.request

E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(u, tries=4):
    for k in range(tries):
        try:
            time.sleep(0.4)
            return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "dataset-survey"}), timeout=60).read().decode("utf8", "replace")
        except Exception as e:
            err = e
            time.sleep(2 * (k + 1))
    return f"ERROR {err}"


def main(path):
    q = '(Xenium[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type]'
    r = json.loads(get(E + "esearch.fcgi?db=gds&retmax=2000&retmode=json&term=" + urllib.parse.quote(q)))["esearchresult"]
    ids = r["idlist"]
    print("series", r["count"], file=sys.stderr)
    out = []
    for k in range(0, len(ids), 100):
        s = json.loads(get(E + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[k:k + 100])))["result"]
        for i in s["uids"]:
            d = s[i]
            out.append(dict(gse=d["accession"], title=d["title"], date=d["pdat"], n=d["n_samples"], summary=d["summary"][:600], supp=d.get("suppfile", ""), pmid=d.get("pubmedids", []),
                            relations=[x.get("targetobject") for x in d.get("extrelations", [])]))
    for d in out:
        g = d["gse"]
        h = get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/suppl/")
        d["files"] = [(a, b.strip()) for a, b in re.findall(r'<a href="([^"?/][^"]*)">[^<]*</a>\s+\S+ \S+\s+(\S+)', h)]
    json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
