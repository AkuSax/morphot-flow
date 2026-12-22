"""Which GEO series hold transcripts and an H&E image? Reads filelist.txt only, no data. python geo_files.py geo.json OUT.json"""
import json
import re
import sys

from geo_search import get

HE = re.compile(r"(?i)(h[&_\-. ]?e(?![a-z])|hande|hematox|haematox|histolog|\.svs|\.ndpi|\.scn|\.mrxs|he_image|heimage|brightfield|(?<![a-z])he[_\-. ]|_he(?![a-z]))")
TX = re.compile(r"(?i)transcripts\.(parquet|csv|zarr)")
OUT = re.compile(r"(?i)(outs|xenium|output)[^/]*\.(tar|zip|tgz|tar\.gz)|\.tar\.gz|\.tar$|\.zip")
if __name__ == "__main__":
    D = json.load(open(sys.argv[1]))
    for d in D:
        g = d["gse"]
        t = get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/suppl/filelist.txt", 2)
        f = [(r[1], int(r[3])) for r in (x.split("\t") for x in t.splitlines()[1:]) if len(r) >= 4 and r[3].isdigit()]
        f += [(a, b) for a, b in d["files"]]
        d["list"] = f
        d["he"], d["tx"], d["arch"] = ([x for x in f if p.search(x[0])] for p in (HE, TX, OUT))
        d["tif"] = [x for x in f if re.search(r"(?i)\.tiff?(\.gz)?$", x[0]) and "morphology" not in x[0].lower()]
    json.dump(D, open(sys.argv[2], "w"))
