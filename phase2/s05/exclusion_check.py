"""Check whether posted exclusion IDs occur in the split release. Metadata only."""
from phase2.s05.release_map import parse, CACHE
import gzip
import io
import csv
from urllib.request import urlopen
import pandas as pd


def audit():
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/GSE250346_remove_"
    def read(kind):
        with urlopen(base + kind + "_VUILD105MA1.csv.gz", timeout=60) as r:
            return list(csv.DictReader(io.StringIO(gzip.decompress(r.read()).decode())))
    ids = {r["cell_id"] for r in read("nuclei")}
    polygon = [(float(r["X"]),float(r["Y"])) for r in read("coordinates")]
    print("Exclusion IDs, vertices, closed",len(ids), len(polygon),polygon[0]==polygon[-1])
    target = next(x for x in parse() if x["sample"]=="VUILD105MA1")
    soft = gzip.decompress((CACHE/"geo/GSE250346_family.soft.gz").read_bytes()).decode()
    block = soft.split("^SAMPLE = "+target["accession"])[1].split("^SAMPLE")[0]
    url, = [x.split(" = ")[1].replace("ftp:","https:") for x in block.splitlines() if x.endswith("_transcripts.csv.gz")]
    from matplotlib.path import Path
    boundary = Path(polygon)
    interior = 0
    seen = set()
    with urlopen(url,timeout=150) as r, gzip.GzipFile(fileobj=r) as stream:
        with pd.read_csv(stream, usecols=["cell_id","x_location","y_location"], dtype={"cell_id":str}, chunksize=250000) as reader:
            for part in reader:
                interior += int(boundary.contains_points(part[["x_location","y_location"]].to_numpy()).sum())
                seen.update(str(x).split("_")[-1] for x in part.cell_id.unique())
    print("Inside supplied polygon in raw units",interior)
    print("Matching IDs, compatible format",len(ids & seen),sum(len(x)==10 and x.endswith("-1") for x in seen))

if __name__=="__main__":audit()
