"""Collect registered images and bounded coordinate-only probes. No gene fields."""
import gzip, csv, zlib, json, hashlib
from pathlib import Path
from urllib.request import Request, urlopen
from concurrent.futures import ThreadPoolExecutor
import numpy as np

BASE=Path("local/phase2/s05")
OUT=BASE/"coord_probe"
OUT.mkdir(exist_ok=True)
with (BASE/"tma5_release_map.csv").open() as f:
    rows=[r for r in csv.DictReader(f) if r['image'] and r['diagnosis'] in ('IPF','Control')]
if len(rows)!=6:raise ValueError("Unexpected candidate count")

def fetch(i):
    row=rows[i]
    gsm=row['accession']
    url=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8505nnn/{gsm}/suppl/"
    coord=OUT/f"{i}.npy"
    if not coord.exists():
        req=Request(url+gsm+"_"+row['sample']+"_transcripts.csv.gz",headers={"Range":"bytes=0-8388607"})
        with urlopen(req,timeout=90) as r:
            if r.status!=206:raise ValueError("Range required")
            raw=zlib.decompressobj(31).decompress(r.read(8388608))
        lines=raw.splitlines()[:-1]
        del raw
        keys=lines[0].decode().replace('"','').split(',')
        j,k,l=[keys.index(x) for x in ['x_location','y_location','overlaps_nucleus']]
        pts=np.array([(float(v[j]),float(v[k]),int(v[l])) for v in (line.split(b',') for line in lines[1:])],dtype='f4')
        np.save(coord,pts)
        print(i,len(pts),flush=True)
    dest=OUT/f"{i}.tif.gz"
    if not dest.exists():
        tmp=dest.with_suffix('.part')
        with urlopen(url+row['image'],timeout=160) as r, tmp.open('wb') as f:
            while chunk:=r.read(1024*1024):f.write(chunk)
            if f.tell()!=int(r.headers['Content-Length']):raise ValueError("Incomplete image")
        tmp.replace(dest)
    print(i,'image',dest.stat().st_size,flush=True)

if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        for future in [pool.submit(fetch,i) for i in range(6)]:
            try:future.result()
            except Exception as exc:raise RuntimeError("Image or coordinate probe failed") from exc
