"""Sample technical coordinates. Ignore all molecular identities."""
from .geometry import run as g
import numpy as np
import pandas as pd
import gzip,io,zlib,json
from pathlib import Path

OUT=Path("local/phase2/s07/point_replication")
N=120000


def sample(chunks,rng):
    best=np.empty((0,3))
    for pts in chunks:
        if not len(pts):
            continue
        combined=np.vstack([best,np.column_stack([rng.random(len(pts)),pts])])
        best=combined[np.argpartition(combined[:,0],N)[:N]] if len(combined)>N else combined
    return best


def cache(row):
    code=row["code"]
    rng=np.random.default_rng([20261221,zlib.crc32(code.encode())])
    path=row["coords"]["path"]
    if row["cohort"]=="B1":
        pools=[np.empty((0,3)),np.empty((0,3))]
        with open(path,"rb") as f:
            stream=g.s06run.HashingReader(f)
            with gzip.GzipFile(fileobj=io.BufferedReader(stream,1<<22)) as gz:
                for ch in pd.read_csv(gz,usecols=["x_location","y_location","overlaps_nucleus","qv"],chunksize=300000):
                    good=ch["qv"].to_numpy()>=20
                    nuc=good&(ch["overlaps_nucleus"].to_numpy()==1)
                    xy=ch[["x_location","y_location"]].to_numpy(float)
                    for i,use in enumerate((good,nuc)):
                        b=np.vstack([pools[i],sample([xy[use]],rng)])
                        pools[i]=b[np.argpartition(b[:,0],N)[:N]] if len(b)>N else b
            digest=stream.drain()
    else:
        digest=g.file_sha(path)
        with np.load(path) as f:
            pts=f["xy"]
            pools=[sample((pts[k:k+300000] for k in range(0,len(pts),300000)),rng)]
    assert digest==row["coords"]["sha256"]
    np.savez(OUT/(code+".npz"),**{k:v[:,1:] for k,v in zip(["pool","nuclear"] if len(pools)==2 else ["nuclear"],pools)})
    print(code,digest,*(len(p) for p in pools),flush=True)


if __name__=="__main__":
    OUT.mkdir(parents=True,exist_ok=True)
    for r in sorted(g.s06run.inventory(),key=lambda r:r["code"]):
        if g.groups()[r["code"]]!="other" and not (OUT/(r["code"]+".npz")).exists():
            cache(r)
