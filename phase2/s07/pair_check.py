"""Technical sensitivity on selected s06 nuclear centroids. No identities in output."""
from .geometry import run as g
from .geometry import sens
import json
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
TMP=Path("local/phase2/s07/pair_check")


def measure(a,b,keep):
    left=(a>=0)&keep[np.maximum(a,0)]
    right=(b>=0)&keep[np.maximum(b,0)]
    both=left&(a==b)
    n=int(both.sum())
    return [int(left.sum()),int(right.sum()),n]


def evaluate(row):
    code=row["code"]
    donor,gsm=g.donor_of(row)
    src=g.S06/f"{code}.json"
    meta=json.loads(src.read_text())
    img=meta["image"]
    if gsm:
        frac=np.load(g.B1/"vm"/"run1"/gsm/"tile_tissue_fraction.npy")
    else:
        cache=TMP/(code+".npy")
        if not cache.exists():
            h=g.scan_tissue(row["he"]["path"])
            assert h["sha256"]==meta["inputs_hash"]["he"]["observed"]
            np.save(cache,g.tile_fraction(h))
        frac=np.load(cache)
    lat=sens.Lattice(row["origin_um"],img["width_px"],img["height_px"],frac)
    assert lat.n_full==len(frac)
    with np.load(src.with_suffix(".pairs.npz")) as f:
        q=f["xe"].astype(float)
    a=lat.tile(q)
    sums=defaultdict(lambda:np.zeros(3))
    for p in sens.perturbations():
        if p["family"] in ("axis","diagonal"):
            sums[p["family"],p["m"]]+=measure(a,lat.tile(q+p["d"]),lat.keep)
    with np.load(src.with_suffix(".tiles.npz")) as f:
        use=f["vote_contrast"]>=g.s06core.VOTE["min_contrast"]
        field={(x,y):(dx,dy) for x,y,dx,dy in zip(*(f["vote_"+k][use] for k in ("tx","ty","dx","dy")))}
    u=np.array([field.get(tuple(idx),(np.nan,np.nan)) for idx in np.floor(q/100).astype(int)])
    valid=np.isfinite(u).all(axis=1)
    for scale in (.5,1,2,-1):
        sums["vote",scale]+=measure(a[valid],lat.tile(q[valid]+scale*u[valid]),lat.keep)
    for (family,m),(n,z,i) in sums.items():
        assert n>0
        yield dict(code=code,cohort=g.groups()[code],slide=row["slide"],family=family,m=m,
                   tiles=len(lat.kept),points=int(n/(1 if family=="vote" else 4)),
                   retained=i/n,jaccard=i/(n+z-i),new=(z-i)/z if z else None),donor


def main():
    TMP.mkdir(exist_ok=True,parents=True)
    results=[]
    by=defaultdict(lambda:defaultdict(list))
    for r in g.s06run.inventory():
        if g.groups()[r["code"]]=="other":
            continue
        for record,donor in evaluate(r):
            results.append(record)
            by[record["cohort"],record["family"],record["m"]][donor].append(record["retained"])
        print(r["code"],record["tiles"],flush=True)
    summary=[]
    for (cohort,family,m),d in by.items():
        x=np.array([np.mean(v) for v in d.values()])
        assert len(x)==(13 if cohort=="primary" else 6)
        summary.append(dict(cohort=cohort,family=family,m=m,donors=len(x),mean=x.mean(),
                            median=np.median(x),min=x.min(),max=x.max(),p95_loss=np.percentile(1-x,95)))
    for name,rows in (("pair_samples",results),("pair_donors",summary)):
        with (HERE/(name+".csv")).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=rows[0])
            w.writeheader()
            w.writerows(rows)


if __name__=="__main__":
    main()
