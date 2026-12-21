"""Independent point-weighted check. Read pooled positions and fixed lattice only."""
from .pool_cache import OUT, g, zlib, json, np
from .pair_check import TMP, measure
from .geometry import sens as s
from collections import defaultdict
from pathlib import Path
import csv
import math
HERE=Path(__file__).resolve().parent


def gaussian_grid(tx,ty,dx,dy,lo,hi):
    # The Gaussian factors in x and y. Group repeated vote positions.
    low=lo-200
    nx,ny=np.ceil((hi+200-low)/10).astype(int)+1
    def weights(x,n,start):
        val,idx=np.unique(x,return_inverse=True)
        return np.exp(-.5*((start+10*np.arange(n)[:,None]-(val+.5)*100)/100)**2),idx
    wx,i=weights(tx,nx,low[0])
    wy,j=weights(ty,ny,low[1])
    def interp(v):
        m=np.zeros((wy.shape[1],wx.shape[1]))
        np.add.at(m,(j,i),v)
        return wy@m@wx.T
    den=interp(1.)
    def field(v):
        return np.divide(interp(v),den,out=np.full_like(den,np.median(v)),where=den>1e-8)
    return low,10.,field(dx),field(dy)


def rows(row):
    code=row["code"]
    _,gsm=g.donor_of(row)
    src=g.S06/f"{code}.json"
    img=json.loads(src.read_text())["image"]
    f=np.load(g.B1/"vm"/"run1"/gsm/"tile_tissue_fraction.npy" if gsm else TMP/(code+".npy"))
    lat=s.Lattice(row["origin_um"],img["width_px"],img["height_px"],f)
    assert lat.n_full==len(f)
    lo=lat.origin
    hi=lo+np.array([lat.ncols,lat.nrows])*54.4
    c=lat.centres()
    center=c.mean(0)
    radius=np.median(np.linalg.norm(c-center,axis=1))
    with np.load(OUT/(code+".npz")) as z:
        sets={k:v for k,v in z.items()}
    limits=np.cumsum([0]+[len(v) for v in sets.values()])
    q=np.vstack(list(sets.values()))
    a=lat.tile(q)
    factors={}
    dx=q-center
    pm=np.full(lat.n_full,-1)
    pm[lat.kept]=np.random.default_rng(0).permutation(lat.kept)
    for p in s.perturbations():
        kind,m=p["kind"],p["m"]
        if kind=="perm":
            b=np.where(a>=0,pm[np.maximum(a,0)],-1)
        elif p["variant"] in ("fulltile","fulltile_diag"):
            # Integer index shift avoids roundoff on exact 54.4 µm boundaries.
            col,rr=np.floor(((q-lo)/s.PX_UM)/256).astype(int).T
            col=col+1
            rr=rr+int(p["variant"]=="fulltile_diag")
            b=np.where((col>=0)&(rr>=0)&(col<lat.ncols)&(rr<lat.nrows),rr*lat.ncols+col,-1)
        elif kind=="const":
            b=lat.tile(q+p["d"])
        elif kind in ("rotation","scale","affine"):
            if kind=="rotation":
                mat=s.rot(2*math.asin(m/(2*radius))*p["sign"])
            elif kind=="scale":
                mat=np.eye(2)*(1+p["sign"]*m/radius)
            else:
                mat=np.asarray(p["A"])
            b=a if m==0 else lat.tile(center+dx@mat.T)
        else:
            key=p["shape"]
            if key not in factors:
                if key.startswith("grf"):
                    sig=int(key[3:6])
                    shape=s.grf_shape(lo,hi,sig,np.random.default_rng([s.SEED,sig,int(key[-1]),zlib.crc32(code.encode())]))
                else:
                    prefix="vote" if key=="s06vote" else "nn"
                    with np.load(src.with_suffix(".tiles.npz")) as z:
                        use=z["vote_contrast"]>=g.s06core.VOTE["min_contrast"] if prefix=="vote" else slice(None)
                        shape=gaussian_grid(*(z[prefix+"_"+k][use] for k in ("tx","ty","dx","dy")),lo,hi)
                factors[key]=(s.eval_grid(shape,q),s.calib_median(s.eval_grid(shape,c)))
            u,norm=factors[key]
            b=lat.tile(q+u*(p["factor"] if kind=="raw" else m/norm))
        for k,start,end in zip(sets,limits,limits[1:]):
            n,z,i=measure(a[start:end],b[start:end],lat.keep)
            assert n and (m!=0 or n==z==i)
            yield dict(code=code,cohort=g.groups()[code],slide=row["slide"],points=k,
                       family=p["family"],m=m,variant=p["variant"],original=n,after=z,intersection=i,
                       retention=i/n,jaccard=i/(n+z-i),newcomers=(z-i)/z if z else None)


def write(path,rr):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rr[0])
        w.writeheader()
        w.writerows(rr)


def main():
    result=[]
    grouped=defaultdict(lambda:defaultdict(list))
    samples=[r for r in g.s06run.inventory() if g.groups()[r["code"]]!="other"]
    for r in sorted(samples,key=lambda r:r["code"]):
        code=r["code"]
        if not (OUT/(code+".npz")).exists():
            continue
        cache=OUT/(code+"-v2.json")
        if not cache.exists():
            cache.write_text(json.dumps(list(rows(r))))
        donor,_=g.donor_of(r)
        data=json.loads(cache.read_text())
        for line in data:
            key=(line["cohort"],line["points"],line["family"],line["m"],line["variant"] if line["m"] is None else "")
            grouped[key][donor].append(line["retention"])
        result.extend(data)
        print(code,len(data),flush=True)
    if len({r["code"] for r in result})!=21:
        print("Staged partial results only")
        return
    summary=[]
    for key,d in grouped.items():
        x=np.array([np.mean(v) for v in d.values()])
        assert len(x)==(13 if key[0]=="primary" else 6)
        rng=np.random.default_rng(20261221)
        ci=np.percentile(rng.choice(x,(2000,len(x))).mean(1),[2.5,97.5])
        summary.append(dict(zip(["cohort","points","family","m","variant"],key),donors=len(x),
                        mean=x.mean(),median=np.median(x),min=x.min(),max=x.max(),p90_loss=np.percentile(1-x,90),
                        p95_loss=np.percentile(1-x,95),lower=ci[0],upper=ci[1]))
    write(HERE/"point_samples.csv",result)
    write(HERE/"point_donors.csv",summary)


if __name__=="__main__":
    main()
