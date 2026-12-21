"""Translation bounds and observed point retention by technical stratum."""
from .point_check import g, s, OUT, TMP, np, json, HERE, write


def coverage_bounds(frac,dx,dy):
    """Bound tissue in a translated square from exact starting fractions. Outside is unknown."""
    ax,ay=abs(dx)/54.4,abs(dy)/54.4
    assert max(ax,ay)<=1
    lo=np.zeros_like(frac,dtype=float)
    hi=lo.copy()
    pad=np.pad(frac.astype(float),1,constant_values=np.nan)
    h,w=frac.shape
    for i,a in ((0,1-ax),(int(np.sign(dx)),ax)):
        for j,b in ((0,1-ay),(int(np.sign(dy)),ay)):
            f=pad[1+j:1+j+h,1+i:1+i+w]
            lo+=np.maximum(0,np.nan_to_num(f)+a*b-1)
            hi+=np.minimum(np.nan_to_num(f,nan=1.),a*b)
    return lo.ravel(),hi.ravel()


def inputs(r):
    code=r["code"]
    _,gsm=g.donor_of(r)
    src=g.S06/f"{code}.json"
    img=json.loads(src.read_text())["image"]
    f=np.load(g.B1/"vm"/"run1"/gsm/"tile_tissue_fraction.npy" if gsm else TMP/(code+".npy"))
    lat=s.Lattice(r["origin_um"],img["width_px"],img["height_px"],f)
    with np.load(src.with_suffix(".pairs.npz")) as z:
        a=lat.tile(z["xe"])
    density=np.bincount(a[a>=0],minlength=lat.n_full)
    with np.load(OUT/(code+".npz")) as z:
        q=z["pool" if gsm else "nuclear"]
    return lat,density,q


def main():
    data={r["code"]:inputs(r) for r in g.s06run.inventory() if g.groups()[r["code"]]!="other"}
    results=[]
    for group in ("primary","TMA5"):
        cases={k:v for k,v in data.items() if g.groups()[k]==group}
        cuts=np.percentile(np.concatenate([d[l.kept] for l,d,_ in cases.values()]),[100/3,200/3])
        for code,(lat,density,q) in cases.items():
            a=lat.tile(q)
            k=lat.kept
            edge=lat.edge_flags()
            labels={"all":np.ones(len(k),bool),"edge":edge,"interior":~edge,
                    "sparse":density[k]<=cuts[0],"dense":density[k]>cuts[1],
                    "low_mask":lat.frac[k]<.75,"high_mask":lat.frac[k]>=.95}
            A=np.bincount(a[a>=0],minlength=lat.n_full)[k]
            for p in s.perturbations():
                if p["family"] not in ("axis","diagonal"):
                    continue
                b=lat.tile(q+p["d"])
                I=np.bincount(a[(a>=0)&(a==b)],minlength=lat.n_full)[k]
                lo,hi=coverage_bounds(lat.frac.reshape(lat.nrows,lat.ncols),*p["d"])
                for label,z in labels.items():
                    if not z.any():
                        continue
                    selected=k[z]
                    results.append(dict(group=group,code=code,family=p["family"],um=p["m"],direction=p["variant"],
                        stratum=label,tiles=len(selected),points=A[z].sum(),retained=I[z].sum(),
                        possible_out=int(sum(lo[selected]<.5-1e-12)),certain_out=int(sum(hi[selected]<.5-1e-12)),
                        lower_coverage_sum=lo[selected].sum(),upper_coverage_sum=hi[selected].sum(),
                        density_low=cuts[0],density_high=cuts[1]))
    write(HERE/"strata.csv",results)
    summary=[]
    import pandas as pd
    frame=pd.DataFrame(results)
    for key,t in frame.groupby(["group","family","um","stratum"]):
        n=t.tiles.sum()
        summary.append(dict(zip(["group","family","um","stratum"],key),tiles=n//4,
           retention=t.retained.sum()/t.points.sum() if t.points.sum() else None,
           possible_out=t.possible_out.sum()/n,certain_out=t.certain_out.sum()/n,
           min_coverage=t.lower_coverage_sum.sum()/n,max_coverage=t.upper_coverage_sum.sum()/n))
    write(HERE/"strata_summary.csv",summary)


if __name__=="__main__":
    main()
