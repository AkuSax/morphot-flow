"""CPU evaluation on the original halves. Save half means and input hashes."""
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import yaml
from scipy import sparse
from scipy.sparse.csgraph import connected_components
import decomp as D

O = Path(os.environ.get("P1", "/ssd/p1"))
GENES = Path(os.environ.get("MOLF_GENES", "genes.yaml"))


def inspect_section(q, masks):
    grid = q["grid"]
    cells, total = np.log1p(q["n_cells"]), np.log1p(q["total"])
    h = q["nuc_frac"]
    def describe(m):
        corr = lambda x, y: float(np.corrcoef(x[m], y[m])[0,1]) if x[m].std() and y[m].std() else None
        return dict(n=int(m.sum()), zero=int((total[m]==0).sum()),
                    fraction_cells=corr(h, cells), fraction_total=corr(h, total),
                    peaks_cells=corr(np.log1p(q["nuc_count"]), cells),
                    medians={k: float(np.median(q[k][m])) for k in
                             ("nuc_frac", "nuc_count", "h_mean", "tissue", "total", "n_cells")})
    zero = total == 0
    lookup = {tuple(x): j for j,x in enumerate(grid[zero])}
    links = [(j, lookup[v]) for (x,y),j in lookup.items() for v in [(x+1,y),(x,y+1)] if v in lookup]
    A = sparse.csr_matrix((np.ones(len(links)), tuple(zip(*links))), shape=(len(lookup),)*2)
    labels = connected_components(A, directed=False)[1]
    regions = dict(masks, zero=zero, positive=~zero)
    for j,c in enumerate(np.array_split(np.argsort(h),5)):
        regions[f"stain{j}"] = np.isin(np.arange(len(h)),c)
    return dict(largest_zero_clusters=sorted(np.bincount(labels).tolist(), reverse=True)[:5],
                regions={k: describe(m) for k,m in regions.items() if len(m) and np.any(m)})


def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for chunk in iter(lambda: f.read(2**20), b""):
            h.update(chunk)
        return h.hexdigest()


def predictors(i, q, tot_minus):
    r = np.load(O / f"ridge/{i}.npz")
    s = np.load(O / f"strict/{i}.npz")
    genes = r["genes"]
    m = np.load(O / f"molf/{i}.npz")
    vocab = yaml.safe_load(GENES.read_text())["genes"]
    c = [vocab.index(g) for g in genes]
    one = (m["s0"].astype(float) + m["s1"].astype(float))/2
    counts = np.expm1(np.maximum(one, 0))
    comp = np.log1p(100 * counts / np.maximum(counts.sum(1, keepdims=True), 1e-6))
    same = lambda v: np.broadcast_to(v[:,None], tot_minus.shape)
    P = dict(molf_5draws=(m["m0"][:,c].astype(float)+m["m1"][:,c].astype(float))/2,
             molf=one[:,c], molf_composition=comp[:,c], hne_density=same(q["nuc_frac"]),
             tissue=same(q["tissue"]), cell_count=same(np.log1p(q["n_cells"])),
             hne_count=same(np.log1p(q["nuc_count"])), rna_minus_gene=tot_minus)
    ridge = {name+"_"+k: data[name+"_"+k] for k in ("raw","cp")
             for name,data in (("public",s),("fixed",s),("within",r))}
    return genes, P, ridge


def section(i):
    q = dict(np.load(O / f"spots/{i}.npz"))
    r = np.load(O / f"ridge/{i}.npz")
    s = np.load(O / f"strict/{i}.npz")
    assert np.array_equal(r["genes"], s["genes"])
    genes = s["genes"]
    X = sparse.load_npz(O / f"spots/{i}.counts.npz")
    C = X[:, np.searchsorted(q["genes"], genes)].toarray().astype(float)
    assert np.array_equal(q["genes"][np.searchsorted(q["genes"], genes)], genes)
    _, P, ridge = predictors(i, q, np.log1p(q["total"][:,None]-C))
    masks = D.interior(q["grid"], q["tissue"])
    files = [O / f"{d}/{i}.{ext}" for d,ext in [("spots","npz"),("spots","counts.npz"),("spots","json"),
             ("features","npy"),("ridge","npz"),("molf","npz"),("strict","npz")]]
    out = dict(eligible=len(C), hashes={str(f.relative_to(O)):digest(f) for f in files}, arms={})
    config = dict(patch_um=112, step_um=100, side=224, tissue_min=.50, color_gt=15,
                  blocks=14, white_samples=4000, white_pixels=32, white_quantile=.98,
                  hashes=out["hashes"])
    out["binding"] = hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()
    if i in ("ND08","NH04"):
        out["inspection"] = inspect_section(q, masks)
    for k, y in dict(raw=D.raw_target(C), cp=D.cp100_target(C,q["total"])).items():
        maps = dict(P, public=ridge["public_"+k], fixed=ridge["fixed_"+k], within=ridge["within_"+k])
        for h,(tr,te) in enumerate(D.far_halves(q["um"])):
            assert min(len(tr),len(te)) >= 50
            for arm, mask in dict(masks, abundant=masks["baseline"]).items():
                rows = te[mask[te]]
                cols = np.flatnonzero(C[tr].mean(0)>=1) if arm=="abundant" else np.arange(len(genes))
                if len(rows)<2 or len(cols)<2:
                    continue
                a = out["arms"].setdefault(arm, {}).setdefault(str(h), dict(n=len(rows), genes=len(cols)))
                groups = D.strata(s["stats"][cols])
                cond = dict(hne=D.basis(q["nuc_frac"][rows]), cells=D.basis(np.log1p(q["n_cells"][rows])),
                            joint=D.basis(np.c_[q["tissue"][rows],q["nuc_frac"][rows]]))
                subset = np.ix_(rows,cols)
                target = y[subset]
                a[k] = {name:D.identity_scores(p[subset],target,cond,groups) for name,p in maps.items()}
    print(i, flush=True)
    return out


if __name__ == "__main__":
    ids = sorted(p.stem for p in (O/"strict").glob("*.npz"))
    assert len(ids)==39
    with ProcessPoolExecutor(16) as pool:
        results = dict(zip(ids,pool.map(section,ids)))
    payload = dict(sections=results, metadata=json.loads((O/"sections.json").read_text()),
                   nested=json.loads((O/"nested.json").read_text()), vocabulary=digest(GENES),
                   build=digest(Path("vm_build.py")))
    Path("halves.json").write_text(json.dumps(payload,allow_nan=False))

