"""Post hoc spatial coherence diagnostic. Fixed-transform fields only."""
from collections import Counter
import json
from pathlib import Path
import numpy as np
from .screen import HERE,LOCAL,read


def edges(x,y):
    lookup = {p:i for i,p in enumerate(zip(x,y))}
    if len(lookup)!=len(x):
        raise ValueError("Repeated tile")
    return np.array([(i,lookup[q]) for (a,b),i in lookup.items()
                     for q in [(a+1,b),(a,b+1)] if q in lookup],dtype=int).reshape(-1,2)


def coherent(e,vec):
    # Both estimates exceed 5 um. They agree to 2 um in Euclidean distance.
    large = np.sum(vec**2,axis=1)>25
    a,b = e.T
    return large[a] & large[b] & (np.sum((vec[a]-vec[b])**2,axis=1)<=4)


def largest(pairs):
    graph = {}
    for a,b in pairs:
        graph.setdefault(a,set()).add(b)
        graph.setdefault(b,set()).add(a)
    best = 0
    while graph:
        stack = [next(iter(graph))]
        n = 0
        while stack:
            i = stack.pop()
            if i in graph:
                stack.extend(graph.pop(i))
                n += 1
        best = max(best,n)
    return best


def analyse(p):
    meta = read(p)
    with np.load(p.with_suffix(".tiles.npz")) as z:
        v = np.stack([z["vote_dx"],z["vote_dy"]],axis=1)
        keep = z["vote_contrast"]>=meta["P2"]["vote"]["min_contrast"]
        adj = edges(z["vote_tx"][keep],z["vote_ty"][keep])
        assert np.allclose(np.linalg.norm(v,axis=1),z["vote_mag"])
        v = v[keep]
    assert len(v)==meta["P2"]["confident_tiles"]
    assert int((np.sum(v*v,axis=1)>25).sum())==meta["P2"]["tiles_gt5"]
    rng = np.random.default_rng(606)
    use = coherent(adj,v)
    null = [int(coherent(adj,rng.permutation(v)).sum()) for _ in range(199)]
    # Counterfactual area lost under a locally constant translation.
    # A 100 um field is not a measured 54.4 um tile displacement.
    loss = 1-np.prod(np.maximum(0,1-np.abs(v)/54.4),axis=1)
    return dict(neighbors=len(adj),consistent_high=int(use.sum()),
                lost_area_median_p95=np.percentile(loss,[50,95]).tolist() if len(loss) else None,largest_component=largest(adj[use]),
                shuffled_median=float(np.median(null)),shuffled_max=max(null),
                comparison=meta["P3"]["agreement_with_P2"],vote_p95=meta["P2"]["magnitude"].get("p95"),
                correlation_p95=meta["P3"]["magnitude"].get("p95"),flags=meta["flags"])


def main():
    folder = LOCAL/"s06/geometry/samples"
    out = {p.stem:analyse(p) for p in sorted(folder.glob("*.json"))}
    if set(out)!=set(read(HERE/"status.json")):
        raise ValueError("Incomplete geometry run")
    (HERE/"coherence.json").write_text(json.dumps(out,indent=2)+"\n")
    print(Counter(v["flags"]["status"] for v in out.values()))
    print("Above shuffle maximum",sum(v["consistent_high"]>v["shuffled_max"] for v in out.values()))


if __name__=="__main__":
    main()


