"""POST HOC (chosen after seeing top genes): is the signal carried by other lineages' marker genes?

python -B -m phase2.s10.posthoc
"""
import json
import pickle

import numpy as np

from phase2.s09.prepare import CLEAN, ROOT
from phase2.s10 import core

EPITHELIAL = {"AT2", "AT1", "secretory", "ciliated", "basal", "epithelial_other"}


def main():
    with open(ROOT / "local/phase2/s10/rows.pkl", "rb") as f:
        d = pickle.load(f)
    genes = [str(g) for g in d["genes"]]
    group = lambda name: "epithelial" if name in EPITHELIAL else name
    owners = {}
    for name, markers in core.MARKERS.items():
        for g in markers.split():
            owners.setdefault(g, set()).add(group(name))
    out = {}
    for kind in ("own_lineage_marker", "other_lineage_marker", "not_a_marker"):
        donors = []
        for donor in CLEAN:
            seeds = []
            for seed in range(5):
                per_type = []
                for r in d["rows"]["both"]:
                    if r["donor"] != donor or r["seed"] != seed or not len(r["genes"]):
                        continue
                    me = group(core.TYPES[r["type"]])
                    kinds = ["not_a_marker" if genes[g] not in owners else
                             "own_lineage_marker" if me in owners[genes[g]] else "other_lineage_marker"
                             for g in r["genes"]]
                    m = np.array([k == kind for k in kinds])
                    if m.any():
                        v = dict(r=r["r"][m].mean(), rel=r["rel"][m].mean(), pairs=m.sum())
                        if "r_swap" in r:
                            v.update(sub=r["r_sub"][m].mean(), swap=r["r_swap"][m].mean())
                        per_type.append(v)
                if per_type:
                    seeds.append({k: np.mean([v[k] for v in per_type if k in v])
                                  for k in ("r", "rel", "pairs", "sub", "swap")})
            donors.append({k: float(np.mean([s[k] for s in seeds])) for k in seeds[0]})
        ceiling = [np.sqrt(max(v["rel"], 0)) for v in donors]
        out[kind] = dict(r=core.t_summary([v["r"] for v in donors]), ceiling=float(np.mean(ceiling)),
                         ratio=core.t_summary([v["r"] / c for v, c in zip(donors, ceiling)]),
                         r_sub=float(np.mean([v["sub"] for v in donors])),
                         r_swap=float(np.mean([v["swap"] for v in donors])),
                         pairs=float(np.mean([v["pairs"] for v in donors])))
    (ROOT / "phase2/s10/posthoc.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))


def sanity():
    """Typing check on seed 0: share of held-out molecules (B and C) from each lineage's markers, by type."""
    from phase2.s10 import run
    genes, data = run.load()
    share = np.zeros((len(core.TYPES), len(core.TYPES)))
    n = np.zeros(len(core.TYPES))
    for c in CLEAN:
        T, B, C = core.thirds(data[c]["Y"], run.rng("thin", c, 0))
        lab = core.assign(T, genes)
        H = (B + C).astype(float)
        H /= np.maximum(H.sum(1, keepdims=True), 1)
        M = np.stack([H[:, [genes.index(g) for g in m.split() if g in genes]].sum(1)
                      for m in core.MARKERS.values()], 1)
        for t in range(len(core.TYPES)):
            share[t] += M[lab == t].sum(0)
            n[t] += (lab == t).sum()
    share /= n[:, None]
    out = {}
    for i, t in enumerate(core.TYPES):
        other = share[i].copy()
        other[i] = -1
        out[t] = dict(own=float(share[i, i]), largest_other=float(other.max()),
                      largest_other_type=core.TYPES[int(other.argmax())])
    (ROOT / "phase2/s10/typing_check.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for t, v in out.items():
        print(t, round(v["own"], 3), round(v["largest_other"], 3), v["largest_other_type"])


if __name__ == "__main__":
    main()
    sanity()
