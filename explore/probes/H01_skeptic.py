"""H01 skeptic: does 'more donors beats more cells' survive (a) no penalty tuning and (b) no shared slide?

All arms use 3,000 training cells. Oracle penalty: best on the held-out donor, the same favour to every arm.
"""
import json

import numpy as np

from explore import data
from explore.swarm import RESULTS
from phase2.s10 import core

ARMS, SEEDS = {"2x1500": (2, 1500), "4x750": (4, 750), "8x375": (8, 375)}, 4


def main():
    from phase2.s09.prepare import row
    slide = {}
    for c in data.POOL:
        r = row(c)
        slide[c] = str(next((r[k] for k in ("tma", "slide", "TMA") if r.get(k)), "TMA5" if c.startswith("extra") else c))
    D = [data.load(c, "H01") for c in data.POOL]
    for d in D:
        d["full"] = data.scale(d["Y"][d["idx"]])
        d["B"], d["C"] = (data.scale(h[d["idx"]]) for h in data.halves(d["Y"]))
    out = {"any_slide": {}, "other_slides_only": {}}
    for t, test in enumerate(D):
        tr = [d for i, d in enumerate(D) if i != t]
        genes = np.argsort(-np.mean([(d["Y"] > 0).mean(0) for d in tr], 0))[:100]
        X = np.concatenate([d["X"] for d in tr])
        m, s = X.mean(0), X.std(0) + 1e-6
        V = np.linalg.eigh(np.cov(((X - m) / s).T))[1][:, ::-1][:, :512]
        B, C = test["B"][:, genes], test["C"][:, genes]
        rel = core.corr(B, C)
        ok = rel >= 0.05
        Zt = (test["X"] - m) / s @ V
        for mode in out:
            pool = [d for d in tr if mode == "any_slide" or slide[d["code"]] != slide[test["code"]]]
            res = {}
            for arm, (nd, nc) in ARMS.items():
                if nd > len(pool):
                    continue
                rs = []
                for k in range(SEEDS):
                    rng = np.random.default_rng((t, k))
                    A, c = 0, 0
                    for j in rng.choice(len(pool), nd, replace=False):
                        q = rng.choice(len(pool[j]["X"]), nc, replace=False)
                        z = core.centre((pool[j]["X"][q] - m) / s @ V)
                        A, c = A + z.T @ z, c + z.T @ core.centre(pool[j]["full"][q][:, genes].astype(float))
                    w, U = np.linalg.eigh(A)
                    best = max(float((((core.corr(P, B) + core.corr(P, C)) / 2)[ok] / np.sqrt(rel[ok])).mean())
                               for P in (Zt @ (U @ ((U.T @ c) / (np.maximum(w, 0) + a)[:, None])) for a in core.ALPHAS))
                    rs.append(best)
                res[arm] = float(np.mean(rs))
            out[mode][test["code"]] = res
        print(test["code"], slide[test["code"]], out["any_slide"][test["code"]], out["other_slides_only"][test["code"]], flush=True)
    summary = {}
    for mode, rows in out.items():
        for hi, lo in (("4x750", "2x1500"), ("8x375", "4x750"), ("8x375", "2x1500")):
            x = [r[hi] - r[lo] for r in rows.values() if hi in r]
            if len(x) >= 3:
                summary[f"{mode}: {hi} minus {lo}"] = data.donor_ci(x)
    (RESULTS / "H01.skeptic.json").write_text(json.dumps(dict(summary=summary, slide=slide, rows=out), indent=1) + "\n", encoding="utf-8")
    for k, v in summary.items():
        print(k, {a: round(b, 4) for a, b in v.items()})


if __name__ == "__main__":
    main()
