"""H14: is one small patch of measured cells enough to correct the public model, or must cells be spread out?

python patch.py DATA FEATURES ENCODER_FOV OUT.json [--sham]
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

import ladder as L
from gap import table
from ladder import centre, corr, halves, solver, take, zscore

SIZES, SPOTS = (300, 1000, 2000), 8


def spots(p, n, rng):
    """n cells in SPOTS clumps of near neighbours."""
    left, out = np.ones(len(p), bool), []
    for c in p[rng.permutation(len(p))[:SPOTS]]:
        d = np.where(left, ((p - c) ** 2).sum(1), np.inf)
        k = np.argsort(d)[:n // SPOTS]
        left[k] = False
        out.append(k)
    return np.concatenate(out)


def run(S, log=print):
    L.stack(S)
    rows = []
    for t, s in enumerate(S):
        rng = np.random.default_rng(3000 + t)
        pool = [x for x in S if x["study"] != s["study"]]
        measured = {g for x in pool for g in x["col"]}
        for h, (tr, te) in enumerate(halves(s, "far")):
            ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
            a = s["up"][:, ax]
            q = np.flatnonzero((a >= s["um"][tr, ax].min()) & (a <= s["um"][tr, ax].max()))     # patch cells on the training side
            if min(len(te), len(tr)) < L.MIN_TEST or len(q) < 1000:
                continue
            rel = corr(take(s, te, s["genes"], "B"), take(s, te, s["genes"], "C"))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
            if len(good) < L.MIN_GENES:
                continue
            rt = rel[[s["col"][g] for g in good]].sqrt()
            Z, B, C = centre(s["Z"][te]), take(s, te, good, "B"), take(s, te, good, "C")

            def score(W):
                P = Z @ W
                return ((corr(P, B) + corr(P, C)) / 2 / rt).mean(1).tolist()
            W0 = L.pooled(pool, good, None, rng)
            res = {"within": score(L.fit([(s, tr)], good)), "all_public": score(W0)}

            def local(name, z, y):
                z, y = centre(z), zscore(y)
                best = int(corr(z @ W0, y).mean(1).argmax())
                res[name] = score(W0[best] + solver(z.T @ z, z.T @ (y - z @ W0[best])))
                res[name + "_alone"] = score(solver(z.T @ z, z.T @ y))
            cols = [s["col"][g] for g in good]
            for n in SIZES:
                r = rng.permutation(tr)[:n]
                local(f"spread_{n}", s["Z"][r], take(s, r, good))
                r = tr[spots(s["um"][tr], n, rng)]
                local(f"spots_{n}", s["Z"][r], take(s, r, good))
                near = s["up"][q]
                r = q[np.argsort(((near - near[rng.integers(len(q))]) ** 2).sum(1))[:n]]
                if len(r) == min(n, len(q)) and len(r) >= 0.75 * n:
                    local(f"patch_{n}", s["Zp"][r], s["yp"][r][:, cols].to(L.F))
            size = float(np.ptp(s["up"][q], 0).max())
            rows.append(dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=h, r=res, patch_um=size, patch_cells=len(q)))
        log(s["id"], s["organ"], {k: round(max(v), 3) for k, v in (rows[-1]["r"] if rows else {}).items()}, flush=True)
    return rows


def metrics(t):
    names = [f"{k}_{n}" for k in ("spread", "spots", "patch") for n in SIZES]
    ss = [s for s in t["within"] if all(s in t[a] for a in names)]
    m = {a: np.array([t[a][s] for s in ss]) for a in ("within", "all_public", *names, *(a + "_alone" for a in names))}
    gap = m["within"].mean() - m["all_public"].mean()
    closes = {a: float((m[a].mean() - m["all_public"].mean()) / gap) for a in m if a not in ("within", "all_public")}
    return dict(studies=len(ss), gap=float(gap), patch_closes=closes["patch_2000"], patch_helps_frac=float((m["patch_2000"] > m["all_public"]).mean()),
                spread_minus_patch=closes["spread_2000"] - closes["patch_2000"], closes=closes, r={a: float(v.mean()) for a, v in m.items()})


if __name__ == "__main__":
    data, feats, enc, out = sys.argv[1:5]
    rows = run(L.load(data, Path(feats) / enc, "--sham" in sys.argv, patch=True))
    t = table(rows)
    Path(out).write_text(json.dumps(dict(encoder=enc, metrics=metrics(t), table=t)))
    Path(out).with_suffix(".rows.json").write_text(json.dumps(rows))
    print("patch width um, median", np.median([r["patch_um"] for r in rows]), "cells", np.median([r["patch_cells"] for r in rows]))
    print(json.dumps(metrics(t), indent=1))
