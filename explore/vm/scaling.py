"""H15: accuracy against the number of public studies, on genes that at least 16 other studies measured.

python scaling.py DATA FEATURES ENCODER_FOV OUT.json [--sham]
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

import ladder as L
from gap import table
from ladder import DEV, centre, corr, halves, solver, take, zscore

KS, ORDERS, LOCAL = (1, 2, 4, 8, 16), 3, (100, 300, 1000)


def run(S, log=print):
    L.stack(S)
    T, rows = S[0]["all"], []
    studies = sorted({s["study"] for s in S})
    secs = {u: [j for j, s in enumerate(S) if s["study"] == u] for u in studies}
    for t, s in enumerate(S):
        rng = np.random.default_rng(4000 + t)
        has = {g: [u for u in studies if u != s["study"] and any(g in S[j]["col"] for j in secs[u])] for g in s["genes"]}
        orders = [rng.permutation([u for u in studies if u != s["study"]]).tolist() for _ in range(ORDERS)]
        for h, (tr, te) in enumerate(halves(s, "far")):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            rel = corr(take(s, te, s["genes"], "B"), take(s, te, s["genes"], "C"))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and len(has[g]) >= KS[-1]]
            if len(good) < L.MIN_GENES:
                continue
            rt = rel[[s["col"][g] for g in good]].sqrt()
            Z, B, C = centre(s["Z"][te]), take(s, te, good, "B"), take(s, te, good, "C")

            def score(W):
                P = Z @ W
                return ((corr(P, B) + corr(P, C)) / 2 / rt).mean(1).tolist()

            def public(k, order):
                groups, at = {}, {g: j for j, g in enumerate(good)}
                for g in good:
                    who = [u for u in order if u in has[g]][:k]
                    groups.setdefault(tuple(sorted(j for u in who for j in secs[u] if g in S[j]["col"])), []).append(g)
                W = torch.zeros(len(L.ALPHAS), Z.shape[1], len(good), device=DEV, dtype=L.F)
                for who, gs in groups.items():
                    j, c = torch.tensor(who, device=DEV), torch.tensor([T["at"][g] for g in gs], device=DEV)
                    W[:, :, [at[g] for g in gs]] = solver(T["gram"][j].sum(0), T["cross"][j][:, :, c].sum(0))
                return W
            res = {f"studies_{k}": np.mean([score(public(k, o)) for o in orders], 0).tolist() for k in KS}
            W0 = public(None, orders[0])
            res["studies_all"], res["within"] = score(W0), score(L.fit([(s, tr)], good))
            p = rng.permutation(tr)
            for q in LOCAL:
                z, y = centre(s["Z"][p[:q]]), zscore(take(s, p[:q], good))
                best = int(corr(z @ W0, y).mean(1).argmax())
                res[f"local_{q}"] = score(W0[best] + solver(z.T @ z, z.T @ (y - z @ W0[best])))
            rows.append(dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=h, r=res,
                             genes=len(good), n_all=float(np.mean([len(has[g]) for g in good]))))
        log(s["id"], s["organ"], {k: round(max(v), 3) for k, v in (rows[-1]["r"] if rows else {}).items()}, flush=True)
    return rows


def metrics(t, rows):
    m = {a: float(np.mean(list(v.values()))) for a, v in t.items()}
    double, local = m["studies_16"] - m["studies_8"], m["local_300"] - m["studies_all"]
    ss = list(t["within"])
    up = np.mean([t["local_300"][s] - t["studies_all"][s] > t["studies_16"][s] - t["studies_8"][s] for s in ss])
    return dict(studies=len(ss), genes=float(np.mean([r["genes"] for r in rows])), n_all=float(np.mean([r["n_all"] for r in rows])),
                last_doubling_gain=double, local_300_gain=local, local_300_in_doublings=local / max(double, 1e-9),
                doublings_to_close=(m["within"] - m["studies_all"]) / max(double, 1e-9), local_wins_frac=float(up), r=m)


if __name__ == "__main__":
    data, feats, enc, out = sys.argv[1:5]
    rows = run(L.load(data, Path(feats) / enc, "--sham" in sys.argv))
    t = table(rows)
    Path(out).write_text(json.dumps(dict(encoder=enc, metrics=metrics(t, rows), table=t)))
    Path(out).with_suffix(".rows.json").write_text(json.dumps(rows))
    print(json.dumps(metrics(t, rows), indent=1))
