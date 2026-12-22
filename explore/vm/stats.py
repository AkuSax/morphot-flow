"""W6: the main numbers under every reasonable way of counting. Runs at home.

python stats.py collect ENCODER_FOV DIR [FIRST STEP]    per gene and penalty: raw correlations and reliability of each arm
python stats.py report DIR OUT.json                     units, reliability cut-offs, raw against corrected, bootstrap over units
python stats.py test DIR ID                             one section against plain NumPy

Units: "merged" (default) counts all 10x datasets of one organ as one study, because they can share donors; the public pool then leaves
the whole unit out, not only the test dataset. "title" is the count by dataset title used in H11 to H15.
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
from confirm import aligned
from ladder import F, centre, corr, halves, solver, zscore

CUTS, LOW = (.05, .10, .15, .20, .25, .30), .05
ARMS = ("within", "all_public", "diag", "adapted_300", "alone_300")


def units(T):
    """{section: unit}; 10x datasets that share an organ are one unit, and so are organs that share a dataset."""
    unit = {}
    for i, t in T.items():
        unit.setdefault(f"10x|{t['organ']}" if i.startswith("TENX") else t["study"], set()).add(t["study"])
    groups = []
    for g in unit.values():
        hit = [x for x in groups if x & g]
        groups = [x for x in groups if not x & g] + [set().union(g, *hit)]
    return {i: next(sorted(g)[0] for g in groups if t["study"] in g) for i, t in T.items()}


def collect(enc, out, ids):
    T, out = home.sums(enc), Path(out)
    U = units(T)
    out.mkdir(parents=True, exist_ok=True)
    for i in ids:
        s, d = home.section(i, enc), {}
        pools = dict(title={j: t for j, t in T.items() if t["study"] != s["study"]}, merged={j: t for j, t in T.items() if U[j] != U[i]})
        same = pools["title"].keys() == pools["merged"].keys()
        measured = {g for t in pools["merged"].values() for g in t["col"]}
        rng = np.random.default_rng(2000 + home.IDS.index(i))
        for h, (tr, te) in enumerate(halves(s, "far")):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            rel = corr(s["B"][te].to(F), s["C"][te].to(F))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= LOW and g in measured]
            col = [s["col"][g] for g in good]
            Z, B, C, y = centre(s["Z"][te]), s["B"][te][:, col].to(F), s["C"][te][:, col].to(F), s["y"][:, col].to(F)

            def score(W):
                P = Z @ W
                return torch.stack([(corr(P, B) + corr(P, C)) / 2, corr(P, y[te])]).numpy().astype(np.float32)
            p = rng.permutation(tr)[:300]
            z, v = centre(s["Z"][p]), zscore(y[p])
            d[f"{h}|within"], d[f"{h}|alone_300"] = score(L.fit([(s, tr)], good)), score(solver(z.T @ z, z.T @ v))
            for k, pool in pools.items():
                if k == "merged" and same:
                    for a in ("all_public", "diag", "adapted_300"):
                        d[f"{h}|{a}|merged"] = d[f"{h}|{a}|title"]
                    continue
                W0 = home.pooled(pool, list(pool), good)
                best = int(corr(z @ W0, v).mean(1).argmax())
                d[f"{h}|all_public|{k}"] = score(W0)
                d[f"{h}|diag|{k}"] = score(home.pooled(aligned(pool, s, "diag"), list(pool), good))
                d[f"{h}|adapted_300|{k}"] = score(W0[best] + solver(z.T @ z, z.T @ (v - z @ W0[best])))
            d[f"{h}|rel"], d[f"{h}|genes"] = rel[col].numpy(), np.array(good)
        np.savez_compressed(out / f"{i}.npz", study=s["study"], organ=s["organ"], patient=s["patient"] or "", unit=U[i], **d)
        print(i, s["organ"], flush=True)


def load(folder):
    R = []
    for p in sorted(Path(folder).glob("*.npz")):
        z = np.load(p)
        for h in "01":
            if f"{h}|rel" in z:
                R.append(dict(id=p.stem, half=h, study=str(z["study"]), unit=str(z["unit"]), organ=str(z["organ"]), patient=str(z["patient"]) or p.stem,
                              rel=z[f"{h}|rel"], r={k[2:]: z[k] for k in z.files if k.startswith(h + "|") and k[2:] not in ("rel", "genes")}))
    return R


def table(R, unit, cut, kind, min_genes=15):
    """{arm: {unit: mean}}. kind: corrected (halves over root reliability), half (halves, raw), full (all counts, raw)."""
    rows = []
    for x in R:
        ok = x["rel"] >= cut
        if ok.sum() < min_genes:
            continue
        r = {}
        for a in ARMS:
            v = x["r"].get(a, x["r"].get(f"{a}|{unit}"))
            v = v[1] if kind == "full" else v[0] / np.sqrt(x["rel"]) if kind == "corrected" else v[0]
            r[a] = v[:, ok].mean(1)
        rows.append(dict(x, r=r, u=x["unit"] if unit == "merged" else x["study"]))
    out = {}
    for a in ARMS:
        tree = {}
        for x in rows:                                  # penalty from the other units, as in H11
            best = int(np.mean([q["r"][a] for q in rows if q["u"] != x["u"]], 0).argmax())
            tree.setdefault(x["u"], {}).setdefault(x["patient"], {}).setdefault(x["id"], []).append(x["r"][a][best])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    genes = [int((x["rel"] >= cut).sum()) for x in rows]
    return out, dict(units=len(out["within"]), sections=len({x["id"] for x in rows}), median_genes=float(np.median(genes)))


def summary(t, draws=10000):
    us = sorted(t["within"])
    v = np.array([[t[a][u] for u in us] for a in ARMS])
    k = np.random.default_rng(0).integers(len(us), size=(draws, len(us)))
    b = v[:, k].mean(2)                                 # arms x draws

    def stat(m):
        w, p, d, a, o = m
        return dict(ratio=w / p, gap=w - p, closes_300=(a - p) / (w - p), closes_diag=(d - p) / (w - p), alone_300=(o - p) / (w - p))
    point, boot = stat(v.mean(1)), stat(b)
    return dict(r=dict(zip(ARMS, v.mean(1).tolist())), wins_300=float((v[3] > v[1]).mean()),
                **{k_: dict(value=float(point[k_]), low=float(np.quantile(boot[k_], .025)), high=float(np.quantile(boot[k_], .975))) for k_ in point})


def report(folder, out):
    R, res = load(folder), []
    for unit in ("merged", "title"):
        for cut in CUTS:
            for kind in ("corrected", "full"):
                t, n = table(R, unit, cut, kind)
                res.append(dict(unit=unit, cut=cut, kind=kind, **n, **summary(t), table=t if cut == .10 else None))
    main = next(x for x in res if (x["unit"], x["cut"], x["kind"]) == ("merged", .10, "corrected"))
    Path(out).write_text(json.dumps(dict(metrics={k: v for k, v in main.items() if k != "table"}, rows=res), indent=1))
    for x in res:
        print(x["unit"], x["cut"], x["kind"], x["units"], "genes", x["median_genes"], {k: [round(q, 2) for q in x[k].values()] for k in ("ratio", "closes_300", "closes_diag")}, "wins", round(x["wins_300"], 2))


def test(folder, i):
    """The merged public arm and the correction, written out in NumPy for one half."""
    z, s, T = np.load(Path(folder) / f"{i}.npz"), home.section(i, "uni2h_56"), home.sums("uni2h_56")
    U = units(T)
    tr, te = halves(s, "far")[0]
    genes, a, big = [str(g) for g in z["0|genes"]], 4, 0
    pick = np.random.default_rng(0).permutation(len(genes))[:12]
    c = lambda x, y: np.corrcoef(x, y)[0, 1]
    Z = s["Z"].numpy()[te]
    for k in pick:
        g = genes[k]
        j = s["col"][g]
        who = [t for q, t in T.items() if U[q] != U[i] and g in t["col"]]
        w = np.linalg.solve(sum(t["gram"].numpy() for t in who) + L.ALPHAS[a] * np.eye(512), sum(t["cross"].numpy()[:, t["col"][g]] for t in who))
        B, C, y = (s[q].numpy()[te, j].astype(float) for q in "BCy")
        mine = np.array([(c(Z @ w, B) + c(Z @ w, C)) / 2, c(Z @ w, y)])
        big = max(big, np.abs(mine - z["0|all_public|merged"][:, a, k]).max(), abs(c(B, C) - z["0|rel"][k]))
    print(i, "largest difference", f"{big:.1e}")


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "collect":
        first, step = (int(v) for v in a[4:6]) if len(a) > 5 else (0, 1)
        collect(a[2], a[3], home.IDS[first::step])
    elif a[1] == "report":
        report(a[2], a[3])
    else:
        test(a[2], a[3])
