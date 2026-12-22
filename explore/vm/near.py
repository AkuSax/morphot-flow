"""H16: is the same-section lead only spatial nearness? Runs at home, one section at a time.

python near.py ENCODER_FOV OUT.json [FIRST STEP]
python near.py join OUT.json PART...

Readings of the card fixed before the first run:
- one model per arm, so its penalty is the H11 choice (whole test half, other studies) in every distance bin;
- "over 1 mm" is all test cells more than 1000 um from the nearest training cell; the four bins are shown beside it;
- the band is the interval covered by the patch block of H14 on the training side; band and patch are drawn 5 times and averaged.
"""
import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.spatial import cKDTree

import home
import ladder as L
from gap import table
from ladder import F, centre, corr, halves, solver, zscore
from surface import patch_cells

BINS = {"0-500": (0, 500), "500-1000": (500, 1000), "1000-2000": (1000, 2000), "2000+": (2000, np.inf), "1000+": (1000, np.inf)}
DRAWS, SIZES, MIN_BIN = 5, (300, 1000, 2000), 300


def run(enc, ids, log=print):
    T, rows = home.sums(enc), []
    for i in ids:
        s, t = home.section(i, enc), home.IDS.index(i)
        rng = np.random.default_rng(9000 + t)
        pool = [j for j in T if T[j]["study"] != s["study"]]
        measured = {g for j in pool for g in T[j]["col"]}
        Zp, yp, up = patch_cells(i, enc)
        for h, (tr, te) in enumerate(halves(s, "far")):
            if min(len(te), len(tr)) < L.MIN_TEST:
                continue
            rel = corr(s["B"][te].to(F), s["C"][te].to(F))
            good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
            if len(good) < L.MIN_GENES:
                continue
            col = [s["col"][g] for g in good]
            root, y = rel[col].sqrt(), s["y"][:, col].to(F)
            B, C = s["B"][:, col].to(F), s["C"][:, col].to(F)

            def score(W, rows=te):
                P = centre(s["Z"][rows]) @ W
                return ((corr(P, B[rows]) + corr(P, C[rows])) / 2 / root).mean(1).tolist()
            W0, W1 = home.pooled(T, pool, good), L.fit([(s, tr)], good)
            r = {"within": score(W1), "all_public": score(W0)}
            d = cKDTree(s["um"][tr]).query(s["um"][te])[0]
            count = {}
            for b, (lo, hi) in BINS.items():
                k = te[(d >= lo) & (d < hi)]
                count[b] = len(k)
                if len(k) >= MIN_BIN:
                    r[f"within|{b}"], r[f"all_public|{b}"] = score(W1, k), score(W0, k)

            def local(z, v):
                z, v = centre(z), zscore(v)
                best = int(corr(z @ W0, v).mean(1).argmax())
                return score(W0[best] + solver(z.T @ z, z.T @ (v - z @ W0[best])))
            ax = int(np.ptp(s["um"][:, 1]) > np.ptp(s["um"][:, 0]))
            side = s["um"][tr, ax]
            q = np.flatnonzero((up[:, ax] >= side.min()) & (up[:, ax] <= side.max()))
            if len(q) >= 1000:
                lo, hi = up[q, ax].min(), up[q, ax].max()
                band = tr[(side >= lo) & (side <= hi)]
                near = [q[np.argsort(((up[q] - up[c]) ** 2).sum(1))] for c in rng.choice(q, DRAWS)]
                mean = lambda f, xs: np.mean([f(x) for x in xs], 0).tolist()
                for n in SIZES:
                    if len(q) >= 0.75 * n:
                        r[f"patch_{n}"] = mean(lambda k: local(Zp[k[:n]], yp[k[:n]][:, col].to(F)), near)
                r["spread_300"] = mean(lambda k: local(s["Z"][k], y[k]), [rng.permutation(tr)[:300] for _ in range(DRAWS)])
                if len(band) >= 300:
                    r["band_300"] = mean(lambda k: local(s["Z"][k], y[k]), [rng.permutation(band)[:300] for _ in range(DRAWS)])
                count.update(band=len(band), band_um=float(hi - lo), to_test=float(np.abs(s["um"][te, ax][:, None] - np.array([lo, hi])).min()))
            rows.append(dict(id=i, study=s["study"], patient=s["patient"], organ=s["organ"], half=h, r=r, count=count))
        log(i, s["organ"], {k: round(max(v), 3) for k, v in rows[-1]["r"].items()} if rows else "", flush=True)
    return rows


def metrics(rows):
    """Bins use the penalty of the whole half: replace each bin's list by its value at that penalty."""
    whole = {}
    for a in ("within", "all_public"):
        for r in rows:
            other = [q["r"][a] for q in rows if q["study"] != r["study"]]
            whole[a, id(r)] = int(np.mean(other, 0).argmax())
    fixed = [dict(r, r={k: [v[whole[k.split("|")[0], id(r)]]] if "|" in k else v for k, v in r["r"].items()}) for r in rows]
    t = table(fixed)

    def gap(b, ss):
        return float(np.mean([t[f"within|{b}"][s] - t[f"all_public|{b}"][s] for s in ss]))
    ss = [s for s in t["within|0-500"] if s in t["within|1000+"]]
    out = dict(studies=len(ss), gap_under_500um=gap("0-500", ss), gap_over_1mm=gap("1000+", ss))
    out["gap_over_1mm_vs_under_500um"] = out["gap_over_1mm"] / out["gap_under_500um"]
    out["bins"] = {b: dict(studies=len(t[f"within|{b}"]), within=float(np.mean(list(t[f"within|{b}"].values()))),
                           all_public=float(np.mean(list(t[f"all_public|{b}"].values())))) for b in BINS if f"within|{b}" in t}
    arms = ["spread_300", "band_300", *(f"patch_{n}" for n in SIZES)]
    ps = [s for s in t["within"] if all(s in t[a] for a in arms)]
    v = {a: float(np.mean([t[a][s] for s in ps])) for a in ("within", "all_public", *arms)}
    closes = {a: (v[a] - v["all_public"]) / (v["within"] - v["all_public"]) for a in arms}
    out.update(patch_studies=len(ps), closes=closes, r=v, band300_minus_patch300=closes["band_300"] - closes["patch_300"],
               band300_minus_patch2000=closes["band_300"] - closes["patch_2000"])
    return out, t


if __name__ == "__main__":
    if sys.argv[1] == "join":
        rows = sum((json.loads(Path(p).read_text()) for p in sys.argv[3:]), [])
        m, t = metrics(rows)
        Path(sys.argv[2]).write_text(json.dumps(dict(metrics=m, table=t, rows=rows)))
        print(json.dumps(m, indent=1))
    else:
        first, step = (int(v) for v in sys.argv[3:5]) if len(sys.argv) > 3 else (0, 1)
        torch.set_num_threads(max(1, 16 // step // 2))
        Path(sys.argv[2]).write_text(json.dumps(run(sys.argv[1], home.IDS[first::step])))
