"""The two headline numbers with other frozen encoders, on HEST (merged units) and on the new sections. Written after H19 was read, so not a test:
same code, split, genes and pass numbers as confirm.py, only the features and their HEST penalties change.

python encoders.py hest ENC OUT PART N        rows of the HEST sections
python encoders.py new ENC OUT PART N         rows of the 39 new sections
python encoders.py check ENC HEST_ROWS NEW_ROWS ID ...   both halves of some sections in plain NumPy, prints differences only
python encoders.py report OUT ENC=HEST_PREFIX,NEW_PREFIX ...   needs every section exactly twice or as often as in the UNI2-h run
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np

import confirm
import home
from stats import units

PENALTY = 5                                              # START of confirm.py: the public model that local cells correct


def merged(enc):
    T = home.sums(enc)
    U = units(T)
    return {i: dict(t, study=U[i]) for i, t in T.items()}


def rows(kind, enc, ids):
    T, out = merged(enc), []
    for i in ids:
        s = dict(home.section(i, enc), study=T[i]["study"]) if kind == "hest" else confirm.new_section(i, enc)
        out += confirm.one(s, {j: t for j, t in T.items() if t["study"] != s["study"]}, arms=("within", "all_public", "diag", "coral", "adapted_300"))
        print(i, flush=True)
    return out


def ids(kind):
    return home.IDS if kind == "hest" else json.loads((confirm.NEW / "gate.json").read_text())["keep"]


def mean(rows, pen):
    """{arm: {unit: score}}: halves, sections, patients, units. pen: {arm: index} or {arm: {unit: index}}."""
    out = {}
    for a in ("within", "all_public", "diag", "coral", "adapted_300"):
        tree = {}
        for r in rows:
            k = pen[a][r["study"]] if isinstance(pen[a], dict) else pen[a]
            tree.setdefault(r["study"], {}).setdefault(r["patient"] or r["id"], {}).setdefault(r["id"], []).append(r["r"][a][k])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    return out


def boot(t, n=10_000):
    w, p, a = (np.array([t[k][u] for u in t["within"]]) for k in ("within", "all_public", "adapted_300"))
    i = np.random.default_rng(0).integers(len(w), size=(n, len(w)))
    w, p, a = (x[i].mean(1) for x in (w, p, a))
    return [np.percentile(x, [2.5, 97.5]).tolist() for x in (w / p, (a - p) / (w - p))]


def summary(t):
    m = {a: float(np.mean(list(v.values()))) for a, v in t.items()}
    ratio, closes = boot(t)
    gap = m["within"] - m["all_public"]
    return dict(units=len(t["within"]), r=m, ratio=m["within"] / m["all_public"], ratio_ci=ratio, closes_300=(m["adapted_300"] - m["all_public"]) / gap, closes_ci=closes,
                closes_diag=(m["diag"] - m["all_public"]) / gap, closes_coral=(m["coral"] - m["all_public"]) / gap,
                wins_same=float(np.mean([t["within"][u] > t["all_public"][u] for u in t["within"]])), wins_300=float(np.mean([t["adapted_300"][u] > t["all_public"][u] for u in t["within"]])),
                p_300=confirm.signflip([t["adapted_300"][u] - t["all_public"][u] for u in t["within"]]), table=t)


def report(out, jobs):
    want = {(r["id"], r["half"]) for r in json.loads((confirm.NEW / "H19.rows.json").read_text())["rows"]}
    res = {}
    for job in jobs:
        enc, stems = job.split("=")
        H, N = (sum((json.loads(p.read_text()) for p in sorted(Path(s).parent.glob(Path(s).name + "_*.json"))), []) for s in stems.split(","))
        hk, nk = ([(r["id"], r["half"]) for r in R] for R in (H, N))
        if len(set(hk)) != len(hk) or {i for i, _ in hk} != set(home.IDS) or len(hk) != 120 or sorted(nk) != sorted(want):
            raise ValueError(f"{enc}: sections missing or double")
        arms = ("within", "all_public", "diag", "coral", "adapted_300")
        best = lambda R: {a: int(np.mean([r["r"][a] for r in R], 0).argmax()) for a in arms}
        other = {u: best([r for r in H if r["study"] != u]) for u in {r["study"] for r in H}}
        res[enc] = dict(hest=summary(mean(H, {a: {u: other[u][a] for u in other} for a in arms})), new=summary(mean(N, best(H))), penalties=best(H))
        if not np.isfinite([res[enc][k][q] for k in ("hest", "new") for q in ("ratio", "closes_300")]).all():
            raise ValueError("not finite")
    Path(out).write_text(json.dumps(res, indent=1))
    for e, v in res.items():
        for k in ("hest", "new"):
            print(e, k, {q: np.round(v[k][q], 3).tolist() for q in ("units", "ratio", "ratio_ci", "closes_300", "closes_ci", "closes_diag", "closes_coral", "wins_same", "wins_300", "p_300")}, {a: round(x, 3) for a, x in v[k]["r"].items()})


def check(enc, hest, new, some):
    """Own normal equations per gene, np.corrcoef, loops over genes and draws. Two penalties of every arm but coral."""
    T = {j: dict(t, gram=t["gram"].numpy(), cross=t["cross"].numpy()) for j, t in merged(enc).items()}
    old = {(r["id"], r["half"]): r for s in (hest, new) for p in sorted(Path(s).parent.glob(Path(s).name + "_*.json")) for r in json.loads(p.read_text())}
    c = lambda x, y: np.corrcoef(x, y)[0, 1] if x.std() > 1e-12 and y.std() > 0 else 0.           # a gene without counts in training predicts nothing
    std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
    eye = np.eye(512)
    for i in some:
        s = home.section(i, enc) if i in home.IDS else confirm.new_section(i, enc)
        me = T[i]["study"] if i in T else s["study"]
        Z, B, C, y, um = s["Z"].numpy(), *(s[k].numpy().astype(float) for k in "BCy"), s["um"]
        pool = [t for t in T.values() if t["study"] != me]
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        cut = np.median(um[:, ax])
        low, high = np.flatnonzero(um[:, ax] < cut - 100), np.flatnonzero(um[:, ax] > cut + 100)
        spread, worst = Z.var(0), {}
        for h, (tr, te) in enumerate(((low, high), (high, low))):
            if (i, h) not in old:
                continue
            o = old[i, h]
            rng = np.random.default_rng([zlib.crc32(i.encode()), h])
            draws = [rng.permutation(tr)[:300] for _ in range(5)]
            rel = {g: c(B[te, k], C[te, k]) for g, k in s["col"].items() if B[te, k].std() > 0 and C[te, k].std() > 0}
            good = [g for g in s["genes"] if rel.get(g, 0) >= .10 and any(g in t["col"] for t in pool)]
            if good != o["genes"]:
                raise ValueError("other genes")
            for a in (4, 6):
                lam, got = 10. ** (a + 1), dict(within=[], all_public=[], diag=[], adapted_300=[])
                z1 = Z[tr] - Z[tr].mean(0)
                inv = {}
                for g in good:
                    k = s["col"][g]
                    r = lambda p: (c(p, B[te, k]) + c(p, C[te, k])) / 2 / np.sqrt(rel[g])
                    who = tuple(j for j, t in enumerate(pool) if g in t["col"])
                    if who not in inv:
                        f = {j: np.sqrt(spread / (np.diag(pool[j]["gram"]) / pool[j]["n"])) for j in who}
                        G = sum(pool[j]["gram"] for j in who)
                        inv[who] = f, np.linalg.inv(G + lam * eye), np.linalg.inv(G + 10. ** (PENALTY + 1) * eye), np.linalg.inv(sum(pool[j]["gram"] * np.outer(f[j], f[j]) for j in who) + lam * eye)
                    f, A, A5, D = inv[who]
                    x = sum(pool[j]["cross"][:, pool[j]["col"][g]] for j in who)
                    got["all_public"].append(r(Z[te] @ (A @ x)))
                    got["diag"].append(r(Z[te] @ (D @ sum(pool[j]["cross"][:, pool[j]["col"][g]] * f[j] for j in who))))
                    got["within"].append(r(Z[te] @ np.linalg.solve(z1.T @ z1 + lam * eye, z1.T @ std(y[tr, k]))))
                    w0, v = A5 @ x, []
                    for q in draws:
                        z = Z[q] - Z[q].mean(0)
                        v.append(r(Z[te] @ (w0 + np.linalg.solve(z.T @ z + lam * eye, z.T @ (std(y[q, k]) - z @ w0)))))
                    got["adapted_300"].append(np.mean(v))
                for q, v in got.items():
                    worst[q] = max(worst.get(q, 0), float(np.nan_to_num(abs(np.mean(v) - o["r"][q][a]), nan=np.inf)))
        print(enc, i, {q: f"{v:.1e}" for q, v in worst.items()}, flush=True)
        if not worst or not max(worst.values()) < 1e-5:
            raise ValueError("NumPy disagrees")


if __name__ == "__main__":
    a = sys.argv
    if a[1] in ("hest", "new"):
        Path(a[3]).write_text(json.dumps(rows(a[1], a[2], ids(a[1])[int(a[4])::int(a[5])])))
    elif a[1] == "check":
        check(a[2], a[3], a[4], a[5:])
    else:
        report(a[2], a[3:])
