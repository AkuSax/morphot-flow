"""H19, the confirmation: new sections against the 60 HEST sections, every choice fixed on HEST. Runs at home.

python confirm.py check N                     the same code on N HEST sections against the stored H12 rows
python confirm.py calibrate PART [FIRST STEP] rows of all HEST sections, leaving each study out, to fix one penalty per arm
python confirm.py project FEATURES            raw UNI2-h features of new sections -> the 512 HEST components
python confirm.py run OUT.json                scores all sections that passed gate.py, once

No choice sees test RNA: the public model that 300 cells correct is the one with the HEST penalty, the residual penalty is the HEST one,
and the cells are drawn from the section name alone, five times. H12 picked the public penalty on the local cells and drew once.
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import home
import ladder as L
from ladder import F, centre, corr, halves, solver, zscore

NEW = home.HOME.parent / "new"
NS, DRAWS, START = (30, 100, 300, 1000, 3000), 5, 5         # START: index of the all_public penalty over all HEST rows of H12
ENC = "uni2h_56"
ARMS = ("within", "all_public", "diag", "coral", *(f"adapted_{n}" for n in NS))


def penalties(rows=None):
    """Best penalty of every arm over all HEST rows, as gap.table chooses it on other studies."""
    rows = rows or sum((json.loads(p.read_text()) for p in sorted((home.HOME.parent / "paper").glob("calibrate_*.json"))), [])
    if len({r["id"] for r in rows}) != 60:
        raise ValueError("calibration is not complete")
    return {a: int(np.mean([r["r"][a] for r in rows if a in r["r"]], 0).argmax()) for a in ARMS}


def root(M, power, eps=1e-2):
    w, U = torch.linalg.eigh(M + eps * M.diagonal().mean() * torch.eye(len(M), dtype=F))
    return (U * w.clamp_min(1e-12) ** power) @ U.T


def aligned(T, s, kind):
    """Public sums moved to this section's feature spread (diag) or covariance (coral). Uses its images, never its RNA."""
    z = centre(s["Z"])
    cov = z.T @ z / len(z)
    out = {}
    for j, t in T.items():
        c = t["gram"] / t["n"]
        if kind == "diag":
            r = (cov.diagonal() / c.diagonal()).sqrt()
            out[j] = dict(t, gram=t["gram"] * r * r[:, None], cross=t["cross"] * r[:, None])
        else:
            M = root(c, -0.5) @ root(cov, 0.5)
            out[j] = dict(t, gram=M.T @ t["gram"] @ M, cross=M.T @ t["cross"])
    return out


def one(s, T, arms=ARMS, h12=None):
    """Rows for both halves of a section. T holds the sums of the public sections, none of this study.

    h12: seed of the old procedure (penalty of the public model chosen on the local cells, one draw), for check() only.
    """
    rows, who = [], list(T)
    old = np.random.default_rng(h12)
    measured = {g for t in T.values() for g in t["col"]}
    moved = {k: aligned(T, s, k) for k in ("diag", "coral") if k in arms}
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rng = np.random.default_rng([zlib.crc32(s["id"].encode()), h])
        draws = [rng.permutation(tr) for _ in range(DRAWS)]            # drawn before anything is known about the test RNA
        rel = corr(s["B"][te].to(F), s["C"][te].to(F))
        good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in measured]
        if len(good) < L.MIN_GENES:
            continue
        col = [s["col"][g] for g in good]
        rt, Z = rel[col].sqrt(), centre(s["Z"][te])
        B, C, y = s["B"][te][:, col].to(F), s["C"][te][:, col].to(F), s["y"][:, col].to(F)

        def score(W):
            P = Z @ W
            return ((corr(P, B) + corr(P, C)) / 2 / rt).mean(1).tolist()
        W0 = home.pooled(T, who, good)
        r = {"within": score(L.fit([(s, tr)], good)), "all_public": score(W0)}
        r.update({k: score(home.pooled(t, who, good)) for k, t in moved.items()})
        if h12 is not None:
            draws = [old.permutation(tr)]
        for n in NS:
            if n <= len(tr) and f"adapted_{n}" in arms:
                got = []
                for p in draws:
                    z, v = centre(s["Z"][p[:n]]), zscore(y[p[:n]])
                    k = START if h12 is None else int(corr(z @ W0, v).mean(1).argmax())
                    got.append(score(W0[k] + solver(z.T @ z, z.T @ (v - z @ W0[k]))))
                r[f"adapted_{n}"] = np.mean(got, 0).tolist()
        rows.append(dict(id=s["id"], study=s["study"], patient=s["patient"], organ=s["organ"], half=h, genes=good, rel=float(rel[col].median()),
                         n_train=len(tr), n_test=len(te), r=r))
    return rows


def new_section(i, enc=ENC):
    """home.section for the new data, seeded by the section name."""
    from scipy import sparse
    X = NEW / "x"
    info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
    keep = ~z["dense"]
    Y = sparse.load_npz(X / f"{i}.counts.npz")[np.flatnonzero(keep)].toarray()
    B = np.random.default_rng([zlib.crc32(i.encode()), 9]).binomial(Y, 0.5)
    s = dict(id=i, study=info["study"], organ=info["organ"], um=z["um"][keep], genes=[str(g) for g in z["genes"]], patient=f"{info['study']}|{info['patient']}",
             Z=torch.tensor(np.load(NEW / f"features/{enc}/{i}.npy")[keep]).to(F), y=torch.tensor(L.scale(Y)),
             B=torch.tensor(L.scale(B)), C=torch.tensor(L.scale(Y - B)))
    s["col"] = {g: j for j, g in enumerate(s["genes"])}
    return s


def table(rows, pen):
    """Study means: halves, sections, patients, studies. The penalty of each arm comes from HEST."""
    out = {}
    for a in ARMS:
        tree = {}
        for r in rows:
            if a in r["r"]:
                tree.setdefault(r["study"], {}).setdefault(r["patient"], {}).setdefault(r["id"], []).append(r["r"][a][pen[a]])
        out[a] = {u: float(np.mean([np.mean([np.mean(h) for h in p.values()]) for p in ps.values()])) for u, ps in tree.items()}
    return out


def signflip(d):
    """One-sided exact test that the mean of d is above zero."""
    d = np.asarray(d, float)
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((signs @ d >= d.sum() - 1e-12).mean())


def metrics(t):
    """The frozen rule uses the first six numbers. The rest is secondary."""
    ss = sorted(u for u in t["within"] if all(u in t[a] for a in ("all_public", "diag", "coral", "adapted_300")))
    v = {a: np.array([t[a][u] for u in ss]) for a in ("within", "all_public", "diag", "coral", "adapted_300")}
    if not all(np.isfinite(x).all() for x in v.values()):
        raise ValueError("a score is not finite")

    def ratio(k):
        w, p, d, c, a = (x[k].mean() for x in v.values())
        return dict(within_over_public=float(w / p), local_300_closes=float((a - p) / (w - p)), diag_closes=float((d - p) / (w - p)), coral_closes=float((c - p) / (w - p)))
    every = np.arange(len(ss))
    loo = [ratio(np.delete(every, k)) for k in every] if len(ss) > 2 else []
    return dict(studies=len(ss), gap=float((v["within"] - v["all_public"]).mean()), **ratio(every), local_300_beats_public_p=signflip(v["adapted_300"] - v["all_public"]),
                within_beats_public_p=signflip(v["within"] - v["all_public"]), within_beats_public_frac=float((v["within"] > v["all_public"]).mean()),
                leave_one_study_out={k: [min(x[k] for x in loo), max(x[k] for x in loo)] for k in loo[0]} if loo else {},
                r={a: float(x.mean()) for a, x in v.items()}, by_study={u: {a: float(v[a][k]) for a in v} for k, u in enumerate(ss)})


def check(n):
    """Must repeat the stored GPU rows of H12, and the correlation must equal plain NumPy."""
    old, worst = json.loads((home.HOME / "runs/H12.rows.json").read_text()), {}
    T = home.sums("uni2h_56")
    for i in home.IDS[:: max(len(home.IDS) // n, 1)]:
        s = home.section(i, "uni2h_56")
        for r in one(s, {j: t for j, t in T.items() if t["study"] != s["study"]}, h12=2000 + home.IDS.index(i)):
            o = next(q for q in old if q["id"] == i and q["half"] == r["half"])
            for a, v in r["r"].items():
                worst[a] = max(worst.get(a, 0), float(np.abs(np.array(v) - o["r"][a]).max()))
        print(i, {a: round(v, 6) for a, v in worst.items()}, flush=True)
    rng = np.random.default_rng(0)
    P, Q = rng.normal(size=(50, 7)), rng.normal(size=(50, 7))
    plain = np.array([np.corrcoef(P[:, k], Q[:, k])[0, 1] for k in range(7)])
    print("corr against NumPy", float(np.abs(corr(torch.tensor(P), torch.tensor(Q)).numpy() - plain).max()))
    from itertools import product
    d = rng.normal(.3, 1, 8)
    print("sign flip against loop", signflip(d), np.mean([np.dot(q, d) >= d.sum() - 1e-12 for q in product((1, -1), repeat=8)]))
    if max(worst.values()) > 2e-5:
        raise ValueError("does not repeat H12")


def calibrate(out, ids):
    T, rows = home.sums(ENC), []
    for i in ids:
        s = home.section(i, ENC)
        rows += one(s, {j: t for j, t in T.items() if t["study"] != s["study"]})
        print(i, flush=True)
    Path(out).write_text(json.dumps(rows))


def project(feats):
    b = np.load(home.HOME / f"features/{ENC}/basis.npz")
    out = NEW / f"features/{ENC}"
    out.mkdir(parents=True, exist_ok=True)
    for p in sorted(Path(feats).glob("N*.npy")):
        np.save(out / p.name, ((np.load(p).astype(np.float64) - b["mean"]) / b["sd"] @ b["V"]).astype(np.float16))


def run(out):
    gate, T, rows, pen = json.loads((NEW / "gate.json").read_text()), home.sums(ENC), [], penalties()
    if len(T) != 60 or Path(out).exists():
        raise ValueError("the pool must be the 60 HEST sections, and the test runs once")
    empty = []
    for i in gate["keep"]:
        got = one(new_section(i), T)
        rows += got
        empty += [i] if len(got) < 2 else []
        print("done", i, len(got), "halves", flush=True)              # no score is shown before the end
    t = table(rows, pen)
    Path(out).write_text(json.dumps(dict(metrics=metrics(t), table=t, penalties=pen, fewer_than_two_halves=empty, rows=rows)))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "check":
        check(int(a[2]))
    elif a[1] == "calibrate":
        first, step = (int(v) for v in a[3:5]) if len(a) > 4 else (0, 1)
        calibrate(a[2], home.IDS[first::step])
    elif a[1] == "project":
        project(a[2])
    else:
        run(a[2])
