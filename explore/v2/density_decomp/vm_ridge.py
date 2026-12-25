"""CPU public ridge refit. Reuse the archived same-section maps unchanged."""
import json
import os
from collections import Counter, defaultdict
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import sparse
from scipy.linalg import solve
import decomp as D

O = Path(os.environ.get("P1", "/ssd/p1"))
LAM = (1., 10**.5, 10.)
TARGETS = ("raw", "cp")


def prepare(study, x, counts, genes, total, grid):
    x = np.asarray(x, float)
    mean = x.mean(0)
    xc = x - mean
    y = [D.raw_target(counts), D.cp100_target(counts, total)]
    z = [D.centre(v) / np.maximum(v.std(0), 1e-9) for v in y]
    # Spatial variability is the fraction of variance between 500 um blocks.
    _, b = np.unique(grid // 5, axis=0, return_inverse=True)
    b = b.ravel()
    H = sparse.csr_matrix((np.ones(len(b)), (b, np.arange(len(b)))))
    spatial = ((H @ z[0])**2 / np.bincount(b)[:, None]).sum(0) / len(b)
    stats = np.stack([counts.mean(0), (counts > 0).mean(0), spatial], 1)
    return dict(study=study, x=x, mean=mean, var=x.var(0), gram=xc.T @ xc / len(x),
                cross=xc.T @ np.hstack(z) / len(x), y=y, stats=stats,
                col={g: j for j, g in enumerate(genes)})


def fit(train, genes, penalties):
    """Remove section intercepts for slopes. Apply a common training intercept at inference."""
    mean = np.mean([s["mean"] for s in train.values()], 0)
    sd = np.maximum(np.sqrt(np.mean([s["var"] for s in train.values()], 0)), 1e-6)
    groups = defaultdict(list)
    for j, g in enumerate(genes):
        who = tuple(i for i, s in train.items() if g in s["col"])
        if not who:
            raise ValueError(g)
        groups[who].append(j)
    weights = np.empty((len(penalties), 2, len(sd), len(genes)))
    stats = np.empty((len(genes), 3))
    for who, jj in groups.items():
        n = Counter(train[i]["study"] for i in who)
        gram = np.zeros((len(sd), len(sd)))
        cross = np.zeros((len(sd), 2 * len(jj)))
        info = np.zeros((len(jj), 3))
        for i in who:
            s = train[i]
            w = 1 / len(n) / n[s["study"]]
            c = np.array([s["col"][genes[j]] for j in jj])
            gram += w * s["gram"]
            cross += w * s["cross"][:, np.r_[c, c + len(s["col"])]]
            info += w * s["stats"][c]
        stats[jj] = info
        gram /= np.outer(sd, sd)
        cross /= sd[:, None]
        for lam in sorted(set(np.ravel(penalties))):
            A = gram.copy()
            A.flat[::len(sd)+1] += lam
            coef = np.hsplit(solve(A, cross, assume_a="pos"), 2)
            for l, pair in enumerate(penalties):
                for t in range(2):
                    if pair[t] == lam:
                        weights[l, t][:, jj] = coef[t]
    return mean, sd, weights, stats


def outer(data, held, genes):
    train = {i: s for i, s in data.items() if s["study"] != held}
    curves = {}
    for val in sorted({s["study"] for s in train.values()}):
        inner = {i: s for i, s in train.items() if s["study"] != val}
        valid = [s for s in train.values() if s["study"] == val]
        available = set().union(*(s["col"] for s in inner.values()))
        gg = sorted(available.intersection(set().union(*(s["col"] for s in valid))))
        if not gg:
            continue
        m, sd, W, _ = fit(inner, gg, [(l, l) for l in LAM])
        scores = []
        for s in valid:
            cols = [(j, s["col"][g]) for j, g in enumerate(gg) if g in s["col"]]
            if not cols:
                continue
            a, b = map(list, zip(*cols))
            x = (s["x"] - m) / sd
            scores.append([[D.pearson(x @ w[t][:, a], s["y"][t][:, b]).mean()
                            for t in range(2)] for w in W])
        curves[val] = np.mean(scores, 0).tolist()
    pick = np.asarray(LAM)[np.mean(list(curves.values()), 0).argmax(0)].tolist()
    return pick, curves, fit(train, genes, [pick, (1., 1.)])


def main():
    import yaml
    meta = json.loads((O / "sections.json").read_text())
    vocab = set(yaml.safe_load(Path(os.environ["MOLF_GENES"]).read_text())["genes"])
    def read(i):
        q = dict(np.load(O / f"spots/{i}.npz"))
        X = sparse.load_npz(O / f"spots/{i}.counts.npz")
        assert np.array_equal(np.asarray(X.sum(1)).ravel(), q["total"])
        keep = np.array([g in vocab for g in q["genes"]])
        return prepare(meta[i]["study"], np.load(O / f"features/{i}.npy"), X[:, keep].toarray(),
                       q["genes"][keep], q["total"], q["grid"])
    ids = sorted(p.stem for p in (O / "features").glob("*.npy"))
    assert len(ids) == 39
    with ThreadPoolExecutor(8) as pool:
        data = dict(zip(ids, pool.map(read, ids)))
    (O / "strict").mkdir(exist_ok=True)
    def run(st):
        out = [i for i in ids if data[i]["study"] == st]
        available = set().union(*(s["col"] for s in data.values() if s["study"] != st))
        genes = sorted(available.intersection(vocab))
        pick, curves, (mean, sd, W, stats) = outer(data, st, genes)
        assert len(curves) == 7
        idx = {g: j for j, g in enumerate(genes)}
        for i in out:
            r = np.load(O / f"ridge/{i}.npz")
            c = [idx[g] for g in r["genes"]]
            x = (data[i]["x"] - mean) / sd
            maps = {f"{name}_{k}": (x @ W[l, t][:, c]).astype("f")
                    for l, name in enumerate(("public", "fixed")) for t, k in enumerate(TARGETS)}
            np.savez(O / f"strict/{i}.npz", stats=stats[c], genes=r["genes"], **maps)
        print(st, pick, flush=True)
        return st, dict(pick=pick, curves=curves)
    with ThreadPoolExecutor(8) as pool:
        fits = dict(pool.map(run, sorted({s["study"] for s in data.values()})))
    (O / "nested.json").write_text(json.dumps(dict(grid=LAM, fits=fits)))


if __name__ == "__main__":
    main()
