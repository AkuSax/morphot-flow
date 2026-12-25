"""Derived inputs that the saved outputs do not contain.  Writes only under ALLOC_DATA/work.

  python prep.py ridge    the corrected strict public ridge of Priority 1 (its maps were never uploaded): same code as
                          density_decomp/vm_ridge.py, plus training-only gene mean/SD to invert its z scores, plus the
                          nested maps (train without study k AND study s) used to fit a temperature for held-out k
  python prep.py aux      image-only total heads, historical gene proportions, training co-expression
  python prep.py p2       Priority 2 A4 maps (refit with the saved penalties; checked against score.json)
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
from scipy.linalg import solve

import data as X

D, S2 = X.D, X.S2
FLOOR_TOTAL = 1e-3


def read_all():
    import vm_ridge as R
    meta = X.p1_meta()
    vocab = set(X.vocab_genes())

    def read(i):
        q = dict(np.load(X.P1 / f"spots/{i}.npz"))
        from scipy import sparse
        M = sparse.load_npz(X.P1 / f"spots/{i}.counts.npz")
        assert np.array_equal(np.asarray(M.sum(1)).ravel(), q["total"])
        keep = np.array([g in vocab for g in q["genes"]])
        C = M[:, keep].toarray()
        s = R.prepare(meta[i]["study"], np.load(X.P1 / f"features/{i}.npy"), C, q["genes"][keep], q["total"], q["grid"])
        s["genes"] = q["genes"][keep]
        s["ymean"], s["yvar"] = s["y"][0].mean(0), s["y"][0].var(0)
        s["csum"] = C.sum(0).astype(float)
        s["ctot"] = C.sum(1).astype(float)
        s["nuc"] = q["nuc_frac"].astype(float)
        return s

    ids = X.p1_ids()
    assert len(ids) == 39
    with ThreadPoolExecutor(8) as pool:
        return R, dict(zip(ids, pool.map(read, ids)))


def weights_for(train, who):
    """Studies weigh the same, sections weigh the same inside a study."""
    n = {}
    for i in who:
        n[train[i]["study"]] = n.get(train[i]["study"], 0) + 1
    return {i: 1 / len(n) / n[train[i]["study"]] for i in who}


def gene_moments(train, genes):
    mu, sd = np.empty(len(genes)), np.empty(len(genes))
    cache = {}
    for j, g in enumerate(genes):
        who = tuple(i for i, s in train.items() if g in s["col"])
        if who not in cache:
            cache[who] = weights_for(train, who)
        w = cache[who]
        mu[j] = sum(w[i] * train[i]["ymean"][train[i]["col"][g]] for i in who)
        sd[j] = np.sqrt(sum(w[i] * train[i]["yvar"][train[i]["col"][g]] for i in who))
    return mu, sd


def ridge():
    R, data = read_all()
    out = X.WORK / "p1_strict"
    out.mkdir(parents=True, exist_ok=True)
    (X.WORK / "p1_nested").mkdir(exist_ok=True)
    vocab = set(X.vocab_genes())
    studies = sorted({s["study"] for s in data.values()})
    record = {}
    for held in studies:
        train = {i: s for i, s in data.items() if s["study"] != held}
        curves, inner_fits = {}, {}
        for val in sorted({s["study"] for s in train.values()}):
            inner = {i: s for i, s in train.items() if s["study"] != val}
            valid = [i for i, s in train.items() if s["study"] == val]
            available = set().union(*(s["col"] for s in inner.values()))
            gg = sorted(available.intersection(set().union(*(train[i]["col"] for i in valid))))
            m, sd, W, _ = R.fit(inner, gg, [(l, l) for l in R.LAM])
            scores = []
            for i in valid:
                s = train[i]
                cols = [(j, s["col"][g]) for j, g in enumerate(gg) if g in s["col"]]
                a, b = map(list, zip(*cols))
                x = (s["x"] - m) / sd
                scores.append([[D.pearson(x @ w[t][:, a], s["y"][t][:, b]).mean() for t in range(2)] for w in W])
            curves[val] = np.mean(scores, 0).tolist()
            inner_fits[val] = (inner, valid, gg, m, sd, W)
        best = np.mean(list(curves.values()), 0).argmax(0)
        pick = np.asarray(R.LAM)[best].tolist()
        # nested maps of the other studies' sections, for the temperature of this held-out study
        for val, (inner, valid, gg, m, sd, W) in inner_fits.items():
            idx = {g: j for j, g in enumerate(gg)}
            mu, sig = gene_moments(inner, gg)
            for i in valid:
                genes = np.load(X.P1 / f"ridge/{i}.npz")["genes"]
                ok = np.array([g in idx for g in genes])
                c = [idx[g] for g in genes[ok]]
                x = (data[i]["x"] - m) / sd
                z = x @ W[best[0], 0][:, c]
                np.savez(X.WORK / f"p1_nested/{studies.index(held)}__{i}.npz", ok=ok,
                         pred=(mu[c] + sig[c] * z).astype("f"))
        # the outer fit, exactly as vm_ridge.py
        mean, sd, W, _ = R.fit(train, sorted(set().union(*(s["col"] for s in train.values())).intersection(vocab)),
                               [pick, (1., 1.)])
        available = set().union(*(s["col"] for s in train.values()))
        genes = sorted(available.intersection(vocab))
        _, _, _, stats = R.fit(train, genes, [pick, (1., 1.)])
        idx = {g: j for j, g in enumerate(genes)}
        mu, sig = gene_moments(train, genes)
        for i in [i for i, s in data.items() if s["study"] == held]:
            r = np.load(X.P1 / f"ridge/{i}.npz")
            c = [idx[g] for g in r["genes"]]
            x = (data[i]["x"] - mean) / sd
            maps = {f"{name}_{k}": (x @ W[l, t][:, c]).astype("f")
                    for l, name in enumerate(("public", "fixed")) for t, k in enumerate(("raw", "cp"))}
            np.savez(out / f"{i}.npz", stats=stats[c], genes=r["genes"], mu=mu[c], sigma=sig[c], **maps)
        record[held] = dict(pick=pick, curves=curves)
        print(held, pick, flush=True)
    (X.WORK / "p1_nested_record.json").write_text(json.dumps(dict(studies=studies, fits=record)))


# ----------------------------------------------------------------------------- totals, proportions, co-expression
def total_head(data, train_ids, lam=10 ** 0.5):
    """Ridge of log1p(mean count per panel gene) on UNI2-h features: slopes from section-centred training data,
    intercept and level from the training sections.  Penalty fixed in advance (no selection)."""
    train = {i: data[i] for i in train_ids}
    w = weights_for(train, train_ids)
    mean = np.mean([s["mean"] for s in train.values()], 0)
    sd = np.maximum(np.sqrt(np.mean([s["var"] for s in train.values()], 0)), 1e-6)
    gram = sum(w[i] * s["gram"] for i, s in train.items()) / np.outer(sd, sd)
    cross, level = 0.0, 0.0
    for i, s in train.items():
        y = np.log1p(s["ctot"] / len(s["genes"]))
        cross = cross + w[i] * ((s["x"] - s["mean"]).T @ (y - y.mean()) / len(y))
        level += w[i] * y.mean()
    gram.flat[::len(sd) + 1] += lam
    coef = solve(gram, cross / sd, assume_a="pos")
    return dict(mean=mean, sd=sd, coef=coef, level=level)


def apply_total(head, features, n_genes):
    y = head["level"] + (features - head["mean"]) / head["sd"] @ head["coef"]
    return n_genes * np.maximum(np.expm1(y), FLOOR_TOTAL)


def density_head(data, train_ids):
    train = {i: data[i] for i in train_ids}
    w = weights_for(train, train_ids)
    cov = var = level = center = 0.0
    for i, s in train.items():
        y = np.log1p(s["ctot"] / len(s["genes"]))
        d = s["nuc"] - s["nuc"].mean()
        cov += w[i] * np.mean(d * (y - y.mean()))
        var += w[i] * np.mean(d * d)
        level += w[i] * y.mean()
        center += w[i] * s["nuc"].mean()
    return dict(slope=cov / var, level=level, center=center)


def aux():
    R, data = read_all()
    ids = sorted(data)
    studies = sorted({s["study"] for s in data.values()})
    (X.WORK / "p1_totals").mkdir(parents=True, exist_ok=True)
    for held in studies:
        train_ids = [i for i in ids if data[i]["study"] != held]
        head = total_head(data, train_ids)
        dh = density_head(data, train_ids)
        for i in [i for i in ids if data[i]["study"] == held]:
            genes = np.load(X.P1 / f"ridge/{i}.npz")["genes"]
            p = np.empty(len(genes))
            for j, g in enumerate(genes):
                who = [t for t in train_ids if g in data[t]["col"]]
                w = weights_for(data, who)
                p[j] = sum(w[t] * data[t]["csum"][data[t]["col"][g]] / data[t]["csum"].sum() for t in who)
            G = len(genes)
            y = dh["level"] + dh["slope"] * (data[i]["nuc"] - dh["center"])
            np.savez(X.WORK / f"p1_totals/{i}.npz", M_common=apply_total(head, data[i]["x"], G),
                     M_density=G * np.maximum(np.expm1(y), FLOOR_TOTAL), p_hist=p / p.sum())
    head = total_head(data, ids)                                   # all Xenium, transported to Priority 2
    np.savez(X.WORK / "total_head_all.npz", **head)

    # training co-expression: Pearson of log1p counts inside a section, sections -> study means
    vocab = X.vocab_genes()
    at = {g: j for j, g in enumerate(vocab)}
    acc = np.zeros((len(studies), len(vocab), len(vocab)), np.float32)
    num = np.zeros((len(studies), len(vocab), len(vocab)), np.int16)
    for i in ids:
        s = data[i]
        Y = s["y"][0] - s["ymean"]
        n = np.sqrt((Y * Y).sum(0))
        ok = n > 0
        U = (Y[:, ok] / n[ok]).astype(np.float32)
        j = np.array([at[g] for g in s["genes"][ok]])
        k = studies.index(s["study"])
        acc[k][np.ix_(j, j)] += U.T @ U
        num[k][np.ix_(j, j)] += 1
    corr = np.where(num > 0, acc / np.maximum(num, 1), np.nan).astype(np.float32)
    np.savez_compressed(X.WORK / "coexpr.npz", corr=corr, studies=np.array(studies), genes=np.array(vocab))
    print("aux done", flush=True)


# ----------------------------------------------------------------------------- Priority 2
def ridge_predict(Xtr, Ytr, Xte, lam):
    """run/score.py ridge_solver in NumPy."""
    mx, sx, my = Xtr.mean(0), np.maximum(Xtr.std(0), 1e-8), Ytr.mean(0)
    Z = (Xtr - mx) / sx
    e, V = np.linalg.eigh(Z.T @ Z)
    b = V.T @ (Z.T @ (Ytr - my))
    Zn = (Xte - mx) / sx
    return (Zn @ V) @ (b / (np.maximum(e, 0) + lam)[:, None]) + my


def p2_one(spec):
    sid = spec["sid"]
    d = X.P2D / sid
    meta = X.load_json(d / "meta.json")
    sc = X.load_json(d / "score.json")
    u = dict(np.load(d / "units.npz"))
    F = np.load(d / "features.npy").astype(np.float64)
    C = u["C"].astype(np.float64)
    Y = np.log1p(C)
    _, half, _ = X.p2_geometry(sid, meta["mpp"], u)
    A, B = half == 0, half == 1
    rid = sc["variants"]["primary"]["targets"]["raw"]["ridge"]
    A4 = np.full(C.shape, np.nan)
    for name, tr, te in (("A_to_B", A, B), ("B_to_A", B, A)):
        assert rid[name]["n_train"] == tr.sum() and rid[name]["n_test"] == te.sum(), (sid, name)
        A4[te] = ridge_predict(F[tr], Y[tr], F[te], rid[name]["lambda"])
    return dict(sid=sid, A4=A4, pseudobulk=C.sum(0), F=F, half=half, n=len(C))


def p2():
    (X.WORK / "p2").mkdir(parents=True, exist_ok=True)
    head = dict(np.load(X.WORK / "total_head_all.npz"))
    specs = X.p2_specs()
    rows = {}
    with ProcessPoolExecutor(8) as pool:
        for r, s in zip(pool.map(p2_one, specs), specs):
            rows[r["sid"]] = (r, s)
            print(r["sid"], r["n"], flush=True)
    for sid, (r, s) in rows.items():
        # historical proportions = pseudobulk of the OTHER donors of the cohort (equal donor weight)
        donors = {}
        for t, (rr, ss) in rows.items():
            if ss["cohort"] == s["cohort"] and ss["donor"] != s["donor"]:
                donors.setdefault(ss["donor"], []).append(rr["pseudobulk"] / rr["pseudobulk"].sum())
        p = np.mean([np.mean(v, 0) for v in donors.values()], 0)
        G = len(p)
        np.savez(X.WORK / f"p2/{sid}.npz", A4=r["A4"].astype(np.float32), p_hist=p / p.sum(),
                 M_common=apply_total(head, r["F"], G))
    print("p2 done", len(rows), flush=True)


if __name__ == "__main__":
    dict(ridge=ridge, aux=aux, p2=p2)[sys.argv[1]]()
