"""The scorers again with other code, before any result is read.  python check_bio.py numpy ID | design ID ... | sham ID

numpy: loops over genes, np.corrcoef, own normal equations, own compartments, own Moran's I and own bins, compared with the stored output of the run.
design: the V-optimal choice derived again from the images, compared with the frozen one of H22; the split and halves of confirm.new_section.
sham: scores with RNA shuffled over cells must be near zero in every arm.
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / "vm")]
import bio_eval as E
import ontology as O


def cc(a, b):
    return np.corrcoef(a, b)[0, 1] if a.std() > 1e-12 and b.std() > 1e-12 else 0.


def numpy_check(i):
    s, d, z0 = E.Section(i), json.loads((HERE / f"cache/out/{i}.json").read_text()), np.load(HERE / f"cache/regions/{i}.npz")
    Y = s.Y.toarray()
    Bn = np.random.default_rng(E.META[i]["seed"]).binomial(Y, .5)                                   # dense split, as in the frozen code
    f = lambda M: np.log1p(100 * M / np.maximum(M.sum(1, keepdims=True), 1)).astype(float)
    y, B, C = f(Y), f(Bn), f(Y - Bn)
    col, worst = {g: k for k, g in enumerate(s.genes)}, {}
    pub = {g: k for k, g in enumerate(s.names)}
    std = lambda v: (v - v.mean()) / max(v.std(), 1e-6)

    def note(k, a, b):
        worst[k] = max(worst.get(k, 0), float(np.abs(np.asarray(a) - np.asarray(b)).max()))
    x = d["halves"][0]
    tr, te = s.halves()[x["half"]]
    um = s.um.astype(float)
    cen = tr[np.random.default_rng([zlib.crc32(i.encode()), x["half"], 5]).permutation(len(tr))[:100]]
    picks, rows = z0[f"{x['half']}|i|4x75|identity"], []
    for a in picks:
        order = tr[np.argsort(np.hypot(*(um[tr] - um[cen[a]]).T), kind="stable")]
        rows += [q for q in order if q not in set(rows)][:75]
    Z, zt = s.Z, s.Z[te] - s.Z[te].mean(0)

    def pred(g, arm):
        w0, k = s.W0[:, pub[g]], col[g]
        if arm == "public":
            return zt @ w0
        q, pen = (rows, 1 / 2e-5) if arm == "vopt" else (tr, 1e5)
        z = Z[q] - Z[q].mean(0)
        base = w0 if arm == "vopt" else 0 * w0
        return zt @ (base + np.linalg.solve(z.T @ z + pen * np.eye(512), z.T @ (std(y[q, k]) - z @ base)))
    arms = ("public", "vopt", "reference")
    # E1
    for g in x["e1"]["genes"][::max(len(x["e1"]["genes"]) // 12, 1)]:
        k, j = col[g], x["e1"]["genes"].index(g)
        for a in arms:
            p = pred(g, a)
            note("e1", (cc(p, B[te, k]) + cc(p, C[te, k])) / 2 / np.sqrt(cc(B[te, k], C[te, k])), x["e1"]["r"][a][j])
    # E2: compartments with plain loops
    known = [g for g in s.genes if g in pub]
    T, res, num = Y[te][:, [col[g] for g in known]].sum(1).astype(float), [], []
    for m in O.MARKERS.values():
        n = Y[te][:, [col[g] for g in known if g in m]].sum(1).astype(float)
        e = T * n.sum() / T.sum()
        res.append((n - e) / np.sqrt(e + 1)); num.append(n)
    lab = np.full(len(te), -1)
    for c in range(len(te)):
        v = [r[c] for r in res]
        o = np.argsort(v)
        if v[o[2]] >= 1 and v[o[2]] - v[o[1]] >= 1 and num[o[2]][c] >= 2:
            lab[c] = o[2]
    for k in range(3):
        if (lab == k).sum() < 50:
            lab[lab == k] = -1
    note("cells", [(lab == k).sum() for k in range(3)], list(x["cells"].values())[:3])
    if "e2" in x:
        if set(x["e2"]["genes"]) & O.HELD_OUT:
            raise ValueError("a marker is scored")
        def rest(v):
            return np.concatenate([v[lab == k] - v[lab == k].mean() for k in range(3) if (lab == k).any()])
        for g in x["e2"]["genes"][::max(len(x["e2"]["genes"]) // 12, 1)]:
            k, j = col[g], x["e2"]["genes"].index(g)
            b, c = rest(B[te, k]), rest(C[te, k])
            for a in arms:
                p = rest(pred(g, a))
                note("e2 within", (cc(p, b) + cc(p, c)) / 2 / np.sqrt(cc(b, c)), x["e2"]["within"][a][j])
    # E3
    for k, v in x["e3"].items():
        if "cell" in v and k in ("Epithelial", "Myeloid", "Proliferation"):
            gs = [g for g in O.LEAF[k] if g in pub]
            b, c = (np.mean([std(M[te, col[g]]) for g in gs], 0) for M in (B, C))
            for a in arms:
                p = np.mean([pred(g, a) for g in gs], 0)
                note("e3", (cc(p, b) + cc(p, c)) / 2 / np.sqrt(cc(b, c)), v["cell"][a])
    # E4a
    if "e4a" in x:
        D = np.hypot(*(um[te][:, None] - um[te][None]).T).T if len(te) < 4500 else None
        np.fill_diagonal(D, np.inf)
        nn = np.argpartition(D, 10, axis=1)[:, :10]
        cell = {}
        for a, q in enumerate(te):
            cell.setdefault((int(um[q, 0] // 200), int(um[q, 1] // 200)), []).append(a)
        cell = [v for v in cell.values() if len(v) >= 5]
        note("bins", len(cell), x["e4a"]["bins"])
        for j in range(0, len(x["e4a"]["genes"]), 6):
            g = x["e4a"]["genes"][j]
            v = std(B[te, col[g]])
            note("moran", np.mean(v * v[nn].mean(1)), x["e4a"]["moran"][j])
            m = lambda v: np.array([v[q].mean() for q in cell])
            for a in arms:
                note("e4a", cc(m(pred(g, a)), m(C[te, col[g]])), x["e4a"]["r"][a][j])
    print(i, {k: f"{v:.1e}" for k, v in worst.items()}, flush=True)
    if max(worst.values()) > 2e-4:                                                                   # the run stores 4 to 5 digits and float32 maps
        raise ValueError("does not agree")
    (HERE / f"cache/checked_{i}.json").write_text(json.dumps(worst))


def design(ids):
    import confirm
    from ladder import halves
    for i in ids:
        s, z0 = E.Section(i), np.load(HERE / f"cache/regions/{i}.npz")
        if E.META[i]["new"]:
            o = confirm.new_section(i)
            if not (np.array_equal(o["B"].numpy(), s.B.toarray()) and np.array_equal(o["C"].numpy(), s.C.toarray()) and all(np.array_equal(a, b) for x, y in zip(halves(o, "far"), s.halves()) for a, b in zip(x, y))):
                raise ValueError("another split")
            del o
        for h, (tr, te) in enumerate(s.halves()):
            got = E.v_optimal(s, tr, te, E.candidates(s, h, tr)[1])
            if got != z0[f"{h}|i|4x75|identity"].tolist():
                raise ValueError(f"{i} {h}: {got}")
        print(i, "same split, halves and regions", flush=True)


def sham(i):
    d = E.section(i, True)
    m = lambda v: round(float(np.mean(v)), 3)
    for x in d["halves"]:
        print(i, x["half"], "e1 genes", len(x["e1"]["genes"]), {a: m(v) if v else None for a, v in x["e1"]["r"].items() if a != "full_method"}, "e3", {a: m([v["cell"][a] for v in x["e3"].values() if "cell" in v] or [np.nan]) for a in E.ARMS},
              "e4a", {a: m(v) for a, v in x.get("e4a", {}).get("r", {}).items()}, "ari", {a: round(v, 3) for a, v in x["e4b"]["ari"]["6"].items()}, flush=True)


if __name__ == "__main__":
    {"numpy": lambda a: numpy_check(a[0]), "design": design, "sham": lambda a: sham(a[0])}[sys.argv[1]](sys.argv[2:])
