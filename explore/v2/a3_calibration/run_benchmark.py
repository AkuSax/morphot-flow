"""Calibration variants with 300 cells: HEST (leave one of 15 units out) and the 39 sections of 8 newer studies, which are exploratory.

python run_benchmark.py run hest|ext frozen|mlp|lora PART N        one json per section in cache/rows
python run_benchmark.py context hest|ext frozen|mlp|lora SIGMA PART N   the same with neighbourhood features (cache/rows_ctx)
python run_benchmark.py sweep hest|ext frozen|lora                  regions only: other caps, the frozen Gamma, every strength (cache/rows_sweep)
python run_benchmark.py runtime METHOD                              one 5,000-gene section, 3,000 labelled cells: seconds and peak memory
python run_benchmark.py hest | external | context_table [hest] | sweep_table | report   tables, in this order; the last one writes results.json

Cells, region designs, count halves and scored genes are those of H21, H22 and H24. A run stops if the public or in-section score, or the old
corrections at their frozen scale, differ from the stored ones. Scores are correlations over the square root of the reliability, averaged over genes.
"""
import json
import sys
import time
import zlib
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import calibrator as K
import data_a3 as D

COARSE, ALL = range(0, len(K.GRID), 2), ("argmin", "gcv")                      # strengths of the stored curves (regions and one or two of the five spread draws); rules that are also scored on the whole panel
RULES, OLD = ("argmin", "one_se", "jack", "gcv", "loo"), dict(ridge=2e-5, both=1.4e-5)
ARMS = [("ridge", "I"), ("full", "I"), ("cap", "I"), ("signal", "I"), ("signal_add", "I"), ("ridge", "F"), ("full", "F"), ("signal", "F")]
SWEEP = [("ridge", "I"), *((f"cap{c}", "I") for c in (50, 100, 200, 400, 800, 1600)), ("full", "I"), ("ridge", "F"), ("full", "F"), ("cap", "F")]


def gelu(x):
    from scipy.special import ndtr
    return x * ndtr(x)


def network():
    import torch
    q = torch.load(D.member("data/gpu/mlp.pt"))
    return {k: v.numpy().astype(np.float32) for k, v in q["state"].items()}, {str(g): k for k, g in enumerate(q["genes"])}


class Public:
    """Prediction of the public model for some cells and genes of a section."""

    def __init__(self, s, backbone, name="W"):
        self.kind = backbone
        if backbone == "lora":
            z = np.load(D.member("data/gpu/head.npz"))
            W, genes = z["W"], z["genes"]
        elif backbone == "mlp":
            self.net, at = network()
            W, genes = None, list(at)
        else:
            z = np.load(D.CACHE / (f"{name}_new.npz" if s.new else f"{name}_{D.unit_names().index(D.hest_units()[s.id])}.npz"))
            W, genes = z["W"], z["genes"]
        at = {str(g): k for k, g in enumerate(genes)}
        self.col = np.array([k for k, g in enumerate(s.genes) if g in at])
        self.at = np.array([at[g] for g in s.genes[self.col]])
        self.W = None if W is None else W[:, self.at].astype(np.float64)

    def __call__(self, Z, dtype=np.float64):
        if self.W is not None:
            return Z.astype(dtype) @ self.W.astype(dtype)
        n, x = self.net, (Z / self.net["scale"].item()).astype(np.float32)
        for k in (0, 3):
            x = gelu(x @ n[f"body.{k}.weight"].T + n[f"body.{k}.bias"])
        return (Z.astype(np.float32) @ n["skip"][:, self.at] + x @ n["body.6.weight"][self.at].T).astype(dtype)


class Score:
    """Mean correlation of public + Z D with the two count halves of the test cells, per gene, from second moments."""

    def __init__(self, Z, B, C, P):
        self.G, n = (Z - Z.mean(0)).T @ (Z - Z.mean(0)), len(Z)
        Z, P = Z - Z.mean(0), np.asarray(P - P.mean(0), order="F")
        self.pp, self.zp, self.t = np.einsum("ij,ij->j", P, P, dtype=np.float64), (P.T @ Z.astype(P.dtype)).T.astype(np.float64), []
        for M in (B, C):
            m, T = np.asarray(M.mean(0)).ravel(), M.T.tocsr()
            pt = np.array([T.data[a:b] @ P[T.indices[a:b], k] for k, (a, b) in enumerate(zip(T.indptr[:-1], T.indptr[1:]))])
            self.t.append(((T @ Z).T, pt, np.asarray(M.multiply(M).sum(0)).ravel() - n * m ** 2))

    def project(self, M):
        """The same with M x in place of D."""
        q = object.__new__(Score)
        low = lambda a: a.astype(np.float32)
        q.G, q.pp, q.zp, q.t = low(M.T @ self.G @ M), self.pp, low(M.T @ self.zp), [(low(M.T @ a), b, c) for a, b, c in self.t]
        return q

    def __call__(self, x=None, genes=slice(None)):
        var, out = self.pp[genes].copy(), 0
        if x is not None:
            x = x.astype(self.G.dtype)
            var += (x * (2 * self.zp[:, genes] + self.G @ x)).sum(0)
        for zt, pt, ss in self.t:
            d = np.sqrt(np.maximum(var, 0) * ss[genes])
            out = out + np.where(d > 1e-9, (pt[genes] + (0 if x is None else (x * zt[:, genes]).sum(0))) / np.maximum(d, 1e-9), 0) / 2
        return out


def curve(b, q, base, kind, scored, root, at):
    """{index of the strength: mean normalised score of the wanted genes}. q: scores projected on b.M."""
    out = {}
    for a in at:
        x, col = b.coef(kind, K.GRID[a], scored)
        r = base.copy()
        r[col] = q(x, scored[col])
        out[int(a)] = float((r / root).mean())
    return out


def design_rows(s, h, tr, chosen):
    """Labelled cells and folds: five draws of 300 spread cells with random fifths, and the four stored regions with one region per fold."""
    key = [zlib.crc32(s.id.encode()), h]
    rng = np.random.default_rng(key)
    for q in range(5):
        yield "spread", rng.permutation(tr)[:300], np.array_split(np.random.default_rng([*key, 9, q]).permutation(300), 5)
    cen, um, free, rows = np.random.default_rng([*key, 5]).permutation(len(tr))[:100], s.um[tr], np.ones(len(tr), bool), []
    for c in chosen:
        n = np.argsort(((um - um[cen[c]]) ** 2).sum(1), kind="stable")
        x = n[free[n]][:75]
        free[x] = False
        rows.append(x)
    yield "regions", tr[np.concatenate(rows)], np.arange(300).reshape(4, 75)


def factor(unit, backbone):
    """Cholesky factor of the frozen Gamma of shift.py."""
    z = np.load(D.CACHE / "gamma.npz")
    G = z["gamma"][list(z["units"]).index(unit)]
    S = np.load(D.member("data/gpu/spread.npz"))["C"] if backbone == "lora" else np.load(D.CACHE / "spread.npy")
    w, E = np.linalg.eigh((G + G.T) / 2)
    G = (E * np.maximum(w, 0)) @ E.T
    return np.linalg.cholesky(.5 * np.eye(len(G)) + .5 * G * np.trace(S) / (G * S).sum())


def section(i, backbone, arms, ctx=0, name="W", sweep=False):
    s = D.Section(i, "lora" if backbone == "lora" else "frozen")
    old, tag = np.load(D.CACHE / "designs.npz"), f"lora:{i}" if backbone == "lora" else i
    unit = s.study if s.new else D.hest_units()[i]
    F, rows, worst = factor("none" if s.new else unit, backbone) if any(a[1] == "F" for a in arms) else None, [], {}
    Z = np.hstack([s.Z, s.context(ctx)]) if ctx else s.Z
    public = Public(s, backbone, name)
    X = Z if name != "W" else s.Z                                                       # what the public model reads
    y, B, C = (m[:, public.col].tocsr() for m in (s.y, s.B, s.C))
    names = s.genes[public.col]
    for h, (tr, te) in enumerate(s.halves()):
        if f"{tag}|{h}|genes" not in old:
            continue
        rel = D.correlation(B[te], C[te])
        scored = np.flatnonzero(rel >= .10)
        if list(names[scored]) != list(old[f"{tag}|{h}|genes"]):
            raise ValueError(f"{i}: other genes")
        root, score = np.sqrt(rel[scored]), Score(Z[te], B[te], C[te], public(X[te], np.float32))
        plain = score()
        note = lambda a, v, w: worst.__setitem__(a, max(worst.get(a, 0), float(np.abs(v - w).max())))
        note("rel", rel[scored], old[f"{tag}|{h}|rel"])
        if name == "W":
            note("public", score(None, scored), old[f"lora:{i}|{h}|mlp" if backbone == "mlp" else f"{tag}|{h}|public"])
        base = dict(id=i, unit=unit, patient=s.patient, half=h, panel=len(s.genes), genes=len(scored), nominal=len(names), public=float((score(None, scored) / root).mean()),
                    public_all=float(score().mean()), within=float((old[f"{tag}|{h}|within"] / root).mean()))
        for draw, (design, p, folds) in enumerate(design_rows(s, h, tr, old[f"{tag}|{h}|chosen"])):
            if sweep and design != "regions":
                continue
            z, P, (yp, bp, cp) = Z[p], public(X[p]), (m[p].toarray() for m in (y, B, C))
            kinds, row = {g: [k for k, x in arms if x == g] for g in "IF"}, dict(base, design=design, arms={})
            specs, spec = {}, None
            for g, f in (("I", None), ("F", F)):
                if not kinds[g]:
                    continue
                halves = (bp, cp) if kinds[g] != ["ridge"] else None
                losses, b = K.fold_losses(z, yp, P, folds, kinds[g], halves, f, specs=specs), K.Block(z, yp, P, halves, f, spec=spec)
                spec = b.spec
                q = score.project(b.M if f is None else f @ b.M)
                for k in kinds[g]:
                    gcv, loo = b.analytic(k)
                    pick = {r: K.choose(r, losses[k], gcv, loo) for r in RULES if r != "loo" or loo is not None}
                    c = curve(b, q, plain[scored], k, scored, root, range(len(K.GRID)) if sweep else sorted({*(COARSE if draw in ((0, 5) if s.new else (0, 1, 5)) else ()), *pick.values()}))
                    every = {}
                    for a in {pick[r] for r in ALL} if design == "regions" else ():
                        r = plain.copy()
                        x, col = b.coef(k, K.GRID[a], np.arange(len(names)))
                        r[col] = q(x, col)
                        every[a] = float(r.mean())
                    row["arms"][f"{k}|{g}"] = dict(curve=c, pick=pick, all={r: every.get(pick[r]) for r in ALL}, **(dict(losses=losses[k].tolist()) if sweep else {}))
                if design == "regions" and not ctx and backbone != "mlp":                # the old corrections: every gene, frozen scale
                    k, a = ("ridge", OLD["ridge"]) if g == "I" else ("full", OLD["both"])
                    o = K.Block(z, yp, P, halves, f, np.ones(len(names), bool))
                    note(f"old {k}", score(f @ o.M @ o.coef(k, a * o.size, scored)[0] if f is not None else o.M @ o.coef(k, a * o.size, scored)[0], scored),
                         old[f"{tag}|{h}|{'ridge' if g == 'I' else 'both'}"])
            row["size"] = b.size
            rows.append(row)
        if h == 0 and name == "W" and backbone != "mlp":
            zc = s.Z[tr] - s.Z[tr].mean(0)
            yt = y[tr][:, scored].toarray()
            W = np.linalg.solve(zc.T @ zc + D.WITHIN * np.eye(512), zc.T @ ((yt - yt.mean(0)) / np.maximum(yt.std(0), 1e-6)))
            note("within", Score(s.Z[te], B[te][:, scored], C[te][:, scored], s.Z[te] @ W)(), old[f"{tag}|{h}|within"])
    return rows, worst


def room(i, reserve=1000):
    """Wait until this section fits: 950 MB for a wide panel, 450 for a small one, on top of what the other benchmark processes will still take, with a reserve (MB) left free."""
    import os
    import psutil
    need = 950 if len(D.panel(i)) >= 1000 else 450
    while True:
        free = psutil.virtual_memory().available / 2 ** 20
        for mark in D.CACHE.glob("claim_*"):
            pid = int(mark.name[6:])
            try:
                free -= max(0, float(mark.read_text() or 0) - psutil.Process(pid).memory_info().rss / 2 ** 20) if pid != os.getpid() else 0
            except psutil.Error:
                try:
                    mark.unlink(missing_ok=True)
                except OSError:                                     # another worker is reading it
                    pass
            except OSError:
                pass
        if free - need >= reserve:
            (D.CACHE / f"claim_{os.getpid()}").write_text(str(need))
            return
        time.sleep(3 + os.getpid() % 7 / 3)


def mine(path):
    """Take this output unless a living process works on it."""
    import os
    import psutil
    lock = path.with_suffix(".lock")
    if path.exists() or lock.exists() and psutil.pid_exists(int(lock.read_text() or 0)):
        return False
    lock.unlink(missing_ok=True)
    try:
        with open(lock, "x") as f:
            f.write(str(os.getpid()))
    except FileExistsError:
        return False
    return True


def run(kind, backbone, first, step, ctx=0, sweep=False):
    ids = (D.IDS if kind == "hest" else D.KEEP)[first::step]
    out = D.CACHE / ("rows_sweep" if sweep else "rows_ctx" if ctx else "rows")
    out.mkdir(exist_ok=True)
    for i in ids:
        jobs = [(f"{backbone}_{i}", (ARMS if kind == "hest" else ARMS[:4] + ARMS[5:7]) if backbone == "frozen" else ARMS[:4], 0, "W")] if not ctx else [(f"{backbone}_{int(ctx)}_cal_{i}", [("ridge", "I")], ctx, "W")] + (
            [(f"{backbone}_{int(ctx)}_pub_{i}", [("ridge", "I")], ctx, f"C{int(ctx)}")] if backbone == "frozen" else [])
        if sweep:
            jobs = [(f"{backbone}_{i}", SWEEP, 0, "W")]
        for name, arms, c, w in jobs:
            path = out / f"{name}.json"
            if not mine(path):
                continue
            room(i)
            t = time.time()
            rows, worst = section(i, backbone, arms, c, w, sweep)
            if not worst or max(worst.values()) > 2e-4:
                raise SystemExit(f"{i}: differs from the stored runs {worst}")
            path.write_text(json.dumps(dict(rows=rows, worst=worst)))
            path.with_suffix(".lock").unlink()
            print(name, round(time.time() - t, 1), {a: f"{v:.0e}" for a, v in worst.items()}, flush=True)


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "run":
        run(a[2], a[3], int(a[4]), int(a[5]))
    elif a[1] == "sweep":
        run(a[2], a[3], 0, 1, sweep=True)
    elif a[1] == "context":
        run(a[2], a[3], int(a[5]), int(a[6]), float(a[4]))
    else:
        import report
        getattr(report, dict(sweep_table="sweep").get(a[1], a[1]))(*a[2:])
