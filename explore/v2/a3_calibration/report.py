"""Tables of run_benchmark.py. Units count equally: halves and draws, then sections, patients, units."""
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import calibrator as K
import data_a3 as D

ROWS, CTX, HERE = D.CACHE / "rows", D.CACHE / "rows_ctx", Path(__file__).parent


def average(items):
    tree = {}
    for u, p, i, h, v in items:
        tree.setdefault(u, {}).setdefault(p, {}).setdefault(i, {}).setdefault(h, []).append(v)
    m = lambda x: float(np.mean(x))
    return {u: m([m([m([m(d) for d in hs.values()]) for hs in ss.values()]) for ss in ps.values()]) for u, ps in tree.items()}


def signflip(d):
    """One-sided exact test (sampled above 16 units) that the mean of d is above zero."""
    d = np.asarray(d, float)
    if len(d) <= 16:
        s = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
        return float((s @ d >= d.sum() - 1e-12).mean())
    s = np.random.default_rng(0).choice([-1, 1], size=(200_000, len(d)))
    return float(((s @ d >= d.sum() - 1e-12).sum() + 1) / 200_001)


def load(folder, prefix, ids):
    paths = [folder / f"{prefix}_{i}.json" for i in ids]
    if missing := [p.name for p in paths if not p.exists()]:
        raise SystemExit(f"{len(missing)} sections missing: {missing[:5]}")
    return [r for p in paths for r in json.loads(p.read_text())["rows"]]


def whole(r, arm):
    """The stored curve covers the grid (regions and two of five spread draws), not only the picks."""
    return all(str(k) in r["arms"][arm]["curve"] for k in range(0, len(K.GRID), 2))


class Table:
    def __init__(self, rows, fixed=None):
        """fixed: {design: {arm: strength index}} from HEST; None picks it on the other units."""
        self.rows, self.fixed = rows, fixed

    def of(self, design, f, keep=lambda r: True):
        return average([(r["unit"], r["patient"], r["id"], r["half"], f(r)) for r in self.rows if r["design"] == design and keep(r)])

    def best(self, design, arm, without=None):
        rows = [r for r in self.rows if r["design"] == design and whole(r, arm)]
        t = [average([(r["unit"], r["patient"], r["id"], r["half"], r["arms"][arm]["curve"][str(k)] - r["public"]) for r in rows]) for k in range(0, len(K.GRID), 2)]
        return 2 * int(np.argmax([np.mean([v for u, v in x.items() if u != without]) for x in t]))

    def arms(self, design, keep=lambda r: True):
        out = {"public": self.of(design, lambda r: r["public"], keep), "within": self.of(design, lambda r: r["within"], keep)}
        for arm in self.rows[0]["arms"]:
            for rule in self.rows[0]["arms"][arm]["pick"]:
                out[f"{arm}|{rule}"] = self.of(design, lambda r: r["arms"][arm]["curve"][str(r["arms"][arm]["pick"][rule])], keep)
            k = {u: self.fixed[design][arm] if self.fixed else self.best(design, arm, u) for u in out["public"]}
            full = lambda r: keep(r) and whole(r, arm)
            out[f"{arm}|fixed"] = self.of(design, lambda r: r["arms"][arm]["curve"][str(k[r["unit"]])], full)
            out[f"{arm}|oracle"] = self.of(design, lambda r: max(r["arms"][arm]["curve"].values()), full)
        return out


def summary(t, pairs):
    us = sorted(t["public"])
    v = {a: np.array([x[u] for u in us]) for a, x in t.items()}
    gap = (v["within"] - v["public"]).mean()
    rng = np.random.default_rng(0).integers(len(us), size=(4000, len(us)))

    def versus(a, b):
        d = v[a] - v[b]
        return dict(points=100 * float(d.mean() / gap), ci=[100 * float(x / gap) for x in np.percentile(d[rng].mean(1), [2.5, 97.5])], wins=int((d > 1e-12).sum()), ties=int((np.abs(d) <= 1e-12).sum()), of=len(us), p=signflip(d))
    return dict(units=us, r={a: float(x.mean()) for a, x in v.items()}, closes={a: 100 * float((x - v["public"]).mean() / gap) for a, x in v.items()},
                by_unit={a: x.tolist() for a, x in v.items() if a.split("|")[-1] in ("public", "within", "argmin", "gcv")},
                versus={f"{a} - {b}": versus(a, b) for a, b in pairs if a in v and b in v})


PAIRS = [(f"{k}|{s}", f"ridge|I|{s}") for k in ("full|I", "cap|I", "signal|I", "signal_add|I", "ridge|F", "full|F", "signal|F") for s in ("argmin", "gcv")] + [
    ("ridge|I|gcv", "ridge|I|argmin"), ("ridge|I|loo", "ridge|I|argmin"), ("ridge|I|one_se", "ridge|I|argmin"), ("ridge|I|jack", "ridge|I|argmin"), ("ridge|I|argmin", "ridge|I|fixed"),
    ("signal|I|argmin", "cap|I|argmin"), ("signal|I|gcv", "signal|I|argmin"), ("ridge|I|argmin", "public"), ("ridge|I|gcv", "public"), ("signal|I|argmin", "public")]


def safety(rows, design):
    """Share of half-sections that a rule leaves worse than the public model, and the worst change of the mean correlation."""
    out = {}
    for arm in rows[0]["arms"]:
        for rule in rows[0]["arms"][arm]["pick"]:
            d = np.array([r["arms"][arm]["curve"][str(r["arms"][arm]["pick"][rule])] - r["public"] for r in rows if r["design"] == design])
            out[f"{arm}|{rule}"] = dict(worse=float((d < -1e-9).mean()), unchanged=float((np.abs(d) <= 1e-9).mean()), worst=float(d.min()))
    return out


def whole_panel(rows):
    """Raw correlation over every gene of the nominal panel, whatever its reliability in the test half (regions)."""
    rows = [r for r in rows if r["design"] == "regions"]
    f = lambda g: average([(r["unit"], r["patient"], r["id"], r["half"], g(r)) for r in rows])
    out = {"public": f(lambda r: r["public_all"])}
    for arm in rows[0]["arms"]:
        for rule in ("argmin", "gcv"):
            out[f"{arm}|{rule}"] = f(lambda r: r["arms"][arm]["all"][rule])
    return {a: float(np.mean(list(x.values()))) for a, x in out.items()}


def block(rows, fixed=None):
    T, out = Table(rows, fixed), {}
    for design in ("regions", "spread"):
        q = {}
        for name, keep in (("all", lambda r: True), ("small", lambda r: r["panel"] < 1000), ("wide", lambda r: r["panel"] >= 1000)):
            q[name] = summary(T.arms(design, keep), PAIRS)
        q["safety"] = safety(rows, design)
        q["picks"] = {f"{arm}|{rule}": np.bincount([r["arms"][arm]["pick"][rule] for r in rows if r["design"] == design], minlength=len(K.GRID)).tolist()
                      for arm in rows[0]["arms"] for rule in rows[0]["arms"][arm]["pick"]}
        out[design] = q
    return dict(out, whole_panel=whole_panel(rows))


def show(name, b):
    for design in ("regions", "spread"):
        for part in ("all", "small", "wide"):
            q = b[design][part]
            print(f"\n{name} {design} {part}: {len(q['units'])} units, public {q['r']['public']:.4f}, within {q['r']['within']:.4f}")
            arms = sorted({a.rsplit("|", 1)[0] for a in q["closes"] if "|" in a})
            for a in arms:
                print(f"  {a:13s}", "  ".join(f"{r} {q['closes'][f'{a}|{r}']:6.1f}" for r in ("argmin", "one_se", "jack", "gcv", "loo", "fixed", "oracle") if f"{a}|{r}" in q["closes"]))
            for p, x in q["versus"].items():
                print(f"     {p:38s} {x['points']:+6.1f} [{x['ci'][0]:+.1f}, {x['ci'][1]:+.1f}]  {x['wins']}/{x['of']}  p {x['p']:.4f}")


def hest():
    rows = load(ROWS, "frozen", D.IDS)
    b = block(rows)
    T = Table(rows)
    b["fixed"] = {d: {a: T.best(d, a) for a in rows[0]["arms"]} for d in ("regions", "spread")}
    (D.CACHE / "hest.json").write_text(json.dumps(b))
    show("HEST", b)


def external():
    fixed = json.loads((D.CACHE / "hest.json").read_text())["fixed"]
    out = {}
    for backbone in ("frozen", "mlp", "lora"):
        rows = load(ROWS, backbone, D.KEEP)
        out[backbone] = block(rows, fixed)
        show(backbone, out[backbone])
    (D.CACHE / "external.json").write_text(json.dumps(out))


def context_table(*only):
    """Neighbourhood features: gains in points of the gap between the plain public and in-section models."""
    out = {}
    for kind, ids, backbones, sigmas in (("hest", D.IDS, ["frozen"], (50, 100, 150)), ("external", D.KEEP, ["frozen", "mlp", "lora"], None)):
        if kind == "external":
            sigmas = (out["hest"]["best"],)
        res = {}
        for backbone in backbones:
            base = load(ROWS, backbone, ids)
            for sigma in sigmas:
                for design in ("regions", "spread"):
                    for part, keep in (("all", lambda r: True), ("small", lambda r: r["panel"] < 1000), ("wide", lambda r: r["panel"] >= 1000)):
                        P = Table(base).of(design, lambda r: r["public"], keep)
                        W = Table(base).of(design, lambda r: r["within"], keep)
                        us, val = sorted(P), {}
                        pick = lambda rule: (lambda r: r["arms"]["ridge|I"]["curve"][str(r["arms"]["ridge|I"]["pick"][rule])])
                        for rule in ("argmin", "gcv"):
                            val[f"plain|{rule}"] = Table(base).of(design, pick(rule), keep)
                            for arm in (("cal", "pub") if backbone == "frozen" else ("cal",)):
                                val[f"{arm}|{rule}"] = Table(load(CTX, f"{backbone}_{sigma}_{arm}", ids)).of(design, pick(rule), keep)
                        if backbone == "frozen":
                            val["public"] = Table(load(CTX, f"{backbone}_{sigma}_pub", ids)).of(design, lambda r: r["public"], keep)
                        gap = np.mean([W[u] - P[u] for u in us])
                        d = lambda a, b: np.array([a[u] - b[u] for u in us])
                        line = lambda x: dict(points=100 * float(x.mean() / gap), wins=int((x > 0).sum()), of=len(us), p=signflip(x))
                        q = {f"{arm} {rule}": line(d(val[f"{arm}|{rule}"], val[f"plain|{rule}"])) for arm in ("cal", "pub") for rule in ("argmin", "gcv") if f"{arm}|{rule}" in val}
                        if "public" in val:
                            q["public model"] = line(d(val["public"], P))
                        res[f"{backbone}|{sigma}|{design}|{part}"] = q
                        print(kind, backbone, sigma, design, part, {a: f"{x['points']:+.1f} ({x['wins']}/{x['of']}, p {x['p']:.3f})" for a, x in q.items()})
        out[kind] = res
        if kind == "hest":
            out["hest"]["best"] = max(sigmas, key=lambda s: np.mean([res[f"frozen|{s}|{d}|all"]["pub gcv"]["points"] for d in ("regions", "spread")]))
            print("best sigma on HEST", out["hest"]["best"])
            if "hest" in sys.argv[2:]:
                (D.CACHE / "context.json").write_text(json.dumps(out))
                return
    (D.CACHE / "context.json").write_text(json.dumps(out))


def sweep():
    """Regions only. The cap is chosen on HEST. `old grid` allows no strength between 0 and 5e-7, as explore/method.py."""
    out = {}
    for name, backbone, ids in (("hest", "frozen", D.IDS), ("frozen", "frozen", D.KEEP), ("lora", "lora", D.KEEP)):
        rows, res = load(D.CACHE / "rows_sweep", backbone, ids), {}
        for part, keep in (("all", lambda r: True), ("small", lambda r: r["panel"] < 1000), ("wide", lambda r: r["panel"] >= 1000)):
            T, at = Table(rows), lambda arm, k: (lambda r: r["arms"][arm]["curve"][str(k(r))])
            P, W = (T.of("regions", lambda r: r[a], keep) for a in ("public", "within"))
            gap, val = np.mean([W[u] - P[u] for u in P]), {}
            for arm in rows[0]["arms"]:
                val[arm] = T.of("regions", at(arm, lambda r: r["arms"][arm]["pick"]["argmin"]), keep)

                def coarse(r):
                    ok = [k for k, g in enumerate(K.GRID) if g == 0 or g / r["size"] >= 4.5e-7]
                    return ok[int(np.argmin(np.mean(r["arms"][arm]["losses"], 0)[ok]))]
                val[arm + "|old grid"] = T.of("regions", at(arm, coarse), keep)
            d = lambda x, y: np.array([x[u] - y[u] for u in sorted(P)])
            res[part] = {a: dict(closes=100 * float(d(v, P).mean() / gap), over_ridge=100 * float(d(v, val["ridge|I"]).mean() / gap), wins=int((d(v, val["ridge|I"]) > 0).sum()), of=len(P),
                                 p=signflip(d(v, val["ridge|I"]))) for a, v in val.items()}
            print(name, part, {a: f"{x['closes']:.1f}" for a, x in res[part].items()})
            if name == "hest" and part == "all":
                caps = [a for a in val if a.startswith("cap") and a.endswith("|I")]
                res["cap"] = max(caps, key=lambda a: res[part][a]["closes"])
                res["cap_without_one_unit"] = {u: max(caps, key=lambda a: np.mean([val[a][v] for v in P if v != u])) for u in P}
                print("cap from HEST", res["cap"], sorted(res["cap_without_one_unit"].values()))
        out[name] = res
    (D.CACHE / "sweep.json").write_text(json.dumps(out))


METHODS = {"ridge_gcv": ("ridge", "gcv"), "ridge_cv": ("ridge", "argmin"), "sigma_cap_cv": ("cap", "argmin"), "sigma_signal_cv": ("signal", "argmin"), "sigma_signal_gcv": ("signal", "gcv")}


def runtime(method, n=3000):
    """Four regions of 750 cells on TENX157 (5,003 genes). method: a key of METHODS, or old for explore/method.py (cell space)."""
    import psutil
    import run_benchmark as R
    s, me = D.Section("TENX157"), psutil.Process()
    public = R.Public(s, "frozen")
    rng, free, rows = np.random.default_rng(0), np.ones(len(s.Z), bool), []
    for c in s.um[rng.permutation(len(s.Z))[:4]]:
        order = np.argsort(((s.um - c) ** 2).sum(1), kind="stable")
        x = order[free[order]][:n // 4]
        free[x] = False
        rows.append(x)
    p, folds = np.concatenate(rows), np.arange(n).reshape(4, -1)
    Z, (Y, B, C), W0 = s.Z[p], (m[p][:, public.col].toarray() for m in (s.y, s.B, s.C)), public.W
    before, t = me.memory_info().rss, time.time()
    if method == "old":
        sys.path.insert(0, str(D.ROOT / "explore"))
        import method as M
        from scipy import sparse
        counts = sparse.load_npz(D.HEST / "features/x/TENX157.counts.npz")[np.flatnonzero(s.keep)][p][:, public.col].toarray()
        before, t = me.memory_info().rss, time.time()
        a = M.pick_scale(W0, Z, counts, np.eye(512), folds, M.SCALES, (B, C))
        M.correct(W0, Z, counts, np.eye(512), a, (B, C))
        g = a
    else:
        kind, rule = METHODS[method]
        g = K.calibrate(Z, Y, Z @ W0, folds, kind, rule, (B, C)).g
    m = me.memory_info()
    q = dict(method=method, cells=n, genes=Y.shape[1], seconds=round(time.time() - t, 2), input_mb=round(before / 2 ** 20), peak_mb=round(m.peak_wset / 2 ** 20), strength=float(g))
    (D.CACHE / f"runtime_{method}.json").write_text(json.dumps(q))
    print(q, flush=True)


def report():
    read = lambda n: json.loads((D.CACHE / n).read_text())
    out = dict(note="HEST: development. External: 39 sections of 8 studies seen before, exploratory. closes = percent of the gap between the public and the in-section model.",
               grid=K.GRID.tolist(), hest=read("hest.json"), external=read("external.json"), context=read("context.json"), sweep=read("sweep.json"), attribution=read("attribution.json"),
               runtime=[json.loads(p.read_text()) for p in sorted(D.CACHE.glob("runtime_*.json"))])
    (HERE / "results.json").write_text(json.dumps(out, indent=1))
