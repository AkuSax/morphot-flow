"""EXP-003 Stage 1: does Phikon still help when composition gets a strong nonlinear learner?

Protocol: docs/STAGE1_PROTOCOL.md. Code and inputs are pinned by config/lock-exp003-stage1-v1.json.

Every model is identified by the set R of studies it never saw (one, two or three studies).
Outer fold f, for each baseline family:
1. Choose the family setting by inner leave-one-study-out: mean over g of the score on g of the
   model fitted without {f, g}.
2. Keep that setting. Image arm: ridge from embeddings to out-of-fold baseline residuals.
   Its penalty is tuned on g with residuals of h taken from models fitted without {f, g, h}.
3. Refit without f: residuals of h come from models fitted without {f, h}. Predict f.
The primary baseline is the family with the best inner score in that fold. Test RNA of f is never
used in steps 1 to 3 because every model used for f has f in R.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve

ROOT = Path(__file__).resolve().parents[2]
LOCAL = ROOT / "local" / "stage1"
RES = ROOT / "results" / "methods" / "exp003_stage1"
SEED = 48317
N_PANEL = 100
INF = math.inf
RIDGE_U = tuple(float(u) for u in np.arange(-4.0, 6.0 + 1e-9, 0.25))
RFF_U = tuple(float(u) for u in np.arange(-5.0, 2.0 + 1e-9, 0.5))
RFF_SCALES = (0.5, 1.0, 2.0, 4.0)
RFF_D = 1500
HGB_LEAVES = (8, 31)
HGB_STAGES = (25, 50, 100, 200)
UE = tuple(float(u) for u in np.arange(-2.0, 4.0 + 1e-9, 0.5)) + (INF,)
FAMILIES = ("ridge", "kernel", "trees")
SENSITIVITY = ("BOW_TENX152_OLIVEIRA2024", "BOW_ILEUM_BERGENSTRAHLE2022", "MISC52")


@dataclass
class Data:
    """Rows of all slides stacked. X is z-scored per slide, Y is centred per slide."""
    slides: list
    study_of: dict
    rows: dict                      # slide -> slice
    X: np.ndarray
    Y: np.ndarray
    genes: np.ndarray
    var: dict                       # slide -> per-gene variance (ddof 1)
    xy: dict = field(default_factory=dict)
    C_raw: dict = field(default_factory=dict)
    n_panel: int = N_PANEL

    def __post_init__(self):
        self.studies = sorted(set(self.study_of.values()))
        self.members = {g: [s for s in self.slides if self.study_of[s] == g] for g in self.studies}
        self._panel = {}

    def panel(self, R):
        """Top genes by mean within-slide variance over slides outside R; ties by gene ID."""
        R = frozenset(R)
        if R not in self._panel:
            v = np.mean([self.var[s] for s in self.slides if self.study_of[s] not in R], axis=0)
            self._panel[R] = np.lexsort((self.genes, -v))[:self.n_panel]
        return self._panel[R]

    def idx(self, studies):
        return np.concatenate([np.arange(self.rows[s].start, self.rows[s].stop)
                               for g in sorted(studies) for s in self.members[g]])

    def genes_needed(self, R):
        """Genes for which a model without R is ever used."""
        R = frozenset(R)
        subs = [R] if len(R) == 1 else [frozenset(c) for k in (1, 2) if k <= len(R)
                                        for c in itertools.combinations(sorted(R), k)]
        if len(R) == 3:
            subs = [s for s in subs if len(s) == 2]
        return np.array(sorted(set(np.concatenate([self.panel(s) for s in subs]).tolist())), dtype=int)


def pcc(y, p):
    """Within-slide Pearson per gene; degenerate genes score zero."""
    y = y - y.mean(0); p = p - p.mean(0)
    d = np.sqrt((y * y).sum(0) * (p * p).sum(0))
    ok = d > 1e-11
    return np.where(ok, (y * p).sum(0) / np.where(ok, d, 1), 0.0)


class Scorer:
    def __init__(self, data):
        self.d = data

    def study(self, g, pred, ix):
        """Equal weight per slide."""
        return float(np.mean(list(self.slides(g, pred, ix).values())))

    def slides(self, g, pred, ix):
        """pred covers the study's rows in member order, columns ix."""
        out, at = {}, 0
        for s in self.d.members[g]:
            sl = self.d.rows[s]; n = sl.stop - sl.start
            out[s] = float(pcc(self.d.Y[sl][:, ix].astype("f8"), pred[at:at + n]).mean()); at += n
        return out


# ------------------------------------------------------------------ baseline families
class GramFamily:
    """Ridge on fixed feature maps. Predictions for the held-out studies of R, all genes."""

    def __init__(self, data, maps, us):
        self.d, self.maps, self.us = data, maps, us
        self.configs = [(m, u) for m in maps for u in us]
        self._mom = {}
        self._pred = {}

    def feat(self, m, g):
        return self.maps[m](self.d.X[self.d.idx([g])].astype("f8"))

    def moments(self, m):
        if m not in self._mom:
            out = {}
            for g in self.d.studies:
                F = self.feat(m, g)
                at, G, H = 0, 0.0, 0.0
                for s in self.d.members[g]:          # centre within slide, as for ridge
                    sl = self.d.rows[s]; n = sl.stop - sl.start
                    f = F[at:at + n]; f = f - f.mean(0); at += n
                    G = G + f.T @ f; H = H + f.T @ self.d.Y[sl].astype("f8")
                out[g] = (G, H, len(F))
            self._mom[m] = out
        return self._mom[m]

    def weights(self, cfg, R):
        m, u = cfg
        mom = self.moments(m); tr = [g for g in self.d.studies if g not in R]
        G = sum(mom[g][0] for g in tr); H = sum(mom[g][1] for g in tr); n = sum(mom[g][2] for g in tr)
        A = G.copy(); A[np.diag_indices_from(A)] += n * 10.0 ** u
        return cho_solve(cho_factor(A, lower=True, check_finite=False), H, check_finite=False)

    def predict(self, cfg, R, g):
        R = frozenset(R); key = (cfg, R)
        if key not in self._pred:
            W = self.weights(cfg, R)
            self._pred[key] = {h: (self.feat(cfg[0], h) @ W).astype("f4") for h in R}
        return self._pred[key][g]

    def tune(self, f, sc):
        """Inner leave-one-study-out score of every setting for outer fold f."""
        tab = np.zeros((len(self.d.studies) - 1, len(self.configs)))
        inner = [g for g in self.d.studies if g != f]
        for a, g in enumerate(inner):
            ix = self.d.panel({f, g})
            for m in self.maps:
                F = self.feat(m, g)
                for u in self.us:
                    W = self.weights((m, u), {f, g})
                    tab[a, self.configs.index((m, u))] = sc.study(g, F @ W[:, ix], ix)
        return tab.mean(0)

    def prepare(self, needed):
        pass


def ridge_family(data):
    return GramFamily(data, {"linear": lambda X: X}, RIDGE_U)


def kernel_family(data, D=RFF_D):
    """Gaussian kernel ridge by random Fourier features. Scale 1 equals the typical spot distance."""
    p = data.X.shape[1]
    rng = np.random.default_rng([SEED, 1])
    W = rng.standard_normal((p, D)); b = rng.uniform(0, 2 * np.pi, D)
    maps = {m: (lambda X, m=m: math.sqrt(2.0 / D) * np.cos(X @ (W / (m * math.sqrt(2 * p))) + b)) for m in RFF_SCALES}
    return GramFamily(data, maps, RFF_U)


_G = {}


def _init(path):
    _G["X"] = np.load(Path(path) / "X.npy", mmap_mode="r"); _G["Y"] = np.load(Path(path) / "Y.npy", mmap_mode="r")


def _fit_gene(args):
    from sklearn.ensemble import HistGradientBoostingRegressor as HGB
    tr, te, j, leaf, stages, min_leaf = args
    X, y = np.asarray(_G["X"][tr]), np.asarray(_G["Y"][tr, j], dtype="f8")
    m = HGB(learning_rate=0.1, max_iter=max(stages), max_leaf_nodes=leaf, min_samples_leaf=min_leaf,
            max_features=0.5, early_stopping=False, random_state=SEED).fit(X, y)
    keep = set(stages); Xt = np.asarray(_G["X"][te])
    return np.stack([p.astype("f4") for k, p in enumerate(m.staged_predict(Xt), 1) if k in keep])


class TreeFamily:
    """One boosted-tree model per gene. Predictions are cached on disk per (leaves, R)."""

    def __init__(self, data, cache, workers=4, leaves=HGB_LEAVES, stages=HGB_STAGES, min_leaf=50):
        self.d, self.cache, self.workers = data, Path(cache), workers
        self.leaves, self.stages, self.min_leaf = leaves, stages, min_leaf
        self.configs = [(l, k) for l in leaves for k in stages]
        self.cache.mkdir(parents=True, exist_ok=True)
        np.save(self.cache / "X.npy", data.X.astype("f4")); np.save(self.cache / "Y.npy", data.Y.astype("f4"))
        self._mem = {}

    def path(self, leaf, R):
        tag = "-".join(str(self.d.studies.index(g)) for g in sorted(R))
        return self.cache / f"trees_l{leaf}_R{tag}.npy"

    def prepare(self, needed):
        """Fit every missing (leaves, R). Settings that share leaves share one fit."""
        from concurrent.futures import ProcessPoolExecutor
        todo = [k for k in sorted({(l, tuple(sorted(R))) for (l, _), R in needed}) if not self.path(*k).is_file()]
        if not todo:
            return
        with ProcessPoolExecutor(self.workers, initializer=_init, initargs=(str(self.cache),)) as ex:
            for n, (leaf, R) in enumerate(todo, 1):
                t = time.time()
                tr = self.d.idx([g for g in self.d.studies if g not in R]); te = self.d.idx(R)
                if np.intersect1d(tr, te).size:
                    raise RuntimeError("training and held-out rows overlap")
                gi = self.d.genes_needed(R)
                P = np.stack(list(ex.map(_fit_gene, [(tr, te, int(j), leaf, self.stages, self.min_leaf) for j in gi],
                                         chunksize=4)), axis=2)
                tmp = self.path(leaf, R).with_suffix(".tmp.npy"); np.save(tmp, P); os.replace(tmp, self.path(leaf, R))
                print(f"trees {n}/{len(todo)} leaves={leaf} heldout={len(R)} genes={len(gi)} {time.time()-t:.0f}s", flush=True)

    def predict(self, cfg, R, g):
        leaf, k = cfg; R = frozenset(R)
        P = np.load(self.path(leaf, R), mmap_mode="r")
        at = 0
        for h in sorted(R):
            n = len(self.d.idx([h]))
            if h == g:
                out = np.full((n, len(self.d.genes)), np.nan, dtype="f4")
                out[:, self.d.genes_needed(R)] = P[self.stages.index(k), at:at + n]
                return out
            at += n
        raise KeyError(g)

    def tune(self, f, sc):
        inner = [g for g in self.d.studies if g != f]
        self.prepare([((l, self.stages[0]), {f, g}) for l in self.leaves for g in inner])
        tab = [[sc.study(g, self.predict(c, {f, g}, g)[:, self.d.panel({f, g})].astype("f8"), self.d.panel({f, g}))
                for c in self.configs] for g in inner]
        return np.mean(tab, axis=0)


# ------------------------------------------------------------------ image arm
class ImageArm:
    """Ridge from a per-slide z-scored image block to out-of-fold baseline residuals."""

    def __init__(self, data, E):
        self.d = data
        self.E = {}
        for g in data.studies:
            parts = []
            for s in data.members[g]:
                e = np.asarray(E[s], dtype="f8"); e = e - e.mean(0); q = e.std(0)
                parts.append(e / np.where(q < 1e-10, 1, q))
            self.E[g] = np.vstack(parts)
        self.G = {g: e.T @ e for g, e in self.E.items()}

    def system(self, fam, cfg, R, ix):
        """Residuals of each training study come from a model that saw neither it nor R."""
        tr = [h for h in self.d.studies if h not in R]
        G = sum(self.G[h] for h in tr); n = sum(len(self.E[h]) for h in tr); H = 0.0
        for h in tr:
            r = self.d.Y[self.d.idx([h])][:, ix] - fam.predict(cfg, set(R) | {h}, h)[:, ix]
            if not np.isfinite(r).all():
                raise RuntimeError("missing baseline prediction")
            H = H + self.E[h].T @ r.astype("f8")
        return G, H, n

    @staticmethod
    def solve(G, H, n, u):
        A = G.copy(); A[np.diag_indices_from(A)] += n * 10.0 ** u
        return cho_solve(cho_factor(A, lower=True, check_finite=False), H, check_finite=False)

    def run(self, f, fam, cfg, sc):
        tab = []
        for g in [x for x in self.d.studies if x != f]:
            ix = self.d.panel({f, g}); G, H, n = self.system(fam, cfg, {f, g}, ix)
            base = fam.predict(cfg, {f, g}, g)[:, ix].astype("f8")
            tab.append([sc.study(g, base if u == INF else base + self.E[g] @ self.solve(G, H, n, u), ix) for u in UE])
        q = np.mean(tab, axis=0); u = UE[max(np.flatnonzero(q == q.max()))]
        ix = self.d.panel({f}); base = fam.predict(cfg, {f}, f)[:, ix].astype("f8")
        if u == INF:
            return base, u
        G, H, n = self.system(fam, cfg, {f}, ix)
        return base + self.E[f] @ self.solve(G, H, n, u), u


def evaluate(data, families, arms, log=print):
    """Returns per-fold scores. arms: name -> {slide: array}."""
    sc = Scorer(data); tuned = {}
    for name, fam in families.items():
        t = time.time()
        for f in data.studies:
            q = fam.tune(f, sc); k = int(np.argmax(q))
            tuned[name, f] = (fam.configs[k], float(q[k]))
        log(f"tuned {name} in {time.time()-t:.0f}s")
        needed = []
        for f in data.studies:
            cfg = tuned[name, f][0]; rest = [g for g in data.studies if g != f]
            needed += [(cfg, {f})] + [(cfg, {f, g}) for g in rest]
            needed += [(cfg, {f, g, h}) for g, h in itertools.combinations(rest, 2)]
        fam.prepare(needed)
    out = {"folds": {}}
    for f in data.studies:
        ix = data.panel({f}); rec = {"families": {}}; preds = {}
        for a, E in arms.items():                       # one image block in memory at a time
            img = ImageArm(data, E() if callable(E) else E)
            for name, fam in families.items():
                preds[name, a] = img.run(f, fam, tuned[name, f][0], sc)
            del img
        for name, fam in families.items():              # test RNA is first read here
            cfg, inner = tuned[name, f]
            r = {"config": list(cfg), "inner_score": inner, "arms": {},
                 "baseline_slides": sc.slides(f, fam.predict(cfg, {f}, f)[:, ix].astype("f8"), ix)}
            r["baseline"] = float(np.mean(list(r["baseline_slides"].values())))
            for a in arms:
                p, u = preds[name, a]
                r["arms"][a] = {"score": sc.study(f, p, ix), "slides": sc.slides(f, p, ix), "uE": "inf" if u == INF else u}
            rec["families"][name] = r
            if hasattr(fam, "_pred"):
                fam._pred.clear()
        rec["primary_family"] = max(families, key=lambda n: rec["families"][n]["inner_score"])
        out["folds"][f] = rec
        log(f"fold {f} done")
    return out


# ------------------------------------------------------------------ summary and rule
def paired(d):
    from scipy import stats
    g = sorted(d); v = np.array([d[k] for k in g]); n = len(v)
    signs = np.array(list(itertools.product([-1, 1], repeat=n)))
    half = stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / math.sqrt(n)
    loo = [float(np.delete(v, i).mean()) for i in range(n)]
    return {"mean": float(v.mean()), "t95": [float(v.mean() - half), float(v.mean() + half)],
            "n_positive": int((v > 0).sum()), "n_studies": n, "loso_min": min(loo), "loso_max": max(loo),
            "signflip_p_two_sided": float(np.mean(np.abs((signs * v).mean(1)) >= abs(v.mean()) - 1e-12)),
            "per_study": {k: float(d[k]) for k in g}}


def gains(res, arm, family="primary", drop=()):
    """Gain per study. drop removes slides or whole studies from scoring only."""
    out = {}
    for f, r in res["folds"].items():
        x = r["families"][r["primary_family"] if family == "primary" else family]
        v = [x["arms"][arm]["slides"][s] - b for s, b in x["baseline_slides"].items() if s not in drop]
        if v and f not in drop:
            out[f] = float(np.mean(v))
    return out


def stage1_rule(phikon, imagenet=None):
    """Stop rule of docs/STAGE1_PROTOCOL.md on the primary contrast."""
    s = paired(phikon)
    checks = {"mean_at_least_0.03": s["mean"] >= 0.03, "at_least_6_positive": s["n_positive"] >= 6,
              "positive_without_any_one_study": s["loso_min"] > 0}
    if not all(checks.values()):
        return "STOP", checks
    if imagenet is None:
        return "PENDING_IMAGENET", checks
    checks["beats_imagenet_on_average"] = float(np.mean([phikon[k] - imagenet[k] for k in phikon])) > 0
    return ("CONTINUE" if checks["beats_imagenet_on_average"] else "STOP"), checks


# ------------------------------------------------------------------ real data
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_real():
    """Same loader, features and alignment guards as the frozen run."""
    from core.eval import zscore
    from streams.methods import bowel_stage2 as b2
    d, _, U, _, study, _, info = b2.prepare()
    slides = sorted(d); rows, at = {}, 0
    for s in slides:
        n = len(d[s]["spots"]); rows[s] = slice(at, at + n); at += n
    data = Data(slides=slides, study_of={s: study[s] for s in slides}, rows=rows,
                X=np.vstack([zscore(np.asarray(d[s]["C"]["combined"], "f8")) for s in slides]).astype("f4"),
                Y=np.vstack([d[s]["Y"] - d[s]["Y"].mean(0) for s in slides]).astype("f4"),
                genes=np.asarray(U).astype(str), var={s: np.var(d[s]["Y"], axis=0, ddof=1) for s in slides},
                xy={s: d[s]["xy"] for s in slides}, C_raw={s: d[s]["C"]["combined"] for s in slides})
    spots = {s: np.asarray(d[s]["spots"]).astype(str) for s in slides}
    hand = {s: np.asarray(d[s]["E"], "f4") for s in slides}
    return data, spots, hand, info


def load_arm(encoder, spots):
    from streams.methods.phikon_eval import load_vision
    return {s: load_vision(encoder, s, b)[0].astype("f4") for s, b in spots.items()}


def control_arms(data, E):
    """Broken-link versions of Phikon, built on demand. Each call is deterministic."""
    from streams.methods import controls as ct

    def full(seed):
        r = np.random.default_rng([SEED, 11, seed])
        return {s: ct.full_shuffle(E[s], r) for s in data.slides}

    def comp(seed):
        r = np.random.default_rng([SEED, 12, seed])
        return {s: ct.composition_matched_shuffle(E[s], data.C_raw[s], r) for s in data.slides}

    out = {"ctrl_torus": lambda: {s: ct.torus_shift(E[s], data.xy[s]) for s in data.slides}}
    for seed in (1, 2, 3):
        out[f"ctrl_full_shuffle_{seed}"] = lambda seed=seed: full(seed)
        out[f"ctrl_comp_shuffle_{seed}"] = lambda seed=seed: comp(seed)
    return out


def verify_lock(path):
    lock = json.loads(Path(path).read_text(encoding="utf-8"))
    for rel, want in lock["files"].items():
        if sha(ROOT / rel) != want:
            raise RuntimeError(f"REFUSED: {rel} differs from the lock")
    return lock


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lock", required=True); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--arms", choices=["main", "imagenet"], default="main")
    a = ap.parse_args(argv)
    verify_lock(a.lock)
    t0 = time.time(); data, spots, hand, info = load_real()
    if a.arms == "main":
        ph = load_arm("phikon", spots)
        arms = {"phikon": ph, "untrained_vitb16": load_arm("untrained_vitb16", spots), "handcrafted": hand}
        arms.update(control_arms(data, ph))
    else:
        arms = {"imagenet_dino_vitb16": load_arm("imagenet_dino_vitb16", spots)}
    fams = {"ridge": ridge_family(data), "kernel": kernel_family(data),
            "trees": TreeFamily(data, LOCAL / "trees", a.workers)}
    res = evaluate(data, fams, arms, log=lambda m: print(f"[{time.time()-t0:.0f}s] {m}", flush=True))
    res["universe"] = info; res["lock_sha256"] = sha(a.lock)
    RES.mkdir(parents=True, exist_ok=True)
    (RES / f"scores_{a.arms}.json").write_text(json.dumps(res, indent=1, default=float) + "\n", encoding="utf-8")
    summary = {arm: {fam: paired(gains(res, arm, fam)) for fam in ("primary",) + FAMILIES} for arm in arms}
    for arm in arms:
        summary[arm]["primary_without"] = {x: paired(gains(res, arm, drop=(x,))) for x in SENSITIVITY}
    (RES / f"summary_{a.arms}.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    if a.arms == "main":
        print(json.dumps(stage1_rule(gains(res, "phikon"))))
    print("finished", flush=True)


if __name__ == "__main__":
    main()
