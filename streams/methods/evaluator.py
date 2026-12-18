"""Leave-one-study-out evaluation: does image embedding E add within-slide RNA beyond composition C?

Design (see results/methods/summary.md for the claims this supports):
- Each slide is validated (unique barcodes, exact barcode agreement across blocks, finite
  arrays, shared gene universe). Features are z-scored within slide; training RNA is centred
  within slide and reduced to a 100-gene panel chosen from training slides only (mean
  within-slide variance, ties broken by gene ID).
- Ridge fits use per-study sufficient statistics (Gram and cross-product sums), so no
  stacked design matrix is ever built. Each study Gram is cached once.
- Methods: C, E, CAT (standardised concatenation, one penalty), TB (two-block, separate
  penalties), RES (out-of-fold C predictions inside training studies; E ridge on residuals).
- Every method receives exactly 25 tuning candidates, chosen by inner leave-one-study-out on
  training studies only (panel re-selected inside each inner fold). Penalties are
  lambda = n_train_rows * 10**u.
- fit() only sees a training RNA mapping (AccessLog) that contains training slides; the log
  records every RNA read so the run can prove no test RNA was touched before scoring.
- Predictions are written to disk before score_run reads test RNA.
"""
from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from core.eval import correlations, loso, zscore

N_PANEL = 100
PRIMARY_SEED = 48317
METHODS = ("C", "E", "CAT", "TB", "RES")
SINGLE_GRID = tuple(float(u) for u in np.linspace(-4.0, 2.0, 25))
PAIR_GRID = tuple(float(u) for u in np.linspace(-4.0, 2.0, 5))
SAFE_ID = re.compile(r"^[A-Za-z0-9_.-]+$")


def candidates(method):
    """Tuning grid. Every method has exactly 25 candidates (equal budget)."""
    if method in ("TB", "RES"):
        return [(a, b) for a in PAIR_GRID for b in PAIR_GRID]
    if method in ("C", "E", "CAT"):
        return [(a,) for a in SINGLE_GRID]
    raise ValueError(f"unknown method {method}")


def ordered_sha256(strings):
    """SHA256 of ordered strings, UTF-8, one newline after every item (contract rule)."""
    h = hashlib.sha256()
    for s in strings:
        h.update((str(s) + "\n").encode("utf-8"))
    return h.hexdigest()


def sha256_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@dataclass(frozen=True)
class Slide:
    """One slide. C is the composition block (pass the frozen comparator features here).
    Y is None for feature-only records. Optional *_barcodes must equal barcodes exactly."""

    slide_id: str
    study_id: str
    barcodes: object
    C: object
    E: object
    Y: object = None
    donor_id: str | None = None
    xy: object = None
    C_barcodes: object = None
    E_barcodes: object = None
    Y_barcodes: object = None

    def features_only(self):
        return replace(self, Y=None)


def _ids(values, name, minimum=1):
    a = np.asarray(values).astype(str)
    if a.ndim != 1 or a.size < minimum or np.unique(a).size != a.size:
        raise ValueError(f"{name}: need unique one-dimensional IDs (min {minimum})")
    return a


def _matrix(values, rows, name, cols=None):
    a = np.asarray(values, dtype=np.float64)
    if a.ndim != 2 or a.shape[0] != rows or a.shape[1] < 1 or not np.isfinite(a).all():
        raise ValueError(f"{name}: need finite 2-D array with {rows} rows")
    if cols is not None and a.shape[1] != cols:
        raise ValueError(f"{name}: expected {cols} columns, got {a.shape[1]}")
    return a


def validate(slides, genes):
    """Return validated slides, gene IDs, and the C and E widths. Refuses bad or mismatched input."""
    genes = _ids(genes, "genes", minimum=N_PANEL)
    out, p, d = {}, None, None
    for s in slides:
        if not SAFE_ID.match(s.slide_id) or not s.study_id:
            raise ValueError(f"bad slide or study id {s.slide_id!r}/{s.study_id!r}")
        if s.slide_id in out:
            raise ValueError(f"duplicate slide {s.slide_id}")
        bc = _ids(s.barcodes, f"{s.slide_id} barcodes", minimum=3)
        for name, other in (("C", s.C_barcodes), ("E", s.E_barcodes), ("Y", s.Y_barcodes)):
            if other is not None and not np.array_equal(np.asarray(other).astype(str), bc):
                raise ValueError(f"{s.slide_id}: {name} barcodes differ from slide barcodes")
        C = _matrix(s.C, bc.size, f"{s.slide_id} C")
        E = _matrix(s.E, bc.size, f"{s.slide_id} E")
        Y = None if s.Y is None else _matrix(s.Y, bc.size, f"{s.slide_id} Y", cols=genes.size)
        xy = None if s.xy is None else _matrix(s.xy, bc.size, f"{s.slide_id} xy", cols=2)
        p = C.shape[1] if p is None else p
        d = E.shape[1] if d is None else d
        if C.shape[1] != p or E.shape[1] != d:
            raise ValueError(f"{s.slide_id}: inconsistent block widths")
        out[s.slide_id] = replace(s, barcodes=bc, C=C, E=E, Y=Y, xy=xy)
    if len(out) < 4:
        raise ValueError("need at least four slides in four or more studies for nested tuning")
    return out, genes, p, d


@dataclass(frozen=True)
class Feat:
    study: str
    donor: str | None
    barcodes: np.ndarray
    zC: np.ndarray
    zE: np.ndarray


def make_features(valid):
    """Per-slide standardised features. Contains no RNA."""
    feats = {}
    for sid, s in valid.items():
        feats[sid] = Feat(s.study_id, s.donor_id, s.barcodes, zscore(s.C), zscore(s.E))
    studies = {f.study for f in feats.values()}
    if len(studies) < 4:
        raise ValueError("need at least four studies")
    return feats


class AccessLog(dict):
    """Training RNA mapping that records every key read (audit of test-RNA access)."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.accessed = set()

    def __getitem__(self, key):
        self.accessed.add(key)
        return super().__getitem__(key)


def select_panel(train_ids, Y, genes, n=N_PANEL):
    """Top-n genes by mean within-slide variance over training slides; ties by gene ID."""
    if not train_ids or len(set(train_ids)) != len(train_ids):
        raise ValueError("need unique training slide IDs")
    v = np.mean([np.var(Y[i], axis=0, ddof=1) for i in train_ids], axis=0)
    order = sorted(range(genes.size), key=lambda j: (-v[j], str(genes[j])))
    return np.asarray(order[:n], dtype=int)


class Context:
    """Holds features and per-study Gram caches. Gram blocks never involve RNA."""

    def __init__(self, feats):
        self.feats = feats
        self.members = {}
        for sid, f in feats.items():
            self.members.setdefault(f.study, []).append(sid)
        any_feat = next(iter(feats.values()))
        self.p = any_feat.zC.shape[1]
        self.k = self.p + any_feat.zE.shape[1]
        self._gram = {}

    def Z(self, sid):
        f = self.feats[sid]
        return np.hstack([f.zC, f.zE])

    def gram(self, study):
        if study not in self._gram:
            G = np.zeros((self.k, self.k))
            n = 0
            for sid in self.members[study]:
                Z = self.Z(sid)
                G += Z.T @ Z
                n += Z.shape[0]
            self._gram[study] = (G, n)
        return self._gram[study]


@dataclass
class Moments:
    studies: list
    G: dict
    H: dict
    n: dict
    p: int


def moments(ctx, train_ids, Y, P):
    """Per-study sufficient statistics on training slides (whole studies only)."""
    by = {}
    for sid in train_ids:
        by.setdefault(ctx.feats[sid].study, []).append(sid)
    G, H, n = {}, {}, {}
    for st in sorted(by):
        if sorted(by[st]) != sorted(ctx.members[st]):
            raise ValueError("training sets must contain whole studies")
        G[st], n[st] = ctx.gram(st)
        h = np.zeros((ctx.k, len(P)))
        for sid in by[st]:
            h += ctx.Z(sid).T @ Y[sid][:, P]
        H[st] = h
    return Moments(sorted(by), G, H, n, ctx.p)


def _solve(A, B, pen):
    return np.linalg.solve(A + np.diag(pen), B)


@dataclass
class Model:
    method: str
    weights: dict

    def digest(self):
        h = hashlib.sha256(self.method.encode())
        for key in sorted(self.weights):
            h.update(key.encode())
            h.update(np.ascontiguousarray(self.weights[key]).tobytes())
        return h.hexdigest()


def fit(method, cand, mom):
    """Fit one method on training sufficient statistics. Penalties are n_rows * 10**u."""
    p = mom.p
    G = sum(mom.G.values())
    H = sum(mom.H.values())
    n = sum(mom.n.values())
    k = G.shape[0]

    def pen(u, size):
        return np.full(size, n * 10.0 ** u)

    if method == "C":
        return Model("C", {"C": _solve(G[:p, :p], H[:p], pen(cand[0], p))})
    if method == "E":
        return Model("E", {"E": _solve(G[p:, p:], H[p:], pen(cand[0], k - p))})
    if method == "CAT":
        return Model("CAT", {"W": _solve(G, H, pen(cand[0], k))})
    if method == "TB":
        vec = np.concatenate([pen(cand[0], p), pen(cand[1], k - p)])
        return Model("TB", {"W": _solve(G, H, vec)})
    if method == "RES":
        if len(mom.studies) < 2:
            raise ValueError("RES needs at least two training studies")
        uC, uE = cand
        rhs = 0.0
        for st in mom.studies:
            # out-of-fold C predictions for study st, from a C ridge on the other studies
            Gm = G[:p, :p] - mom.G[st][:p, :p]
            Hm = H[:p] - mom.H[st][:p]
            nm = n - mom.n[st]
            Wm = _solve(Gm, Hm, np.full(p, nm * 10.0 ** uC))
            rhs = rhs + mom.H[st][p:] - mom.G[st][p:, :p] @ Wm
        WC = _solve(G[:p, :p], H[:p], pen(uC, p))
        WE = _solve(G[p:, p:], rhs, pen(uE, k - p))
        return Model("RES", {"C": WC, "E": WE})
    raise ValueError(f"unknown method {method}")


def predict(model, feat):
    if model.method == "C":
        return feat.zC @ model.weights["C"]
    if model.method == "E":
        return feat.zE @ model.weights["E"]
    if model.method in ("CAT", "TB"):
        return np.hstack([feat.zC, feat.zE]) @ model.weights["W"]
    if model.method == "RES":
        return feat.zC @ model.weights["C"] + feat.zE @ model.weights["E"]
    raise ValueError(model.method)


def slide_pcc(y, pred):
    """Mean over genes of within-slide Pearson correlation; degenerate genes score zero."""
    r, degenerate = correlations(y, pred)
    return float(np.mean(r)), int(degenerate)


def tune(method, ctx, train_ids, Y, genes, n_panel=N_PANEL):
    """Inner leave-one-study-out on training studies. Returns best candidate and inner scores."""
    studies = {i: ctx.feats[i].study for i in train_ids}
    donors = {i: ctx.feats[i].donor for i in train_ids if ctx.feats[i].donor}
    grid = candidates(method)
    table = []
    for _, inner_train, inner_test in loso(studies, donors):
        P = select_panel(inner_train, Y, genes, n_panel)
        mom = moments(ctx, inner_train, Y, P)
        truth = {i: Y[i][:, P] for i in inner_test}
        row = []
        for cand in grid:
            model = fit(method, cand, mom)
            scores = [slide_pcc(truth[i], predict(model, ctx.feats[i]))[0] for i in inner_test]
            row.append(float(np.mean(scores)))  # one held-out study per inner fold
        table.append(row)
    inner = np.mean(table, axis=0)  # equal weight per held-out study
    best = int(np.argmax(inner))
    return grid[best], inner


def run(slides, genes, *, comparator_id, run_dir, organ="synthetic", methods=METHODS,
        folds=None, n_panel=N_PANEL, seed=PRIMARY_SEED):
    """Fit and predict every outer fold, writing predictions before any scoring.

    Test RNA is never placed in the training mapping. The manifest records every RNA
    slide read during fitting; a fold fails if any test slide was read.
    """
    run_dir = Path(run_dir)
    valid, genes, p, d = validate(slides, genes)
    feats = make_features(valid)
    studies = {i: f.study for i, f in feats.items()}
    donors = {i: f.donor for i, f in feats.items() if f.donor}
    ctx = Context(feats)
    Y_all = {i: valid[i].Y for i in valid if valid[i].Y is not None}
    manifest = {
        "comparator_id": comparator_id, "organ": organ, "seed": seed, "n_panel": n_panel,
        "methods": list(methods), "genes_sha256": ordered_sha256(genes), "p": p, "d": d,
        "grid_single": list(SINGLE_GRID), "grid_pair": list(PAIR_GRID), "folds": [],
    }
    run_dir.mkdir(parents=True, exist_ok=True)
    for group, train_ids, test_ids in loso(studies, donors):
        if folds is not None and group not in folds:
            continue
        log = AccessLog({i: Y_all[i] for i in train_ids})
        P = select_panel(train_ids, log, genes, n_panel)
        fold = {
            "test_study": group, "train_ids": train_ids, "test_ids": test_ids,
            "panel_index": P.tolist(), "panel_sha256": ordered_sha256(genes[P]),
            "rows_sha256": {i: ordered_sha256(feats[i].barcodes) for i in test_ids},
            "choices": {}, "tuning_scores": {}, "weights_sha256": {}, "predictions": {},
        }
        mom = moments(ctx, train_ids, log, P)
        for method in methods:
            choice, inner = tune(method, ctx, train_ids, log, genes, n_panel)
            model = fit(method, choice, mom)
            fold["choices"][method] = list(choice)
            fold["tuning_scores"][method] = [float(x) for x in inner]
            fold["weights_sha256"][method] = model.digest()
            fold["predictions"][method] = {}
            for sid in test_ids:
                pred = predict(model, feats[sid]).astype(np.float64)
                path = run_dir / "predictions" / method / f"{sid}.npy"
                path.parent.mkdir(parents=True, exist_ok=True)
                np.save(path, pred)
                fold["predictions"][method][sid] = sha256_file(path)
        if not set(log.accessed) <= set(train_ids):
            raise RuntimeError(f"fold {group} read RNA outside training slides")
        fold["training_rna_read"] = sorted(log.accessed)
        manifest["folds"].append(fold)
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    return manifest


def score_run(run_dir, slides, genes, seed=PRIMARY_SEED):
    """Score saved predictions after verifying their hashes. Test RNA is read only here."""
    run_dir = Path(run_dir)
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    valid, genes, _, _ = validate(slides, genes)
    if ordered_sha256(genes) != manifest["genes_sha256"]:
        raise ValueError("gene universe differs from run manifest")
    rows = []
    for fold in manifest["folds"]:
        P = np.asarray(fold["panel_index"], dtype=int)
        if ordered_sha256(genes[P]) != fold["panel_sha256"]:
            raise ValueError("panel hash mismatch")
        for method in manifest["methods"]:
            for sid in fold["test_ids"]:
                path = run_dir / "predictions" / method / f"{sid}.npy"
                if sha256_file(path) != fold["predictions"][method][sid]:
                    raise ValueError(f"prediction changed after fit: {method} {sid}")
                pred = np.load(path, allow_pickle=False)
                pcc, degenerate = slide_pcc(valid[sid].Y[:, P], pred)
                rows.append({
                    "organ": manifest["organ"], "study_id": valid[sid].study_id, "slide_id": sid,
                    "panel_sha256": fold["panel_sha256"],
                    "rows_sha256": fold["rows_sha256"][sid], "method": method,
                    "pcc": pcc, "n_spots": int(pred.shape[0]), "n_genes": int(pred.shape[1]),
                    "n_degenerate": degenerate, "seed": seed,
                })
    return rows, manifest
