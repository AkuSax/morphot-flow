"""Shared math for the panel-normalization experiment: normalizations, panels, loaders, scoring, aggregation.

Reads only cached HEST (Partition D) and H19 external (Partition E) files. Writes nothing.
The ridge, the split, the penalties and the aggregation are the ones of explore/vm (imported, not edited).
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "explore/vm"))

import confirm  # noqa: E402
import home  # noqa: E402
import ladder as L  # noqa: E402
from ladder import F, centre, corr, halves, zscore  # noqa: E402

ENC = "uni2h_56"
DRAWS, N_LOCAL, START = 5, 300, 5
MIN_REL, MIN_GENES, MIN_TEST = L.MIN_REL, L.MIN_GENES, L.MIN_TEST


# ---------- normalizations ----------
def normalize(Y, kind="std", denom=None, cols=None):
    """Targets of integer counts Y (cells x panel genes).

    std:  log1p(100 c / sum over the denominator genes); denom None = the whole panel. This is the repository's target.
    med:  log1p(m c / sum), m = median denominator total of the cells (panel-size-aware scale factor).
    raw:  log1p(c). No denominator.
    sqrt: sqrt(c). Variance-stabilized counts, no denominator.
    denom, cols: column indices of the denominator genes and of the genes to return.
    """
    Y = np.asarray(Y)
    part = Y if cols is None else Y[:, cols]
    if kind == "raw":
        return np.log1p(part).astype(np.float32)
    if kind == "sqrt":
        return np.sqrt(part).astype(np.float32)
    if kind not in ("std", "med"):
        raise ValueError(kind)
    total = (Y if denom is None else Y[:, denom]).sum(1, keepdims=True, dtype=np.int64)
    m = 100.0 if kind == "std" else float(max(np.median(total), 1.0))
    return np.log1p(m * part / np.maximum(total, 1)).astype(np.float32)


def positions(genes, wanted):
    """Columns of `genes` that are in the set `wanted`, in the order of `genes`."""
    return np.array([j for j, g in enumerate(genes) if g in wanted], dtype=np.int64)


def intersection(source_genes, target_genes):
    """Columns in the source of the genes shared with the target."""
    return positions(source_genes, set(target_genes))


def core_genes(panels, k):
    """Genes measured by at least k of the given panels. Gene lists only."""
    n = {}
    for p in panels:
        for g in set(p):
            n[g] = n.get(g, 0) + 1
    return {g for g, c in n.items() if c >= k}


# ---------- sections ----------
def hest_ids():
    return list(home.IDS)


def external_ids():
    return confirm.new_ids() if hasattr(confirm, "new_ids") else json.loads((confirm.NEW / "gate.json").read_text())["keep"]


def raw_section(i):
    """Counts, count split, image features and metadata, with the cells and seeds of home.section / confirm.new_section."""
    new = i not in home.IDS
    X = (confirm.NEW / "x") if new else home.X
    info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
    keep = ~z["dense"]
    Y = sparse.load_npz(X / f"{i}.counts.npz")[np.flatnonzero(keep)]
    if Y.dtype.kind not in "iu":
        raise ValueError(f"{i}: counts are not integers ({Y.dtype})")
    Y = Y.toarray()
    seed = [zlib.crc32(i.encode()), 9] if new else home.IDS.index(i)
    B = np.random.default_rng(seed).binomial(Y, 0.5)
    feats = (confirm.NEW if new else home.HOME) / f"features/{ENC}/{i}.npy"
    patient = None if info["patient"] in ("nan", "None", "") else f"{info['study']}|{info['patient']}"
    if new:                                              # confirm.new_section keeps the string as it is
        patient = f"{info['study']}|{info['patient']}"
    return dict(id=i, new=new, study=info["study"], organ=info["organ"], patient=patient, um=z["um"][keep], genes=[str(g) for g in z["genes"]],
                Y=Y, B=B, C=Y - B, Z=torch.tensor(np.load(feats)[keep]).to(F))


# ---------- scoring ----------
def ridge(A, c, k):
    """Ridge weights for one penalty index."""
    eye = torch.eye(len(A), dtype=F)
    return torch.cholesky_solve(c, torch.linalg.cholesky(A + float(L.ALPHAS[k]) * eye))


class Test:
    """Test cells of one half: mean of the two raw correlations with the count halves, from second moments."""

    def __init__(self, Z, B, C):
        Z = centre(Z)
        self.n, self.G, self.Z = len(Z), Z.T @ Z, Z
        self.t = []
        for v in (B, C):
            v = centre(v)
            self.t.append((Z.T @ v, v.pow(2).sum(0)))

    def __call__(self, W):
        q = (W * (self.G @ W)).sum(-2).clamp_min(0)
        out = 0
        for x, v in self.t:
            d = (q * v).sqrt()
            out = out + torch.where(d > 1e-9, (W * x).sum(-2) / d.clamp_min(1e-9), torch.zeros_like(d))
        return out / 2


def rescaled(W, Ztr, Btr, Ctr, Zte, Bte, Cte):
    """MSE and R2 after one affine map per gene, fitted on train-half cells and one count half, scored on test cells and the other half.

    Cells and counts of the fit and of the score are disjoint. Returns (mse, r2), each the mean of the two directions, per gene.
    """
    ztr, zte = centre(Ztr), centre(Zte)
    Ptr, Pte = ztr @ W, zte @ W
    mse, r2 = 0, 0
    for fit, score in ((Btr, Cte), (Ctr, Bte)):
        p = Ptr - Ptr.mean(0)
        b = (p * (fit - fit.mean(0))).sum(0) / p.pow(2).sum(0).clamp_min(1e-12)
        a = fit.mean(0) - b * Ptr.mean(0)
        e = (score - a - b * Pte).pow(2).mean(0)
        v = (score - score.mean(0)).pow(2).mean(0)
        mse = mse + e / 2
        r2 = r2 + torch.where(v > 1e-12, 1 - e / v.clamp_min(1e-12), torch.zeros_like(e)) / 2
    return mse, r2


def draws_of(i, h, tr):
    """The five samples of local cells of H19."""
    rng = np.random.default_rng([zlib.crc32(i.encode()), h])
    return [rng.permutation(tr)[:N_LOCAL] for _ in range(DRAWS)]


# ---------- grouping and aggregation ----------
def blocks(rows):
    """Connected components over sections that share a donor (within a study) or a glass-slide H&E file.

    rows: dicts with id, study, donor (None if unknown), slide (None if unknown). Returns {id: block name}.
    """
    parent = {r["id"]: r["id"] for r in rows}

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    first = {}
    for r in rows:
        keys = []
        if r.get("donor") not in (None, "", "None", "nan"):
            keys.append(("donor", r["study"], str(r["donor"]).lower().replace(" ", "")))
        if r.get("slide"):
            keys.append(("slide", r["slide"]))
        for k in keys:
            if k in first:
                a, b = find(r["id"]), find(first[k])
                if a != b:
                    parent[max(a, b)] = min(a, b)
            else:
                first[k] = r["id"]
    return {r["id"]: find(r["id"]) for r in rows}


def aggregate(items, levels):
    """Nested means. items: [(keys, value)], keys outermost first; returns {outermost key: mean}. levels: number of keys."""
    tree = {}
    for keys, v in items:
        if len(keys) != levels:
            raise ValueError("wrong number of keys")
        d = tree
        for k in keys[:-1]:
            d = d.setdefault(k, {})
        d.setdefault(keys[-1], []).append(v)

    def mean(d):
        return float(np.mean([mean(x) for x in d.values()])) if isinstance(d, dict) else float(np.mean(d))
    return {k: mean(v) for k, v in tree.items()}
