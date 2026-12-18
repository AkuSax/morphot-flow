"""Importable inference interface for one outer fold of one comparator.

Returns feature matrices, tuned settings, panel and held-out predictions. Training uses
only training-study statistics. Held-out RNA is used only to score, never to fit.
"""
from pathlib import Path

import numpy as np

from .config import COMPARATORS, LOCAL_OUT
from .data import development_slides, load_genes, sha256_lines
from .model import Fitter, groups_of, tune
from .store import build_store, slide_features  # noqa: F401  (re-exported for callers)
from .model import safe


def load_store(rebuild=False):
    return build_store(development_slides(), rebuild=rebuild)


def outer_fold(store, held_out_study, method, tuned=True, weighting="pooled", universe=None):
    """Fit one comparator on all other studies and predict one held-out study."""
    if method not in COMPARATORS:
        raise KeyError(f"unknown comparator {method}")
    slides = list(universe) if universe is not None else sorted(store)
    groups = groups_of(store, slides)
    if held_out_study not in groups:
        raise KeyError(f"unknown study {held_out_study}")
    test = groups[held_out_study]
    train = [s for s in slides if s not in test]
    fitter = Fitter(store, weighting)
    if tuned:
        setting, _ = tune(fitter, train, method)
    else:
        setting = {"key": f"{method}|l3" if COMPARATORS[method][1] else method, "alpha": 100.0,
                   "inner_score": None}
    W, P = fitter.fit(train, setting["key"], setting["alpha"])
    genes = load_genes()[P]
    s = safe(setting["key"])
    result = {
        "outer_study": held_out_study, "method": method, "weighting": weighting,
        "settings": setting, "train_ids": train, "test_ids": test,
        "panel_index": P, "panel_gene_ids": genes.tolist(),
        "panel_sha256": sha256_lines(genes.tolist()), "weights": W,
        "train_features": {t: store[t][f"Z__{s}"] for t in train},
        "test_features": {t: store[t][f"Z__{s}"] for t in test},
        "predictions": {}, "pcc": {}, "n_degenerate": {}, "rows_sha256": {},
    }
    for t in test:
        r, nd, pred = fitter.score(t, setting["key"], W, P)
        result["predictions"][t] = pred.astype(np.float32)
        result["pcc"][t] = float(r.mean())
        result["n_degenerate"][t] = nd
        result["rows_sha256"][t] = str(store[t]["row_sha"])
    return result


def save_fold(result, folder=None):
    """Save per-gene predictions, gene IDs and fold membership before any scoring is reported."""
    folder = Path(folder or LOCAL_OUT / "interface")
    folder.mkdir(parents=True, exist_ok=True)
    name = f"{result['method']}_{result['outer_study']}_{result['weighting']}".replace("|", "_")
    arrays = {f"pred__{s}": v for s, v in result["predictions"].items()}
    path = folder / f"{name}.npz"
    np.savez(path, gene_ids=np.array(result["panel_gene_ids"]),
             panel_index=result["panel_index"], train_ids=np.array(result["train_ids"]),
             test_ids=np.array(result["test_ids"]), **arrays)
    return path
