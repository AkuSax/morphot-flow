"""Independent review checks for methods stage 2 (development Bowel only).

Own code throughout: scoring, paired summaries, fold PCC and ridge fits are re-implemented here and do
NOT import streams.methods scoring or core.eval. The only pipeline import is in `adversarial_validator`,
which asks the real evaluator whether it rejects a row-rolled composition block.

Run from the repository root:  .\\run.ps1 python -m streams.review.recompute [section ...]
Sections: deltas, fold, decomp, sweep, align, adversarial, power, rescore (default: all).
Writes compact evidence to results/review/ (JSON or CSV). Reads results/methods/real/ and
local/data, local/methods/real/ (large, not committed).
"""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "local" / "data"
FEAT = ROOT / "local" / "methods" / "real" / "features"
RUNS = ROOT / "local" / "methods" / "real" / "runs"
SCORES = ROOT / "results" / "methods" / "real"
OUT = ROOT / "results" / "review"
FRAC_IDX = [5, 6, 7, 8, 9, 19, 20, 21, 22, 23]  # *_fraction_* columns of cells.npy (checked by name)
SEED = 48317
N_PANEL = 100


# ----------------------------------------------------------------- primitives (no pipeline imports)
def ordered_sha256(strings):
    h = hashlib.sha256()
    for s in strings:
        h.update((str(s) + "\n").encode("utf-8"))
    return h.hexdigest()


def zscore(x):
    z = x - x.mean(axis=0)
    s = z.std(axis=0)
    return z / np.where(s < 1e-10, 1.0, s)


def pcc_mean(Y, P):
    """Mean over genes of within-slide Pearson r; a constant column scores zero."""
    a = Y - Y.mean(axis=0)
    b = P - P.mean(axis=0)
    den = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    ok = den > 1e-11
    r = np.zeros(Y.shape[1])
    r[ok] = (a * b).sum(axis=0)[ok] / den[ok]
    return float(r.mean())


def log_norm(X):
    tot = np.asarray(X.sum(axis=1)).ravel()
    L = X.tocsr().astype(np.float64).copy()
    L.data = np.log1p(L.data * np.repeat(1e4 / np.maximum(1.0, tot), np.diff(L.indptr)))
    return L


def equal_group_mean(values_by_group):
    return float(np.mean([np.mean(v) for v in values_by_group.values()]))


def signflip(d):
    d = np.asarray(d, float)
    k = d.size
    flips = (np.array(list(itertools.product([-1.0, 1.0], repeat=k))) * d).mean(axis=1)
    obs = d.mean()
    return {"p_two_sided": float(np.mean(np.abs(flips) >= abs(obs) - 1e-12)),
            "p_one_sided": float(np.mean(flips >= obs - 1e-12)),
            "min_possible_one_sided": 1.0 / 2 ** k}


def group_bootstrap(d, seed=SEED, n=10000):
    d = np.asarray(d, float)
    idx = np.random.default_rng(seed).integers(0, d.size, size=(n, d.size))
    lo, hi = np.percentile(d[idx].mean(axis=1), [2.5, 97.5])
    return float(lo), float(hi)


def read_scores(path):
    with open(path, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    by = {}
    study = {}
    for r in rows:
        by.setdefault(r["method"], {})[r["slide_id"]] = float(r["pcc"])
        study[r["slide_id"]] = r["study_id"]
    return by, study


# ----------------------------------------------------------------- 1. paired deltas from score files
def deltas():
    out = {}
    for var in ("fractions", "all28", "combined"):
        by, study = read_scores(SCORES / f"scores_{var}.csv")
        groups = sorted(set(study.values()))
        slides = sorted(by["C"])
        res = {"C_equal_study_mean": equal_group_mean({g: [by["C"][s] for s in slides if study[s] == g] for g in groups})}
        for m in ("E", "CAT", "TB", "RES"):
            per = {g: float(np.mean([by[m][s] - by["C"][s] for s in slides if study[s] == g])) for g in groups}
            d = np.array([per[g] for g in groups])
            loso = [float(np.delete(d, j).mean()) for j in range(d.size)]
            res[m] = {"mean": float(d.mean()), "n_positive": int((d > 0).sum()), "n_zero": int((d == 0).sum()),
                      "loso_min": min(loso), "loso_max": max(loso), "sd_groups": float(d.std(ddof=1)),
                      "boot95": group_bootstrap(d), "signflip": signflip(d), "per_group": per}
        out[var] = res
    return out


# ----------------------------------------------------------------- bowel data loader (one slide at a time)
def slide_ids():
    return sorted(p.name for p in DATA.iterdir() if p.is_dir())


def load_bowel():
    """Return dict with per-slide composition (ZC), E (ZE), gene-universe-restricted log values (YU) and
    the manifest-matched panels per outer fold. Panels are recomputed from training slides only."""
    sids = slide_ids()
    genes = np.load(DATA / "TENX70" / "genes.npy").astype(str)
    man = json.loads((RUNS / "primary_fractions" / "manifest.json").read_text())
    V, ZC, ZE = {}, {}, {}
    for sid in sids:
        X = sp.load_npz(DATA / sid / "counts.npz")
        L = log_norm(X)
        n = L.shape[0]
        m1 = np.asarray(L.sum(axis=0)).ravel() / n
        m2 = np.asarray(L.multiply(L).sum(axis=0)).ravel() / n
        V[sid] = (m2 - m1 ** 2) * n / (n - 1)
        cells = np.load(DATA / sid / "cells.npy").astype(np.float64)
        ZC[sid] = zscore(cells[:, FRAC_IDX])
        ZE[sid] = zscore(np.load(FEAT / f"{sid}.npz")["E"].astype(np.float64))
        del X, L
    panels = {}
    for f in man["folds"]:
        mv = np.mean([V[s] for s in f["train_ids"]], axis=0)
        order = sorted(range(genes.size), key=lambda j: (-mv[j], genes[j]))
        P = np.array(order[:N_PANEL])
        if ordered_sha256(genes[P]) != f["panel_sha256"]:
            raise RuntimeError(f"panel mismatch for {f['test_study']}")
        panels[f["test_study"]] = P
    union = sorted(set(np.concatenate(list(panels.values())).tolist()))
    upos = {j: k for k, j in enumerate(union)}
    YU = {}
    for sid in sids:
        X = sp.load_npz(DATA / sid / "counts.npz")
        YU[sid] = log_norm(X)[:, union].toarray()
        del X
    return {"man": man, "ZC": ZC, "ZE": ZE, "YU": YU, "panels": panels, "upos": upos, "genes": genes}


def fit_block(train, Z, Y, pen_by_block, sizes):
    """Ridge on stacked blocks. Z: slide -> design, Y: slide -> target; pen_by_block: list of exponents."""
    n_tr = sum(Z[s].shape[0] for s in train)
    G = sum(Z[s].T @ Z[s] for s in train)
    H = sum(Z[s].T @ Y[s] for s in train)
    pen = np.concatenate([np.full(k, n_tr * 10 ** u) for k, u in zip(sizes, pen_by_block)])
    return np.linalg.solve(G + np.diag(pen), H)


def _blocks(B, s, which):
    if which == "C":
        return B["ZC"][s]
    if which == "E":
        return B["ZE"][s]
    return np.hstack([B["ZC"][s], B["ZE"][s]])


# ----------------------------------------------------------------- 2. one full fold from raw inputs
def fold_check(B=None):
    """TENX70 fold (test = CRC11MM group): recompute C, E and TB predictions from raw inputs with the saved
    manifest penalties and compare with saved prediction files and with scores_fractions.csv."""
    B = B or load_bowel()
    f = next(x for x in B["man"]["folds"] if x["test_study"] == "BOW_10X_CRC11MM_2023")
    tr, te = f["train_ids"], f["test_ids"][0]
    pc = [B["upos"][j] for j in B["panels"][f["test_study"]]]
    Y = {s: B["YU"][s][:, pc] for s in tr + [te]}
    by, _ = read_scores(SCORES / "scores_fractions.csv")
    rep = {"panel_sha_matches_manifest": True, "rows_sha_matches": ordered_sha256(
        np.load(DATA / te / "spot_ids.npy").astype(str)) == f["rows_sha256"][te]}
    for meth, pen in (("C", [f["choices"]["C"][0]]), ("E", [f["choices"]["E"][0]]),
                      ("TB", f["choices"]["TB"])):
        which = {"C": "C", "E": "E", "TB": "CE"}[meth]
        if meth == "TB":
            Z = {s: np.hstack([B["ZC"][s], B["ZE"][s]]) for s in tr + [te]}
            n_tr = sum(Z[s].shape[0] for s in tr)
            G = sum(Z[s].T @ Z[s] for s in tr); H = sum(Z[s].T @ Y[s] for s in tr)
            pvec = np.concatenate([np.full(10, n_tr * 10 ** pen[0]), np.full(42, n_tr * 10 ** pen[1])])
            W = np.linalg.solve(G + np.diag(pvec), H)
            pred = Z[te] @ W
        else:
            Z = {s: _blocks(B, s, which) for s in tr + [te]}
            W = fit_block(tr, Z, Y, pen, [Z[tr[0]].shape[1]])
            pred = Z[te] @ W
        saved = np.load(RUNS / "primary_fractions" / "predictions" / meth / f"{te}.npy")
        sha_ok = hashlib.sha256((RUNS / "primary_fractions" / "predictions" / meth / f"{te}.npy").read_bytes()).hexdigest() \
            == f["predictions"][meth][te]
        rep[meth] = {"choice": pen, "saved_sha_matches": sha_ok, "max_abs_diff_vs_saved": float(np.abs(pred - saved).max()),
                     "pcc_recomputed": pcc_mean(Y[te], pred), "pcc_scores_fractions_csv": by[meth][te]}
    rep["test_slide"] = te
    return rep


# ----------------------------------------------------------------- 3. decomposition of TB minus C
def decomposition(B=None):
    """TB - C_chosen = (C at TB's own C penalty - C_chosen) [penalty-grid part] + (TB - C at TB's C penalty) [E part]."""
    B = B or load_bowel()
    rows = []
    for f in B["man"]["folds"]:
        tr, grp = f["train_ids"], f["test_study"]
        pc = [B["upos"][j] for j in B["panels"][grp]]
        Y = {s: B["YU"][s][:, pc] for s in tr + f["test_ids"]}
        Zc = {s: B["ZC"][s] for s in tr + f["test_ids"]}
        Zt = {s: np.hstack([B["ZC"][s], B["ZE"][s]]) for s in tr + f["test_ids"]}
        uC, uTB = f["choices"]["C"][0], f["choices"]["TB"]
        Wc = fit_block(tr, Zc, Y, [uC], [10])
        Wcp = fit_block(tr, Zc, Y, [uTB[0]], [10])
        Wtb = fit_block(tr, Zt, Y, uTB, [10, 42])
        per = []
        for t in f["test_ids"]:
            per.append([pcc_mean(Y[t], Zc[t] @ Wc), pcc_mean(Y[t], Zc[t] @ Wcp), pcc_mean(Y[t], Zt[t] @ Wtb)])
        m = np.mean(per, axis=0)
        rows.append({"group": grp, "n_slides": len(per), "C_chosen": m[0], "C_at_TB_Cpen": m[1], "TB": m[2],
                     "TB_minus_C": m[2] - m[0], "penalty_part": m[1] - m[0], "E_part": m[2] - m[1],
                     "u_C": uC, "u_TB": uTB})
    tot = {k: float(np.mean([r[k] for r in rows])) for k in ("TB_minus_C", "penalty_part", "E_part")}
    no152 = [r["E_part"] for r in rows if "TENX152" not in r["group"]]
    tot["E_part_without_TENX152"] = float(np.mean(no152))
    tot["E_part_positive_groups"] = int(sum(r["E_part"] > 0 for r in rows))
    return rows, tot


# ----------------------------------------------------------------- 4. penalty sweeps (descriptive, not tuned)
def penalty_sweep(B=None):
    """TB-minus-C over a shared E-penalty grid with each fold's own C penalty. Also E_perp: E with its
    linear fit on C removed (feature-only, fitted on training slides)."""
    B = B or load_bowel()
    grid = [-1.0, 0.0, 0.5, 1.0, 2.0, 2.5, 3.0, 4.0]
    res = {"raw": {u: [] for u in grid}, "perp": {u: [] for u in grid}}
    for f in B["man"]["folds"]:
        tr, grp = f["train_ids"], f["test_study"]
        pc = [B["upos"][j] for j in B["panels"][grp]]
        Y = {s: B["YU"][s][:, pc] for s in tr + f["test_ids"]}
        Zc = {s: B["ZC"][s] for s in tr + f["test_ids"]}
        Bm = np.linalg.lstsq(np.vstack([Zc[s] for s in tr]), np.vstack([B["ZE"][s] for s in tr]), rcond=None)[0]
        EP = {s: zscore(B["ZE"][s] - B["ZC"][s] @ Bm) for s in tr + f["test_ids"]}
        Wc = fit_block(tr, Zc, Y, [f["choices"]["C"][0]], [10])
        base = np.mean([pcc_mean(Y[t], Zc[t] @ Wc) for t in f["test_ids"]])
        for name, E in (("raw", B["ZE"]), ("perp", EP)):
            Zt = {s: np.hstack([Zc[s], E[s]]) for s in tr + f["test_ids"]}
            for u in grid:
                W = fit_block(tr, Zt, Y, [f["choices"]["TB"][0], u], [10, 42])
                res[name][u].append(np.mean([pcc_mean(Y[t], Zt[t] @ W) for t in f["test_ids"]]) - base)
    out = {}
    for name in res:
        out[name] = {str(u): {"equal_group_mean": float(np.mean(v)), "n_positive": int(sum(x > 0 for x in v)),
                              "per_group": [round(float(x), 4) for x in v]} for u, v in res[name].items()}
    return out


def cat_profile(B=None):
    """CAT-minus-C with C at each fold's own penalty and one shared CAT penalty (descriptive)."""
    B = B or load_bowel()
    us = [-2.5, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0]
    acc = {u: [] for u in us}
    for f in B["man"]["folds"]:
        tr, grp = f["train_ids"], f["test_study"]
        pc = [B["upos"][j] for j in B["panels"][grp]]
        Y = {s: B["YU"][s][:, pc] for s in tr + f["test_ids"]}
        Zc = {s: B["ZC"][s] for s in tr + f["test_ids"]}
        Zt = {s: np.hstack([B["ZC"][s], B["ZE"][s]]) for s in tr + f["test_ids"]}
        Wc = fit_block(tr, Zc, Y, [f["choices"]["C"][0]], [10])
        base = np.mean([pcc_mean(Y[t], Zc[t] @ Wc) for t in f["test_ids"]])
        for u in us:
            W = fit_block(tr, Zt, Y, [u], [52])
            acc[u].append(np.mean([pcc_mean(Y[t], Zt[t] @ W) for t in f["test_ids"]]) - base)
    return {str(u): {"equal_group_mean": float(np.mean(v)), "n_positive": int(sum(x > 0 for x in v))}
            for u, v in acc.items()}


# ----------------------------------------------------------------- 5. adversarial mismatch tests
def adversarial(B=None):
    """Alignment failures on the TENX70 fold, C-only at the manifest penalty, plus the pipeline validator."""
    B = B or load_bowel()
    f = next(x for x in B["man"]["folds"] if x["test_study"] == "BOW_10X_CRC11MM_2023")
    tr, te = f["train_ids"], "TENX70"
    pc = [B["upos"][j] for j in B["panels"][f["test_study"]]]
    Y = {s: B["YU"][s][:, pc] for s in tr + [te]}
    rng = np.random.default_rng(1)

    def run(Ctest_fn, Ctrain_fn):
        Ztr = {s: Ctrain_fn(s) for s in tr}
        W = fit_block(tr, Ztr, {s: Y[s] for s in tr}, [f["choices"]["C"][0]], [10])
        return pcc_mean(Y[te], Ctest_fn(te) @ W)

    out = {"correct": run(lambda s: B["ZC"][s], lambda s: B["ZC"][s])}
    out["test_C_rows_shuffled"] = run(lambda s: B["ZC"][s][rng.permutation(B["ZC"][s].shape[0])], lambda s: B["ZC"][s])
    out["train_and_test_C_rows_shuffled"] = run(lambda s: B["ZC"][s][rng.permutation(B["ZC"][s].shape[0])],
                                               lambda s: B["ZC"][s][rng.permutation(B["ZC"][s].shape[0])])
    out["test_C_rolled_one_row"] = run(lambda s: np.roll(B["ZC"][s], 1, axis=0), lambda s: B["ZC"][s])
    # E-only model: fit on training E, score the test slide with its E rows rolled by one
    WE = fit_block(tr, {s: B["ZE"][s] for s in tr}, {s: Y[s] for s in tr}, [f["choices"]["E"][0]], [42])
    out["E_only_correct"] = pcc_mean(Y[te], B["ZE"][te] @ WE)
    out["E_only_test_E_rolled_one_row"] = pcc_mean(Y[te], np.roll(B["ZE"][te], 1, axis=0) @ WE)
    return out


def adversarial_validator():
    """Does the real evaluator refuse row-rolled composition when no barcode arrays are supplied?"""
    sys.path.insert(0, str(ROOT))
    from streams.methods import evaluator as ev
    from streams.baseline.data import load_genes
    genes = load_genes()
    sids = slide_ids()
    slides = []
    for sid in sids:
        spots = np.load(DATA / sid / "spot_ids.npy").astype(str)
        cells = np.load(DATA / sid / "cells.npy").astype(float)
        E = np.load(FEAT / f"{sid}.npz")["E"].astype(float)
        slides.append(ev.Slide(sid, sid, spots, cells[:, FRAC_IDX], E, None, None, None))
    accepted_correct = len(ev.validate(slides, genes)[0])
    rolled = [ev.Slide(s.slide_id, s.study_id, s.barcodes, np.roll(s.C, 1, axis=0), s.E, None, None, None)
              for s in slides]
    accepted_rolled = len(ev.validate(rolled, genes)[0])
    return {"slides": len(slides), "accepted_correct": accepted_correct, "accepted_row_rolled_C": accepted_rolled,
            "barcode_guard_used_by_stage2": False}


# ----------------------------------------------------------------- 6. alignment via marker genes
def alignment():
    markers = {"EPCAM": ["Neoplastic", "Epithelial"], "KRT8": ["Neoplastic", "Epithelial"],
               "PTPRC": ["Inflammatory"], "COL1A2": ["Connective"], "DCN": ["Connective"]}
    sids = slide_ids()
    cols = json.loads((DATA / "TENX70" / "metadata.json").read_text())["cells_columns"]
    genes = np.load(DATA / "TENX70" / "genes.npy").astype(str)
    gidx = {g: int(np.where(genes == g)[0][0]) for g in markers}
    rng = np.random.default_rng(0)
    out = {}
    for sid in sids:
        X = sp.load_npz(DATA / sid / "counts.npz").tocsr()
        tot = np.asarray(X.sum(axis=1)).ravel()
        cells = np.load(DATA / sid / "cells.npy").astype(float)
        L = {g: np.log1p(1e4 * X[:, gidx[g]].toarray().ravel() / np.maximum(tot, 1)) for g in markers}

        def score(C):
            vals = []
            for g, names in markers.items():
                f = sum(C[:, cols.index(f"r35_fraction_{n}")] for n in names)
                vals.append(stats.spearmanr(f, L[g]).statistic)
            return float(np.mean(vals))
        out[sid] = {"real": round(score(cells), 3),
                    "shuffled_mean_of_5": round(float(np.mean([score(cells[rng.permutation(cells.shape[0])]) for _ in range(5)])), 3),
                    "rolled_one_row": round(score(np.roll(cells, 1, axis=0)), 3)}
        del X
    return out


# ----------------------------------------------------------------- 7. power and SD uncertainty
def power(delta_result):
    def mde(sd, k):
        return (stats.t.ppf(0.975, k - 1) + stats.t.ppf(0.8, k - 1)) * sd / np.sqrt(k)

    def sd_ci(sd, n):
        return (sd * np.sqrt((n - 1) / stats.chi2.ppf(0.975, n - 1)), sd * np.sqrt((n - 1) / stats.chi2.ppf(0.025, n - 1)))
    proxy7 = [0.0296782, -0.0138155, -0.0334569, -0.0513115, -0.0680805, 0.0186982, -0.0518417]
    cands = {"pilot_image_block_proxy_7_groups": (float(np.std(proxy7, ddof=1)), 7),
             "TB_minus_C_fractions_8_groups": (delta_result["fractions"]["TB"]["sd_groups"], 8),
             "CAT_minus_C_fractions_8_groups": (delta_result["fractions"]["CAT"]["sd_groups"], 8)}
    out = {}
    for name, (sd, n) in cands.items():
        lo, hi = sd_ci(sd, n)
        out[name] = {"sd": sd, "sd_ci95_chi2": [lo, hi], "mde80_k4": mde(sd, 4), "mde80_k4_range_over_sd_ci": [mde(lo, 4), mde(hi, 4)],
                     "mde80_k6": mde(sd, 6), "mde80_k8": mde(sd, 8)}
    out["signflip_min_one_sided_p"] = {str(k): 1 / 2 ** k for k in (3, 4, 6, 8)}
    return out


# ----------------------------------------------------------------- 8. rescoring of saved run predictions
def rescore(B=None, names=("ctrl_none", "ctrl_E_comp_shuffle_s1", "ctrl_E_full_shuffle_s1", "ctrl_E_gaussian_s1",
                           "ctrl_E_torus_shift_s1", "meas_s1.0_seed1", "planted_s0.5_seed1", "planted_s8.0_seed1")):
    B = B or load_bowel()
    res = {}
    for name in names:
        rd = RUNS / name
        man = json.loads((rd / "manifest.json").read_text())
        gains, bad = {}, 0
        for f in man["folds"]:
            pc = [B["upos"][j] for j in B["panels"][f["test_study"]]]
            vals = []
            for t in f["test_ids"]:
                pr = {}
                for meth in ("C", "TB"):
                    p = rd / "predictions" / meth / f"{t}.npy"
                    bad += hashlib.sha256(p.read_bytes()).hexdigest() != f["predictions"][meth][t]
                    pr[meth] = np.load(p)
                vals.append(pcc_mean(B["YU"][t][:, pc], pr["TB"]) - pcc_mean(B["YU"][t][:, pc], pr["C"]))
            gains[f["test_study"]] = float(np.mean(vals))
        v = np.array(list(gains.values()))
        res[name] = {"hash_mismatches": bad, "TB_minus_C_equal_group": float(v.mean()), "n_positive": int((v > 0).sum()), "n_groups": int(v.size)}
    return res


# ----------------------------------------------------------------- 9. comparator boundary and pilot penalty
def comparator_boundary(B=None):
    """C-only fractions model over a wider penalty grid (descriptive): is the chosen edge value saturated?"""
    B = B or load_bowel()
    grid = [-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 2.5, 3.0, 4.0]
    out = {}
    for f in B["man"]["folds"]:
        tr, grp = f["train_ids"], f["test_study"]
        pc = [B["upos"][j] for j in B["panels"][grp]]
        Y = {s: B["YU"][s][:, pc] for s in tr + f["test_ids"]}
        Zc = {s: B["ZC"][s] for s in tr + f["test_ids"]}
        out[grp] = {"chosen_u": f["choices"]["C"][0]}
        for u in grid:
            W = fit_block(tr, Zc, Y, [u], [10])
            out[grp][str(u)] = float(np.mean([pcc_mean(Y[t], Zc[t] @ W) for t in f["test_ids"]]))
    return out


def pilot_penalty(B=None):
    """CAT minus C with the pilot's ABSOLUTE ridge penalty 100 (not n-scaled), same features and per-fold panels.
    Reproduces the pilot's -0.024 seven-group proxy when TENX70 is excluded from the mean; also checks the
    design in which TENX70 is removed from training."""
    B = B or load_bowel()
    res = {"eight_groups_TENX70_in_training": {}, "seven_groups_TENX70_removed_from_training": {}}
    for f in B["man"]["folds"]:
        tr, grp = f["train_ids"], f["test_study"]
        pc = [B["upos"][j] for j in B["panels"][grp]]
        for key, train in (("eight_groups_TENX70_in_training", tr),
                           ("seven_groups_TENX70_removed_from_training", [s for s in tr if s != "TENX70"])):
            if key.startswith("seven") and grp == "BOW_10X_CRC11MM_2023":
                continue
            Y = {s: B["YU"][s][:, pc] for s in train + f["test_ids"]}
            Zc = {s: B["ZC"][s] for s in train + f["test_ids"]}
            Zt = {s: np.hstack([B["ZC"][s], B["ZE"][s]]) for s in train + f["test_ids"]}
            A = sum(Zc[s].T @ Zc[s] for s in train); Hc = sum(Zc[s].T @ Y[s] for s in train)
            Wc = np.linalg.solve(A + 100.0 * np.eye(10), Hc)
            A2 = sum(Zt[s].T @ Zt[s] for s in train); H2 = sum(Zt[s].T @ Y[s] for s in train)
            Wk = np.linalg.solve(A2 + 100.0 * np.eye(52), H2)
            c = np.mean([pcc_mean(Y[t], Zc[t] @ Wc) for t in f["test_ids"]])
            k = np.mean([pcc_mean(Y[t], Zt[t] @ Wk) for t in f["test_ids"]])
            res[key][grp] = float(k - c)
    for key in res:
        v = list(res[key].values())
        res[key]["_mean"] = float(np.mean(v))
    return res


# ----------------------------------------------------------------- driver
def _write(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1, default=float) + "\n", encoding="utf-8")


def main(sections):
    want = set(sections) or {"deltas", "fold", "decomp", "sweep", "align", "adversarial", "power", "rescore", "boundary"}
    dres = deltas()
    if "deltas" in want:
        _write("deltas_recomputed.json", dres)
    if "power" in want:
        _write("power_sd_check.json", power(dres))
    B = None
    if want & {"fold", "decomp", "sweep", "adversarial", "rescore", "boundary"}:
        B = load_bowel()
    if "fold" in want:
        _write("fold_TENX70_recomputed.json", fold_check(B))
    if "decomp" in want:
        rows, tot = decomposition(B)
        _write("decomposition_fractions.json", {"groups": rows, "totals": tot})
    if "sweep" in want:
        _write("penalty_sweep_tb.json", penalty_sweep(B))
        _write("penalty_profile_cat.json", cat_profile(B))
    if "adversarial" in want:
        _write("adversarial_fold.json", adversarial(B))
        _write("adversarial_validator.json", adversarial_validator())
    if "boundary" in want:
        _write("comparator_boundary_c.json", comparator_boundary(B))
        _write("pilot_penalty_cat.json", pilot_penalty(B))
    if "align" in want:
        _write("alignment_marker_check.json", alignment())
    if "rescore" in want:
        _write("rescore_runs.json", rescore(B))


if __name__ == "__main__":
    main(sys.argv[1:])
