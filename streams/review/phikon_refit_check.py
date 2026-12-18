"""Review check D (EXP-002-PHIKON): independent refit of all eight outer folds.

Part 1 (validation): refit C and NEST with the manifest penalty choices and compare per-slide
pcc with results/methods/phikon_dev/phikon/scores_combined.csv.

Part 2 (sensitivity, post hoc): fix the composition penalty uC and the image penalty uE on
every fold (no inner tuning) and report the equal-study NEST minus C gain. This tests whether
the frozen result depends on the tuning procedure. It is not a replacement for the frozen
primary result.

Independent of the project scorer. Outputs results/review/phikon_refit_check.json.
Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_refit_check
"""
import csv
import itertools
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "local" / "data"
VIS = ROOT / "local" / "vision" / "phikon"
MANIFEST = ROOT / "local" / "methods" / "phikon_dev" / "phikon" / "combined" / "manifest.json"
SCORES = ROOT / "results" / "methods" / "phikon_dev" / "phikon" / "scores_combined.csv"
COHORT = ROOT / "results" / "data" / "cohort.csv"
OUT = ROOT / "results" / "review" / "phikon_refit_check.json"

FR = [5, 6, 7, 8, 9, 19, 20, 21, 22, 23]
CT = [0, 1, 2, 3, 4, 14, 15, 16, 17, 18]
DN = [10, 24]
NPANEL = 100
UC_GRID = [-1.0, 0.0, 1.0, 2.0]
UE_GRID = [0.0, 1.0, 2.0, 3.0]


def z(x):
    x = np.asarray(x, dtype="f8")
    x = x - x.mean(0)
    sd = x.std(0)
    return x / np.where(sd < 1e-10, 1.0, sd)


def neighbour_means(xy, f, radii=(150.0, 300.0, 450.0)):
    tree = cKDTree(xy)
    out = []
    for r in radii:
        nbrs = tree.query_ball_point(xy, r)
        out.append(np.stack([f[idx].mean(0) for idx in nbrs]))
    return np.hstack(out)


def pcc_per_gene(P, Y):
    Pc = P - P.mean(0)
    Yc = Y - Y.mean(0)
    num = (Pc * Yc).sum(0)
    den = np.sqrt((Pc ** 2).sum(0) * (Yc ** 2).sum(0))
    ok = den > 1e-11
    return float(np.where(ok, num / np.where(ok, den, 1.0), 0.0).mean())


def signflip_two_sided(values):
    n = len(values)
    obs = abs(sum(values) / n)
    hits = 0
    for signs in itertools.product((1.0, -1.0), repeat=n):
        if abs(sum(s * x for s, x in zip(signs, values)) / n) >= obs - 1e-12:
            hits += 1
    return hits / 2 ** n


def parse_penalty(token):
    token = str(token)
    return np.inf if token == "inf" else float(token.replace("+", ""))


def main():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    with open(COHORT, encoding="utf-8", newline="") as fh:
        study_of = {r["slide_id"]: r["study_id"] for r in csv.DictReader(fh)}
    slides = sorted(s for s in study_of if (DATA / s).is_dir())
    genes = np.load(DATA / slides[0] / "genes.npy").astype(str)

    # Per-slide variances on all slides, then per-fold panels from training slides only.
    var = {}
    for s in slides:
        c = sp.load_npz(DATA / s / "counts.npz").tocsr().astype("f8")
        total = np.asarray(c.sum(1)).ravel()
        c = (sp.diags(1e4 / np.maximum(total, 1)) @ c).tocsr()
        c.data = np.log1p(c.data)
        c = c.tocsc()
        n = c.shape[0]
        m = np.asarray(c.mean(0)).ravel()
        var[s] = (np.asarray(c.multiply(c).mean(0)).ravel() - m * m) * n / (n - 1)

    fold_info = []
    union = set()
    for fold in manifest["folds"]:
        train = [s for s in slides if s not in fold["test_ids"]]
        idx = np.lexsort((genes, -np.mean([var[s] for s in train], 0)))[:NPANEL]
        fold_info.append({"study": fold["test_study"], "test": fold["test_ids"], "train": train,
                          "panel_idx": idx, "choices": fold["choices"]})
        union |= set(idx.tolist())
    union = np.array(sorted(union))
    upos = {g: i for i, g in enumerate(union)}

    # Features, targets and per-slide Gram sums.
    G, HY, nrow, yfull, G_feat = {}, {}, {}, {}, {}
    p_c = None
    for s in slides:
        c = sp.load_npz(DATA / s / "counts.npz").tocsr().astype("f8")
        total = np.asarray(c.sum(1)).ravel()
        c = (sp.diags(1e4 / np.maximum(total, 1)) @ c).tocsc()
        c.data = np.log1p(c.data)
        y = c[:, union].toarray()
        y = y - y.mean(0)
        yfull[s] = y
        cells = np.load(DATA / s / "cells.npy").astype("f8")
        xy = np.load(DATA / s / "xy_um.npy")
        comp = np.hstack([cells[:, FR], cells[:, CT], cells[:, DN], neighbour_means(xy, cells[:, FR])])
        spot_ids = np.load(DATA / s / "spot_ids.npy").astype(str)
        e = np.load(VIS / s / "embeddings.npy").astype("f8")
        emb_ids = np.load(VIS / s / "spot_ids.npy").astype(str)
        index = {b: k for k, b in enumerate(emb_ids)}
        e = e[[index[b] for b in spot_ids]]
        X = np.hstack([z(comp), z(e)])
        p_c = comp.shape[1]
        G_feat[s] = X
        G[s] = X.T @ X
        HY[s] = X.T @ y
        nrow[s] = X.shape[0]

    def fit_predict(train, test, uc, ue, cols_y):
        """Ridge with block penalties on the summed Gram matrices. Returns per-test-slide pcc."""
        N = sum(nrow[s] for s in train)
        g = sum(G[s] for s in train)
        h = sum(HY[s] for s in train)
        p_e = g.shape[0] - p_c
        results = {}
        for name, use_e in (("C", False), ("NEST", True)):
            if use_e and ue is None:
                continue
            cols = np.arange(p_c) if not use_e else np.arange(g.shape[0])
            pen = np.full(len(cols), N * 10.0 ** uc)
            if use_e:
                pen = np.r_[pen[:p_c], np.full(p_e, N * 10.0 ** ue)]
            gg = g[np.ix_(cols, cols)] + np.diag(pen)
            W = cho_solve(cho_factor(gg), h[cols][:, cols_y])
            scores = {}
            for s in test:
                Xs = np.hstack([G_feat[s][:, :p_c]] + ([G_feat[s][:, p_c:]] if use_e else []))
                scores[s] = pcc_per_gene(Xs @ W, yfull[s][:, cols_y])
            results[name] = scores
        return results

    def fold_cols(fi):
        return np.array([upos[i] for i in fold_info[fi]["panel_idx"].tolist()])

    def run_config(uc, ue, use_manifest=False):
        per_study = {"C": {}, "NEST": {}}
        slide_pcc = {"C": {}, "NEST": {}}
        for fi, info in enumerate(fold_info):
            cols = fold_cols(fi)
            if use_manifest:
                uc_c = parse_penalty(info["choices"]["C"][0])
                uc_n = parse_penalty(info["choices"]["NEST"][0])
                ue_n = parse_penalty(info["choices"]["NEST"][1])
                res_c = fit_predict(info["train"], info["test"], uc_c, None, cols)["C"]
                res_n = fit_predict(info["train"], info["test"], uc_n, ue_n, cols)["NEST"]
            else:
                res = fit_predict(info["train"], info["test"], uc, ue, cols)
                res_c = res["C"]
                res_n = res.get("NEST")
            slide_pcc["C"].update(res_c)
            per_study["C"][info["study"]] = float(np.mean(list(res_c.values())))
            if res_n is not None:
                slide_pcc["NEST"].update(res_n)
                per_study["NEST"][info["study"]] = float(np.mean(list(res_n.values())))
        return per_study, slide_pcc

    # Part 1: validation against the frozen scores, slide by slide.
    rows = [r for r in csv.DictReader(open(SCORES, encoding="utf-8", newline="")) if r["method"] in ("C", "NEST")]
    frozen = {(r["method"], r["slide_id"]): float(r["pcc"]) for r in rows}
    _, val = run_config(None, None, use_manifest=True)
    max_abs = {m: max(abs(val[m][s] - frozen[(m, s)]) for s in val[m]) for m in ("C", "NEST")}

    # Part 2: fixed-penalty sensitivity (post hoc). Same penalties on every fold.
    sens = {}
    for uc in UC_GRID:
        for ue in UE_GRID:
            per_study, _ = run_config(uc, ue)
            c_fold = per_study["C"]
            d = {k: per_study["NEST"][k] - c_fold[k] for k in c_fold}
            vals = list(d.values())
            loo = [np.mean([v for k2, v in d.items() if k2 != k]) for k in d]
            sens[f"uC={uc},uE={ue}"] = {
                "mean_equal_study_gain": round(float(np.mean(vals)), 5),
                "n_positive": int(sum(v > 0 for v in vals)),
                "signflip_p": round(signflip_two_sided(vals), 5),
                "loso_min": round(float(min(loo)), 5),
                "loso_max": round(float(max(loo)), 5),
                "C_mean": round(float(np.mean(list(c_fold.values()))), 5),
                "per_study": {k.replace("BOW_", ""): round(v, 5) for k, v in d.items()},
            }

    out = {
        "validation_max_abs_pcc_diff_vs_frozen": {k: float(v) for k, v in max_abs.items()},
        "validation_note": "Manifest penalties per fold; zero difference means the independent refit reproduces the frozen per-slide scores.",
        "sensitivity_fixed_penalties_post_hoc": sens,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("validation max abs diff", out["validation_max_abs_pcc_diff_vs_frozen"])
    for k, v in sens.items():
        print(k, "C", v["C_mean"], "gain", v["mean_equal_study_gain"], "pos", v["n_positive"],
              "p", v["signflip_p"], "LOSO", v["loso_min"], v["loso_max"])


if __name__ == "__main__":
    main()
