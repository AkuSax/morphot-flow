"""Review check E (EXP-002-PHIKON): claim C at fixed penalties, independent implementation.

Tests whether the Phikon gain on marker-excluded genes falls when RNA cell-type marker signatures
join the composition baseline (post hoc analysis in streams/integration/marker_controls.py).

Differences from the project analysis, all deliberate:
  * fixed penalties (uC, uE in {1, 2}) on every fold, no inner tuning, so this is a sensitivity
    check of the direction and size of the effect, not a replication of the nested numbers;
  * marker lists are copied verbatim from marker_controls.py; the RNA signatures are computed
    from the held-out slide itself, as in the original analysis, and that is flagged as a
    limitation (test-slide RNA used as a feature).

Outputs results/review/phikon_marker_check.json. Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_marker_check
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
COHORT = ROOT / "results" / "data" / "cohort.csv"
OUT = ROOT / "results" / "review" / "phikon_marker_check.json"

FR = [5, 6, 7, 8, 9, 19, 20, 21, 22, 23]
CT = [0, 1, 2, 3, 4, 14, 15, 16, 17, 18]
DN = [10, 24]
NPANEL = 100
UC_LIST = [-1.0, 0.0, 1.0, 2.0]
UE_LIST = [1.0, 2.0]

# Copied verbatim from streams/integration/marker_controls.py.
MARKERS = {
    "plasma": "JCHAIN IGHA1 IGHA2 IGKC IGHM IGHG1 IGHG2 IGHG3 IGHG4 IGLC1 IGLC2 IGLC3 MZB1 DERL3",
    "goblet": "ZG16 MUC2 FCGBP TFF3 CLCA1 SPINK4 AGR2 REP15 ITLN1",
    "macroph": "SELENOP APOE CD74 CD68 CD14 C1QA C1QB C1QC CTSD LYZ HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1",
    "enterocyte": "KRT20 ANPEP FABP1 FABP2 APOA1 APOA4 CA1 CA2 AQP8 SLC26A3 CEACAM7 GUCA2A",
    "epithelium": "EPCAM KRT8 KRT18 KRT19 CDH1 PIGR",
    "fibro": "COL1A1 COL1A2 COL3A1 DCN LUM COL6A1 COL6A2 COL6A3",
    "muscle": "ACTA2 MYH11 DES TAGLN ACTG2 CNN1 SYNM SYNPO2",
    "endoth": "PECAM1 VWF PLVAP CLDN5 ENG",
    "tcell": "CD3D CD3E CD2 TRAC IL7R",
    "bcell": "MS4A1 CD79A CD19 CR2",
}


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


def pcc_mean(P, Y):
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


def main():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    with open(COHORT, encoding="utf-8", newline="") as fh:
        study_of = {r["slide_id"]: r["study_id"] for r in csv.DictReader(fh)}
    slides = sorted(s for s in study_of if (DATA / s).is_dir())
    genes = np.load(DATA / slides[0] / "genes.npy").astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    marker_genes = sorted({g for v in MARKERS.values() for g in v.split()})
    marker_idx = [gi[g] for g in marker_genes if g in gi]

    var, sig = {}, {}
    for s in slides:
        c = sp.load_npz(DATA / s / "counts.npz").tocsr().astype("f8")
        total = np.asarray(c.sum(1)).ravel()
        c = (sp.diags(1e4 / np.maximum(total, 1)) @ c).tocsr()
        c.data = np.log1p(c.data)
        c = c.tocsc()
        n = c.shape[0]
        m = np.asarray(c.mean(0)).ravel()
        v = (np.asarray(c.multiply(c).mean(0)).ravel() - m * m) * n / (n - 1)
        v[marker_idx] = 0.0  # markers cannot enter a panel (as in marker_controls.py)
        var[s] = v
        sig[s] = np.stack(
            [z(c[:, [gi[g] for g in vals.split() if g in gi]].toarray()).mean(1) for vals in MARKERS.values()],
            1,
        )

    folds = []
    union = set()
    for fold in manifest["folds"]:
        train = [s for s in slides if s not in fold["test_ids"]]
        idx = np.lexsort((genes, -np.mean([var[s] for s in train], 0)))[:NPANEL]
        folds.append({"study": fold["test_study"], "test": fold["test_ids"], "train": train, "idx": idx})
        union |= set(idx.tolist())
    union = np.array(sorted(union))
    upos = {g: i for i, g in enumerate(union)}

    Yf, X52, X62, G52, G62, HY52, HY62, nrow = {}, {}, {}, {}, {}, {}, {}, {}
    for s in slides:
        c = sp.load_npz(DATA / s / "counts.npz").tocsr().astype("f8")
        total = np.asarray(c.sum(1)).ravel()
        c = (sp.diags(1e4 / np.maximum(total, 1)) @ c).tocsc()
        c.data = np.log1p(c.data)
        y = c[:, union].toarray()
        Yf[s] = y - y.mean(0)
        cells = np.load(DATA / s / "cells.npy").astype("f8")
        xy = np.load(DATA / s / "xy_um.npy")
        comp = np.hstack([cells[:, FR], cells[:, CT], cells[:, DN], neighbour_means(xy, cells[:, FR])])
        spot_ids = np.load(DATA / s / "spot_ids.npy").astype(str)
        e = np.load(VIS / s / "embeddings.npy").astype("f8")
        emb_ids = np.load(VIS / s / "spot_ids.npy").astype(str)
        index = {b: k for k, b in enumerate(emb_ids)}
        e = e[[index[b] for b in spot_ids]]
        Xc = z(comp)
        Xs = z(sig[s])
        Xe = z(e)
        X52[s] = np.hstack([Xc, Xe])
        X62[s] = np.hstack([Xc, Xs, Xe])
        nrow[s] = Xc.shape[0]
        G52[s] = X52[s].T @ X52[s]
        HY52[s] = X52[s].T @ Yf[s]
        G62[s] = X62[s].T @ X62[s]
        HY62[s] = X62[s].T @ Yf[s]

    def evaluate(fold, which, uc, ue, use_image):
        """Return per-test-slide pcc for one fold, with fixed penalties."""
        G, HY, X = (G52, HY52, X52) if which == "C52" else (G62, HY62, X62)
        p_base = 52 if which == "C52" else 62
        train = fold["train"]
        N = sum(nrow[s] for s in train)
        g = sum(G[s] for s in train)
        h = sum(HY[s] for s in train)
        cols = np.array([upos[i] for i in fold["idx"].tolist()])
        h = h[:, cols]
        p_tot = g.shape[0]
        if use_image:
            idx = np.arange(p_tot)
            pen = np.r_[np.full(p_base, N * 10.0 ** uc), np.full(p_tot - p_base, N * 10.0 ** ue)]
        else:
            idx = np.arange(p_base)
            pen = np.full(p_base, N * 10.0 ** uc)
        W = cho_solve(cho_factor(g[np.ix_(idx, idx)] + np.diag(pen)), h[idx])
        return {s: pcc_mean(X[s][:, idx] @ W, Yf[s][:, cols]) for s in fold["test"]}

    results = {}
    for which in ("C52", "C62"):
        for uc in UC_LIST:
            base_study = {}
            for fold in folds:
                vals = evaluate(fold, which, uc, None, False)
                base_study[fold["study"]] = float(np.mean(list(vals.values())))
            base_mean = float(np.mean(list(base_study.values())))
            for ue in UE_LIST:
                nest_study = {}
                for fold in folds:
                    vals = evaluate(fold, which, uc, ue, True)
                    nest_study[fold["study"]] = float(np.mean(list(vals.values())))
                d = {k: nest_study[k] - base_study[k] for k in base_study}
                vals = list(d.values())
                loo = [np.mean([v for k2, v in d.items() if k2 != k]) for k in d]
                key = f"{which},uC={uc},uE={ue}"
                results[key] = {
                    "baseline_mean_equal_study": round(base_mean, 5),
                    "gain_mean_equal_study": round(float(np.mean(vals)), 5),
                    "n_positive": int(sum(v > 0 for v in vals)),
                    "signflip_p": round(signflip_two_sided(vals), 5),
                    "loso_min": round(float(min(loo)), 5),
                    "loso_max": round(float(max(loo)), 5),
                    "per_study": {k.replace("BOW_", ""): round(v, 5) for k, v in d.items()},
                }

    out = {
        "design": "fixed penalties, no inner tuning, post hoc sensitivity; C52 = combined composition, "
                  "C62 = combined + 10 RNA marker signatures from the held-out slide itself",
        "n_union_target_genes": int(len(union)),
        "results": results,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    for k, v in results.items():
        print(k, "base", v["baseline_mean_equal_study"], "gain", v["gain_mean_equal_study"],
              "pos", v["n_positive"], "p", v["signflip_p"], "LOSO", v["loso_min"], v["loso_max"])


if __name__ == "__main__":
    main()
