"""Review check B (EXP-002-PHIKON): rebuild the TENX152 held-out fold from local inputs.

Independent of the project scorer. Steps:
  1. Recompute per-slide variances from local/data counts, select the 100-gene panel on the
     11 training slides, and compare the panel and row hashes with the manifest.
  2. Refit the composition-only ridge (C) and the Phikon-augmented ridge (NEST) on the 11
     training slides at the manifest penalties, and compare with the saved TENX152 predictions.
  3. Score the saved predictions against the TENX152 truth and compare with the CSV values.
  4. Adversarial mismatch: row roll, row permutation and gene-order reversal on the saved predictions.
  5. Sensitivity: the TENX152 composition-penalty choice (manifest uses uC = 0.25) versus 1.0 and 2.0.

Outputs results/review/phikon_fold_check.json. Run from the repository root:
    powershell.exe -NoProfile -File run.ps1 python -m streams.review.phikon_fold_check
"""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "local" / "data"
VIS = ROOT / "local" / "vision" / "phikon"
PHI = ROOT / "local" / "methods" / "phikon_dev" / "phikon"
PRED = PHI / "combined" / "pred"
MANIFEST = PHI / "combined" / "manifest.json"
SCORES = ROOT / "results" / "methods" / "phikon_dev" / "phikon" / "scores_combined.csv"
COHORT = ROOT / "results" / "data" / "cohort.csv"
OUT = ROOT / "results" / "review" / "phikon_fold_check.json"

HELD_SLIDE = "TENX152"
HELD_STUDY = "BOW_TENX152_OLIVEIRA2024"
FR = [5, 6, 7, 8, 9, 19, 20, 21, 22, 23]
CT = [0, 1, 2, 3, 4, 14, 15, 16, 17, 18]
DN = [10, 24]
NPANEL = 100
UC_FIXED = 0.25
UE_FIXED = 1.0


def sha_ids(ids):
    """SHA256 of ordered IDs, UTF-8, one newline after every ID (contract convention)."""
    return hashlib.sha256("".join(f"{x}\n" for x in ids).encode("utf-8")).hexdigest()


def load_cohort():
    with open(COHORT, encoding="utf-8", newline="") as fh:
        return {r["slide_id"]: r["study_id"] for r in csv.DictReader(fh)}


def load_counts_logcp10k(slide):
    c = sp.load_npz(DATA / slide / "counts.npz").tocsr().astype("f8")
    total = np.asarray(c.sum(1)).ravel()
    c = sp.diags(1e4 / np.maximum(total, 1)) @ c
    c.data = np.log1p(c.data)
    return c.tocsc()


def z(x):
    x = np.asarray(x, dtype="f8")
    x = x - x.mean(0)
    sd = x.std(0)
    return x / np.where(sd < 1e-10, 1.0, sd)


def neighbour_means(xy, f, radii=(150.0, 300.0, 450.0)):
    """Mean over self plus neighbours within each radius (independent implementation)."""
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
    r = np.where(ok, num / np.where(ok, den, 1.0), 0.0)
    return float(r.mean()), r


def ridge_fit_predict(Xtr, Ytr, Xte, pen_vec):
    """Sum of per-slide Gram matrices, one penalty per column (N times 10**u per block)."""
    G = sum(x.T @ x for x in Xtr)
    H = sum(x.T @ y for x, y in zip(Xtr, Ytr))
    W = cho_solve(cho_factor(G + np.diag(pen_vec)), H)
    return Xte @ W


def main():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    fold = [f for f in manifest["folds"] if f["test_ids"] == [HELD_SLIDE]][0]
    cohort = load_cohort()
    slides = sorted(s for s in cohort if (DATA / s).is_dir())
    train = [s for s in slides if s != HELD_SLIDE]
    result = {"held_slide": HELD_SLIDE, "n_slides_local": len(slides)}

    # Train split must match the manifest exactly.
    result["train_split_matches_manifest"] = sorted(train) == sorted(fold["train_ids"])

    genes = np.load(DATA / slides[0] / "genes.npy").astype(str)
    var = {}
    for s in slides:
        assert np.array_equal(np.load(DATA / s / "genes.npy").astype(str), genes), s
        c = load_counts_logcp10k(s)
        n = c.shape[0]
        m = np.asarray(c.mean(0)).ravel()
        var[s] = (np.asarray(c.multiply(c).mean(0)).ravel() - m * m) * n / (n - 1)
    panel_idx = np.lexsort((genes, -np.mean([var[s] for s in train], 0)))[:NPANEL]
    panel_genes = genes[panel_idx]
    fold_panel_sha = fold["panel_sha256"]
    result["panel_sha_matches_manifest"] = sha_ids(panel_genes) == fold_panel_sha
    result["panel_first10"] = panel_genes[:10].tolist()

    # Row order checks for every slide in the held-out fold.
    spot_ids = {s: np.load(DATA / s / "spot_ids.npy").astype(str) for s in slides}
    result["rows_sha_matches_manifest"] = sha_ids(spot_ids[HELD_SLIDE]) == fold["rows_sha256"][HELD_SLIDE]

    # Build responses (centred per slide) and composition/embedding features.
    Y, Xc, Xe = {}, {}, {}
    for s in slides:
        c = load_counts_logcp10k(s)[:, panel_idx].toarray()
        Y[s] = c - c.mean(0)
        cells = np.load(DATA / s / "cells.npy").astype("f8")
        xy = np.load(DATA / s / "xy_um.npy")
        comp = np.hstack([cells[:, FR], cells[:, CT], cells[:, DN], neighbour_means(xy, cells[:, FR])])
        Xc[s] = z(comp)
        e = np.load(VIS / s / "embeddings.npy").astype("f8")
        emb_ids = np.load(VIS / s / "spot_ids.npy").astype(str)
        index = {b: k for k, b in enumerate(emb_ids)}
        missing = [b for b in spot_ids[s] if b not in index]
        result.setdefault("embedding_missing", {})[s] = len(missing)
        Xe[s] = z(e[[index[b] for b in spot_ids[s]]])

    # Saved predictions and CSV values for the held-out slide.
    csv_rows = [r for r in csv.DictReader(open(SCORES, encoding="utf-8", newline="")) if r["slide_id"] == HELD_SLIDE]
    csv_pcc = {r["method"]: float(r["pcc"]) for r in csv_rows if r["method"] in ("C", "NEST")}
    saved = {m: np.load(PRED / m / f"{HELD_SLIDE}.npy").astype("f8") for m in ("C", "NEST")}
    result["saved_shapes"] = {m: list(v.shape) for m, v in saved.items()}
    result["csv_pcc"] = csv_pcc
    result["saved_pcc_recomputed"] = {m: round(pcc_per_gene(saved[m], Y[HELD_SLIDE])[0], 6) for m in saved}

    N = sum(len(Y[s]) for s in train)
    p_c = Xc[HELD_SLIDE].shape[1]
    p_e = Xe[HELD_SLIDE].shape[1]

    def refit(uc, ue=None):
        Xtr = [np.hstack([Xc[s], Xe[s]]) if ue is not None else Xc[s] for s in train]
        Xte = np.hstack([Xc[HELD_SLIDE], Xe[HELD_SLIDE]]) if ue is not None else Xc[HELD_SLIDE]
        pen = np.full(p_c, N * 10.0 ** uc)
        if ue is not None:
            pen = np.r_[pen, np.full(p_e, N * 10.0 ** ue)]
        return ridge_fit_predict(Xtr, [Y[s] for s in train], Xte, pen)

    P_c = refit(UC_FIXED)
    P_n = refit(UC_FIXED, UE_FIXED)
    result["refit_vs_saved"] = {
        "C_max_rel_diff": float(np.max(np.abs(P_c - saved["C"])) / np.max(np.abs(saved["C"]))),
        "NEST_max_rel_diff": float(np.max(np.abs(P_n - saved["NEST"])) / np.max(np.abs(saved["NEST"]))),
        "C_refit_pcc": round(pcc_per_gene(P_c, Y[HELD_SLIDE])[0], 6),
        "NEST_refit_pcc": round(pcc_per_gene(P_n, Y[HELD_SLIDE])[0], 6),
    }

    # Adversarial mismatch on the saved NEST predictions.
    truth = Y[HELD_SLIDE]
    rng = np.random.default_rng(0)
    adv = {
        "aligned": pcc_per_gene(saved["NEST"], truth)[0],
        "row_roll_by_1": pcc_per_gene(saved["NEST"], np.roll(truth, 1, axis=0))[0],
        "row_permutation": pcc_per_gene(saved["NEST"], truth[rng.permutation(len(truth))])[0],
        "gene_order_reversed": pcc_per_gene(saved["NEST"], truth[:, ::-1])[0],
    }
    result["adversarial_mismatch_pcc"] = {k: round(float(v), 5) for k, v in adv.items()}

    # Penalty sensitivity for the held-out slide only.
    sens = {}
    for uc in (0.25, 1.0, 2.0):
        c_only = refit(uc)
        nest = refit(uc, UE_FIXED)
        sens[f"uC={uc}"] = {
            "C_pcc": round(pcc_per_gene(c_only, truth)[0], 5),
            "NEST_pcc_ue1.0": round(pcc_per_gene(nest, truth)[0], 5),
            "gain_ue1.0": round(pcc_per_gene(nest, truth)[0] - pcc_per_gene(c_only, truth)[0], 5),
        }
    result["TENX152_penalty_sensitivity"] = sens

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
