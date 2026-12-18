"""Stage 2a scoring on Orion: registration, composition agreement, and the P1 increment.

Everything measured here follows docs/STAGE2A_PROTOCOL.md (v4, locked) as amended by
docs/STAGE2A_AMENDMENT_V5.md (autofluorescence correction, three classes kept, 10 usable patients).
The measures themselves live in `orion_eval`; this module only assembles the inputs and reports.

    python -m streams.methods.orion_stage2a prepare [PATIENT ...]
    python -m streams.methods.orion_stage2a endpoints
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from streams.methods import orion_af as af
from streams.methods import orion_eval as oe
from streams.vision.orion import build as bd
from streams.vision.orion import cells as oc

PATIENTS = ("CRC02", "CRC08", "CRC17", "CRC22", "CRC23", "CRC27", "CRC29", "CRC31", "CRC35", "CRC37", "CRC38", "CRC39")
CKPTS = ("256-x40", "SAM-H-x40")
CELL = ("Neoplastic", "Inflammatory", "Connective", "Epithelial")        # Dead dropped, per protocol
MAP = {"Epithelial": ("Neoplastic", "Epithelial"), "Immune": ("Inflammatory",), "Stromal": ("Connective",)}
RADII = (35.0, 150.0)
SCORE = Path("local/stage2a/score")
RES = Path("results/methods")


# ------------------------------------------------------------------ inputs
def protein(patient, method="gmm_valley"):
    """Autofluorescence-corrected marker table, protein classes, and their shares."""
    z = np.load(bd.LOCAL / patient / "region_cells_af.npz", allow_pickle=True)
    cols = [str(c) for c in z["columns"]]
    V, done = af.correct_table(z["values"], cols)          # amendment v5: published lambda and bias
    table = {c: V[:, i] for i, c in enumerate(cols)}
    table["_corrected"] = done
    lab, share = oe.classify(table, method=method)
    xy_um = np.stack([table["X_centroid"], table["Y_centroid"]], 1) * bd.SRC_UM
    both = float(np.mean(oe.positive(table["CD3e"], method=method)[0] & oe.positive(table["Pan-CK"], method=method)[0]))
    share["cd3e_and_panck"] = both
    share["corrected"] = table.pop("_corrected")
    return xy_um, lab, share


def spots(patient):
    """Spot centres in micrometres, with the two embeddings on the same rows."""
    E = {}
    for which in ("phikon", "imagenet"):
        z = np.load(bd.LOCAL / patient / f"emb_{which}.npz")
        E[which] = z["E"]; xy = z["xy"]
    return xy * bd.SRC_UM, E


def cell_block(xy_um, kind, sp):
    """Composition columns from one checkpoint: class fractions at both radii, plus density."""
    F, N = oe.fractions(xy_um, kind, sp, radii=RADII, classes=CELL)
    X = np.hstack([F, np.log1p(N)])
    names = [f"{c}@{int(r)}" for r in RADII for c in CELL] + [f"n@{int(r)}" for r in RADII]
    return X, names, N


def three(xy_um, kind, sp):
    """CellViT composition folded onto the three protein classes, for the agreement measure."""
    g = np.array([next((c for c, ks in MAP.items() if k in ks), "none") for k in kind], dtype=object)
    F, _ = oe.fractions(xy_um, g, sp, radii=RADII, classes=oe.CLASSES)
    return F


def prepare(patient, method="gmm_valley", run=oc.RUN, workers=6):
    """One patient's arrays: protein classes, spots, embeddings and both checkpoints' composition."""
    SCORE.mkdir(parents=True, exist_ok=True)
    xy_p, lab, share = protein(patient, method)
    sp, E = spots(patient)
    Y, _ = oe.fractions(xy_p, lab, sp, radii=RADII, classes=oe.CLASSES)                  # over assigned cells
    A, _ = oe.fractions(xy_p, lab, sp, radii=RADII, classes=oe.GROUPS)                   # over all cells
    keep = [i * len(oe.GROUPS) + j for i in range(len(RADII)) for j in range(len(oe.CLASSES))]
    out = {"patient": patient, "method": method, "share": share, "spots": len(sp),
           "cells_protein": int(len(xy_p)), "cellvit": {}}
    blob = {"spots": sp, "Y": Y, "Y_all": A[:, keep], "E_phikon": E["phikon"], "E_imagenet": E["imagenet"]}
    for c in CKPTS:
        xy_c, kind = oc.nuclei(patient, c, run, workers)
        X, names, N = cell_block(xy_c, kind, sp)
        blob[f"X_{c}"] = X; blob[f"F3_{c}"] = three(xy_c, kind, sp); blob[f"xy_{c}"] = xy_c
        out["cellvit"][c] = {"nuclei": int(len(xy_c)), "classes": {k: int((kind == k).sum()) for k in sorted(set(kind))},
                             "registration": oe.registration(xy_c, xy_p),
                             "median_n": [float(np.median(N[:, i])) for i in range(len(RADII))]}
        out["names"] = names
    blob["xy_protein"] = xy_p; blob["labels"] = lab.astype("U12")
    np.savez_compressed(SCORE / f"{patient}_{method}.npz", **blob)
    (SCORE / f"{patient}_{method}.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
    return out


# ------------------------------------------------------------------ endpoints
def load(patient, method="gmm_valley"):
    z = np.load(SCORE / f"{patient}_{method}.npz", allow_pickle=True)
    j = json.loads((SCORE / f"{patient}_{method}.json").read_text())
    return z, j


def usable(method="gmm_valley"):
    """Patients that pass the amendment's class guard and both checkpoints' registration."""
    keep, why = [], {}
    for p in PATIENTS:
        try:
            _, j = load(p, method)
        except FileNotFoundError:
            why[p] = "not prepared"; continue
        reasons = []
        if not j["share"]["usable"]:
            reasons.append(f"panels_lost={j['share']['panels_lost']} classes_absent={j['share']['classes_absent']}")
        for c, v in j["cellvit"].items():
            r = v["registration"]
            if not (r["matched"] >= 0.70 and r["excess"] >= 0.40):
                reasons.append(f"{c} registration matched={r['matched']:.2f} excess={r['excess']:.2f}")
        why[p] = "; ".join(reasons) or "ok"
        if not reasons:
            keep.append(p)
    return keep, why


def reliability(patients, method="gmm_valley"):
    """Per-checkpoint agreement with the protein fractions, and the error's spatial range."""
    out = {}
    for c in CKPTS:
        per, rng = {}, {}
        for p in patients:
            z, _ = load(p, method)
            m, cols = oe.agreement(z[f"F3_{c}"], z["Y"])
            per[p] = {"mean_r2": m, "per_column": cols}
            d, prof = oe.error_range(z["spots"], z[f"F3_{c}"] - z["Y"])
            rng[p] = {"range_um": d, "profile": prof}
        out[c] = {"per_patient": per, "mean_r2": oe.bounds([v["mean_r2"] for v in per.values()]),
                  "range_um": float(np.median([v["range_um"] for v in rng.values()])), "ranges": rng}
    return out


def endpoint(patients, method="gmm_valley", target="Y", families=("ridge", "kernel", "trees"),
             baseline="both", seed=oe.nl.SEED, workers=4):
    """P1: does Phikon predict protein composition beyond the CellViT composition?"""
    rng = np.random.default_rng(seed)
    Xs, Ys, rows, arms = [], [], {}, {"phikon": {}, "imagenet": {}, "phikon_shuffled": {}}
    at = 0
    for p in patients:
        z, _ = load(p, method)
        blocks = [z[f"X_{c}"] for c in CKPTS] if baseline == "both" else [z[f"X_{baseline}"]]
        X = np.hstack(blocks); Y = z[target]
        n = len(X); rows[p] = slice(at, at + n); at += n          # nl.Data indexes slides by slice
        Xs.append(X); Ys.append(Y)
        arms["phikon"][p] = z["E_phikon"]; arms["imagenet"][p] = z["E_imagenet"]
        arms["phikon_shuffled"][p] = z["E_phikon"][rng.permutation(n)]
    X, Y = np.vstack(Xs), np.vstack(Ys)
    names = [f"{c}@{int(r)}" for r in RADII for c in oe.CLASSES]
    oe.check_targets(Y, names)
    tag = json.dumps({"patients": list(patients), "method": method, "target": target, "baseline": baseline,
                      "families": list(families), "arms": sorted(arms), "seed": seed}, sort_keys=True)
    res = oe.increment(X, Y, arms, list(patients), rows, names, SCORE / "trees", workers=workers,
                       families=families, tag=tag, comparator="imagenet")
    return {"summary": res["summary"], "gains": res["gains"], "folds": res["folds"],
            "x_columns": int(X.shape[1]), "y_columns": int(Y.shape[1]), "spots": int(len(X)),
            "patients": list(patients), "baseline": baseline, "target": target, "families": list(families)}


def main(what, *args):
    if what == "prepare":
        for p in (args or PATIENTS):
            o = prepare(p)
            print(p, "protein", o["cells_protein"], "spots", o["spots"], "usable", o["share"]["usable"],
                  {c: v["nuclei"] for c, v in o["cellvit"].items()},
                  {c: round(v["registration"]["matched"], 3) for c, v in o["cellvit"].items()})
    elif what == "endpoints":
        keep, why = usable()
        print("usable:", keep); print(json.dumps(why, indent=1))
        out = {"usable": keep, "why": why, "reliability": reliability(keep)}
        RES.mkdir(parents=True, exist_ok=True)
        (RES / "stage2a_reliability.json").write_text(json.dumps(out, indent=1, default=float) + "\n", encoding="utf-8")
        for c in CKPTS:
            print(c, "mean r2", round(out["reliability"][c]["mean_r2"]["mean"], 3),
                  "range um", out["reliability"][c]["range_um"])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(*sys.argv[1:])
