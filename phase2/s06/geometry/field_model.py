"""Post-hoc diagnostic: how much of each sample's P2 tile field is affine (scale/rotation/shear) and how
much is spatially smooth but non-affine. Never applied to any transform.

Holdout: models are fitted on checkerboard tiles of one parity and scored on the other, then the
roles swap. Vectors use the contract sign (spatial - H&E, um).

    python -B -m phase2.s06.geometry.field_model
"""
import json
from pathlib import Path

import numpy as np

from phase2.s06.geometry import core

OUT = Path(__file__).resolve().parents[3] / "local/phase2/s06/geometry"


def affine_fit(p, v):
    X = np.c_[p, np.ones(len(p))]
    coef, *_ = np.linalg.lstsq(X, v, rcond=None)
    for _ in range(2):  # two trimming passes against outlier tiles
        r = np.hypot(*(X @ coef - v).T)
        keep = r <= max(np.percentile(r, 90), 1e-9)
        coef, *_ = np.linalg.lstsq(X[keep], v[keep], rcond=None)
    return coef  # [3, 2]: rows x, y, 1


def affine_params(coef):
    A = coef[:2].T  # displacement gradient (um per um)
    M = np.eye(2) + A
    u, s, vt = np.linalg.svd(M)
    rot = np.degrees(np.arctan2((u @ vt)[1, 0], (u @ vt)[0, 0]))
    return dict(scale_pct=[float((x - 1) * 100) for x in s], rotation_deg=float(rot),
                translation_um=coef[2].tolist())


def smooth_predict(p_fit, v_fit, p_eval, bw=150.0):
    d2 = ((p_eval[:, None, :] - p_fit[None, :, :]) ** 2).sum(-1)
    w = np.exp(-d2 / (2 * bw * bw))
    w[d2 < 1.0] = 0.0
    s = w.sum(1, keepdims=True)
    return np.where(s > 1e-6, (w @ v_fit) / np.maximum(s, 1e-12), np.nan)


def sample(code):
    t = np.load(OUT / "samples" / f"{code}.tiles.npz")
    ok = t["vote_contrast"] >= core.VOTE["min_contrast"]
    tx, ty = t["vote_tx"][ok], t["vote_ty"][ok]
    p = np.c_[(tx + 0.5), (ty + 0.5)] * core.PARAMS["tile_um"]
    v = -np.c_[t["vote_dx"][ok], t["vote_dy"][ok]]
    if len(p) < 20:
        return dict(code=code, tiles=int(len(p)), status="too_few_tiles")
    par = (tx + ty) % 2
    res = dict(raw=[], affine=[], smooth=[], affine_then_smooth=[])
    params = []
    pc = p - p.mean(0)
    for q in (0, 1):
        f, e = par == q, par != q
        coef = affine_fit(pc[f], v[f])
        params.append(affine_params(coef))
        ra = v[e] - np.c_[pc[e], np.ones(e.sum())] @ coef
        rs = v[e] - smooth_predict(pc[f], v[f], pc[e])
        rf = v[f] - np.c_[pc[f], np.ones(f.sum())] @ coef
        ras = ra - smooth_predict(pc[f], rf, pc[e])
        res["raw"].append(np.hypot(*v[e].T))
        res["affine"].append(np.hypot(*ra.T))
        res["smooth"].append(np.hypot(*rs.T))
        res["affine_then_smooth"].append(np.hypot(*ras.T))
    stats = {k: core.distance_stats(np.concatenate(x)[np.isfinite(np.concatenate(x))]) for k, x in res.items()}
    full = affine_params(affine_fit(pc, v))
    return dict(code=code, tiles=int(len(p)), extent_um=float(np.ptp(p, axis=0).max()),
                affine_full=full, affine_halves=params,
                heldout={k: {m: s.get(m) for m in ("median", "p95", "frac_le_2", "frac_le_5")} for k, s in stats.items()})


def main():
    codes = sorted(p.name.split(".")[0] for p in (OUT / "samples").glob("*.tiles.npz"))
    rows = [sample(c) for c in codes]
    (OUT / "field_model.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    for r in rows:
        if "heldout" in r:
            h = r["heldout"]
            print(r["code"], r["tiles"], "scale%", [round(x, 3) for x in r["affine_full"]["scale_pct"]],
                  "rot", round(r["affine_full"]["rotation_deg"], 3),
                  "| med raw/aff/smooth/aff+sm", *[round(h[k]["median"], 2) for k in ("raw", "affine", "smooth", "affine_then_smooth")],
                  "| p95", *[round(h[k]["p95"], 2) for k in ("raw", "affine", "smooth", "affine_then_smooth")])


if __name__ == "__main__":
    main()
