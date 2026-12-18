"""Measurement error for the H2 bound (frozen protocol; does not edit frozen files).

Noise enters the nuclear class counts at 35 and 150 um. Fractions, counts, density and the
neighbourhood-smoothed columns are recomputed by the baseline's own feature code
(streams.baseline.features.base_blocks). Clean E is the clean `combined` block.

Noise types
- (a) independent: each spot, class and scale is multiplied by exp(s * eps), eps ~ N(0,1).
- (b) confusion: each nucleus moves to a partner class with share q, with a slide-specific bias
  beta_s ~ N(0, tau^2) on destination classes, sampled by conditional binomials per slide.
  tau = 0.5 fixed.
- (c) region-level error (post-lock add-on): per slide and class a smooth random field f_c(x)
  with unit variance over xy_um and correlation length ell in {200, 500, 1000} um. Counts of
  class c at both radii are multiplied by exp(s * f_c), with the same field at both radii.

Each type is calibrated so the mean squared correlation between clean and noisy standardised
fractions (fraction reliability) hits 0.92, 0.74 and 0.50 (5 seeds each). Achieved reliability is
reported for the fractions and for the 30 smoothed columns. Each row reports the equal-study
composition score with noise, the NEST score and their gain.
Limitation: counts that are exactly zero stay zero under (a) and (c), so new classes never appear.
Spot-level error (a, b) is absorbed by smoothing and the linear model; region-level error (c) is not.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from streams.baseline.config import COUNT_COLS, DENSITY_COLS, FRACTION_COLS
from streams.baseline.features import base_blocks
from streams.methods import phikon_eval as pe

TARGETS = (0.92, 0.74, 0.50)
SEEDS = (1, 2, 3, 4, 5)
ELLS = (200.0, 500.0, 1000.0)
TAU = 0.5
N_CLASS = 5
N_RFF = 512
RES = pe.RES_ROOT
COMBINED_SMOOTH = slice(22, 52)


def raw_counts(cells):
    """Per-class counts at 35 and 150 um, recovered from the log1p columns of cells.npy."""
    n35 = np.clip(np.expm1(cells[:, COUNT_COLS[:5]]), 0, None)
    n150 = np.clip(np.expm1(cells[:, COUNT_COLS[5:]]), 0, None)
    return n35, n150


def rebuild_cells(cells, n35, n150):
    """Copy of cells with counts, fractions and density recomputed from the (noisy) class counts."""
    out = cells.astype(np.float64).copy()
    k35, k150 = n35.sum(1), n150.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        f35 = np.where(k35[:, None] > 0, n35 / np.maximum(k35[:, None], 1e-300), 0.0)
        f150 = np.where(k150[:, None] > 0, n150 / np.maximum(k150[:, None], 1e-300), 0.0)
    out[:, COUNT_COLS[:5]] = np.log1p(n35)
    out[:, COUNT_COLS[5:]] = np.log1p(n150)
    out[:, FRACTION_COLS[:5]] = f35
    out[:, FRACTION_COLS[5:]] = f150
    out[:, DENSITY_COLS[0]] = np.log1p(k35)
    out[:, DENSITY_COLS[1]] = np.log1p(k150)
    return out


def noise_independent(n, s, rng):
    if s == 0:
        return n.copy()
    return n * np.exp(s * rng.standard_normal(n.shape))


def _confusion_matrix(q):
    P0 = (1 - q) * np.eye(N_CLASS)
    for i in range(N_CLASS):
        P0[i, (i + 1) % N_CLASS] += q
    return P0


def noise_confusion(n, q, tau, rng):
    """Class confusion with a slide-specific bias. Counts are rounded before sampling."""
    if q == 0 and tau == 0:
        return n.copy()
    counts = np.rint(n)
    P0 = _confusion_matrix(q)
    beta = tau * rng.standard_normal(N_CLASS) if tau > 0 else np.zeros(N_CLASS)
    probs = P0 * np.exp(beta)[None, :]
    probs /= probs.sum(axis=1, keepdims=True)
    new = np.zeros_like(counts, dtype=np.float64)
    for i in range(N_CLASS):
        rem = counts[:, i].copy()
        tail = probs[i, :].copy()
        for j in range(N_CLASS - 1):
            suffix = tail[j:].sum()
            pj = tail[j] / suffix if suffix > 0 else 0.0
            x = rng.binomial(rem.astype(np.int64), pj)
            new[:, j] += x
            rem = rem - x
        new[:, N_CLASS - 1] += rem
    return new


def smooth_class_fields(xy, ell, rng, n_class=N_CLASS, n_rff=N_RFF):
    """Unit-variance smooth random fields over xy, one per class, squared-exponential scale ell (um)."""
    xy = np.asarray(xy, dtype=np.float64)
    out = np.empty((xy.shape[0], n_class))
    for c in range(n_class):
        W = rng.normal(0.0, 1.0 / ell, size=(n_rff, 2))
        phase = rng.uniform(0.0, 2 * np.pi, n_rff)
        f = np.sqrt(2.0 / n_rff) * np.cos(xy @ W.T + phase).sum(axis=1)
        out[:, c] = (f - f.mean()) / max(f.std(), 1e-12)
    return out


def noise_region(n, field, s):
    """Multiply each class by exp(s * field); the same field is passed for both radii."""
    if s == 0:
        return n.copy()
    return n * np.exp(s * field)


def sq_corr(a, b):
    """Mean over columns of squared correlation between a and b (one slide)."""
    out = []
    for j in range(a.shape[1]):
        x, y = a[:, j] - a[:, j].mean(), b[:, j] - b[:, j].mean()
        den = np.sqrt((x * x).sum() * (y * y).sum())
        out.append((x @ y / den) ** 2 if den > 0 else 0.0)
    return float(np.mean(out))


def reliability(clean_blocks, noisy_blocks, cols):
    return float(np.mean([sq_corr(clean_blocks[s][:, cols], noisy_blocks[s][:, cols]) for s in clean_blocks]))


def fractions_from(cells_new):
    return cells_new[:, FRACTION_COLS]


def bisect(fn, lo, hi, target, increasing, iters=18):
    """Find x with fn(x) near target. fn is monotone in x; increasing says the direction."""
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        val = fn(mid)
        if (val < target) == increasing:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _noisy_fraction_blocks(cells_by, xy_by, kind, param, seed):
    rng = np.random.default_rng([48317, seed, int(round(abs(_scalar(param)) * 1e6)) % 2 ** 31, kind_code(kind)])
    fr = {}
    for sid, cells in cells_by.items():
        n35, n150 = raw_counts(cells)
        n35n, n150n = _perturb(kind, n35, n150, param, xy_by[sid], rng)
        fr[sid] = fractions_from(rebuild_cells(cells, n35n, n150n))
    return fr


def kind_code(kind):
    return {"independent": 1, "confusion": 2, "region": 3, "zero": 0}[kind]


def _perturb(kind, n35, n150, param, xy, rng):
    if kind == "independent":
        return noise_independent(n35, param, rng), noise_independent(n150, param, rng)
    if kind == "confusion":
        return noise_confusion(n35, param, TAU, rng), noise_confusion(n150, param, TAU, rng)
    if kind == "region":
        ell, s = param
        field = smooth_class_fields(xy, ell, rng)
        return noise_region(n35, field, s), noise_region(n150, field, s)
    if kind == "zero":
        return n35, n150
    raise ValueError(kind)


def calibrate_kind(cells_by, xy_by, kind, targets=TARGETS, ell=None):
    """Parameter per target. Calibrated on fractions only, pooled over all slides, fixed seed."""
    clean = {s: fractions_from(c) for s, c in cells_by.items()}
    out = {}
    for t in targets:
        if kind == "independent":
            fn = lambda s: reliability(clean, _noisy_fraction_blocks(cells_by, xy_by, kind, s, 0), slice(0, 10))
            out[t] = bisect(fn, 0.0, 4.0, t, increasing=False)
        elif kind == "confusion":
            fn = lambda q: reliability(clean, _noisy_fraction_blocks(cells_by, xy_by, kind, q, 0), slice(0, 10))
            out[t] = bisect(fn, 0.0, 1.0, t, increasing=False)
        elif kind == "region":
            # the field does not depend on s, so draw it once per correlation length
            fields = {sid: smooth_class_fields(xy_by[sid], ell, np.random.default_rng([48317, 0, int(ell)]))
                      for sid in cells_by}

            def fn(s, fields=fields):
                fr = {}
                for sid, cells in cells_by.items():
                    n35, n150 = raw_counts(cells)
                    fr[sid] = fractions_from(rebuild_cells(cells, noise_region(n35, fields[sid], s),
                                                           noise_region(n150, fields[sid], s)))
                return reliability(clean, fr, slice(0, 10))
            out[t] = bisect(fn, 0.0, 4.0, t, increasing=False)
        else:
            raise ValueError(kind)
    return out


def make_noisy_combined(cells_by, xy_by, kind, param, seed):
    """Noisy combined block per slide, plus achieved fraction and smoothed reliabilities."""
    rng = np.random.default_rng([48317, seed, int(round(abs(_scalar(param)) * 1e6)) % 2 ** 31, kind_code(kind)])
    comb_clean, comb_noisy, fr_clean, fr_noisy = {}, {}, {}, {}
    for sid, cells in cells_by.items():
        n35, n150 = raw_counts(cells)
        n35n, n150n = _perturb(kind, n35, n150, param, xy_by[sid], rng)
        cells_new = rebuild_cells(cells, n35n, n150n)
        comb_noisy[sid] = base_blocks(cells_new, xy_by[sid])["combined"]
        fr_noisy[sid] = fractions_from(cells_new)
        fr_clean[sid] = fractions_from(cells)
        if sid not in _CLEAN_COMBINED:
            _CLEAN_COMBINED[sid] = base_blocks(cells, xy_by[sid])["combined"]
        comb_clean[sid] = _CLEAN_COMBINED[sid]
    return comb_clean, comb_noisy, {
        "reliability_fractions": reliability(fr_clean, fr_noisy, slice(0, 10)),
        "reliability_smooth": reliability(comb_clean, comb_noisy, COMBINED_SMOOTH),
    }


def _scalar(param):
    return param[1] if isinstance(param, tuple) else param


_CLEAN_COMBINED = {}


def equal_study_mean(rows, method):
    by = {}
    for r in rows:
        if r["method"] == method:
            by.setdefault(r["study_id"], []).append(r["pcc"])
    return float(np.mean([np.mean(v) for v in by.values()]))


def scores_from(rows):
    return {"composition": equal_study_mean(rows, "C"), "nest": equal_study_mean(rows, "NEST")}


def zero_noise_check(cells_by, xy_by, comb_clean, aligned, U_ids, run_variant, study_deltas, derived_aligned,
                     PRIMARY_VARIANT):
    _, comb_zero, rel = make_noisy_combined(cells_by, xy_by, "zero", 0.0, 0)
    maxgap = max(float(np.max(np.abs(comb_zero[s] - comb_clean[s]))) for s in comb_clean)
    check = {"max_abs_gap": maxgap, "identical": bool(all(np.array_equal(comb_zero[s], comb_clean[s])
                                                          for s in comb_clean))}
    zero_ali = derived_aligned(aligned, E_map=comb_clean, C_map=comb_clean, label="zero_noise_clean_as_E")
    zrows, _ = run_variant(zero_ali, U_ids, PRIMARY_VARIANT, Path(pe.LOCAL_ROOT) / "correlated" / "zero",
                           methods=("C", "NEST"), curve=False)
    zd = study_deltas(zrows, "NEST", base="C")
    check["NEST_minus_C_mean_clean_E_equals_C"] = round(float(np.mean(list(zd.values()))), 6)
    check["within_0.001_of_zero"] = bool(abs(check["NEST_minus_C_mean_clean_E_equals_C"]) < 0.001)
    check["clean_composition_score"] = round(equal_study_mean(zrows, "C"), 6)
    check["clean_nest_score"] = round(equal_study_mean(zrows, "NEST"), 6)
    return check


def run(out_csv=None):
    from streams.baseline.data import development_slides, load_slide
    from streams.methods import bowel_stage2 as b2
    from streams.methods.phikon_eval import (build_aligned, derived_aligned, run_variant, PRIMARY_VARIANT)
    from streams.methods.stats import study_deltas
    data, genes_all, U_ids, U_idx, study, mean_expr, info = b2.prepare()
    cells_by, xy_by = {}, {}
    for ref in development_slides():
        spots, xy, cells, counts = load_slide(ref.slide_id, ref.n_spots)
        cells_by[ref.slide_id] = cells.astype(np.float64)
        xy_by[ref.slide_id] = xy
    aligned = build_aligned("handcrafted", data, U_ids)
    comb_clean = {s: data[s]["C"]["combined"] for s in data}
    check = zero_noise_check(cells_by, xy_by, comb_clean, aligned, U_ids, run_variant, study_deltas,
                             derived_aligned, PRIMARY_VARIANT)
    conditions = [("independent", None), ("confusion", None)] + [("region", ell) for ell in ELLS]
    rows, summary = [], {"zero_noise": check}
    clean_E = {s: comb_clean[s] for s in data}
    for kind, ell in conditions:
        cal = calibrate_kind(cells_by, xy_by, kind, ell=ell)
        for t in TARGETS:
            param = (ell, cal[t]) if kind == "region" else cal[t]
            key = f"{kind}_{ell:g}_{t}" if kind == "region" else f"{kind}_{t}"
            per_seed, metrics = [], []
            for seed in SEEDS:
                _, noisy, rel = make_noisy_combined(cells_by, xy_by, kind, param, seed)
                ali = derived_aligned(aligned, E_map=clean_E, C_map=noisy,
                                      label=f"corrnoise_{key}_{seed}")
                out = Path(pe.LOCAL_ROOT) / "correlated" / f"{key}_s{seed}"
                rows_seed, _ = run_variant(ali, U_ids, PRIMARY_VARIANT, out, methods=("C", "NEST"), curve=False)
                d = study_deltas(rows_seed, "NEST", base="C")
                per_seed.append(d)
                sc = scores_from(rows_seed)
                metrics.append((sc["composition"], sc["nest"], float(np.mean(list(d.values())))))
                rows.append({"noise": kind, "ell_um": ell if ell is not None else "", "target_reliability": t,
                             "seed": seed, "parameter": round(cal[t], 6),
                             "achieved_reliability_fractions": round(rel["reliability_fractions"], 4),
                             "achieved_reliability_smooth": round(rel["reliability_smooth"], 4),
                             "composition_score_with_noise": round(sc["composition"], 6),
                             "nest_score": round(sc["nest"], 6),
                             "NEST_minus_C_mean": round(float(np.mean(list(d.values()))), 6),
                             "n_positive_studies": int(sum(v > 0 for v in d.values()))})
            gains = [m[2] for m in metrics]
            studies = sorted(per_seed[0])
            seed_avg = {g: float(np.mean([p[g] for p in per_seed])) for g in studies}
            summary[key] = {
                "parameter_calibrated": round(cal[t], 6),
                "composition_score_mean": round(float(np.mean([m[0] for m in metrics])), 6),
                "nest_score_mean": round(float(np.mean([m[1] for m in metrics])), 6),
                "gain_mean_over_seeds": round(float(np.mean(gains)), 6),
                "gain_sd_over_seeds": round(float(np.std(gains, ddof=1)), 6),
                "positive_studies_of_8_seed_averaged": int(sum(v > 0 for v in seed_avg.values())),
                "achieved_reliability_fractions_mean": round(float(np.mean(
                    [r["achieved_reliability_fractions"] for r in rows if r["noise"] == kind and
                     r["target_reliability"] == t and r["ell_um"] == (ell if ell is not None else "")])), 4),
                "achieved_reliability_smooth_mean": round(float(np.mean(
                    [r["achieved_reliability_smooth"] for r in rows if r["noise"] == kind and
                     r["target_reliability"] == t and r["ell_um"] == (ell if ell is not None else "")])), 4),
            }
    out_dir = RES
    out_dir.mkdir(parents=True, exist_ok=True)
    path = Path(out_csv) if out_csv else out_dir / "correlated_noise_by_seed.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    summ_rows = []
    for key, v in summary.items():
        if key == "zero_noise":
            continue
        parts = key.split("_")
        summ_rows.append({"condition": key, **v})
    with (out_dir / "correlated_noise.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ_rows[0].keys()))
        w.writeheader()
        w.writerows(summ_rows)
    (out_dir / "correlated_noise.json").write_text(json.dumps({"label": "post-lock add-on for the H2 bound",
                                                               "summary": summary}, indent=1, default=float) + "\n",
                                                              encoding="utf-8")
    return rows, summary


if __name__ == "__main__":
    rows, summary = run()
    print(json.dumps(summary, indent=1, default=float))
