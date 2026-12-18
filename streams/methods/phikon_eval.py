"""Phikon development protocol: NEST primary, secondaries, controls, curve, sensitivities.

One command: .\\run.ps1 python -m streams.methods.phikon_eval --encoder NAME --lock config/lock-phikon-dev-v1.json
Handcrafted development dry run: --encoder handcrafted --no-lock

NEST (primary). For each outer fold: (a) tune u_C for C alone by inner leave-one-study-out on the
25-point grid (exactly method C); (b) with u_C fixed, tune u_E on {-2.0, -1.5, ..., 4.0} plus
infinity by the same inner folds. Infinity drops the image block and must reproduce C exactly.
Ties go to the larger penalty. NEST minus C is then attributable to the image block.

Secondaries (E alone, CAT, old TB) keep their evaluator tuning unchanged. Every fitted block
enters through the alignment guard. Test RNA is read only after predictions are saved.

Panels: per-slide variances are computed up front for every slide (bowel_data), and each panel is
selected from its own training slides only (evaluator.select_panel rule, ties by gene ID).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from core.eval import loso
from streams.methods import alignment as al
from streams.methods import controls as ct
from streams.methods import evaluator as ev
from streams.methods.stats import paired_summary, study_deltas

ROOT = al.ROOT
VISION = ROOT / "local" / "vision"
DATA = ROOT / "local" / "data"
RES_ROOT = ROOT / "results" / "methods" / "phikon_dev"
LOCAL_ROOT = ROOT / "local" / "methods" / "phikon_dev"
ENCODERS = ("phikon", "untrained_vitb16", "handcrafted")
VARIANTS = ("combined", "fractions", "all28")
PRIMARY_VARIANT = "combined"
SEED = ev.PRIMARY_SEED
INF = math.inf
UE_GRID = tuple(float(round(x, 2)) for x in np.arange(-2.0, 4.0 + 1e-9, 0.5))
UE_CANDS = UE_GRID + (INF,)
CONTROL_NAMES = ("E_comp_shuffle", "E_full_shuffle", "E_gaussian")
RANDOM_SEEDS = (1, 2, 3, 4, 5)
MEAS_SIGMAS = (0.3, 0.6, 1.0)
SENSITIVITIES = {
    "without_MISC52": {"slides": ("MISC52",), "groups": ()},
    "without_TENX152": {"slides": ("TENX152",), "groups": ()},
    "without_TENX29_TENX49_scoring": {"slides": (), "groups": ("BOW_10X_CRC_2020", "BOW_10X_INTESTINE_2022")},
}
EVAL_CODE_FILES = (
    "streams/methods/evaluator.py", "streams/methods/controls.py", "streams/methods/stats.py",
    "streams/methods/alignment.py", "streams/methods/phikon_eval.py", "streams/methods/bowel_data.py",
    "streams/methods/bowel_stage2.py", "streams/baseline/features.py", "streams/baseline/config.py",
    "streams/baseline/data.py", "core/eval.py",
)


def fmt_u(u):
    return "inf" if u == INF else f"{u:+.1f}"


def choose_penalty(cands, scores):
    """Highest score wins. Exact ties go to the larger penalty (candidates ordered ascending, infinity last)."""
    scores = np.asarray(scores, dtype=float)
    best = scores.max()
    idx = max(i for i, s in enumerate(scores) if s == best)
    return cands[idx]


def tune_image_penalty(ctx, train_ids, Y, genes, uC, n_panel=ev.N_PANEL):
    """Inner leave-one-study-out over the image penalty with u_C fixed. Same inner folds as the evaluator."""
    studies = {i: ctx.feats[i].study for i in train_ids}
    donors = {i: ctx.feats[i].donor for i in train_ids if ctx.feats[i].donor}
    table = []
    for _, inner_train, inner_test in loso(studies, donors):
        P = ev.select_panel(inner_train, Y, genes, n_panel)
        mom = ev.moments(ctx, inner_train, Y, P)
        truth = {i: Y[i][:, P] for i in inner_test}
        row = []
        for uE in UE_CANDS:
            model = ev.fit("C", (uC,), mom) if uE == INF else ev.fit("TB", (uC, uE), mom)
            row.append(float(np.mean([ev.slide_pcc(truth[i], ev.predict(model, ctx.feats[i]))[0]
                                      for i in inner_test])))
        table.append(row)
    scores = np.mean(table, axis=0)
    return choose_penalty(UE_CANDS, scores), scores


def nest_model(uC, uE, mom):
    return ev.fit("C", (uC,), mom) if uE == INF else ev.fit("TB", (uC, uE), mom)


# ------------------------------------------------------------------ alignment and inputs
@dataclass
class Aligned:
    slide_id: str
    study_id: str
    donor_id: object
    xy: np.ndarray
    barcodes: np.ndarray
    C: dict
    E: al.Block
    Y: al.Block


def load_vision(encoder, sid, spots):
    base = VISION / encoder / sid
    emb_path = base / "embeddings.npy"
    if not emb_path.is_file():
        raise al.BlockedError(f"no embeddings for {encoder}/{sid}: vision stream must extract before this run")
    meta = json.loads((base / "metadata.json").read_text(encoding="utf-8-sig"))
    file_sha = al.sha_file(emb_path)
    if file_sha != meta.get("embeddings_sha256"):
        raise al.AlignmentError(f"{encoder}/{sid}: embeddings.npy sha differs from metadata embeddings_sha256")
    raw = np.load(emb_path, allow_pickle=False)
    src_ids = np.load(base / "spot_ids.npy", allow_pickle=False).astype(str)
    if not np.isfinite(raw).all():
        raise al.AlignmentError(f"{encoder}/{sid}: non-finite embeddings")
    E = al.canonical_rows(src_ids, raw.astype(np.float64), spots)
    return E, file_sha, meta


def build_aligned(encoder, data, U_ids, U_idx=None):
    """Blocks from their own sources. Each carries barcodes and a load-time content hash."""
    if encoder != "handcrafted":
        missing = [s for s in data if not (VISION / encoder / s / "embeddings.npy").is_file()]
        if missing:
            raise al.BlockedError(f"{encoder}: embeddings missing for {len(missing)} slides (e.g. {missing[0]})")
    out = {}
    for sid, d in data.items():
        spots = np.asarray(d["spots"]).astype(str)
        spot_src = DATA / sid / "spot_ids.npy"
        if not np.array_equal(np.load(spot_src, allow_pickle=False).astype(str), spots):
            raise al.AlignmentError(f"{sid}: spot_ids.npy differs from loaded spots")
        C = {}
        for v in VARIANTS:
            arr = np.asarray(d["C"][v], dtype=np.float64)
            C[v] = al.Block("C", arr, spots, al.sha_array(arr), f"local/data/{sid}/cells.npy",
                            al.sha_file(DATA / sid / "cells.npy"))
        if encoder == "handcrafted":
            E = np.asarray(d["E"], dtype=np.float64)
            E_block = al.Block("E", E, spots, al.sha_array(E), "local/methods/real/features (handcrafted)")
        else:
            E, file_sha, _ = load_vision(encoder, sid, spots)
            E_block = al.Block("E", E, spots, al.sha_array(E), f"local/vision/{encoder}/{sid}/embeddings.npy",
                               file_sha)
        Y = np.asarray(d["Y"], dtype=np.float64)
        Y_block = al.Block("Y", Y, spots, al.sha_array(Y), f"local/data/{sid}/counts.npz",
                           al.sha_file(DATA / sid / "counts.npz"))
        out[sid] = Aligned(sid, d["study"], d["donor"], np.asarray(d["xy"], dtype=np.float64), spots,
                           C, E_block, Y_block)
    return out


def to_slides(aligned, variant):
    """Verify every block against its load-time hash and barcodes, then build evaluator slides."""
    slides = []
    for a in aligned.values():
        Cb = a.C[variant]
        for blk in (Cb, a.E, a.Y):
            al.verify_block(a.slide_id, blk, a.barcodes)
        slides.append(ev.Slide(slide_id=a.slide_id, study_id=a.study_id, barcodes=a.barcodes,
                               C=Cb.array, E=a.E.array, Y=a.Y.array, donor_id=a.donor_id, xy=a.xy,
                               C_barcodes=Cb.barcodes, E_barcodes=a.E.barcodes, Y_barcodes=a.Y.barcodes))
    return slides


# ------------------------------------------------------------------ one variant run
def run_variant(aligned, genes, variant, out_dir, methods=("C", "NEST", "E", "CAT", "TB"), curve=True):
    """Fit, save predictions, then score. Returns scoring rows and the manifest."""
    out_dir = Path(out_dir)
    slides = to_slides(aligned, variant)
    valid, genes, p, d = ev.validate(slides, genes)
    feats = ev.make_features(valid)
    ctx = ev.Context(feats)
    studies = {i: f.study for i, f in feats.items()}
    donors = {i: f.donor for i, f in feats.items() if f.donor}
    Y_all = {i: valid[i].Y for i in valid}
    manifest = {"variant": variant, "methods": list(methods), "curve": curve, "n_panel": ev.N_PANEL,
                "uE_grid": [fmt_u(u) for u in UE_CANDS], "genes_sha256": ev.ordered_sha256(genes),
                "p": p, "d": d, "folds": []}
    for group, train, test in loso(studies, donors):
        log = ev.AccessLog({i: Y_all[i] for i in train})
        P = ev.select_panel(train, log, genes, ev.N_PANEL)
        mom = ev.moments(ctx, train, log, P)
        fold = {"test_study": group, "train_ids": train, "test_ids": test,
                "panel_index": P.tolist(), "panel_sha256": ev.ordered_sha256(genes[P]), "rows_sha256": {i: ev.ordered_sha256(feats[i].barcodes) for i in test},
                "choices": {}, "tuning": {}, "pred_sha256": {}}
        preds = {}
        cC, innerC = ev.tune("C", ctx, train, log, genes, ev.N_PANEL)
        mC = ev.fit("C", cC, mom)
        preds["C"] = {i: ev.predict(mC, feats[i]) for i in test}
        fold["choices"]["C"] = list(cC)
        fold["tuning"]["C"] = [float(x) for x in innerC]
        if "NEST" in methods:
            uC = cC[0]
            uE, innerE = tune_image_penalty(ctx, train, log, genes, uC)
            mN = nest_model(uC, uE, mom)
            preds["NEST"] = {i: ev.predict(mN, feats[i]) for i in test}
            fold["choices"]["NEST"] = [uC, fmt_u(uE)]
            fold["tuning"]["NEST_uE"] = [float(x) for x in innerE]
            if curve:
                for u in UE_CANDS:
                    m = nest_model(uC, u, mom)
                    preds[f"curve_{fmt_u(u)}"] = {i: ev.predict(m, feats[i]) for i in test}
                inf_key = "curve_inf"
                same = all(np.array_equal(preds[inf_key][i], preds["C"][i]) for i in test)
                max_gap = max(float(np.max(np.abs(preds[inf_key][i] - preds["C"][i]))) for i in test)
                fold["inf_equals_C"] = {"bit_identical": bool(same), "max_abs_gap": max_gap}
                if not (same or max_gap <= 1e-10):
                    raise RuntimeError("infinity penalty does not reproduce C")
        for m in [x for x in ("E", "CAT", "TB") if x in methods]:
            c, inner = ev.tune(m, ctx, train, log, genes, ev.N_PANEL)
            model = ev.fit(m, c, mom)
            preds[m] = {i: ev.predict(model, feats[i]) for i in test}
            fold["choices"][m] = list(c)
            fold["tuning"][m] = [float(x) for x in inner]
        for name, dct in preds.items():
            for i in test:
                path = out_dir / "pred" / name / f"{i}.npy"
                path.parent.mkdir(parents=True, exist_ok=True)
                np.save(path, dct[i].astype(np.float64))
                fold["pred_sha256"].setdefault(name, {})[i] = al.sha_file(path)
        if not set(log.accessed) <= set(train):
            raise RuntimeError(f"fold {group} read RNA outside training slides")
        fold["training_rna_read"] = sorted(log.accessed)
        manifest["folds"].append(fold)
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=1, default=float) + "\n", encoding="utf-8")
    rows = score_saved(out_dir, valid, manifest)
    return rows, manifest


def score_saved(out_dir, valid, manifest):
    out_dir = Path(out_dir)
    rows = []
    for fold in manifest["folds"]:
        for name, per in fold["pred_sha256"].items():
            for sid, sha in per.items():
                path = out_dir / "pred" / name / f"{sid}.npy"
                if al.sha_file(path) != sha:
                    raise RuntimeError(f"prediction changed after save: {name} {sid}")
                pred = np.load(path, allow_pickle=False)
                Pidx = fold["panel_index"]
                pcc, degen = ev.slide_pcc(valid[sid].Y[:, Pidx], pred)
                rows.append({"method": name, "slide_id": sid, "study_id": valid[sid].study_id,
                             "pcc": pcc, "n_degenerate": degen, "n_spots": int(pred.shape[0]),
                             "n_genes": int(pred.shape[1]), "panel_sha256": fold["panel_sha256"],
                             "rows_sha256": fold["rows_sha256"][sid]})
    return rows


def summarize(rows, method, base="C", exclude_slides=(), drop_groups=()):
    keep = [r for r in rows if r["slide_id"] not in exclude_slides]
    if not any(r["method"] == method for r in keep):
        return None
    deltas = study_deltas(keep, method, base=base)
    for g in drop_groups:
        deltas.pop(g, None)
    s = paired_summary(deltas, seed=SEED, n_boot=10000)
    return {"per_study_delta": {g: round(x, 6) for g, x in s["per_study_delta"].items()},
            "mean_equal_study_weight": round(s["mean_equal_study_weight"], 6),
            "n_positive": s["n_positive"], "n_negative": s["n_negative"], "n_groups": s["n_groups"],
            "loso_mean_min": round(s["loso_mean_min"], 6), "loso_mean_max": round(s["loso_mean_max"], 6),
            "bootstrap_ci95_descriptive": [round(x, 6) for x in s["bootstrap_ci95_descriptive"]],
            "bootstrap_seed": SEED, "bootstrap_distinct_resamples_possible": s["bootstrap_distinct_resamples_possible"],
            "signflip_p_two_sided": round(s["signflip_p_two_sided"], 6),
            "signflip_p_one_sided": round(s["signflip_p_one_sided"], 6),
            "signflip_min_p_two_sided": s["signflip_min_p_two_sided"]}


def c_means(rows):
    """Composition-only mean PCC two ways: equal study weight, and plain slide average."""
    c = [r for r in rows if r["method"] == "C"]
    by_study = {}
    for r in c:
        by_study.setdefault(r["study_id"], []).append(r["pcc"])
    return {"C_mean_pcc_equal_study": round(float(np.mean([np.mean(v) for v in by_study.values()])), 6),
            "C_mean_pcc_slide_average": round(float(np.mean([r["pcc"] for r in c])), 6)}


def variant_summary(rows, manifest):
    out = {"variant": manifest["variant"], "n_slides": len({r["slide_id"] for r in rows})}
    out.update(c_means(rows))
    for m in ("NEST", "E", "CAT", "TB"):
        s = summarize(rows, m)
        if s:
            out[m] = s
    out["sensitivity"] = {}
    for name, spec in SENSITIVITIES.items():
        out["sensitivity"][name] = {m: summarize(rows, m, exclude_slides=spec["slides"], drop_groups=spec["groups"])
                                    for m in ("NEST",) if any(r["method"] == m for r in rows)}
    curve = {}
    for r in rows:
        if r["method"].startswith("curve_"):
            curve.setdefault(r["method"][6:], None)
    for key in curve:
        s = summarize(rows, f"curve_{key}")
        curve[key] = s
    out["uE_curve_fixed_across_folds"] = curve
    out["nest_choices"] = {f["test_study"]: f["choices"].get("NEST") for f in manifest["folds"]}
    out["inf_equals_C"] = {f["test_study"]: f.get("inf_equals_C") for f in manifest["folds"]}
    return out


# ------------------------------------------------------------------ controls and measurement error
def derived_aligned(aligned, E_map=None, C_map=None, label=""):
    """Copies with declared perturbations. Derived blocks record their own load-time hash."""
    out = {}
    for sid, a in aligned.items():
        C = dict(a.C)
        E = a.E
        if E_map is not None:
            arr = np.asarray(E_map[sid], dtype=np.float64)
            E = al.Block("E", arr, a.E.barcodes, al.sha_array(arr), f"derived:{label}")
        if C_map is not None:
            arr = np.asarray(C_map[sid], dtype=np.float64)
            C[PRIMARY_VARIANT] = al.Block("C", arr, a.C[PRIMARY_VARIANT].barcodes, al.sha_array(arr),
                                          f"derived:{label}")
        out[sid] = Aligned(a.slide_id, a.study_id, a.donor_id, a.xy, a.barcodes, C, E, a.Y)
    return out


def control_suite(aligned, genes, out_root):
    rows_out = []
    base_slides = [ev.Slide(a.slide_id, a.study_id, a.barcodes, a.C[PRIMARY_VARIANT].array, a.E.array,
                            a.Y.array, a.donor_id, a.xy) for a in aligned.values()]
    for name in CONTROL_NAMES + ("E_torus_shift",):
        seeds = (1,) if name == "E_torus_shift" else RANDOM_SEEDS
        for seed in seeds:
            perturbed = {s.slide_id: s.E for s in ct.apply_control(base_slides, name, seed)}
            seeded = derived_aligned(aligned, E_map=perturbed, label=f"{name}_seed{seed}")
            rows, man = run_variant(seeded, genes, PRIMARY_VARIANT, out_root / f"control_{name}_s{seed}",
                                    methods=("C", "NEST"), curve=False)
            d = study_deltas(rows, "NEST", base="C")
            rows_out.append({"control": name, "seed": seed, "NEST_minus_C_mean": round(float(np.mean(list(d.values()))), 6),
                             "n_positive": int(sum(v > 0 for v in d.values())), "n_groups": len(d),
                             "per_study": {g: round(v, 6) for g, v in d.items()}})
    return rows_out


def measurement_E_map(aligned):
    """E is the clean combined block, so E differs from C only through measurement error."""
    return {sid: a.C[PRIMARY_VARIANT].array for sid, a in aligned.items()}


def measurement_suite(aligned, genes, out_root):
    """Noise is independent per column. Smoothed columns of combined derive from fractions, so the
    curve is an approximation of correlated segmentation error, not an exact model of it."""
    rows_out = []
    clean_E = measurement_E_map(aligned)
    for sigma in MEAS_SIGMAS:
        for seed in RANDOM_SEEDS:
            rng = np.random.default_rng([SEED, seed, int(round(sigma * 100))])
            Cn = {}
            for sid, a in aligned.items():
                base = a.C[PRIMARY_VARIANT].array
                z = (base - base.mean(axis=0)) / np.where(base.std(axis=0) < 1e-10, 1.0, base.std(axis=0))
                Cn[sid] = z + sigma * rng.standard_normal(z.shape)
            ms = derived_aligned(aligned, E_map=clean_E, C_map=Cn, label=f"meas_sigma{sigma}_seed{seed}")
            rows, _ = run_variant(ms, genes, PRIMARY_VARIANT, out_root / f"meas_s{sigma}_seed{seed}",
                                  methods=("C", "NEST"), curve=False)
            d = study_deltas(rows, "NEST", base="C")
            rows_out.append({"sigma": sigma, "reliability_1_over_1_plus_sigma2": round(1 / (1 + sigma ** 2), 4),
                             "seed": seed, "NEST_minus_C_mean": round(float(np.mean(list(d.values()))), 6),
                             "n_positive": int(sum(v > 0 for v in d.values()))})
    return rows_out


# ------------------------------------------------------------------ lock
def evaluation_code_hashes():
    return {rel: al.sha_file(ROOT / rel) for rel in EVAL_CODE_FILES}


def input_paths():
    """Repo-relative input files for every cached bowel slide: spot IDs, coordinates, genes, cells, counts."""
    from streams.baseline.data import development_slides
    out = []
    for ref in development_slides():
        base = Path("local") / "data" / ref.slide_id
        for name in ("spot_ids.npy", "xy_um.npy", "genes.npy", "cells.npy"):
            out.append((base / name).as_posix())
        out.append((base / "counts.npz").as_posix())
    return out


def input_hashes():
    return {rel: al.sha_file(ROOT / rel) for rel in input_paths()}


def verify_inputs(lock):
    inputs = lock.get("inputs")
    if not isinstance(inputs, dict) or not inputs:
        raise al.LockError("lock has no inputs mapping")
    expected_keys = set(input_paths())
    if set(inputs) != expected_keys:
        raise al.LockError(f"inputs mapping covers {len(inputs)} files, expected {len(expected_keys)}")
    for rel, expected in inputs.items():
        path = ROOT / rel
        actual = al.sha_file(path) if path.is_file() else None
        if actual != expected:
            raise al.LockError(f"input {rel}: lock {expected} disk {actual}")


def verify_lock(lock_path):
    path_lock = Path(lock_path)
    if not path_lock.is_file():
        raise al.LockError(f"lock file not found: {lock_path}")
    lock = json.loads(path_lock.read_text(encoding="utf-8-sig"))
    codes = lock.get("evaluation_code")
    if not isinstance(codes, dict) or not codes:
        raise al.LockError("lock has no evaluation_code mapping")
    for rel, expected in codes.items():
        path = ROOT / rel
        actual = al.sha_file(path) if path.is_file() else None
        if actual != expected:
            raise al.LockError(f"{rel}: lock {expected} disk {actual}")
    verify_inputs(lock)
    return lock


# ------------------------------------------------------------------ entry
def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1, default=float) + "\n", encoding="utf-8")


def run_encoder(encoder, lock_path=None, no_lock=False):
    if encoder in ("phikon", "untrained_vitb16") and no_lock:
        raise al.LockError(f"{encoder} requires the lock; --no-lock is for handcrafted only")
    if not no_lock:
        verify_lock(lock_path)
    out_root = RES_ROOT / encoder
    local_root = LOCAL_ROOT / encoder
    from streams.methods import bowel_stage2 as b2
    data, genes_all, U_ids, U_idx, study, mean_expr, info = b2.prepare()
    aligned = build_aligned(encoder, data, U_ids)
    summaries = {}
    for variant in VARIANTS:
        rows, man = run_variant(aligned, U_ids, variant, local_root / variant)
        write_csv(out_root / f"scores_{variant}.csv", rows)
        summaries[variant] = variant_summary(rows, man)
    write_json(out_root / "primary_summaries.json", summaries)
    controls = control_suite(aligned, U_ids, local_root / "controls")
    write_csv(out_root / "controls.csv", [{k: v for k, v in r.items() if k != "per_study"} for r in controls])
    meas = measurement_suite(aligned, U_ids, local_root / "measurement")
    write_csv(out_root / "measurement_error.csv", meas)
    write_json(out_root / "controls_and_measurement.json", {"controls": controls, "measurement_error": meas})
    write_json(out_root / "run_info.json", {"encoder": encoder, "lock": None if no_lock else str(lock_path),
                                            "no_lock": no_lock, "universe": info,
                                            "evaluation_code_sha256": evaluation_code_hashes()})
    return summaries


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in rows[0].keys()})


# ------------------------------------------------------------------ compare and labels
def t_interval(values, level=0.95):
    from scipy import stats
    v = np.asarray(values, dtype=float)
    n = v.size
    if n < 2:
        return [float("nan"), float("nan")]
    half = stats.t.ppf(0.5 + level / 2, n - 1) * v.std(ddof=1) / math.sqrt(n)
    return [float(v.mean() - half), float(v.mean() + half)]


def paired_stats(deltas):
    """Equal-study summary with a t interval, bootstrap (seed 48317) and exact sign-flip test."""
    s = paired_summary(deltas, seed=SEED, n_boot=10000)
    vals = list(deltas.values())
    return {"per_study": {g: round(v, 6) for g, v in deltas.items()},
            "mean": round(float(np.mean(vals)), 6), "t95": [round(x, 6) for x in t_interval(vals)],
            "n_positive": s["n_positive"], "n_groups": s["n_groups"],
            "loso_mean_min": round(s["loso_mean_min"], 6), "loso_mean_max": round(s["loso_mean_max"], 6),
            "bootstrap_ci95_descriptive": [round(x, 6) for x in s["bootstrap_ci95_descriptive"]],
            "signflip_p_two_sided": round(s["signflip_p_two_sided"], 6),
            "signflip_min_p_two_sided": s["signflip_min_p_two_sided"]}


def load_encoder_results(encoder):
    root = RES_ROOT / encoder
    summ = json.loads((root / "primary_summaries.json").read_text(encoding="utf-8"))
    cm = json.loads((root / "controls_and_measurement.json").read_text(encoding="utf-8"))
    return summ, cm


def protocol_label(summ, cm, ref_summ=None):
    """Label as written in docs/PHIKON_DEV.md. Size readout only; never a GO decision."""
    combined = summ["combined"]["NEST"]
    mean = combined["mean_equal_study_weight"]
    checks = {"mean_at_least_0.03": mean >= 0.03,
              "at_least_6_of_8_positive": combined["n_positive"] >= 6,
              "positive_after_dropping_any_study": combined["loso_mean_min"] > 0,
              "positive_for_all_three_C": all(summ[v]["NEST"]["mean_equal_study_weight"] > 0 for v in VARIANTS),
              "one_point_0.01_at_three_adjacent_penalties": _adjacent_run(summ["combined"]["uE_curve_fixed_across_folds"]) >= 3,
              "controls_within_0.01_of_zero": _controls_ok(cm),
              "positive_against_both_reference_blocks": ref_summ is not None and all(v > 0 for v in ref_summ.values())}
    if all(checks.values()):
        label = "PROMISING"
    elif mean >= 0.01:
        label = "WEAK"
    else:
        label = "NOT SUPPORTED"
    return label, mean, checks


def _adjacent_run(curve):
    """Longest run of adjacent grid points (in ascending order) whose mean gain is at least 0.01."""
    best = run = 0
    for u in UE_GRID:
        key = fmt_u(u)
        entry = curve.get(key)
        ok = entry is not None and entry["mean_equal_study_weight"] >= 0.01
        run = run + 1 if ok else 0
        best = max(best, run)
    return best


def _controls_ok(cm):
    by = {}
    for r in cm["controls"]:
        by.setdefault(r["control"], []).append(r["NEST_minus_C_mean"])
    return all(abs(float(np.mean(v))) < 0.01 for v in by.values()) and len(by) > 0


def compare_encoders(results_by_encoder):
    """results_by_encoder: {encoder: (primary_summaries, controls_and_measurement)}. Pure function, testable."""
    need = ("phikon", "handcrafted", "untrained_vitb16")
    missing = [e for e in need if e not in results_by_encoder]
    if missing:
        raise al.BlockedError(f"compare needs all three encoders; missing {missing}")
    out = {"contrasts": {}, "labels": {}}
    for ref in ("handcrafted", "untrained_vitb16"):
        out["contrasts"][f"phikon_minus_{ref}"] = {}
        for v in VARIANTS:
            pk = results_by_encoder["phikon"][0][v]["NEST"]["per_study_delta"]
            rf = results_by_encoder[ref][0][v]["NEST"]["per_study_delta"]
            diff = {g: pk[g] - rf[g] for g in pk}
            out["contrasts"][f"phikon_minus_{ref}"][v] = paired_stats(diff)
    out["encoder_NEST_minus_C"] = {}
    for enc in need:
        out["encoder_NEST_minus_C"][enc] = {
            v: paired_stats(results_by_encoder[enc][0][v]["NEST"]["per_study_delta"]) for v in VARIANTS}
    refs = {ref: out["contrasts"][f"phikon_minus_{ref}"]["combined"]["mean"] for ref in ("handcrafted", "untrained_vitb16")}
    label, mean, checks = protocol_label(results_by_encoder["phikon"][0], results_by_encoder["phikon"][1],
                                         ref_summ=refs)
    out["labels"]["phikon_primary"] = {"label": label, "mean_NEST_minus_C_combined": round(mean, 6),
                                       "checks": checks, "reference_diff_means": refs}
    for enc in ("handcrafted", "untrained_vitb16"):
        lab, m, _ = protocol_label(results_by_encoder[enc][0], results_by_encoder[enc][1])
        out["labels"][f"{enc}_reference"] = {"label": lab, "mean_NEST_minus_C_combined": round(m, 6)}
    return out


def refresh_c_means(encoder):
    """Recompute the composition means from saved scores; no refit."""
    import csv as _csv
    root = RES_ROOT / encoder
    summ = json.loads((root / "primary_summaries.json").read_text(encoding="utf-8"))
    for v in VARIANTS:
        with (root / f"scores_{v}.csv").open(encoding="utf-8") as fh:
            rows = [{"method": r["method"], "study_id": r["study_id"], "slide_id": r["slide_id"], "pcc": float(r["pcc"])}
                    for r in _csv.DictReader(fh)]
        summ[v].pop("C_mean_pcc", None)
        summ[v].update(c_means(rows))
    write_json(root / "primary_summaries.json", summ)
    return summ


def compare_main(argv):
    ap = argparse.ArgumentParser(prog="phikon_eval compare")
    ap.add_argument("--lock", required=True)
    args = ap.parse_args(argv)
    verify_lock(args.lock)
    loaded = {}
    for enc in ENCODERS:
        if (RES_ROOT / enc / "primary_summaries.json").is_file():
            loaded[enc] = load_encoder_results(enc)
    try:
        out = compare_encoders(loaded)
    except al.BlockedError as exc:
        print(f"BLOCKED: {exc}", file=sys.stderr)
        return 2
    write_json(RES_ROOT / "compare.json", out)
    print(json.dumps(out["labels"], indent=1, default=float))
    return 0


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "compare":
        return compare_main(argv[1:])
    if argv and argv[0] == "hashes":
        print(json.dumps({"evaluation_code": evaluation_code_hashes(), "inputs": input_hashes()}, indent=1))
        return 0
    ap = argparse.ArgumentParser(description="Phikon development protocol (NEST primary).")
    ap.add_argument("--encoder", required=True, choices=ENCODERS)
    ap.add_argument("--lock", default=None)
    ap.add_argument("--no-lock", action="store_true")
    ap.add_argument("--only", default="all", choices=["all", "measurement", "refresh"])
    args = ap.parse_args(argv)
    if args.only == "refresh":
        refresh_c_means(args.encoder)
        print("refreshed composition means for", args.encoder)
        return 0
    if not args.no_lock and not args.lock:
        print("refused: --lock is required unless --no-lock (handcrafted only)", file=sys.stderr)
        return 3
    try:
        if args.only == "measurement":
            run_measurement_only(args.encoder, args.lock, args.no_lock)
            print("measurement section rewritten for", args.encoder)
            return 0
        summaries = run_encoder(args.encoder, lock_path=args.lock, no_lock=args.no_lock)
    except al.BlockedError as exc:
        print(f"BLOCKED: {exc}", file=sys.stderr)
        return 2
    except (al.LockError, al.AlignmentError) as exc:
        print(f"REFUSED: {exc}", file=sys.stderr)
        return 4
    for v, s in summaries.items():
        n = s.get("NEST", {})
        print(v, "NEST mean", n.get("mean_equal_study_weight"), "pos", n.get("n_positive"), "p2", n.get("signflip_p_two_sided"))
    return 0


def run_measurement_only(encoder, lock_path, no_lock):
    if not no_lock:
        verify_lock(lock_path)
    from streams.methods import bowel_stage2 as b2
    data, genes_all, U_ids, U_idx, study, mean_expr, info = b2.prepare()
    aligned = build_aligned(encoder, data, U_ids)
    meas = measurement_suite(aligned, U_ids, LOCAL_ROOT / encoder / "measurement")
    root = RES_ROOT / encoder
    write_csv(root / "measurement_error.csv", meas)
    cm_path = root / "controls_and_measurement.json"
    cm = json.loads(cm_path.read_text(encoding="utf-8"))
    cm["measurement_error"] = meas
    write_json(cm_path, cm)


if __name__ == "__main__":
    raise SystemExit(main())
