"""Fixture-stage driver for the methods stream. Synthetic data only; not evidence about real encoders.

Usage (repository root): .\\run.ps1 python -m streams.methods.run_fixtures
Writes compact evidence to results/methods/ and predictions/runs to local/methods/runs/.
"""
from __future__ import annotations

import csv
import json
import platform
import shutil
import time
from pathlib import Path

import numpy as np

from core.eval import correlations
from streams.methods import evaluator as ev
from streams.methods.controls import CONTROL_NOTES, apply_control, neighbour_roughness, torus_shift
from streams.methods.simulate import simulate
from streams.methods.stats import paired_summary, study_deltas

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / "results" / "methods"
LOCAL = ROOT / "local" / "methods"
SEEDS = (1, 2, 3, 4, 5)
MAIN_METHODS = ("C", "E", "CAT", "TB", "RES")
CALIB = [
    ("a_noisy_function", {"sigma_c": 0.3, "sigma_e": 0.5}),
    ("b_measurement", {"sigma_c": 0.3, "sigma_e": 0.1}),
    ("b_measurement", {"sigma_c": 0.6, "sigma_e": 0.1}),
    ("b_measurement", {"sigma_c": 1.0, "sigma_e": 0.1}),
    ("c_real_signal", {"sigma_c": 0.3, "sigma_e": 0.5}),
]
CONTROLS = ["none", "E_comp_shuffle", "E_full_shuffle", "E_torus_shift", "E_gaussian", "C_smooth"]


def label(scenario, kw):
    return f"{scenario}_sc{kw['sigma_c']}_se{kw['sigma_e']}"


def run_one(slides, genes, tag, methods=MAIN_METHODS, folds=None):
    run_dir = LOCAL / "runs" / tag
    if run_dir.exists():
        shutil.rmtree(run_dir)
    ev.run(slides, genes, comparator_id="C", run_dir=run_dir, organ="synthetic",
           methods=methods, folds=folds)
    rows, manifest = ev.score_run(run_dir, slides, genes)
    return rows, manifest


def calibration(store):
    out_rows, per_cfg = [], {}
    for scenario, kw in CALIB:
        cfg = label(scenario, kw)
        per_cfg[cfg] = {}
        for seed in SEEDS:
            slides, genes = simulate(seed, scenario, **kw)
            rows, _ = run_one(slides, genes, f"calib_{cfg}_seed{seed}")
            store[(cfg, seed)] = rows
            for method in ("E", "CAT", "TB", "RES"):
                deltas = study_deltas(rows, method, base="C")
                summ = paired_summary(deltas, seed=48317, n_boot=10000)
                per_cfg[cfg].setdefault(method, []).append(summ["mean_equal_study_weight"])
                out_rows.append({
                    "config": cfg, "scenario": scenario, "sigma_c": kw["sigma_c"],
                    "sigma_e": kw["sigma_e"], "seed": seed, "method_minus_C": method,
                    "mean_gain_equal_study": round(summ["mean_equal_study_weight"], 5),
                    "n_positive_studies": summ["n_positive"], "n_studies": summ["n_groups"],
                    "loso_mean_min": round(summ["loso_mean_min"], 5),
                    "loso_mean_max": round(summ["loso_mean_max"], 5),
                })
    summary = []
    for cfg, methods in per_cfg.items():
        for method, vals in methods.items():
            v = np.array(vals)
            summary.append({
                "config": cfg, "method_minus_C": method, "seeds": len(v),
                "mean_over_seeds": round(float(v.mean()), 5),
                "sd_over_seeds": round(float(v.std(ddof=1)), 5),
                "seeds_positive": int((v > 0).sum()),
            })
    write_csv(RES / "calibration.csv", out_rows)
    write_csv(RES / "calibration_summary.csv", summary)
    return summary


def controls():
    summary, per_control = [], {}
    raw_pcc = {}
    for name in CONTROLS:
        per_control[name] = []
        for seed in SEEDS:
            slides, genes = simulate(seed, "c_real_signal", sigma_c=0.3, sigma_e=0.5)
            slides_c = slides if name == "none" else apply_control(slides, name, seed)
            methods = ("C", "E", "TB")
            rows, _ = run_one(slides_c, genes, f"ctrl_{name}_seed{seed}", methods=methods)
            if name == "none":
                raw_pcc[seed] = {r["slide_id"]: r["pcc"] for r in rows if r["method"] == "C"}
            per_control[name].append({
                "seed": seed,
                "TB_minus_C": study_deltas(rows, "TB", base="C"),
                "E_minus_C": study_deltas(rows, "E", base="C"),
            })
    rows_out = []
    for name, entries in per_control.items():
        vals = []
        for e in entries:
            d = np.array(list(e["TB_minus_C"].values()))
            vals.append(float(d.mean()))
            rows_out.append({"control": name, "seed": e["seed"],
                             "TB_minus_C_equal_study": round(float(d.mean()), 5),
                             "n_positive_studies": int((d > 0).sum()),
                             "n_studies": d.size,
                             "E_only_minus_C_equal_study": round(float(np.mean(list(e["E_minus_C"].values()))), 5)})
        v = np.array(vals)
        summary.append({"control": name, "seeds": len(v),
                        "TB_minus_C_mean_over_seeds": round(float(v.mean()), 5),
                        "sd_over_seeds": round(float(v.std(ddof=1)), 5),
                        "seeds_positive": int((v > 0).sum()),
                        "note": CONTROL_NOTES.get(name, "No perturbation; primary fixture.")})
    write_csv(RES / "controls.csv", rows_out)
    # the C_smooth control's comparator is smoothed C, so also report smoothed C minus raw C
    smooth_vs_raw = []
    for seed in SEEDS:
        slides, genes = simulate(seed, "c_real_signal", sigma_c=0.3, sigma_e=0.5)
        smooth = apply_control(slides, "C_smooth", seed)
        rows, _ = run_one(smooth, genes, f"ctrl_C_only_smooth_seed{seed}", methods=("C",))
        pcc_s = {r["slide_id"]: r["pcc"] for r in rows if r["method"] == "C"}
        diff = {sid: pcc_s[sid] - raw_pcc[seed][sid] for sid in pcc_s}
        studies = {s.slide_id: s.study_id for s in slides}
        g = {}
        for sid, dlt in diff.items():
            g.setdefault(studies[sid], []).append(dlt)
        smooth_vs_raw.append(float(np.mean([np.mean(v) for v in g.values()])))
    write_csv(RES / "controls_summary.csv", summary)
    return summary, smooth_vs_raw, neighbour_check()


def neighbour_check():
    slides, _ = simulate(1, "c_real_signal", sigma_c=0.3, sigma_e=0.5)
    s = slides[0]
    rng = np.random.default_rng(7)
    shifted = torus_shift(s.E, s.xy)
    shuffled = s.E[rng.permutation(s.E.shape[0])]
    return {
        "roughness_original_E": round(neighbour_roughness(s.E, s.xy), 4),
        "roughness_torus_shift_E": round(neighbour_roughness(shifted, s.xy), 4),
        "roughness_full_shuffle_E": round(neighbour_roughness(shuffled, s.xy), 4),
        "note": "smaller is smoother; torus shift should stay near the original, full shuffle should not",
    }


def leakage_checks():
    checks = {}
    slides, genes = simulate(1, "c_real_signal", sigma_c=0.3, sigma_e=0.5)
    test_group = sorted({s.study_id for s in slides})[0]
    rng = np.random.default_rng(99)
    replaced = []
    for s in slides:
        if s.study_id == test_group:
            replaced.append(_replace_y(s, rng.standard_normal(s.Y.shape)))
        else:
            replaced.append(s)
    a, _ = run_one(slides, genes, "leak_orig", folds=[test_group])
    man_a = json.loads((LOCAL / "runs" / "leak_orig" / "manifest.json").read_text(encoding="utf-8"))
    ev.run(replaced, genes, comparator_id="C", run_dir=LOCAL / "runs" / "leak_perm", folds=[test_group])
    man_b = json.loads((LOCAL / "runs" / "leak_perm" / "manifest.json").read_text(encoding="utf-8"))
    fa = [f for f in man_a["folds"] if f["test_study"] == test_group][0]
    fb = [f for f in man_b["folds"] if f["test_study"] == test_group][0]
    keys = ["panel_index", "panel_sha256", "choices", "tuning_scores", "weights_sha256", "predictions"]
    checks["test_rna_replaced_identical_panel_penalties_weights_predictions"] = all(fa[k] == fb[k] for k in keys)
    checks["training_rna_read_only_training_slides"] = set(fa["training_rna_read"]) <= set(fa["train_ids"])
    checks["test_slides_never_read"] = not (set(fa["training_rna_read"]) & set(fa["test_ids"]))
    # Refusals
    s0 = slides[0]
    checks["barcode_mismatch_refused"] = _refused(lambda: ev.validate(
        [_with(s0, E_barcodes=s0.barcodes[::-1])] + slides[1:], genes))
    checks["duplicate_barcode_refused"] = _refused(lambda: ev.validate(
        [_with(s0, barcodes=np.r_[s0.barcodes[:-1], s0.barcodes[0]])] + slides[1:], genes))
    dup = [s if s.study_id != "study1" else _with(s, donor_id="syn_study0_donor0") for s in slides]
    checks["donor_overlap_across_studies_refused"] = _refused(
        lambda: ev.run(dup, genes, comparator_id="C", run_dir=LOCAL / "runs" / "leak_donor"))
    # Identical panel and row hashes across methods, read from scores
    rows, _ = ev.score_run(LOCAL / "runs" / "leak_orig", slides, genes)
    by_slide = {}
    for r in rows:
        by_slide.setdefault(r["slide_id"], set()).add((r["panel_sha256"], r["rows_sha256"]))
    checks["panel_and_row_hash_identical_across_methods"] = all(len(v) == 1 for v in by_slide.values())
    checks["panel_size_is_100"] = all(r["n_genes"] == 100 for r in rows)
    # Panel tie-break uses gene ID, independent of input order
    v_train = {"a": np.zeros((5, 3)), "b": np.zeros((5, 3))}
    g3 = np.array(["G3", "G1", "G2"])
    checks["panel_ties_broken_by_gene_id"] = list(g3[ev.select_panel(["a", "b"], v_train, g3, 3)]) == ["G1", "G2", "G3"]
    return checks, {"test_study": test_group, "leak_orig_scores": len(a)}


def _replace_y(s, y):
    from dataclasses import replace
    return replace(s, Y=y)


def _with(s, **kw):
    from dataclasses import replace
    return replace(s, **kw)


def _refused(fn):
    try:
        fn()
    except (ValueError, RuntimeError):
        return True
    return False


def primary_paired(store):
    """Paired TB-minus-C summary per seed for the signal scenario (c) and the null-embedding scenario (a)."""
    out = {}
    for scenario, kw in [("c_real_signal", CALIB[4][1]), ("a_noisy_function", CALIB[0][1])]:
        cfg = label(scenario, kw)
        out[cfg] = {str(seed): paired_summary(study_deltas(store[(cfg, seed)], "TB", base="C"), seed=48317)
                    for seed in SEEDS}
    return out


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def write_scores(rows):
    fields = ["organ", "study_id", "slide_id", "panel_sha256", "rows_sha256", "method",
              "pcc", "n_spots", "n_genes", "n_degenerate", "seed"]
    write_csv(RES / "scores.csv", [{k: r[k] for k in fields} for r in rows])


def main():
    t0 = time.time()
    RES.mkdir(parents=True, exist_ok=True)
    LOCAL.mkdir(parents=True, exist_ok=True)
    # primary scores file for the scenario with real signal, seed 1 (synthetic)
    slides, genes = simulate(1, "c_real_signal", sigma_c=0.3, sigma_e=0.5)
    rows, manifest = run_one(slides, genes, "primary_c_seed1")
    write_scores(rows)
    store = {}
    calib = calibration(store)
    ctrl_summary, smooth_vs_raw, roughness = controls()
    leak, leak_meta = leakage_checks()
    paired = primary_paired(store)
    payload = {
        "label": "SYNTHETIC FIXTURES ONLY. Not evidence about pathology encoders.",
        "calibration_summary": calib,
        "controls_summary": ctrl_summary,
        "C_smooth_minus_C_raw_per_seed_equal_study": [round(x, 5) for x in smooth_vs_raw],
        "neighbour_roughness": roughness,
        "leakage_checks": leak,
        "leakage_meta": leak_meta,
        "paired_TB_minus_C": paired,
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "seeds": list(SEEDS),
        "seconds": round(time.time() - t0, 1),
        "methods_file_sha256": ev.sha256_file(Path(ev.__file__)),
    }
    (RES / "fixture_results.json").write_text(json.dumps(payload, indent=1, default=float) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ["leakage_checks", "seconds"]}, indent=1, default=float))


if __name__ == "__main__":
    main()
