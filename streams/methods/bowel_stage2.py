"""Methods stage 2: real Bowel development data (exploratory). Not evidence about pathology foundation models.

Run from the repository root:  .\\run.ps1 python -m streams.methods.bowel_stage2 [section ...]
Sections: prepare, primary, controls, meas, planted, program, timing (default: all but timing).
Writes compact evidence to results/methods/real/ and per-run predictions under local/methods/real/runs/.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

from core.eval import correlations, zscore
from streams.methods import bowel_data as bd
from streams.methods import controls as ct
from streams.methods import evaluator as ev
from streams.methods.stats import paired_summary, study_deltas

RES = bd.ROOT / "results" / "methods" / "real"
LOCAL = bd.LOCAL
SEED = ev.PRIMARY_SEED
ALL_METHODS = ("C", "E", "CAT", "TB", "RES")
VARIANTS = ("fractions", "all28", "combined")
CONTROL_NAMES = ("E_comp_shuffle", "E_full_shuffle", "E_torus_shift", "E_gaussian")
RANDOM_SEEDS = (1, 2, 3, 4, 5)


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def dump_json(name, obj):
    RES.mkdir(parents=True, exist_ok=True)
    (RES / name).write_text(json.dumps(obj, indent=1, default=float) + "\n", encoding="utf-8")


# ---------------------------------------------------------------- preparation
def prepare():
    t0 = time.time()
    data, genes_all = bd.load_all()
    V, log_by, mean_expr = {}, {}, np.zeros(genes_all.size)
    total_spots = 0
    for sid, d in data.items():
        L = bd.log_counts(d["counts"])
        V[sid] = bd.slide_variances(L)
        log_by[sid] = L
        mean_expr += np.asarray(L.sum(axis=0)).ravel()
        total_spots += L.shape[0]
    mean_expr /= total_spots
    study = {sid: d["study"] for sid, d in data.items()}
    U_ids, U_idx, per_set = bd.union_universe(study, V, genes_all)
    # Panel-equality test on the actual evaluator, restricted to the union universe
    equal = []
    for sets, P_full in per_set.items():
        train = [s for s in study if study[s] in sets]
        Yr = {s: log_by[s][:, U_idx].toarray() for s in train}
        P_sub = ev.select_panel(train, Yr, U_ids, bd.N_PANEL)
        equal.append(bool(np.array_equal(U_ids[P_sub], genes_all[P_full])))
    for sid in data:
        data[sid]["Y"] = log_by[sid][:, U_idx].toarray()
        data[sid]["Y_full_genes"] = None
    info = {
        "slides": len(data), "studies": len(set(study.values())), "spots_total": total_spots,
        "assay_genes": int(genes_all.size), "training_sets": len(per_set),
        "union_universe_genes": int(U_ids.size),
        "panels_equal_full_universe": int(sum(equal)), "panels_checked": len(equal),
        "universe_sha256": bd.gene_universe_hash(U_ids.tolist()),
        "seconds": round(time.time() - t0, 1),
    }
    return data, genes_all, U_ids, U_idx, study, mean_expr, info


def slides_for(data, variant="fractions", E_fn=None, C_fn=None):
    out = []
    for sid, d in data.items():
        C = d["C"][variant] if C_fn is None else C_fn(sid, d)
        E = d["E"] if E_fn is None else E_fn(sid, d)
        out.append(ev.Slide(slide_id=sid, study_id=d["study"], donor_id=d["donor"],
                            barcodes=d["spots"], C=C, E=E, Y=d["Y"], xy=d["xy"]))
    return out


def run_tag(tag, slides, U_ids, methods, comparator):
    run_dir = LOCAL / "runs" / tag
    if run_dir.exists():
        import shutil
        shutil.rmtree(run_dir)
    ev.run(slides, U_ids, comparator_id=comparator, run_dir=run_dir, organ="bowel_dev",
           methods=methods)
    rows, manifest = ev.score_run(run_dir, slides, U_ids)
    return rows, manifest


def summarize(rows, method, base="C", seed=SEED):
    deltas = study_deltas(rows, method, base=base)
    s = paired_summary(deltas, seed=seed, n_boot=10000)
    s["per_study_delta"] = {g: round(x, 5) for g, x in s["per_study_delta"].items()}
    return s


# ---------------------------------------------------------------- 1. primary
def primary(data, U_ids):
    results, all_rows = {}, {}
    for variant in VARIANTS:
        rows, manifest = run_tag(f"primary_{variant}", slides_for(data, variant), U_ids, ALL_METHODS, variant)
        all_rows[variant] = rows
        write_csv(RES / f"scores_{variant}.csv", [{k: r[k] for k in
                  ["organ", "study_id", "slide_id", "panel_sha256", "rows_sha256", "method", "pcc",
                   "n_spots", "n_genes", "n_degenerate", "seed"]} for r in rows])
        results[variant] = {m: summarize(rows, m) for m in ("E", "CAT", "TB", "RES")}
        results[variant]["C_mean_pcc"] = float(np.mean([r["pcc"] for r in rows if r["method"] == "C"]))
        results[variant]["E_mean_pcc"] = float(np.mean([r["pcc"] for r in rows if r["method"] == "E"]))
    dump_json("primary.json", results)
    table = []
    for variant, res in results.items():
        for m in ("E", "CAT", "TB", "RES"):
            s = res[m]
            table.append({"comparator": variant, "method_minus_C": m,
                          "mean_equal_study": round(s["mean_equal_study_weight"], 5),
                          "n_positive": s["n_positive"], "n_groups": s["n_groups"],
                          "loso_min": round(s["loso_mean_min"], 5), "loso_max": round(s["loso_mean_max"], 5),
                          "boot_lo": round(s["bootstrap_ci95_descriptive"][0], 5),
                          "boot_hi": round(s["bootstrap_ci95_descriptive"][1], 5),
                          "signflip_p_two": round(s["signflip_p_two_sided"], 5),
                          "signflip_min_p_two": round(s["signflip_min_p_two_sided"], 5)})
    write_csv(RES / "primary_summary.csv", table)
    return all_rows


# ---------------------------------------------------------------- 2. controls
def _tb_minus_c(data, U_ids, tag, E_fn, base="fractions"):
    rows, _ = run_tag(tag, slides_for(data, base, E_fn=E_fn), U_ids, ("C", "TB"), base)
    return study_deltas(rows, "TB", base="C")


def controls_E(data, name, seed):
    """Perturbed E for every slide at once (per-slide RNG streams differ inside apply_control)."""
    base = slides_for(data, "fractions")
    return {s.slide_id: s.E for s in ct.apply_control(base, name, seed)}


def controls(data, U_ids):
    out, summary = [], {}
    for name in CONTROL_NAMES:
        seeds = (1,) if name == "E_torus_shift" else RANDOM_SEEDS
        vals = []
        for seed in seeds:
            Eperturbed = controls_E(data, name, seed)
            E_fn = lambda sid, d, Eperturbed=Eperturbed: Eperturbed[sid]
            deltas = _tb_minus_c(data, U_ids, f"ctrl_{name}_s{seed}", E_fn)
            m = float(np.mean(list(deltas.values())))
            vals.append(m)
            out.append({"control": name, "seed": seed, "TB_minus_C_mean": round(m, 5),
                        "n_positive_studies": int(sum(v > 0 for v in deltas.values())),
                        "per_study": json.dumps({g: round(v, 5) for g, v in deltas.items()})})
        summary[name] = {"seeds": len(seeds), "mean_over_seeds": round(float(np.mean(vals)), 5),
                         "sd_over_seeds": round(float(np.std(vals, ddof=1)), 5) if len(vals) > 1 else None,
                         "note": ct.CONTROL_NOTES[name]}
    deltas_real = _tb_minus_c(data, U_ids, "ctrl_none", lambda sid, d: d["E"])
    summary["none"] = {"mean": round(float(np.mean(list(deltas_real.values()))), 5)}
    write_csv(RES / "controls.csv", out)
    dump_json("controls_summary.json", summary)
    torus = torus_isolation(data, U_ids)
    dump_json("torus_isolation.json", torus)
    return summary, torus


def torus_isolation(data, U_ids):
    """Why was the torus shift not null? Measure residual spatial structure at each shift lag.

    Residual RNA: panel log values minus an in-slide least-squares fit on the fraction block
    (diagnostic only). For shift fraction f, compare: (a) gain of TB from a shifted E, (b) gain
    from a shifted copy of the composition block (no image content), (c) correlation of the
    residual with itself at the shifted location, which is shared large-scale structure.
    """
    res = {}
    for f in (0.1, 0.25, 0.5):
        gains_E, gains_C = [], []
        resid_lag, shiftE_corr = [], []
        E_fn = lambda sid, d, f=f: ct.torus_shift(d["E"], d["xy"], frac=(f, f))
        C_fn = lambda sid, d, f=f: ct.torus_shift(d["C"]["fractions"], d["xy"], frac=(f, f))
        gains_E = _tb_minus_c(data, U_ids, f"iso_E_f{f}", E_fn)
        # shifted composition used as the image block; comparator C stays the real fractions
        gains_Cshift = _tb_minus_c(data, U_ids, f"iso_Cshift_f{f}", C_fn)
        # misplaced composition used as a second block: C is the shifted fraction, E is the real E
        for sid, d in data.items():
            Fz = zscore(d["C"]["fractions"])
            ok = ct.torus_shift(Fz, d["xy"], frac=(f, f))
            Zr = np.hstack([np.ones((Fz.shape[0], 1)), Fz])
            Yc = d["Y"] - d["Y"].mean(axis=0)
            beta = np.linalg.lstsq(Zr, Yc, rcond=None)[0]
            R = Yc - Zr @ beta
            Rs = ct.torus_shift(R, d["xy"], frac=(f, f))
            resid_lag.append(float(np.nanmean([np.corrcoef(R[:, j], Rs[:, j])[0, 1]
                                               for j in range(R.shape[1]) if R[:, j].std() > 0])))
            Ez = zscore(d["E"])
            Es = ct.torus_shift(Ez, d["xy"], frac=(f, f))
            shiftE_corr.append(float(np.nanmean([abs(np.corrcoef(Ez[:, j], Es[:, j])[0, 1])
                                                 for j in range(Ez.shape[1]) if Ez[:, j].std() > 0])))
        res[str(f)] = {
            "TB_minus_C_shifted_E": round(float(np.mean(list(gains_E.values()))), 5),
            "per_study_shifted_E": {g: round(v, 5) for g, v in gains_E.items()},
            "TB_minus_C_shifted_composition_as_E": round(float(np.mean(list(gains_Cshift.values()))), 5),
            "residual_RNA_lag_corr_mean": round(float(np.mean(resid_lag)), 4),
            "mean_abs_corr_E_with_its_shift": round(float(np.mean(shiftE_corr)), 4),
        }
    res["interpretation"] = ("If shifted composition also gains, a misplaced copy of composition carries "
                             "shared large-scale structure, so the shift does not sever spatial dependence.")
    return res


# ---------------------------------------------------------------- 3. measurement error
def measurement_error(data, U_ids):
    rows_out = []
    for sigma in (0.3, 0.6, 1.0):
        for seed in RANDOM_SEEDS:
            rng = np.random.default_rng([SEED, seed, int(sigma * 100)])

            def C_fn(sid, d, rng=rng, sigma=sigma):
                F = zscore(d["C"]["fractions"])
                return F + sigma * rng.standard_normal(F.shape)

            E_fn = lambda sid, d: d["C"]["fractions"]
            rows, _ = run_tag(f"meas_s{sigma}_seed{seed}", slides_for(data, "fractions", E_fn=E_fn, C_fn=C_fn),
                              U_ids, ("C", "TB"), f"meas_{sigma}")
            deltas = study_deltas(rows, "TB", base="C")
            d = np.array(list(deltas.values()))
            rows_out.append({"sigma": sigma, "reliability_1_over_1_plus_sigma2": round(1 / (1 + sigma ** 2), 4),
                             "seed": seed, "TB_minus_C_equal_study": round(float(d.mean()), 5),
                             "n_positive_studies": int((d > 0).sum()), "n_studies": d.size})
    summary = []
    for sigma in (0.3, 0.6, 1.0):
        v = np.array([r["TB_minus_C_equal_study"] for r in rows_out if r["sigma"] == sigma])
        summary.append({"sigma": sigma, "reliability": round(1 / (1 + sigma ** 2), 4),
                        "mean_over_5_seeds": round(float(v.mean()), 5),
                        "sd_over_5_seeds": round(float(v.std(ddof=1)), 5)})
    write_csv(RES / "measurement_error.csv", rows_out)
    dump_json("measurement_error_summary.json", summary)
    return summary


# ---------------------------------------------------------------- 4. planted positive control
def planted(data, U_ids, sigmas=(0.5, 1.0, 2.0, 4.0, 8.0), out_name="planted_positive_control.csv"):
    """PLANTED. Uses test RNA by design; never evidence about images.

    Factor = top PC of the RNA residual after a pooled linear fit on the fraction block, over all
    slides. E_plant = factor times a fixed loading plus Gaussian noise of scale sigma.
    """
    sids = list(data)
    Z = np.vstack([zscore(data[s]["C"]["fractions"]) for s in sids])
    Yc = np.vstack([data[s]["Y"] - data[s]["Y"].mean(axis=0) for s in sids])
    beta = np.linalg.lstsq(Z, Yc, rcond=None)[0]
    R = Yc - Z @ beta
    _, _, vt = np.linalg.svd(R - R.mean(axis=0), full_matrices=False)
    score = (R - R.mean(axis=0)) @ vt[0]
    out, pos = [], 0
    factor = {}
    for s in sids:
        n = data[s]["Y"].shape[0]
        factor[s] = zscore(score[pos:pos + n][:, None])[:, 0]
        pos += n
    rows_out = []
    for sigma in sigmas:
        for seed in (1, 2, 3):
            rng = np.random.default_rng([SEED, seed, int(sigma * 10)])
            loading = rng.standard_normal(bd.N_FEAT)
            loading /= np.linalg.norm(loading)

            def E_fn(sid, d, rng=rng, sigma=sigma, loading=loading):
                return np.outer(factor[sid], loading) * np.sqrt(bd.N_FEAT) + sigma * rng.standard_normal(
                    (d["Y"].shape[0], bd.N_FEAT))

            rows, _ = run_tag(f"planted_s{sigma}_seed{seed}", slides_for(data, "fractions", E_fn=E_fn),
                              U_ids, ("C", "TB"), "planted")
            deltas = study_deltas(rows, "TB", base="C")
            d = np.array(list(deltas.values()))
            rows_out.append({"sigma_noise": sigma, "seed": seed, "label": "PLANTED",
                             "TB_minus_C_equal_study": round(float(d.mean()), 5),
                             "n_positive_studies": int((d > 0).sum()), "n_studies": d.size,
                             "per_study": json.dumps({g: round(v, 5) for g, v in deltas.items()})})
    write_csv(RES / out_name, rows_out)
    return rows_out


# ---------------------------------------------------------------- 5. program scoring
def program_scores(data, genes_all, mean_expr):
    prog = json.loads((bd.ROOT / "results" / "biology" / "programs.json").read_text(encoding="utf-8-sig"))
    p = next(x for x in prog["programs"] if x["id"] == "BOW_DEV_WNT")
    symbols = list(p["directions"].keys())
    index = {g: i for i, g in enumerate(genes_all.tolist())}
    covered = [g for g in symbols if g in index]
    if len(covered) < max(20, 0.8 * len(symbols)):
        return {"status": "not_scored", "covered": len(covered)}
    cols = np.array([index[g] for g in covered])
    prog_genes = set(cols.tolist())
    # size and expression matched random sets, drawn from genes outside the program
    bins = np.quantile(mean_expr[mean_expr > 0], np.linspace(0, 1, 11))
    bin_of = np.clip(np.searchsorted(bins, mean_expr, side="right") - 1, 0, 9)
    target_bins = np.bincount(bin_of[cols], minlength=10)
    candidates_pool = np.array([j for j in range(genes_all.size) if j not in prog_genes and mean_expr[j] > 0])
    results = {"program": "BOW_DEV_WNT", "symbols": len(symbols), "covered": len(covered),
               "random_sets": []}
    feat_base = {}

    def score_target(sets, cols_set, tag):
        Y1 = {}
        for sid, d in data.items():
            L = d["Y"]  # union only; recompute from full log for the target genes
            Y1[sid] = None
        return Y1

    # build full-assay log values only for needed columns, per slide
    def target_for(idx):
        out = {}
        for sid in data:
            out[sid] = np.asarray(_log_cache[sid][:, idx].mean(axis=1)).reshape(-1, 1)
        return out

    global _log_cache
    _log_cache = {}
    for sid, d in data.items():
        _log_cache[sid] = bd.log_counts(d["counts"])

    def gains(Y1, base_variant="fractions"):
        feats_slides = slides_for(data, base_variant)
        valid, _, _, _ = ev.validate([ev.Slide(s.slide_id, s.study_id, s.barcodes, s.C, s.E, None, s.donor_id, s.xy)
                                      for s in feats_slides], bd.load_genes()[:ev.N_PANEL])
        feats = ev.make_features(valid)
        ctx = ev.Context(feats)
        studies = {s: feats[s].study for s in feats}
        donors = {s: feats[s].donor for s in feats if feats[s].donor}
        out = {"C": {}, "TB": {}}
        for _, train, test in ev.loso(studies, donors):
            Ytr = {s: Y1[s] for s in train}
            genes1 = np.array(["PROG"])
            for m in ("C", "TB"):
                cand, _ = ev.tune(m, ctx, train, Ytr, genes1, n_panel=1)
                mom = ev.moments(ctx, train, Ytr, np.array([0]))
                model = ev.fit(m, cand, mom)
                for s in test:
                    pcc, _ = ev.slide_pcc(Y1[s], ev.predict(model, feats[s]))
                    out[m][s] = pcc
        g = {}
        for m in ("C", "TB"):
            g[m] = out[m]
        return g

    prog_target = target_for(cols)
    res = gains(prog_target)
    rows = []
    for s in res["C"]:
        rows.append({"slide": s, "pcc_C": round(res["C"][s], 5), "pcc_C_plus_E": round(res["TB"][s], 5)})
    results["program"] = {"pcc_C_mean": round(float(np.mean(list(res["C"].values()))), 5),
                          "pcc_CE_mean": round(float(np.mean(list(res["TB"].values()))), 5)}
    rng = np.random.default_rng(SEED)
    for k in range(20):
        pick = []
        for b in range(10):
            need = int(target_bins[b])
            pool = candidates_pool[bin_of[candidates_pool] == b]
            if need:
                pick.extend(rng.choice(pool, size=need, replace=False).tolist())
        r_cols = np.array(pick, dtype=int)
        r = gains(target_for(r_cols))
        results["random_sets"].append({"draw": k,
                                       "pcc_C_mean": round(float(np.mean(list(r["C"].values()))), 5),
                                       "pcc_CE_mean": round(float(np.mean(list(r["TB"].values()))), 5)})
    rand_gain = [x["pcc_CE_mean"] - x["pcc_C_mean"] for x in results["random_sets"]]
    results["random_gain_range"] = [round(min(rand_gain), 5), round(max(rand_gain), 5)]
    results["random_gain_mean"] = round(float(np.mean(rand_gain)), 5)
    results["program_gain"] = round(results["program"]["pcc_CE_mean"] - results["program"]["pcc_C_mean"], 5)
    results["per_slide_program"] = rows
    dump_json("program.json", results)
    return results


# ---------------------------------------------------------------- 6. timing (d = 1536, 28,000 rows)
def timing_d1536(seed=1):
    import tracemalloc
    sizes = [3271, 2029, 1137, 1064, 643, 215, 4096, 3134, 2657, 8962, 387, 328]
    rng = np.random.default_rng(seed)
    slides = []
    studies = ["a", "a", "b", "b", "c", "c", "d", "e", "f", "g", "h", "h"]
    for k, n in enumerate(sizes):
        slides.append(ev.Slide(f"r{k}", studies[k], np.array([f"r{k}_{j}" for j in range(n)]),
                               rng.standard_normal((n, 10)), rng.standard_normal((n, 1536)),
                               rng.standard_normal((n, 100)), None, None))
    genes = np.array([f"G{j:05d}" for j in range(100)])
    timing = {"rows": int(sum(sizes)), "d": 1536, "C_width": 10, "panel": 100, "seed": seed}
    tracemalloc.start()
    t = time.time()
    valid, g, p, d = ev.validate(slides, genes)
    feats = ev.make_features(valid)
    ctx = ev.Context(feats)
    timing["validate_and_zscore_seconds"] = round(time.time() - t, 2)
    t = time.time()
    for st in sorted(set(s.study_id for s in slides)):
        ctx.gram(st)
    timing["gram_all_studies_seconds"] = round(time.time() - t, 2)
    train = [s.slide_id for s in slides if s.study_id != "h"]
    Y = {s.slide_id: s.Y for s in slides if s.slide_id in train}
    t = time.time()
    P = ev.select_panel(train, Y, g)
    mom = ev.moments(ctx, train, Y, P)
    timing["moments_one_outer_fold_seconds"] = round(time.time() - t, 2)
    for m in ("C", "E", "CAT", "TB", "RES"):
        cand = ev.candidates(m)[12]
        t = time.time()
        model = ev.fit(m, cand, mom)
        timing[f"fit_{m}_one_candidate_seconds"] = round(time.time() - t, 3)
        t = time.time()
        for s in slides:
            if s.study_id == "h":
                ev.predict(model, feats[s.slide_id])
        timing[f"predict_{m}_test_study_seconds"] = round(time.time() - t, 3)
    cur, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    timing["peak_traced_mb"] = round(peak / 2 ** 20, 1)
    per_fold_fits = 5 * 25 * 7  # methods x candidates x inner folds, per outer fold, RES inner loops included in timing
    timing["extrapolated_full_loso_hours_rough"] = round(
        (timing["fit_TB_one_candidate_seconds"] * per_fold_fits * 8 + timing["moments_one_outer_fold_seconds"] * 56)
        / 3600, 2)
    timing["note"] = "Random numbers; timing only, not evidence about encoders. Single-threaded BLAS."
    dump_json("timing_d1536.json", timing)
    return timing


def main(sections):
    RES.mkdir(parents=True, exist_ok=True)
    LOCAL.mkdir(parents=True, exist_ok=True)
    if not sections or "prepare" in sections or any(s in sections for s in ("primary", "controls", "meas", "planted", "planted_ext", "program")):
        data, genes_all, U_ids, U_idx, study, mean_expr, info = prepare()
        dump_json("universe_check.json", info)
        print("prepare", info, flush=True)
    else:
        return
    if not sections or "primary" in sections:
        primary(data, U_ids)
        print("primary done", flush=True)
    if not sections or "controls" in sections:
        print("controls", controls(data, U_ids)[0], flush=True)
    if not sections or "meas" in sections:
        print("meas", measurement_error(data, U_ids), flush=True)
    if "planted_ext" in sections:
        prepare_data = prepare()
        planted(prepare_data[0], prepare_data[2], sigmas=(10.0, 13.0, 16.0, 20.0, 26.0, 32.0),
                out_name="planted_extension.csv")
        return
    if not sections or "planted" in sections:
        planted(data, U_ids)
        print("planted done", flush=True)
    if not sections or "program" in sections:
        r = program_scores(data, genes_all, mean_expr)
        print("program", {k: v for k, v in r.items() if k in ("program", "program_gain", "random_gain_range")}, flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    if "timing" in args:
        print(timing_d1536())
    else:
        main(args)
