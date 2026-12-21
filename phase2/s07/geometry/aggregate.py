"""s07 Workstream F aggregation: cohort tables, uncertainty, breakpoints, figures (protocol sec. 8-9).

    python -B -m phase2.s07.geometry.aggregate

Reads local/phase2/s07/geometry/samples/*.{npz,json}; writes coded aggregate tables and figures
to phase2/s07/geometry/results/. Donor keys are used only for the cluster bootstrap and spread
statistics and are never written.
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from phase2.s07.geometry import sens

ROOT = Path(__file__).resolve().parents[3]
SAMPLES = ROOT / "local/phase2/s07/geometry/samples"
RES = ROOT / "phase2/s07/geometry/results"
COHORTS = ("primary", "TMA5", "other")
OVERLAP = ("iou_area", "ret", "jac", "jac_nucpool", "nuc_ret", "nuc_jac", "maskcov", "maskcov_lat")
MFAM = ("axis", "diagonal", "rotation", "scale", "smooth", "correlated", "s06shape")
BOOT = 2000
COLORS = {"primary": "#257de0", "TMA5": "#f47230", "other": "#00b894"}


def q(x, p):
    x = x[np.isfinite(x)]
    return float(np.quantile(x, p)) if len(x) else float("nan")


def summ(x, prefix):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return {f"{prefix}_{k}": float("nan") for k in ("mean", "median", "p10", "p5", "worst", "n")}
    return {f"{prefix}_mean": float(x.mean()), f"{prefix}_median": float(np.median(x)),
            f"{prefix}_p10": q(x, 0.10), f"{prefix}_p5": q(x, 0.05), f"{prefix}_worst": float(x.min()),
            f"{prefix}_n": int(len(x))}


def summ_loss(x, prefix):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return {f"{prefix}_{k}": float("nan") for k in ("mean", "median", "p90", "p95", "worst")}
    return {f"{prefix}_mean": float(x.mean()), f"{prefix}_median": float(np.median(x)),
            f"{prefix}_p90": q(x, 0.90), f"{prefix}_p95": q(x, 0.95), f"{prefix}_worst": float(x.max())}


def load():
    out = []
    for js in sorted(SAMPLES.glob("*.json")):
        r = json.loads(js.read_text(encoding="utf-8"))
        z = np.load(js.with_suffix(".npz"))
        r["arr"] = {k: z[k] for k in z.files}
        # A5: image-side metrics invalid where the p99 inverse residual exceeds INV_VALID_UM
        M = r["arr"]["M"].astype(np.float64)
        bad = r["arr"]["inv_resid"][:, 0] > sens.INV_VALID_UM
        img_cols = [r["metrics"].index(n) for n in ("maskcov", "pert_frac", "maskcov_lat", "pert_frac_lat",
                                                     "pert_frac_latc")]
        for c in img_cols:
            M[bad, :, c] = np.nan
        r["arr"]["M"] = M
        r["img_invalid"] = bad
        out.append(r)
    return out


def strata(samples):
    """Per-sample per-tile stratum labels; density cut-points fixed per cohort (unperturbed)."""
    cuts = {}
    for c in COHORTS:
        n = np.concatenate([s["arr"]["nuclei"] for s in samples if s["group"] == c] or [np.zeros(0)])
        cuts[c] = (q(n, 1 / 3), q(n, 2 / 3)) if len(n) else (np.nan, np.nan)
    for s in samples:
        a = s["arr"]
        lo, hi = cuts[s["group"]]
        dens = np.where(a["nuclei"] <= lo, "density_low", np.where(a["nuclei"] <= hi, "density_mid", "density_high"))
        f = a["frac0"]
        tis = np.where(f < 0.75, "tissue_050_075", np.where(f < 0.95, "tissue_075_095", "tissue_095_100"))
        s["strata"] = {"all": np.ones(len(f), bool), "edge": a["edge"].astype(bool),
                       "interior": ~a["edge"].astype(bool)}
        for lab in ("density_low", "density_mid", "density_high"):
            s["strata"][lab] = dens == lab
        for lab in ("tissue_050_075", "tissue_075_095", "tissue_095_100"):
            s["strata"][lab] = tis == lab
    return cuts


def cell_key(p):
    if p["m"] is not None:
        return (p["family"], float(p["m"]))
    return (p["family"], str(p["variant"]))


def per_sample_rows(samples):
    rows = []
    for s in samples:
        M, mi = s["arr"]["M"], {n: i for i, n in enumerate(s["metrics"])}
        for p in s["perturbations"]:
            k = p["id"]
            r = dict(code=s["code"], group=s["group"], slide=s["slide"], family=p["family"],
                     m=p["m"], variant=p["variant"], achieved_median_u=float(s["arr"]["achieved"][k]))
            for name in ("iou_area", "jac", "nuc_jac", "maskcov_lat"):
                r.update({k2: round(v, 5) if isinstance(v, float) else v
                          for k2, v in summ(M[k, :, mi[name]], name).items() if not k2.endswith("_n")})
            r.update({k2: round(v, 5) for k2, v in summ_loss(1 - M[k, :, mi["ret"]], "loss").items()})
            r.update({k2: round(v, 5) for k2, v in summ_loss(M[k, :, mi["new"]], "newcomers").items()})
            r["image_side_valid"] = not bool(s["img_invalid"][k])
            r["flip_out"] = int(np.sum(M[k, :, mi["pert_frac_latc"]] < sens.MIN_TISSUE)) if r["image_side_valid"] else None
            r["flip_in"] = int(s["arr"]["flips"][k, 1]) if r["image_side_valid"] else None
            r["inv_resid_p99_um"] = round(float(s["arr"]["inv_resid"][k, 0]), 4)
            r["n_kept"] = s["n_kept"]
            rows.append(r)
    return rows


def boot_ci(per_sample, donors, rng):
    """Donor-cluster bootstrap of pooled-tile mean: per_sample = list of (sum, count)."""
    by = defaultdict(lambda: [0.0, 0.0])
    for (sm, n), d in zip(per_sample, donors):
        by[d][0] += sm; by[d][1] += n
    keys = list(by)
    S = np.array([by[k][0] for k in keys]); N = np.array([by[k][1] for k in keys])
    if len(keys) < 2:
        return float("nan"), float("nan")
    idx = rng.integers(0, len(keys), size=(BOOT, len(keys)))
    est = S[idx].sum(1) / np.maximum(N[idx].sum(1), 1)
    return float(np.quantile(est, 0.025)), float(np.quantile(est, 0.975))


def cohort_rows(samples):
    rng = np.random.default_rng(sens.SEED)
    rows = []
    for c in COHORTS:
        ss = [s for s in samples if s["group"] == c]
        if not ss:
            continue
        cells = defaultdict(list)
        for s in ss:
            for p in s["perturbations"]:
                cells[cell_key(p)].append((s, p))
        for key, members in cells.items():
            fam = key[0]
            variants = sorted({str(p["variant"]) for _, p in members})
            for st in ("all", "edge", "interior", "density_low", "density_mid", "density_high",
                       "tissue_050_075", "tissue_075_095", "tissue_095_100"):
                r = dict(cohort=c, family=fam, m=key[1] if isinstance(key[1], float) else None,
                         variant=None if isinstance(key[1], float) else key[1], stratum=st,
                         n_samples=len({s["code"] for s, _ in members}), n_variants=len(variants))
                pooled = defaultdict(list)
                samp_med = defaultdict(lambda: defaultdict(list))
                by_var = defaultdict(lambda: defaultdict(list))
                persum = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0]))
                for s, p in members:
                    M, mi = s["arr"]["M"], {n: i for i, n in enumerate(s["metrics"])}
                    msk = s["strata"][st]
                    if not msk.any():
                        continue
                    for name in OVERLAP + ("new",):
                        v = M[p["id"], msk, mi[name]].astype(float)
                        if name == "ret":
                            pooled["loss"].append(1 - v)
                        pooled[name].append(v)
                        samp_med[name][s["code"]].append(np.nanmedian(v) if np.isfinite(v).any() else np.nan)
                        by_var[name][str(p["variant"])].append(v)
                        f = np.isfinite(v)
                        persum[name][s["code"]][0] += float(v[f].sum()); persum[name][s["code"]][1] += int(f.sum())
                    pf = M[p["id"], msk, mi["pert_frac_latc"]]
                    pooled["flip_out"].append(np.where(np.isfinite(pf), (pf < sens.MIN_TISSUE).astype(float), np.nan))
                    pooled["img_invalid"].append(np.array([float(s["img_invalid"][p["id"]])]))
                    if st == "all":
                        pooled["flip_in"].append(np.array([np.nan if s["img_invalid"][p["id"]] else
                                                           float(s["arr"]["flips"][p["id"], 1])]))
                        pooled["n_nonkept"].append(np.array([float(s["arr"]["n_nonkept"])]))
                if not pooled:
                    continue
                for name in ("iou_area", "jac", "jac_nucpool", "nuc_jac", "maskcov_lat", "maskcov"):
                    x = np.concatenate(pooled[name])
                    r.update({f"{name}_{k.split('_')[-1]}": v for k, v in summ(x, name).items()})
                    meds = [np.nanmean(v) for v in samp_med[name].values()]
                    r[f"{name}_median_of_sample_medians"] = float(np.nanmedian(meds)) if np.isfinite(meds).any() else np.nan
                    # worst variant: lowest pooled mean
                    vm = {k: np.nanmean(np.concatenate(v)) for k, v in by_var[name].items()}
                    if vm and np.isfinite(list(vm.values())).any():
                        wk = min(vm, key=lambda k: np.inf if not np.isfinite(vm[k]) else vm[k])
                        r[f"{name}_worst_variant_mean"] = float(vm[wk])
                r.update(summ_loss(np.concatenate(pooled["loss"]), "loss"))
                r.update(summ_loss(np.concatenate(pooled["new"]), "newcomers"))
                fo = np.concatenate(pooled["flip_out"])
                r["flip_out_rate"] = float(np.nanmean(fo)) if np.isfinite(fo).any() else np.nan
                r["image_side_invalid_fraction"] = float(np.mean(np.concatenate(pooled["img_invalid"])))
                if st == "all":
                    fi = np.concatenate(pooled["flip_in"])
                    r["flip_in_per_sample_mean"] = float(np.nanmean(fi)) if np.isfinite(fi).any() else np.nan
                if st == "all":
                    codes = list(persum["jac"].keys())
                    donors = [next(s["donor_key"] for s, _ in members if s["code"] == cd) for cd in codes]
                    slides = [next(s["slide"] for s, _ in members if s["code"] == cd) for cd in codes]
                    for name, lab in (("jac", "jac_mean"), ("ret", "ret_mean")):
                        lo, hi = boot_ci([tuple(persum[name][cd]) for cd in codes], donors, rng)
                        r[f"{lab}_ci95_lo"], r[f"{lab}_ci95_hi"] = lo, hi
                    med = {cd: float(np.nanmean(samp_med["jac"][cd])) for cd in codes}
                    dmed = defaultdict(list); smed = defaultdict(list)
                    for cd, d, sl in zip(codes, donors, slides):
                        dmed[d].append(med[cd]); smed[sl].append(med[cd])
                    dv = np.array([np.mean(v) for v in dmed.values()]); sv = np.array([np.mean(v) for v in smed.values()])
                    r.update(n_donors=len(dv), donor_sd_jac_median=float(np.nanstd(dv, ddof=1)) if len(dv) > 1 else np.nan,
                             donor_range_jac_median=float(np.nanmax(dv) - np.nanmin(dv)),
                             n_slides=len(sv), slide_sd_jac_median=float(np.nanstd(sv, ddof=1)) if len(sv) > 1 else np.nan,
                             slide_range_jac_median=float(np.nanmax(sv) - np.nanmin(sv)),
                             sample_min_jac_median=float(np.nanmin(list(med.values()))),
                             sample_max_jac_median=float(np.nanmax(list(med.values()))))
                    if fam in ("smooth", "correlated"):
                        sm = [np.nanmean(np.concatenate(v)) for v in by_var["jac"].values()]
                        r["seed_sd_jac_mean"] = float(np.std(sm, ddof=1)) if len(sm) > 1 else np.nan
                if fam in ("axis", "diagonal") and r["m"] is not None:
                    mm = r["m"]
                    r["ideal_analytic_iou"] = sens.analytic_iou(mm, 0) if fam == "axis" else \
                        sens.analytic_iou(mm / np.sqrt(2), mm / np.sqrt(2))
                r["jac_minus_area_iou_mean"] = r.get("jac_mean", np.nan) - r.get("iou_area_mean", np.nan)
                rows.append(r)
    return rows


def breakpoints(rows):
    out = []
    for c in COHORTS:
        for fam in MFAM:
            rr = sorted([r for r in rows if r["cohort"] == c and r["family"] == fam and r["stratum"] == "all"
                         and r["m"] is not None], key=lambda r: r["m"])
            if not rr:
                continue
            ms = np.array([r["m"] for r in rr])
            for metric, thr in (("jac_median_of_sample_medians", 0.9), ("jac_median_of_sample_medians", 0.8),
                                ("jac_median_of_sample_medians", 0.5), ("jac_p5", 0.8),
                                ("iou_area_median_of_sample_medians", 0.9), ("maskcov_lat_median_of_sample_medians", 0.9)):
                y = np.array([r.get(metric, np.nan) for r in rr])
                m_cross = None
                for i in range(1, len(ms)):
                    if y[i - 1] >= thr > y[i]:
                        m_cross = float(ms[i - 1] + (y[i - 1] - thr) * (ms[i] - ms[i - 1]) / (y[i - 1] - y[i]))
                        break
                if m_cross is None and np.isfinite(y).any() and np.nanmin(y) >= thr:
                    m_cross = ">50"
                if m_cross is None and np.isfinite(y[0]) and y[0] < thr:
                    m_cross = "<=0"
                out.append(dict(cohort=c, family=fam, metric=metric, threshold=thr, m_cross_um=m_cross))
    return out


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})


def figures(rows, samples):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#666666", "axes.labelcolor": "#191919", "xtick.color": "#666666",
                         "ytick.color": "#666666", "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
    mgrid = np.linspace(0, 50, 201)
    ideal = [sens.analytic_iou(m, 0) for m in mgrid]
    for metric, ylab, fname in (("jac", "pooled-coordinate Jaccard", "fig1_jaccard_vs_magnitude.png"),
                                ("maskcov_lat", "tissue-mask coverage", "fig2_maskcov_vs_magnitude.png"),
                                ("nuc_jac", "nucleus Jaccard", "fig3_nucleus_jaccard_vs_magnitude.png")):
        fig, axs = plt.subplots(2, 4, figsize=(13, 6.2), sharex=True, sharey=True)
        for ax, fam in zip(axs.ravel(), MFAM + ("ideal",)):
            if fam == "ideal":
                ax.axis("off")
                continue
            ax.plot(mgrid, ideal, ls="--", color="#9c9c9c", lw=1.2, label="ideal (axis translation, analytic)")
            for c in ("primary", "TMA5"):
                rr = sorted([r for r in rows if r["cohort"] == c and r["family"] == fam and r["stratum"] == "all"
                             and r["m"] is not None], key=lambda r: r["m"])
                if not rr:
                    continue
                m = [r["m"] for r in rr]
                y = [r.get(f"{metric}_median_of_sample_medians", np.nan) for r in rr]
                lo = [r.get(f"{metric}_p10", np.nan) for r in rr]
                hi = [r.get(f"{metric}_median", np.nan) for r in rr]
                ax.fill_between(m, lo, [max(a, b) for a, b in zip(hi, y)], color=COLORS[c], alpha=0.12, lw=0)
                ax.plot(m, y, color=COLORS[c], lw=2, marker="o", ms=3.5, label=f"{c} (median of sample medians)")
            ax.set_title(fam, fontsize=10, color="#191919")
            ax.set_ylim(-0.02, 1.02)
            ax.set_xlim(0, 51)
        for ax in axs[-1]:
            ax.set_xlabel("perturbation magnitude m (µm, median |u| at kept tiles)")
        for ax in axs[:, 0]:
            ax.set_ylabel(ylab)
        h, l = axs[0, 0].get_legend_handles_labels()
        fig.legend(h, l + [], loc="lower right", bbox_to_anchor=(0.97, 0.12), frameon=False)
        fig.text(0.74, 0.08, "band: pooled-tile p10 to median", color="#666666", fontsize=8)
        fig.suptitle(f"s07 geometric sensitivity — {ylab} (54.4 µm production tiles)", fontsize=11, x=0.01, ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.96))
        fig.savefig(RES / fname, dpi=150)
        plt.close(fig)
    # loss tail
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, c in zip(axs, ("primary", "TMA5")):
        for i, (fam, col) in enumerate(zip(("axis", "smooth", "correlated", "s06shape"),
                                           ("#257de0", "#f47230", "#00b894", "#f2a600"))):
            rr = sorted([r for r in rows if r["cohort"] == c and r["family"] == fam and r["stratum"] == "all"
                         and r["m"] is not None], key=lambda r: r["m"])
            if rr:
                ax.plot([r["m"] for r in rr], [r["loss_p95"] for r in rr], color=col, lw=2, marker="o", ms=3.5,
                        label=fam)
        ax.set_title(f"{c}: pooled-tile p95 coordinate loss", fontsize=10)
        ax.set_xlabel("m (µm)")
        ax.set_xlim(0, 51)
    axs[0].set_ylabel("loss = 1 − retention (p95 over tiles)")
    axs[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(RES / "fig4_loss_p95.png", dpi=150)
    plt.close(fig)
    # strata at axis family
    fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, c in zip(axs, ("primary", "TMA5")):
        for st, col in (("edge", "#257de0"), ("interior", "#f47230"), ("density_low", "#00b894"),
                        ("density_high", "#f2a600")):
            rr = sorted([r for r in rows if r["cohort"] == c and r["family"] == "axis" and r["stratum"] == st
                         and r["m"] is not None], key=lambda r: r["m"])
            if rr:
                ax.plot([r["m"] for r in rr], [r["jac_mean"] for r in rr], color=col, lw=2, marker="o", ms=3.5, label=st)
        ax.plot(mgrid, ideal, ls="--", color="#9c9c9c", lw=1.2, label="ideal")
        ax.set_title(f"{c}: axis translation, mean Jaccard by stratum", fontsize=10)
        ax.set_xlabel("m (µm)"); ax.set_xlim(0, 51)
    axs[0].set_ylabel("pooled-coordinate Jaccard (mean)")
    axs[0].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(RES / "fig5_strata_axis.png", dpi=150)
    plt.close(fig)


def main():
    RES.mkdir(parents=True, exist_ok=True)
    samples = load()
    cuts = strata(samples)
    ps = per_sample_rows(samples)
    write_csv(RES / "per_sample_all_tiles.csv", ps)
    cr = cohort_rows(samples)
    write_csv(RES / "cohort_summary.csv", cr)
    bp = breakpoints(cr)
    write_csv(RES / "breakpoints.csv", bp)
    checks = []
    for s in samples:
        r = dict(code=s["code"], group=s["group"], slide=s["slide"], n_kept=s["n_kept"],
                 wall_s=s["wall_s"], peak_mem_gb=s["peak_mem_gb"], all_pass=s["checks_all_pass"])
        for k, v in s["checks"].items():
            r[k] = v.get("passed")
        r.update({f"q_{k}": v for k, v in s.get("quadrature", {}).items()})
        r.update({f"s06_{k}": v for k, v in s.get("s06_field", {}).items()})
        checks.append(r)
    write_csv(RES / "checks.csv", checks)
    (RES / "density_cutpoints.json").write_text(json.dumps(cuts, indent=1), encoding="utf-8")
    figures(cr, samples)
    print(f"samples={len(samples)} per_sample_rows={len(ps)} cohort_rows={len(cr)}")


if __name__ == "__main__":
    main()
