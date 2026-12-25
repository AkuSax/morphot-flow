"""VM stage 4: targets, A0-A4 maps, decompositions, shuffles, sensitivities and single-checkpoint trust maps of one section.
All scoring math is score_p2's; this file only builds arrays, picks rows and summarises.

python score.py [WORKER NWORKERS]"""
import gzip
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import common as C

sys.path.insert(0, str(C.P2))
import score_p2 as S  # noqa: E402

W = Path("/ssd/work")
GAP = 200.0
LAMBDAS = (1.0, 10.0, 1e2, 1e3, 1e4, 1e5)
STATS = ("r", "shared", "residual", "partial")


def log(*a):
    print(time.strftime("%H:%M:%S"), "score", *a, flush=True)


def nm(x):
    x = np.asarray(x, float)
    return float(x[np.isfinite(x)].mean()) if np.isfinite(x).any() else None


# ------------------------------------------------------------------ A4 ridge
def ridge_solver(X, Y, device):
    import torch
    X = torch.as_tensor(X, dtype=torch.float64, device=device)
    Y = torch.as_tensor(Y, dtype=torch.float64, device=device)
    mx, sx, my = X.mean(0), X.std(0, unbiased=False).clamp_min(1e-8), Y.mean(0)
    Z = (X - mx) / sx
    e, V = torch.linalg.eigh(Z.T @ Z)
    b = V.T @ (Z.T @ (Y - my))

    def predict(Xn, lam):
        Zn = (torch.as_tensor(Xn, dtype=torch.float64, device=device) - mx) / sx
        return ((Zn @ V) @ (b / (e.clamp_min(0) + lam)[:, None]) + my).cpu().numpy()
    return predict


def ridge_direction(F, Y, train, test, other, device):
    """Penalty by 5 spatially blocked folds (strips of the other axis, 200 um gap) inside the training half, then refit."""
    idx = np.flatnonzero(train)
    edges = np.quantile(other[idx], np.linspace(0, 1, 6))
    scores = []
    for k in range(5):
        lo, hi = edges[k], edges[k + 1]
        val = idx[(other[idx] >= lo) & ((other[idx] < hi) if k < 4 else (other[idx] <= hi))]
        fit = idx[(other[idx] < lo - GAP) | (other[idx] > hi + GAP)]
        if len(val) < 10 or len(fit) < 50:
            continue
        pred = ridge_solver(F[fit], Y[fit], device)
        scores.append([np.nanmean(S.pearson(pred(F[val], l), Y[val])) for l in LAMBDAS])
    assert scores, "no usable ridge fold"
    sc = np.nanmean(np.array(scores), 0)
    lam = LAMBDAS[int(np.nanargmax(sc))]
    return ridge_solver(F[idx], Y[idx], device)(F[test], lam), lam, sc.tolist(), len(scores)


# ------------------------------------------------------------------ scoring of one row set
def score_rows(Y, preds, rows, D, tf, T, Cc, strata, full):
    """One row set -> {covariate: {arm: per-gene dict (length G, NaN off mask)}}, mask, report, shuffle dict.
    full=False: only the projector on H&E density (used for the Unknown-label arm)."""
    G = Y.shape[1]
    res = S.score_section(Y, preds, S.covariate_variants(D, tf), rows, strata)
    mask = res["mask"]
    out, shuf, gaps = {}, {}, []
    blank = lambda d: {k: np.where(mask, d[k], np.nan) for k in STATS}
    for arm, cv in res["arms"].items():
        for cname in ("density", "tissue_fraction", "joint"):
            out.setdefault(cname, {})[arm] = blank(cv[cname])
            gaps.append(cv[cname]["identity_gap"])
        for kind in ("unrestricted", "matched"):
            q = cv.get("shuffle_" + kind)
            if q is not None:
                shuf.setdefault(arm, {})[kind] = {k: np.asarray(v, float) for k, v in q.items()}
    if "A1" in res["arms"]:
        a1 = res["arms"]["A1"]["density"]["residual"]
        assert not np.isfinite(a1).any() or np.nanmax(np.abs(a1)) < S.SANITY_TOL, "A1 residual with covariate (a)"
    zero = {a: nm(S.zero_score(res["arms"][a]["density"]["r"], ~S.is_const(Y[rows]))) for a in res["arms"]}
    if full:
        arms = [a for a in preds if a != "A0"]
        r = rows
        bins = S.score_section(Y, preds, {"density": D}, r, None, smoother="bins")
        for arm in arms:
            out.setdefault("density_bins20", {})[arm] = blank(bins["arms"][arm]["density"])
        Dr, Yr = D[r], Y[r]
        Qlin = np.linalg.qr(np.column_stack([np.ones(len(Dr)), Dr]))[0]
        for arm in arms:
            out.setdefault("density_linear", {})[arm] = blank(S.decompose(preds[arm][r], Yr, Qlin))
        # covariate (b): one projector per gene (identical to score_p2.decompose_retrospective, arms stacked)
        PS = np.stack([preds[a][r] for a in arms], 2)
        acc = {a: {k: np.full(G, np.nan) for k in STATS} for a in arms}
        Tr, Cr = T[r], Cc[r]
        for g in np.flatnonzero(mask):
            Q = S.projector_basis(np.log1p(np.maximum(Tr - Cr[:, g], 0)))
            d = S.decompose(PS[:, g, :], np.repeat(Yr[:, g:g + 1], len(arms), 1), Q)
            for i, a in enumerate(arms):
                for k in STATS:
                    acc[a][k][g] = d[k][i]
        for a in arms:
            out.setdefault("total_rna", {})[a] = acc[a]
            fin = np.isfinite(acc[a]["r"])
            if fin.any():
                gaps.append(float(np.max(np.abs(acc[a]["r"][fin] - acc[a]["shared"][fin] - acc[a]["residual"][fin]))))
        if "A2" in arms and np.isfinite(acc["A2"]["residual"]).any():
            assert np.nanmax(np.abs(acc["A2"]["residual"])) < S.SANITY_TOL, "A2 residual with covariate (b)"
    assert max(gaps, default=0.0) < S.SANITY_TOL, f"identity gap {max(gaps)}"
    return dict(cov=out, mask=mask, report=res["mask_report"], shuffle=shuf, zero=zero, n=int(rows.sum()),
                gap=max(gaps, default=0.0), n_outcome=int((~S.is_const(Y[rows])).sum()))


def summarise(q):
    """Section means of one scored row set."""
    out = {"n_rows": q["n"], "n_genes": int(q["mask"].sum()), "n_outcome_defined": q["n_outcome"], "identity_gap": q["gap"],
           "constant_prediction_failures": q["report"]["constant_prediction_failures"],
           "veto_removed_for": q["report"]["veto_removed_for"], "cov": {}, "shuffle": {}, "zero_score_m_total": q["zero"]}
    for cname, arms in q["cov"].items():
        out["cov"][cname] = {a: {"m_total": nm(v["r"]), "m_shared": nm(v["shared"]), "m_residual": nm(v["residual"]),
                                 "m_partial": nm(v["partial"])} for a, v in arms.items()}
    for a, kinds in q["shuffle"].items():
        out["shuffle"][a] = {k: {"r_shuffle": nm(v["expected_r"]), "delta_total": nm(v["delta_total"]),
                                 "delta_residual": nm(v["delta_residual"]),
                                 "n_genes": int(np.isfinite(v["expected_r"]).sum())} for k, v in kinds.items()}
    return out


def average(parts):
    """Mean of numeric leaves over the two halves (None if either is missing)."""
    if isinstance(parts[0], dict):
        return {k: average([p[k] for p in parts if k in p]) for k in parts[0]}
    if isinstance(parts[0], (int, float)):
        return float(np.mean(parts)) if all(p is not None for p in parts) else None
    return parts[0]


def crossfit(Y, preds, D, rows, A, B, mask):
    """Projector fitted on the other spatial half (200 um gap).  The identity is approximate; its gap is reported."""
    idx = np.flatnonzero(rows)
    basis = np.zeros((len(D), 1))
    Z = np.column_stack([np.ones(len(idx)), S.natural_spline_columns(D[idx])])
    basis = np.zeros((len(D), Z.shape[1]))
    basis[idx] = Z
    out = {}
    for a, P in preds.items():
        if a == "A0":
            continue
        halves = []
        for tr, te in ((A, B), (B, A)):
            tr, te = tr & rows, te & rows
            if tr.sum() < C.MIN_SET or te.sum() < C.MIN_SET:
                return None
            fit = lambda M: basis[te] @ np.linalg.lstsq(basis[tr], M[tr], rcond=None)[0]
            p, y = P[te], Y[te]
            ph, yh = fit(P), fit(Y)
            c = lambda v: v - v.mean(0)
            den = np.sqrt((c(p) ** 2).sum(0) * (c(y) ** 2).sum(0))
            den1 = np.where(den > 0, den, 1.0)
            r = (c(p) * c(y)).sum(0) / den1
            sh = (c(ph) * c(yh)).sum(0) / den1
            rs = (c(p - ph) * c(y - yh)).sum(0) / den1
            bad = S.is_const(p) | S.is_const(y) | ~mask
            halves.append({k: nm(np.where(bad, np.nan, v)) for k, v in (("m_total", r), ("m_shared", sh), ("m_residual", rs),
                                                                       ("m_identity_gap", r - sh - rs))})
        out[a] = average(halves)
    return out


# ------------------------------------------------------------------ one section
def variants(meta, u, nuc):
    base = dict(C=u["C"], T=u["T"], N=nuc["N"], od=nuc["od"], rows=np.ones(len(u["T"]), bool), refit=True)
    out = {"primary": base}
    if meta["kind"] == "hd":
        out["hds1"] = dict(base, rows=u["n_in"] == 144, refit=False)
        out["hds2"] = dict(C=u["C2"], T=u["T2"], N=nuc["N2"], od=nuc["od2"], rows=np.ones(len(u["T"]), bool), refit=True)
    return out


def score_section_dir(sid, device="cuda"):
    t0 = time.time()
    d = W / sid
    meta = json.loads((d / "meta.json").read_text())
    u = dict(np.load(d / "units.npz"))
    nuc = dict(np.load(d / "nuclei.npz"))
    mo = dict(np.load(d / "molf.npz"))
    F = np.load(d / "features.npy")
    genes = meta["genes"]
    G = len(genes)
    st = json.loads((C.P2 / "gene_strata.json").read_text())
    st = st.get("strata", st.get("genes", st))
    strata = np.array([str(st.get(g, "NA")) for g in genes], dtype=object)
    s0, s1 = mo["s0"].astype(np.float64), mo["s1"].astype(np.float64)
    ens, unk = 0.5 * (s0 + s1), 0.5 * (mo["u0"].astype(np.float64) + mo["u1"].astype(np.float64))
    xy = np.c_[u["px"], u["py"]] * meta["mpp"]
    axis = int(np.argmax(np.ptp(xy, 0)))
    c, other = xy[:, axis], xy[:, 1 - axis]
    med = float(np.median(c))
    A, B, gap = c < med - GAP, c > med + GAP, np.abs(c - med) > GAP
    out = {"sid": sid, "meta": {k: v for k, v in meta.items() if k not in ("genes",)}, "n_units": len(c),
           "split": {"axis": "x" if axis == 0 else "y", "median_um": med, "n_A": int(A.sum()), "n_B": int(B.sum()),
                     "n_gap_dropped": int((~gap).sum())},
           "variants": {}, "n_strata_NA": int((strata == "NA").sum()), "strata_used": sorted(set(strata.tolist()))}
    gene_npz, trust, primary_A4 = {}, {}, {}
    for vname, v in variants(meta, u, nuc).items():
        Cc, T = v["C"].astype(np.float64), v["T"].astype(np.float64)
        N, od = v["N"].astype(np.float64), v["od"].astype(np.float64)
        D = np.log1p(N)
        rows_v = v["rows"]
        if vname != "primary" and rows_v.sum() < C.MIN_SET:
            continue
        vo = {"n_units": int(rows_v.sum()), "nuclei_median": float(np.median(N)), "n_T_zero": int((T == 0).sum()),
              "od_mean": float(np.mean(od)), "targets": {}}
        sets = S.spot_sets(u["tf"], u["interior"], eligible=rows_v, split_gap_ok=gap)
        vo["retained"] = {k: {"n": int(m.sum()), "n_A": int((m & A).sum()), "n_B": int((m & B).sum())} for k, m in sets.items()}
        for target in ("raw", "cp10k"):
            keep = np.ones(len(T), bool) if target == "raw" else T > 0
            with np.errstate(all="ignore"):
                Y = np.log1p(Cc) if target == "raw" else np.log1p(1e4 * Cc / np.where(T > 0, T, 1)[:, None])
            preds = {"A0": np.full((len(T), G), 1.0), "A1": np.repeat(D[:, None], G, 1), "A1p": np.repeat(od[:, None], G, 1),
                     "A2": np.log1p(np.maximum(T[:, None] - Cc, 0)), "A3": ens, "A3_0": s0, "A3_1": s1}
            A4 = np.full((len(T), G), np.nan)
            rid = {}
            for name, tr, te in (("A_to_B", A, B), ("B_to_A", B, A)):
                tr, te = tr & keep, te & keep
                if v["refit"] and tr.sum() >= 100 and te.sum() >= C.MIN_SET:
                    A4[te], lam, cv, nf = ridge_direction(F, Y, tr, te, other, device)
                    rid[name] = {"lambda": lam, "cv_mean_r": cv, "folds": nf, "n_train": int(tr.sum()), "n_test": int(te.sum())}
                elif not v["refit"] and te.sum() >= C.MIN_SET:
                    A4[te] = primary_A4[target][te]
                    rid[name] = {"reused_primary": True, "n_test": int(te.sum())}
            if vname == "primary":
                primary_A4[target] = A4
            to = {"ridge": rid, "sets": {}}
            for sname, m in sets.items():
                m = m & keep
                if sname.endswith("_gap"):
                    halves = []
                    for half, tag in ((B, "B"), (A, "A")):
                        h = m & half
                        if h.sum() < C.MIN_SET or not np.isfinite(A4[h]).all():
                            continue
                        halves.append(score_rows(Y, dict(preds, A4=np.nan_to_num(A4)), h, D, u["tf"], T, Cc, strata, True))
                    if len(halves) != 2:
                        to["sets"][sname] = {"skipped": "a half has < %d units" % C.MIN_SET, "n_rows": int(m.sum())}
                        continue
                    summ = average([summarise(q) for q in halves])
                    summ["halves"] = [summarise(q) for q in halves]
                    to["sets"][sname] = summ
                    if vname == "primary" and sname == "E_full_gap":
                        for a in ("A1", "A3", "A4"):
                            for k in STATS:
                                gene_npz[f"{target}|{sname}|density|{a}|{k}"] = np.nanmean(
                                    np.stack([q["cov"]["density"][a][k] for q in halves]), 0).astype(np.float32)
                        cat = m & np.isfinite(A4).all(1)
                        q = score_rows(Y, dict(preds, A4=np.nan_to_num(A4)), cat, D, u["tf"], T, Cc, strata, False)
                        to["sets"]["E_full_gap_concatenated"] = summarise(q)
                    continue
                if m.sum() < C.MIN_SET:
                    to["sets"][sname] = {"skipped": "< %d units" % C.MIN_SET, "n_rows": int(m.sum())}
                    continue
                q = score_rows(Y, preds, m, D, u["tf"], T, Cc, strata, True)
                to["sets"][sname] = summarise(q)
                if sname != "E_full":
                    continue
                qu = score_rows(Y, {"A3unk": unk}, m, D, u["tf"], T, Cc, strata, False)
                to["sets"]["E_full_unknown_label"] = summarise(qu)
                if vname != "primary":
                    continue
                for cname in ("density", "total_rna"):
                    for a in ("A1", "A2", "A3", "A3_0", "A3_1"):
                        for k in STATS:
                            gene_npz[f"{target}|E_full|{cname}|{a}|{k}"] = q["cov"][cname][a][k].astype(np.float32)
                edges = np.quantile(D[m], [1 / 3, 2 / 3])
                tert = np.searchsorted(edges, D, side="right")
                to["density_tertiles"] = {}
                for t in range(3):
                    h = m & (tert == t)
                    to["density_tertiles"][str(t)] = {"n": int(h.sum()), "m_r": {a: nm(np.where(q["mask"], S.pearson(P[h], Y[h]), np.nan))
                                                      for a, P in preds.items() if a != "A0"} if h.sum() >= C.MIN_SET else None}
                to["crossfit_density"] = crossfit(Y, preds, D, m, A, B, q["mask"])
                # Monte-Carlo check of the exact shuffle expectation (200 derangements)
                Q = S.projector_basis(D[m])
                R, _ = S.cross_scores(ens[m][:, q["mask"]], Y[m][:, q["mask"]], Q)
                ok = np.ones(R.shape[0], bool)
                to["shuffle_mc"] = {}
                for kind, lab in (("unrestricted", None), ("matched", S.merge_small_groups(strata[q["mask"]], ok))):
                    ex = S.shuffle_expectation(R, ok, lab)
                    mc = S.shuffle_mc(R, ok, lab, 200, S.seed_for(sid, f"shuffle_mc_{target}_{kind}"))
                    to["shuffle_mc"][kind] = {"mean_exact": nm(ex), "mean_mc": nm(mc), "max_abs_diff_per_gene": float(np.nanmax(np.abs(ex - mc)))}
                if target == "raw":
                    trust = trust_maps(genes, Y[m], s0[m], s1[m], ens[m])
                    out["low_signal_excluded"] = bool(q["n_outcome"] < 0.5 * G)
            vo["targets"][target] = to
        out["variants"][vname] = vo
    out["gap_eligible"] = int(gap.sum())
    out["h4_excluded_E_gap_lt_300"] = bool(gap.sum() < 300)
    out["seconds"] = round(time.time() - t0, 1)
    np.savez_compressed(d / "genes.npz", genes=np.array(genes), **gene_npz)
    np.savez_compressed(d / "trust.npz", genes=np.array(genes), **trust)
    (d / "score.json").write_text(json.dumps(out))
    log(sid, len(c), "units", out["seconds"], "s")


def trust_maps(genes, Y, s0, s1, ens):
    """(section, gene) maps of the single checkpoints with the frozen HEST gate models (PROTOCOL 7)."""
    import joblib
    tables = json.load(gzip.open(C.P2 / "frozen_gates/hest_gate_tables.json.gz", "rt", encoding="utf-8"))
    out = {"outcome_ok": ~S.is_const(Y)}
    stats = lambda P: (P.mean(0), (np.expm1(np.maximum(P, 0.0)) >= 0.5).mean(0), P.std(0))
    for c, P in ((0, s0), (1, s1)):
        recs = [{"gene": str(r["gene"]).strip().upper(), "group": r["group"], "r": np.nan if r["r"] is None else float(r["r"])}
                for r in tables["splits"][f"split_{c}"]["records"]]
        mean, prev, sd = stats(P)
        F = {"hist_mean": S.history_for_target(recs, genes), "pred_mean": mean, "pred_prev": prev, "pred_sd": sd}
        for k, v in F.items():
            out[f"c{c}|{k}"] = v
        out[f"c{c}|r"] = S.pearson(P, Y)
        out[f"c{c}|gii_valid"] = np.array(bool(np.std(mean) > 0 and np.mean(mean) > 0.01))
        models = joblib.load(C.P2 / f"frozen_gates/gate_models_split{c}.joblib")["models"]
        for rung, m in models.items():
            out[f"c{c}|score|{rung}"] = m.score(F)
    mean, prev, sd = stats(ens)
    out.update({"ens|pred_mean": mean, "ens|pred_prev": prev, "ens|pred_sd": sd, "ens|r": S.pearson(ens, Y),
                "ens|disagree": 1 - S.pearson(s0, s1),
                "ens|hist_mean": 0.5 * (out["c0|hist_mean"] + out["c1|hist_mean"])})
    return out


def upload(sid):
    d = W / sid
    files = [str(d / f) for f in ("score.json", "genes.npz", "trust.npz", "units.npz", "nuclei.npz", "molf.npz", "features.npy", "meta.json")]
    subprocess.run(["gcloud", "storage", "cp", "-q", *files, f"{C.GCS}/sections/{sid}/"], check=True)
    # score.json last: it marks a finished section for a restarted machine
    subprocess.run(["gcloud", "storage", "cp", "-q", str(d / "score.json"), f"{C.GCS}/done/{sid}.json"], check=True)
    for f in ("patches.npy", "img05.npy"):
        (d / f).unlink(missing_ok=True)


if __name__ == "__main__":
    assert S.sanity_checks()
    worker, nw = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
    todo = [s["sid"] for s in C.sections()]
    for i, sid in enumerate(todo):
        if i % nw != worker:
            continue
        d = W / sid
        while not ((d / "NUC_DONE").exists() and (d / "GPU_DONE").exists()) and not (d / "FAILED").exists() and not (d / "SCORE_DONE").exists():
            time.sleep(10)
        if (d / "SCORE_DONE").exists() or (d / "FAILED").exists():
            continue
        try:
            score_section_dir(sid)
            upload(sid)
            (d / "SCORE_DONE").touch()
        except Exception as e:  # noqa
            import traceback
            traceback.print_exc()
            (d / "FAILED").write_text("score: " + repr(e))
    log("ALL", worker)
