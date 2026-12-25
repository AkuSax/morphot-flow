"""Priority 2 analysis (Phase 2 v2 repaired): STPath vs MoLF + 4-Encoder Same-Section Ridge (L, B-V, B-HD, H).

Repairs applied per review-astra-phase2.md:
- P1: PCA-768 centered WITHOUT per-PC Z-scaling (sx = 1.0), PCA refit strictly INSIDE each
  inner spatial CV fold as well as outer training half, numerical rank cap (`evals > 1e-10 * max(evals)`),
  scale-appropriate penalty grid `(1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5, 1e6)`, and rank < 768 logging.
- P1: Exact gene-list identity assertion before positional sums constructing LODO `p_ref`.
- P1: Deterministic SHA-256 seeds (`M.stable_seed`) replacing salted Python `hash()`.
- P1: Floor-frequency & marginal-bias diagnostics (`frac_at_floor_1e3`, `mean_pred_log1p`,
  `mean_true_log1p`, `gene_mean_corr`).
- P1: Ratio-of-means wrong-gene retention `100 * mean(shuf_r) / mean(raw_r)` from full precision
  at the donor-equal level, suppressed when `mean(raw_r) <= 0.02`.
"""
import json
import multiprocessing as mp
import os
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from audit_config import P2_COHORT_PROVENANCE
import metrics as M

P2_CACHE = Path("/ssd/p2_cache/sections")
WORK_P2 = Path("/ssd/work/p2")
OUT_PATH = Path("/ssd/work/p2_results.json")

GAP = 200.0
LAMBDAS = (1.0, 10.0, 1e2, 1e3, 1e4, 1e5)
# Local ridge forms G = Z.T @ Z (not divided by n), so include 1e-1..1e6 for centered unscaled PCs
LAMBDAS_PCA = (1e-1, 1.0, 10.0, 1e2, 1e3, 1e4, 1e5, 1e6)
MIN_SET = 20
ENCODERS = ("dinov2", "phikon", "uni2h", "gigapath")
ENC_MODELS = ("dinov2", "phikon", "uni2h", "gigapath", "uni2h_pca768", "gigapath_pca768")


def log(*a):
    print(time.strftime("%H:%M:%S"), "p2_analyze", *a, flush=True)


def ridge_direction_gpu_or_cpu(F, Y, train, test, other, pca768=False, rank_log=None, tag=""):
    """Same-section spatial ridge.

    When pca768=True:
    - PCA is refit strictly INSIDE each inner spatial CV fold AND on the outer training half.
    - Projected PCs are centered WITHOUT per-PC Z-scaling (sx = 1.0).
    - Dimension is capped at numerical rank (evals > 1e-10 * max(evals)).
    """
    idx = np.flatnonzero(train)
    Ftr = np.asarray(F[idx], np.float64)
    Fte = np.asarray(F[test], np.float64)
    Ytr = np.asarray(Y[idx], np.float64)
    oth_tr = other[idx]
    edges = np.quantile(oth_tr, np.linspace(0, 1, 6))
    is_pca = bool(pca768 and Ftr.shape[1] > 768)
    lams = LAMBDAS_PCA if is_pca else LAMBDAS

    def solver(Xa, Ya, fold_tag):
        my = Ya.mean(0)
        if is_pca:
            mu0 = Xa.mean(0)
            Xc = Xa - mu0
            cov = (Xc.T @ Xc) / max(len(Xc), 1)
            evals, evecs = np.linalg.eigh(cov)
            order = np.argsort(evals)[::-1]
            ev_s = evals[order]
            max_ev = float(ev_s[0]) if len(ev_s) else 0.0
            rank = int(np.sum(ev_s > 1e-10 * max(max_ev, 0.0)))
            k = max(1, min(768, rank))
            if rank < 768 and rank_log is not None:
                rank_log.append({"stage": fold_tag, "tag": tag, "rank": rank, "k": k, "n": int(len(Xa))})
            proj = evecs[:, order[:k]]
            # Center WITHOUT per-PC Z-scaling (sx = 1.0)
            Z = Xc @ proj
            e, V = np.linalg.eigh(Z.T @ Z)
            e = np.maximum(e, 0.0)
            b = V.T @ (Z.T @ (Ya - my))

            def pred(Xn, lam):
                Zn = (Xn - mu0) @ proj
                return (Zn @ V) @ (b / (e + lam)[:, None]) + my
            return pred
        else:
            mx = Xa.mean(0)
            sx = np.maximum(Xa.std(0), 1e-8)
            Z = (Xa - mx) / sx
            e, V = np.linalg.eigh(Z.T @ Z)
            e = np.maximum(e, 0.0)
            b = V.T @ (Z.T @ (Ya - my))

            def pred(Xn, lam):
                Zn = (Xn - mx) / sx
                return (Zn @ V) @ (b / (e + lam)[:, None]) + my
            return pred

    scores = []
    for k in range(5):
        lo, hi = edges[k], edges[k + 1]
        vm = (oth_tr >= lo) & ((oth_tr < hi) if k < 4 else (oth_tr <= hi))
        fm = (oth_tr < lo - GAP) | (oth_tr > hi + GAP)
        if vm.sum() < 10 or fm.sum() < 50:
            continue
        p = solver(Ftr[fm], Ytr[fm], f"inner_{k}")
        scores.append([float(np.nanmean(M.pearson(p(Ftr[vm], l), Ytr[vm]))) for l in lams])
    if not scores:
        lam = 1e3
    else:
        lam = lams[int(np.nanargmax(np.nanmean(scores, axis=0)))]
    return solver(Ftr, Ytr, "outer")(Fte, lam), float(lam)


def load_gene_strata():
    candidates = [
        Path("/ssd/repo/morphot_flow/explore/v2/visium_prospective/gene_strata.json"),
        Path("/ssd/gene_strata.json"),
    ]
    for p in candidates:
        if p.exists():
            raw = json.loads(p.read_text())
            return raw.get("strata", raw.get("genes", raw))
    raise FileNotFoundError("gene_strata.json not found")


_GLOBAL_SECS = None


def _score_one_section(args):
    cohort, sid, p_ref = args
    s = _GLOBAL_SECS[sid]
    donor = s["donor"]

    C = s["C"]
    T = s["T"]
    Y_raw = np.log1p(C)
    Y_cp_full = M.full_cp(C, T, scale=1e4)
    Y_cp_panel = M.panel_cp10k(C)
    D = s["D"]
    xy = np.column_stack([s["px"], s["py"]]) * s["mpp"]
    ax = int(np.argmax(np.ptp(xy, axis=0)))
    coord, other = xy[:, ax], xy[:, 1 - ax]
    med = float(np.median(coord))
    A = coord < med - GAP
    B = coord > med + GAP
    gap_ok = np.abs(coord - med) > GAP

    a4_raw = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
    a4_cp = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
    rank_log = []
    lam_picks = {}
    for d_name, (tr, te) in (("A_to_B", (A, B)), ("B_to_A", (B, A))):
        if tr.sum() < 100 or te.sum() < MIN_SET:
            continue
        for mn in ENC_MODELS:
            use_pca = mn.endswith("_pca768")
            base_e = mn.replace("_pca768", "")
            pr, lr = ridge_direction_gpu_or_cpu(
                s["feats"][base_e], Y_raw, tr, te, other,
                pca768=use_pca, rank_log=rank_log, tag=f"{cohort}/{sid}/{d_name}/{mn}/raw",
            )
            a4_raw[mn][te] = pr
            lam_c = None
            tr_c, te_c = tr & (T > 0), te & (T > 0)
            if tr_c.sum() >= 100 and te_c.sum() >= MIN_SET:
                pc, lc = ridge_direction_gpu_or_cpu(
                    s["feats"][base_e], Y_cp_full, tr_c, te_c, other,
                    pca768=use_pca, rank_log=rank_log, tag=f"{cohort}/{sid}/{d_name}/{mn}/cp",
                )
                a4_cp[mn][te_c] = pc
                lam_c = lc
            lam_picks[f"{d_name}_{mn}"] = {"lam_raw": lr, "lam_cp": lam_c}

    preds_full = {
        "stpath": s["stpath"],
        "stpath_others": s["stpath_others"],
        "molf": s["molf"],
        "molf_unk": s["molf_unk"],
        "hne_density": np.broadcast_to(D[:, None], Y_raw.shape),
    }
    for mn in ENC_MODELS:
        preds_full[f"{mn}_local"] = a4_raw[mn]

    ok_full = ~M.is_const(Y_raw)
    for a_k in ("stpath", "molf"):
        ok_full &= ~M.is_const(preds_full[a_k])
    tables_full = M.build_alloc_tables(
        C[:, ok_full], xy, np.zeros(len(C), dtype=np.int64),
        n_total=1500, seed=M.stable_seed("p2_full_tables", cohort, sid),
    )
    efull_scores = {}
    for a_k in ("stpath", "stpath_others", "molf", "molf_unk", "hne_density"):
        efull_scores[a_k] = M.score_section_arm(
            preds_full[a_k], Y_raw, Y_cp_full, Y_cp_panel, D, s["strata"],
            mask_genes=ok_full, p_ref=p_ref, counts=C, tables=tables_full,
            seed=M.stable_seed("p2_full_gs", cohort, sid, a_k),
        )
    ys_full = M.yield_swap_analysis(
        C[:, ok_full], preds_full["stpath"][:, ok_full], preds_full["molf"][:, ok_full],
        p_ref[ok_full] / p_ref[ok_full].sum(), tables=tables_full,
    )
    ys_full_rec = {"sid": sid, "donor": donor, "role": s["role"], "cells": ys_full}

    gap_excluded = bool(gap_ok.sum() < 300)
    egap_halves = []
    ys_gap_recs = []
    if not gap_excluded:
        for h_name, h_mask in (("B", B), ("A", A)):
            if h_mask.sum() < MIN_SET:
                continue
            if not all(np.isfinite(a4_raw[mn][h_mask]).all() for mn in ENC_MODELS):
                continue
            ok_h = ~M.is_const(Y_raw[h_mask])
            for a_k in ("stpath", "molf"):
                ok_h &= ~M.is_const(preds_full[a_k][h_mask])
            for mn in ENC_MODELS:
                ok_h &= ~M.is_const(a4_raw[mn][h_mask])
            if ok_h.sum() < 20:
                continue
            t_h = M.build_alloc_tables(
                C[h_mask][:, ok_h], xy[h_mask], np.zeros(int(h_mask.sum()), dtype=np.int64),
                n_total=1000, seed=M.stable_seed("p2_gap_tables", cohort, sid, h_name),
            )
            hsc = {}
            for a_k in ("stpath", "stpath_others", "molf", "hne_density") + tuple(f"{mn}_local" for mn in ENC_MODELS):
                hsc[a_k] = M.score_section_arm(
                    preds_full[a_k][h_mask], Y_raw[h_mask], Y_cp_full[h_mask], Y_cp_panel[h_mask],
                    D[h_mask], s["strata"], mask_genes=ok_h, p_ref=p_ref, counts=C[h_mask], tables=t_h,
                    seed=M.stable_seed("p2_gap_gs", cohort, sid, h_name, a_k),
                )
            ys_g = M.yield_swap_analysis(
                C[h_mask][:, ok_h], preds_full["stpath"][h_mask][:, ok_h], a4_raw["uni2h"][h_mask][:, ok_h],
                p_ref[ok_h] / p_ref[ok_h].sum(), tables=t_h,
            )
            ys_gap_recs.append({"sid": sid, "donor": donor, "role": s["role"], "cells": ys_g})
            egap_halves.append(hsc)

    egap_avg = None
    if len(egap_halves) == 2:
        egap_avg = {}
        for a_k in egap_halves[0]:
            egap_avg[a_k] = {
                mt: float(np.nanmean([egap_halves[0][a_k][mt], egap_halves[1][a_k][mt]]))
                for mt in egap_halves[0][a_k]
            }

    sec_rec = {
        "donor": donor, "role": s["role"], "n_units": int(len(C)),
        "n_genes": int(len(s["genes"])), "n_genes_efull_ok": int(ok_full.sum()),
        "gap_excluded": gap_excluded,
        "lam_picks": lam_picks,
        "E_full": efull_scores,
        "E_full_gap": egap_avg,
    }
    log(f"  {cohort}/{sid} ({s['role']}) n={len(C)} stpath_r={efull_scores['stpath']['raw_r']:.4f} molf_r={efull_scores['molf']['raw_r']:.4f} G_s_stp={efull_scores['stpath']['G_s']:.4f} G_s_molf={efull_scores['molf']['G_s']:.4f} rank<768={len(rank_log)}")
    return sid, sec_rec, ys_full_rec, ys_gap_recs, rank_log


def main():
    t0 = time.time()
    strata_map = load_gene_strata()
    sdirs = sorted(p.name for p in P2_CACHE.iterdir() if p.is_dir())
    assert len(sdirs) == 33, f"Expected 33 P2 sections, got {len(sdirs)}"

    secs = {}
    by_cohort = defaultdict(list)
    for sid in sdirs:
        sdir = P2_CACHE / sid
        meta = json.loads((sdir / "meta.json").read_text())
        u = np.load(sdir / "units.npz")
        nuc = np.load(sdir / "nuclei.npz")
        mo = np.load(sdir / "molf.npz")
        st = np.load(WORK_P2 / sid / "stpath.npz")
        sto = np.load(WORK_P2 / sid / "stpath_others.npz")
        genes = [str(g) for g in meta["genes"]]
        expected_g = 1357 if meta["cohort"] == "L" else 1364
        assert len(genes) == expected_g, f"{sid}: bad gene count {len(genes)}"
        assert [str(g) for g in st["genes"]] == genes, f"{sid}: STPath gene order mismatch"

        feats = {
            "uni2h": np.load(sdir / "features.npy").astype(np.float32),
            "gigapath": np.load(WORK_P2 / sid / "gigapath.npy").astype(np.float32),
            "dinov2": np.load(WORK_P2 / sid / "dinov2.npy").astype(np.float32),
            "phikon": np.load(WORK_P2 / sid / "phikon.npy").astype(np.float32),
        }
        molf_ens = 0.5 * (mo["s0"].astype(np.float64) + mo["s1"].astype(np.float64))
        molf_unk = 0.5 * (mo["u0"].astype(np.float64) + mo["u1"].astype(np.float64))

        secs[sid] = {
            "sid": sid, "cohort": meta["cohort"], "donor": meta["donor"], "role": meta["role"],
            "mpp": float(meta["mpp"]), "genes": genes, "C": u["C"].astype(np.float64),
            "T": u["T"].astype(np.float64), "px": u["px"].astype(np.float64), "py": u["py"].astype(np.float64),
            "tf": u["tf"].astype(np.float64), "D": np.log1p(nuc["N"].astype(np.float64)),
            "molf": molf_ens, "molf_unk": molf_unk,
            "stpath": st["preds"].astype(np.float64), "stpath_others": sto["preds"].astype(np.float64),
            "feats": feats,
            "strata": np.array([str(strata_map.get(g, "NA")) for g in genes], dtype=object),
        }
        by_cohort[meta["cohort"]].append(sid)

    global _GLOBAL_SECS
    _GLOBAL_SECS = secs
    cohort_results = {}
    pca_rank_below_768 = []
    ctx = mp.get_context("fork")

    for cohort in ("L", "B-V", "B-HD", "H"):
        csids = sorted(by_cohort[cohort])
        log(f"=== Cohort {cohort} ({len(csids)} sections, provenance={P2_COHORT_PROVENANCE[cohort]}) ===")
        sec_scores = {}
        yield_swaps = defaultdict(list)

        jobs = []
        for sid in csids:
            s = secs[sid]
            donor = s["donor"]
            ref_sum = np.zeros(len(s["genes"]), dtype=np.float64)
            n_ref_donors = 0
            for o_sid in csids:
                if secs[o_sid]["donor"] == donor:
                    continue
                # Strict gene-order assertion before positional sum (review-astra-phase2 P1)
                assert secs[o_sid]["genes"] == s["genes"], f"{cohort}: gene list mismatch {o_sid} vs {sid}"
                ref_sum += secs[o_sid]["C"].sum(axis=0)
                n_ref_donors += 1
            assert n_ref_donors > 0, f"{cohort}/{sid}: no other donor for p_ref!"
            p_ref = M.smoothed_reference_composition(ref_sum, alpha=0.5)
            jobs.append((cohort, sid, p_ref))

        n_workers = min(int(os.environ.get("P2_WORKERS", "10")), len(jobs))
        with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as ex:
            results_by_sid = {}
            for sid_r, sec_rec, ys_full_rec, ys_gap_recs, r_log in ex.map(_score_one_section, jobs):
                results_by_sid[sid_r] = (sec_rec, ys_full_rec, ys_gap_recs, r_log)
        for sid in csids:
            sec_rec, ys_full_rec, ys_gap_recs, r_log = results_by_sid[sid]
            sec_scores[sid] = sec_rec
            pca_rank_below_768.extend(r_log)
            yield_swaps["E_full|stpath_vs_molf"].append(ys_full_rec)
            yield_swaps["E_gap|stpath_vs_uni2h_local"].extend(ys_gap_recs)

        METRICS = (
            "raw_r", "cp_full_r", "cp_panel_r", "cp_panel_pred_r",
            "lin_shared", "lin_residual", "lin_partial",
            "spl_shared", "spl_residual", "spl_partial",
            "shuf_unres_r", "shuf_unres_retention_pct",
            "shuf_match_r", "shuf_match_retention_pct",
            "lin_delta_id_unres", "lin_delta_id_res_unres", "spl_delta_id_res_unres",
            "lin_delta_id_match", "lin_delta_id_res_match", "spl_delta_id_res_match",
            "G_s", "G_s_const_pooled", "G_s_const_mean", "G_s_ref_check", "G_s_shuf",
            "delta_G_s_spatial", "delta_G_s_vs_const", "G_s_best_T", "G_s_best_T_val",
            "frac_at_floor_1e3", "mean_pred_log1p", "mean_true_log1p", "gene_mean_corr",
            "S_t", "S_t_best", "S_t_best_T", "S_t_concordance",
        )
        groups = {"primary": [s for s in csids if secs[s]["role"] == "primary"]}
        alt_name = "all_with_S4" if cohort == "H" else "all_with_S5"
        groups[alt_name] = csids

        cohort_out = {
            "provenance": P2_COHORT_PROVENANCE[cohort],
            "groups": {},
            "sections": sec_scores,
        }
        for gname, g_sids in groups.items():
            def donor_vec(set_key, arm, mt):
                by_d = defaultdict(list)
                for sid in g_sids:
                    blk = sec_scores[sid].get(set_key)
                    if blk is None or arm not in blk:
                        continue
                    v = blk[arm].get(mt, np.nan)
                    if np.isfinite(v):
                        by_d[sec_scores[sid]["donor"]].append(float(v))
                return {d: float(np.mean(vs)) for d, vs in sorted(by_d.items())}

            def donor_ratio_retention(set_key, arm, shuf_key="shuf_unres_r"):
                # Strictly paired sections where BOTH raw_r and shuf_r are finite, averaged within donor then across donors
                by_d_r = defaultdict(list)
                by_d_s = defaultdict(list)
                for sid in g_sids:
                    blk = sec_scores[sid].get(set_key)
                    if blk is None or arm not in blk:
                        continue
                    rv = blk[arm].get("raw_r", np.nan)
                    sv = blk[arm].get(shuf_key, np.nan)
                    if np.isfinite(rv) and np.isfinite(sv):
                        by_d_r[sec_scores[sid]["donor"]].append(float(rv))
                        by_d_s[sec_scores[sid]["donor"]].append(float(sv))
                common_d = sorted(set(by_d_r).intersection(by_d_s))
                raw_d = [float(np.mean(by_d_r[d])) for d in common_d]
                shuf_d = [float(np.mean(by_d_s[d])) for d in common_d]
                return M.ratio_retention_summary(raw_d, shuf_d)

            def summarize_dv(dv):
                if not dv:
                    return None
                arr = np.array(list(dv.values()), np.float64)
                out = {
                    "mean": float(arr.mean()), "n_donors": len(arr),
                    "positive_donors": int((arr > 0).sum()),
                    "donors": dv,
                }
                if len(arr) >= 3:
                    out["ci95"] = M.bootstrap_ci(arr, seed=0)
                if cohort in ("L", "B-V") and len(arr) >= 6:
                    out["p_signflip"] = M.signflip_p(arr)
                return out

            g_out = {
                "n_sections": len(g_sids),
                "E_full": {}, "E_full_gap": {},
                "retention_ratio": {"E_full": {}, "E_full_gap": {}},
                "contrasts": {}, "yield_swap": {},
            }
            for arm in ("stpath", "stpath_others", "molf", "molf_unk", "hne_density"):
                g_out["E_full"][arm] = {mt: summarize_dv(donor_vec("E_full", arm, mt)) for mt in METRICS}
                g_out["retention_ratio"]["E_full"][arm] = {
                    "unres": donor_ratio_retention("E_full", arm, "shuf_unres_r"),
                    "match": donor_ratio_retention("E_full", arm, "shuf_match_r"),
                }
            for arm in ("stpath", "stpath_others", "molf", "hne_density") + tuple(f"{mn}_local" for mn in ENC_MODELS):
                g_out["E_full_gap"][arm] = {mt: summarize_dv(donor_vec("E_full_gap", arm, mt)) for mt in METRICS}
                g_out["retention_ratio"]["E_full_gap"][arm] = {
                    "unres": donor_ratio_retention("E_full_gap", arm, "shuf_unres_r"),
                    "match": donor_ratio_retention("E_full_gap", arm, "shuf_match_r"),
                }

            for set_k, a, b in (
                ("E_full", "stpath", "molf"),
                ("E_full", "stpath", "hne_density"),
                ("E_full", "stpath", "stpath_others"),
                ("E_full_gap", "gigapath_local", "dinov2_local"),
                ("E_full_gap", "uni2h_local", "dinov2_local"),
                ("E_full_gap", "phikon_local", "dinov2_local"),
                ("E_full_gap", "gigapath_local", "uni2h_local"),
                ("E_full_gap", "gigapath_local", "phikon_local"),
                ("E_full_gap", "uni2h_local", "phikon_local"),
                ("E_full_gap", "gigapath_pca768_local", "uni2h_pca768_local"),
                ("E_full_gap", "stpath", "uni2h_local"),
                ("E_full_gap", "stpath", "gigapath_local"),
            ):
                crow = {}
                for mt in ("raw_r", "cp_full_r", "cp_panel_r", "lin_residual", "spl_residual", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "delta_G_s_spatial", "S_t"):
                    da = donor_vec(set_k, a, mt)
                    db = donor_vec(set_k, b, mt)
                    common = sorted(set(da).intersection(db))
                    if common:
                        crow[mt] = summarize_dv({d: da[d] - db[d] for d in common})
                g_out["contrasts"][f"{set_k}|{a}__minus__{b}"] = crow

            for yname, rows in yield_swaps.items():
                frows = [r for r in rows if r["sid"] in g_sids]
                if not frows:
                    continue
                yout = {}
                for cell in ("qA_TA", "qA_TB", "qB_TA", "qB_TB"):
                    cout = {}
                    for mt in ("raw_r", "G_s", "S_t", "concordance", "mean_log1p_pred"):
                        by_d = defaultdict(list)
                        for r in frows:
                            v = r["cells"][cell].get(mt, np.nan)
                            if np.isfinite(v):
                                by_d[r["donor"]].append(float(v))
                        if by_d:
                            cout[mt] = float(np.mean([np.mean(vs) for vs in by_d.values()]))
                    yout[cell] = cout
                g_out["yield_swap"][yname] = yout

            cohort_out["groups"][gname] = g_out
        cohort_results[cohort] = cohort_out

    result = {
        "schema_version": 2,
        "repairs": [
            "pca768_centered_unscaled_nested_inner_cv_rank_capped",
            "p2_lodo_pref_gene_order_asserted",
            "sha256_deterministic_seeds",
            "marginal_bias_and_floor_1e3_diagnostics",
            "ratio_of_means_retention_pct",
        ],
        "cohorts": cohort_results,
        "pca_rank_below_768": pca_rank_below_768,
        "provenance_separation": {
            "PROVEN_DISJOINT": ["B-V", "B-HD"],
            "NO_MATCHING_IDENTIFIER_FOUND": ["L", "H"],
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    OUT_PATH.write_text(json.dumps(result, indent=1))
    log(f"P2_ANALYSIS_DONE elapsed={result['elapsed_s']}s pca_rank<768_events={len(pca_rank_below_768)} -> {OUT_PATH}")


if __name__ == "__main__":
    main()
