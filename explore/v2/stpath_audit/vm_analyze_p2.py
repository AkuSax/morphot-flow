"""Priority 2 analysis: STPath vs MoLF + 4-Encoder Same-Section Ridge (L, B-V, B-HD, H).

Strictly separates PROVEN_DISJOINT (B-V, B-HD) from NO_MATCHING_IDENTIFIER_FOUND (L, H).
Never pools cohorts. Reuses frozen visium_prospective geometry, masks, E_full / E_full_gap halves,
and gene_strata.json. Evaluates primary AND S5/S4 sensitivity groupings.
"""
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

from audit_config import P2_COHORT_PROVENANCE
import metrics as M

P2_CACHE = Path("/ssd/p2_cache/sections")
WORK_P2 = Path("/ssd/work/p2")
OUT_PATH = Path("/ssd/work/p2_results.json")

GAP = 200.0
LAMBDAS = (1.0, 10.0, 1e2, 1e3, 1e4, 1e5)
MIN_SET = 20
ENCODERS = ("dinov2", "phikon", "uni2h", "gigapath")
ENC_MODELS = ("dinov2", "phikon", "uni2h", "gigapath", "uni2h_pca768", "gigapath_pca768")


def log(*a):
    print(time.strftime("%H:%M:%S"), "p2_analyze", *a, flush=True)


def ridge_direction_gpu_or_cpu(F, Y, train, test, other, pca768=False):
    """Exact replica of visium_prospective/run/score.py ridge_direction (with optional train-only PCA-768)."""
    idx = np.flatnonzero(train)
    Ftr = np.asarray(F[idx], np.float64)
    Fte = np.asarray(F[test], np.float64)
    if pca768 and Ftr.shape[1] > 768:
        mu0 = Ftr.mean(0)
        Xc = Ftr - mu0
        cov = (Xc.T @ Xc) / max(len(Xc), 1)
        evals, evecs = np.linalg.eigh(cov)
        proj = evecs[:, np.argsort(evals)[::-1][:768]]
        Ftr = Xc @ proj
        Fte = (Fte - mu0) @ proj

    Ytr = np.asarray(Y[idx], np.float64)
    oth_tr = other[idx]
    edges = np.quantile(oth_tr, np.linspace(0, 1, 6))

    def solver(Xa, Ya):
        mx = Xa.mean(0)
        sx = np.maximum(Xa.std(0), 1e-8)
        my = Ya.mean(0)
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
        p = solver(Ftr[fm], Ytr[fm])
        scores.append([float(np.nanmean(M.pearson(p(Ftr[vm], l), Ytr[vm]))) for l in LAMBDAS])
    if not scores:
        lam = 1e3
    else:
        lam = LAMBDAS[int(np.nanargmax(np.nanmean(scores, axis=0)))]
    return solver(Ftr, Ytr)(Fte, lam), float(lam)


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


def main():
    t0 = time.time()
    strata_map = load_gene_strata()
    sdirs = sorted(p.name for p in P2_CACHE.iterdir() if p.is_dir())
    assert len(sdirs) == 33, f"Expected 33 P2 sections, got {len(sdirs)}"

    # Load all sections grouped by cohort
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
        genes = meta["genes"]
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

    cohort_results = {}
    for cohort in ("L", "B-V", "B-HD", "H"):
        csids = sorted(by_cohort[cohort])
        log(f"=== Cohort {cohort} ({len(csids)} sections, provenance={P2_COHORT_PROVENANCE[cohort]}) ===")
        sec_scores = {}
        yield_swaps = defaultdict(list)

        for sid in csids:
            s = secs[sid]
            donor = s["donor"]
            # Leave-one-donor-out reference composition p_ref strictly from other donors in same cohort
            ref_sum = np.zeros(len(s["genes"]), dtype=np.float64)
            n_ref_donors = 0
            for o_sid in csids:
                if secs[o_sid]["donor"] == donor:
                    continue
                ref_sum += secs[o_sid]["C"].sum(axis=0)
                n_ref_donors += 1
            assert n_ref_donors > 0, f"{cohort}/{sid}: no other donor for p_ref!"
            p_ref = M.smoothed_reference_composition(ref_sum, alpha=0.5)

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

            # Fit same-section ridge on all 6 encoder models (exact E_full_gap directions A->B and B->A)
            a4_raw = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
            a4_cp = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
            for tr, te in ((A, B), (B, A)):
                if tr.sum() < 100 or te.sum() < MIN_SET:
                    continue
                for mn in ENC_MODELS:
                    use_pca = mn.endswith("_pca768")
                    base_e = mn.replace("_pca768", "")
                    pr, _ = ridge_direction_gpu_or_cpu(s["feats"][base_e], Y_raw, tr, te, other, pca768=use_pca)
                    a4_raw[mn][te] = pr
                    tr_c, te_c = tr & (T > 0), te & (T > 0)
                    if tr_c.sum() >= 100 and te_c.sum() >= MIN_SET:
                        pc, _ = ridge_direction_gpu_or_cpu(s["feats"][base_e], Y_cp_full, tr_c, te_c, other, pca768=use_pca)
                        a4_cp[mn][te_c] = pc

            preds_full = {
                "stpath": s["stpath"],
                "stpath_others": s["stpath_others"],
                "molf": s["molf"],
                "molf_unk": s["molf_unk"],
                "hne_density": np.broadcast_to(D[:, None], Y_raw.shape),
            }
            for mn in ENC_MODELS:
                preds_full[f"{mn}_local"] = a4_raw[mn]

            # 1. E_full scoring (zero-context models: STPath, STPath-Others, MoLF, H&E)
            ok_full = ~M.is_const(Y_raw)
            for a_k in ("stpath", "molf"):
                ok_full &= ~M.is_const(preds_full[a_k])
            tables_full = M.build_alloc_tables(C, xy, np.zeros(len(C), dtype=np.int64), n_total=1500, seed=3000 + hash(sid) % 100000)
            efull_scores = {}
            for a_k in ("stpath", "stpath_others", "molf", "molf_unk", "hne_density"):
                efull_scores[a_k] = M.score_section_arm(
                    preds_full[a_k], Y_raw, Y_cp_full, Y_cp_panel, D, s["strata"],
                    mask_genes=ok_full, p_ref=p_ref, counts=C, tables=tables_full,
                    seed=4000 + hash((sid, a_k)) % 100000,
                )
            # Yield-swap on E_full (STPath vs MoLF)
            ys_full = M.yield_swap_analysis(
                C[:, ok_full], preds_full["stpath"][:, ok_full], preds_full["molf"][:, ok_full],
                p_ref[ok_full] / p_ref[ok_full].sum(), tables=M.build_alloc_tables(C[:, ok_full], xy, np.zeros(len(C), dtype=np.int64), n_total=1500, seed=5000 + hash(sid) % 100000),
            )
            yield_swaps["E_full|stpath_vs_molf"].append({"sid": sid, "donor": donor, "role": s["role"], "cells": ys_full})

            # 2. E_full_gap scoring (head-to-head with all 4 encoders Same-Section Ridge)
            gap_excluded = bool(gap_ok.sum() < 300)
            egap_halves = []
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
                    t_h = M.build_alloc_tables(C[h_mask][:, ok_h], xy[h_mask], np.zeros(int(h_mask.sum()), dtype=np.int64), n_total=1000, seed=6000 + hash((sid, h_name)) % 100000)
                    hsc = {}
                    for a_k in ("stpath", "stpath_others", "molf", "hne_density") + tuple(f"{mn}_local" for mn in ENC_MODELS):
                        hsc[a_k] = M.score_section_arm(
                            preds_full[a_k][h_mask], Y_raw[h_mask], Y_cp_full[h_mask], Y_cp_panel[h_mask],
                            D[h_mask], s["strata"], mask_genes=ok_h, p_ref=p_ref, counts=C[h_mask], tables=t_h,
                            seed=7000 + hash((sid, h_name, a_k)) % 100000,
                        )
                    ys_g = M.yield_swap_analysis(
                        C[h_mask][:, ok_h], preds_full["stpath"][h_mask][:, ok_h], a4_raw["uni2h"][h_mask][:, ok_h],
                        p_ref[ok_h] / p_ref[ok_h].sum(), tables=t_h,
                    )
                    yield_swaps["E_gap|stpath_vs_uni2h_local"].append({"sid": sid, "donor": donor, "role": s["role"], "cells": ys_g})
                    egap_halves.append(hsc)

            egap_avg = None
            if len(egap_halves) == 2:
                egap_avg = {}
                for a_k in egap_halves[0]:
                    egap_avg[a_k] = {
                        mt: float(np.nanmean([egap_halves[0][a_k][mt], egap_halves[1][a_k][mt]]))
                        for mt in egap_halves[0][a_k]
                    }

            sec_scores[sid] = {
                "donor": donor, "role": s["role"], "n_units": int(len(C)),
                "n_genes": int(len(s["genes"])), "n_genes_efull_ok": int(ok_full.sum()),
                "gap_excluded": gap_excluded,
                "E_full": efull_scores,
                "E_full_gap": egap_avg,
            }
            log(f"  {cohort}/{sid} ({s['role']}) n={len(C)} stpath_r={efull_scores['stpath']['raw_r']:.4f} molf_r={efull_scores['molf']['raw_r']:.4f} G_s_stp={efull_scores['stpath']['G_s']:.4f} G_s_molf={efull_scores['molf']['G_s']:.4f}")

        # Aggregate per role group: primary AND primary+S5/S4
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

            g_out = {"n_sections": len(g_sids), "E_full": {}, "E_full_gap": {}, "contrasts": {}, "yield_swap": {}}
            for arm in ("stpath", "stpath_others", "molf", "molf_unk", "hne_density"):
                g_out["E_full"][arm] = {mt: summarize_dv(donor_vec("E_full", arm, mt)) for mt in METRICS}
            for arm in ("stpath", "stpath_others", "molf", "hne_density") + tuple(f"{mn}_local" for mn in ENC_MODELS):
                g_out["E_full_gap"][arm] = {mt: summarize_dv(donor_vec("E_full_gap", arm, mt)) for mt in METRICS}

            # Key contrasts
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

            # Yield-swap summary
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
        "cohorts": cohort_results,
        "provenance_separation": {
            "PROVEN_DISJOINT": ["B-V", "B-HD"],
            "NO_MATCHING_IDENTIFIER_FOUND": ["L", "H"],
        },
        "elapsed_s": round(time.time() - t0, 1),
    }
    OUT_PATH.write_text(json.dumps(result, indent=1))
    log(f"P2_ANALYSIS_DONE elapsed={result['elapsed_s']}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
