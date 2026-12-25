"""Priority 1 analysis: STPath vs MoLF + 4-Encoder Scaling-Transfer Dissociation (8 studies, 39 sections).

Zero-leakage LOSO Public Ridge matches density_decomp/vm_ridge.py identically, extended to all
4 encoders (dinov2, phikon, uni2h, gigapath) + training-only PCA-768 sensitivities (uni2h_pca768,
gigapath_pca768). All 8 P1 studies are PROVEN_DISJOINT.
"""
import json
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import solve

from audit_config import P1_STUDY_PROVENANCE
import metrics as M

P1_CACHE = Path("/ssd/p1_cache")
P1_STORED = Path("/ssd/p1_stored")
WORK_P1 = Path("/ssd/work/p1")
OUT_PATH = Path("/ssd/work/p1_results.json")

LAM = (1.0, 10.0 ** 0.5, 10.0)
ENCODERS = ("dinov2", "phikon", "uni2h", "gigapath")
ENC_MODELS = ("dinov2", "phikon", "uni2h", "gigapath", "uni2h_pca768", "gigapath_pca768")
GAP = 200.0


def log(*a):
    print(time.strftime("%H:%M:%S"), "p1_analyze", *a, flush=True)


def far_halves(um, gap=GAP):
    p = np.asarray(um, np.float64)
    ax = int(np.ptp(p[:, 1]) > np.ptp(p[:, 0]))
    cut = float(np.median(p[:, ax]))
    a = np.flatnonzero(p[:, ax] < cut - gap / 2.0)
    b = np.flatnonzero(p[:, ax] > cut + gap / 2.0)
    return [(a, b), (b, a)], ax, cut


def blocks_for_sections(rows):
    comp = {r["id"]: r["id"] for r in rows}
    for a in rows:
        for b in rows:
            if a["study"] == b["study"] and a["id"] < b["id"]:
                if (a["donor"] and a["donor"] == b["donor"]) or (a["slide"] and a["slide"] == b["slide"]):
                    x, y = comp[a["id"]], comp[b["id"]]
                    comp = {k: (x if v == y else v) for k, v in comp.items()}
    return comp


def study_weights(keys, block_of, study_of):
    """keys: list of (sid, half_idx). Returns dict {study: np.array weights over keys}."""
    studies = sorted({study_of[k[0]] for k in keys})
    W = {}
    for st in studies:
        st_blocks = defaultdict(lambda: defaultdict(list))
        for j, (sid, h) in enumerate(keys):
            if study_of[sid] == st:
                st_blocks[block_of[sid]][sid].append(j)
        w = np.zeros(len(keys), np.float64)
        nb = len(st_blocks)
        for b_secs in st_blocks.values():
            ns = len(b_secs)
            for js in b_secs.values():
                nh = len(js)
                for j in js:
                    w[j] += 1.0 / (nb * ns * nh)
        W[st] = w
    return studies, W


def prepare_section_stats(study, x, counts, genes, total):
    """Sufficient statistics for zero-leakage study-equal ridge (matches density_decomp/vm_ridge.py)."""
    x = np.asarray(x, np.float64)
    mean = x.mean(0)
    xc = x - mean
    y_raw = np.log1p(counts)
    y_cp = M.full_cp(counts, total, scale=100.0)
    z = [
        (y - y.mean(0)) / np.maximum(y.std(0), 1e-9)
        for y in (y_raw, y_cp)
    ]
    n = len(x)
    gram = (xc.T @ xc) / n
    cross = (xc.T @ np.hstack(z)) / n
    stats = np.stack([counts.mean(0), (counts > 0).mean(0)], axis=1)
    return {
        "study": study, "x": x, "mean": mean, "var": x.var(0),
        "gram": gram, "cross": cross, "y_raw": y_raw, "y_cp": y_cp,
        "counts_sum": counts.sum(0), "stats": stats,
        "col": {g: j for j, g in enumerate(genes)}, "n": n,
    }


def _weighted_pca_basis(train, pca_dim=768):
    """Training-only PCA projection matrix (D, pca_dim) computed strictly from training studies."""
    studies = Counter(s["study"] for s in train.values())
    d = next(iter(train.values()))["gram"].shape[0]
    if d <= pca_dim:
        return np.eye(d, dtype=np.float64)
    # Pool study-equal centered covariance (including between-section mean variance)
    w_mean = np.zeros(d, np.float64)
    for s in train.values():
        w = 1.0 / len(studies) / studies[s["study"]]
        w_mean += w * s["mean"]
    cov = np.zeros((d, d), np.float64)
    for s in train.values():
        w = 1.0 / len(studies) / studies[s["study"]]
        dm = s["mean"] - w_mean
        cov += w * (s["gram"] + np.outer(dm, dm))
    eigvals, eigvecs = np.linalg.eigh(cov)
    idx = np.argsort(eigvals)[::-1][:pca_dim]
    return eigvecs[:, idx].astype(np.float64)


def fit_public_ridge(train, genes, penalties, proj=None):
    """Zero-leakage public ridge matching density_decomp/vm_ridge.py.
    If proj (D, k) is provided (computed strictly from train!), projects features into k-dim PCA subspace."""
    d_orig = next(iter(train.values()))["mean"].shape[0]
    if proj is None:
        means = [s["mean"] for s in train.values()]
        vars_ = [s["var"] for s in train.values()]
        d = d_orig
    else:
        means = [s["mean"] @ proj for s in train.values()]
        vars_ = [np.diag(proj.T @ s["gram"] @ proj) for s in train.values()]
        d = proj.shape[1]
    mean = np.mean(means, axis=0)
    sd = np.maximum(np.sqrt(np.mean(vars_, axis=0)), 1e-6)

    groups = defaultdict(list)
    for j, g in enumerate(genes):
        who = tuple(i for i, s in train.items() if g in s["col"])
        if not who:
            raise ValueError(f"Gene missing in train: {g}")
        groups[who].append(j)

    weights = np.empty((len(penalties), 2, d, len(genes)), dtype=np.float64)
    stats = np.empty((len(genes), 2), dtype=np.float64)
    for who, jj in groups.items():
        n_st = Counter(train[i]["study"] for i in who)
        gram = np.zeros((d, d), dtype=np.float64)
        cross = np.zeros((d, 2 * len(jj)), dtype=np.float64)
        info = np.zeros((len(jj), 2), dtype=np.float64)
        for i in who:
            s = train[i]
            w = 1.0 / len(n_st) / n_st[s["study"]]
            c = np.array([s["col"][genes[j]] for j in jj])
            if proj is None:
                gram += w * s["gram"]
                cross += w * s["cross"][:, np.r_[c, c + len(s["col"])]]
            else:
                gram += w * (proj.T @ s["gram"] @ proj)
                cross += w * (proj.T @ s["cross"][:, np.r_[c, c + len(s["col"])]])
            info += w * s["stats"][c]
        stats[jj] = info
        gram = gram / np.outer(sd, sd)
        cross = cross / sd[:, None]
        for lam in sorted(set(np.ravel(penalties))):
            A = gram.copy()
            A.flat[:: d + 1] += lam
            coef = np.hsplit(solve(A, cross, assume_a="pos"), 2)
            for l_i, pair in enumerate(penalties):
                for t in range(2):
                    if pair[t] == lam:
                        weights[l_i, t][:, jj] = coef[t]
    return mean, sd, weights, stats, proj


def outer_loso_ridge(data, held_study, genes, use_pca768=False):
    """Strict nested LOSO outer fit: excludes held_study completely from PCA, standardization, CV, and fitting."""
    train = {i: s for i, s in data.items() if s["study"] != held_study}
    val_studies = sorted({s["study"] for s in train.values()})
    curves = {}
    for val in val_studies:
        inner = {i: s for i, s in train.items() if s["study"] != val}
        valid = [s for s in train.values() if s["study"] == val]
        avail = set().union(*(s["col"] for s in inner.values()))
        gg = sorted(avail.intersection(set().union(*(s["col"] for s in valid))))
        if not gg:
            continue
        proj_in = _weighted_pca_basis(inner, 768) if use_pca768 else None
        m, sd, W, _, pj = fit_public_ridge(inner, gg, [(l, l) for l in LAM], proj=proj_in)
        scores = []
        for s in valid:
            cols = [(j, s["col"][g]) for j, g in enumerate(gg) if g in s["col"]]
            if not cols:
                continue
            a, b = map(list, zip(*cols))
            xr = s["x"] if pj is None else (s["x"] @ pj)
            x = (xr - m) / sd
            scores.append([
                [float(np.nanmean(M.pearson(x @ w[0][:, a], s["y_raw"][:, b]))),
                 float(np.nanmean(M.pearson(x @ w[1][:, a], s["y_cp"][:, b])))]
                for w in W
            ])
        curves[val] = np.mean(scores, axis=0).tolist()
    pick = np.asarray(LAM)[np.mean(list(curves.values()), axis=0).argmax(axis=0)].tolist()
    proj_out = _weighted_pca_basis(train, 768) if use_pca768 else None
    return pick, curves, fit_public_ridge(train, genes, [pick], proj=proj_out)


def local_same_section_ridge(X, Y_raw, Y_cp, tr, te, other, pca768=False):
    """Same-section ridge fit strictly on training half `tr`, predicting `te`.
    Uses 5-strip spatial CV (200 um gap) along `other` axis to pick lambda."""
    Xtr = np.asarray(X[tr], np.float64)
    Xte = np.asarray(X[te], np.float64)
    if pca768 and Xtr.shape[1] > 768:
        mu0 = Xtr.mean(0)
        Xc = Xtr - mu0
        # Fast SVD/PCA strictly on training half
        cov = (Xc.T @ Xc) / max(len(Xc), 1)
        evals, evecs = np.linalg.eigh(cov)
        proj = evecs[:, np.argsort(evals)[::-1][:768]]
        Xtr = Xc @ proj
        Xte = (Xte - mu0) @ proj

    # Inner spatial CV on training half
    oth_tr = other[tr]
    edges = np.quantile(oth_tr, np.linspace(0, 1, 6))
    lams = (1.0, 10.0, 1e2, 1e3, 1e4)
    cv_scores_raw, cv_scores_cp = [], []

    def fit_pred(Xa, Ya_r, Ya_c, Xb):
        mx = Xa.mean(0)
        sx = np.maximum(Xa.std(0), 1e-8)
        Za = (Xa - mx) / sx
        Zb = (Xb - mx) / sx
        my_r, my_c = Ya_r.mean(0), Ya_c.mean(0)
        G = Za.T @ Za
        evals, V = np.linalg.eigh(G)
        evals = np.maximum(evals, 0.0)
        br = V.T @ (Za.T @ (Ya_r - my_r))
        bc = V.T @ (Za.T @ (Ya_c - my_c))
        ZbV = Zb @ V
        return (
            {l: (ZbV @ (br / (evals + l)[:, None]) + my_r) for l in lams},
            {l: (ZbV @ (bc / (evals + l)[:, None]) + my_c) for l in lams},
        )

    for k in range(5):
        lo, hi = edges[k], edges[k + 1]
        vm = (oth_tr >= lo) & ((oth_tr < hi) if k < 4 else (oth_tr <= hi))
        fm = (oth_tr < lo - GAP) | (oth_tr > hi + GAP)
        if vm.sum() < 10 or fm.sum() < 50:
            continue
        pr, pc = fit_pred(Xtr[fm], Y_raw[tr][fm], Y_cp[tr][fm], Xtr[vm])
        cv_scores_raw.append([float(np.nanmean(M.pearson(pr[l], Y_raw[tr][vm]))) for l in lams])
        cv_scores_cp.append([float(np.nanmean(M.pearson(pc[l], Y_cp[tr][vm]))) for l in lams])

    lam_r = lams[int(np.nanargmax(np.nanmean(cv_scores_raw, axis=0)))] if cv_scores_raw else 1e3
    lam_c = lams[int(np.nanargmax(np.nanmean(cv_scores_cp, axis=0)))] if cv_scores_cp else 1e3
    pr_f, pc_f = fit_pred(Xtr, Y_raw[tr], Y_cp[tr], Xte)
    return pr_f[lam_r], pc_f[lam_c], lam_r, lam_c


def make_matched_strata(stats_arr):
    """Balanced 5x4 rank strata from strictly training-study mean & prevalence."""
    order = np.argsort(stats_arr[:, 0], kind="stable")
    labels = np.empty(len(stats_arr), dtype=object)
    b_idx = 0
    for a in np.array_split(order, max(1, min(5, len(order) // 8))):
        for sub in np.array_split(a[np.argsort(stats_arr[a, 1], kind="stable")], max(1, min(4, len(a) // 2))):
            labels[sub] = f"b{b_idx}"
            b_idx += 1
    return labels


def main():
    t0 = time.time()
    # Load P1 manifest metadata
    a1 = {r["id"]: r for r in json.loads((P1_STORED / "a1_manifest.json").read_text())["retained_sections"]
          if r["sets"] == "external (gate keep)"}
    sids = sorted(a1.keys())
    assert len(sids) == 39, f"Expected 39 P1 sections, got {len(sids)}"
    meta_rows = [{"id": i, "study": a1[i]["study"], "donor": a1[i]["donor"], "slide": a1[i]["glass_slide_key"]} for i in sids]
    block_of = blocks_for_sections(meta_rows)
    study_of = {i: a1[i]["study"] for i in sids}
    studies = sorted(set(study_of.values()))
    assert len(studies) == 8

    # Load molf gene vocabulary from density_decomp reference / molf_audit
    import yaml
    molf_yaml_path = Path("/ssd/repo/morphot_flow/explore/v2/molf_audit/molf_genes.yaml")
    if not molf_yaml_path.exists():
        molf_yaml_path = Path("/ssd/molf_genes.yaml")
    molf_vocab = yaml.safe_load(molf_yaml_path.read_text())["genes"]
    molf_idx = {g: j for j, g in enumerate(molf_vocab)}

    log("Loading all 39 P1 sections (spots, counts, MoLF, STPath, 4 encoders)...")
    sec_raw = {}
    for i in sids:
        sp = np.load(P1_CACHE / "spots" / f"{i}.npz")
        X = sparse.load_npz(P1_CACHE / "spots" / f"{i}.counts.npz")
        rd = np.load(P1_CACHE / "ridge" / f"{i}.npz")
        mo = np.load(P1_CACHE / "molf" / f"{i}.npz")
        st = np.load(WORK_P1 / i / "stpath.npz")
        sto = np.load(WORK_P1 / i / "stpath_others.npz")

        genes_r = [str(g) for g in rd["genes"]]
        sp_genes = [str(g) for g in sp["genes"]]
        sp_pos = {g: k for k, g in enumerate(sp_genes)}
        C_all = X[:, [sp_pos[g] for g in genes_r]].toarray().astype(np.float64)

        # Verify exact alignment with STPath orig_indices
        orig_idx = st["orig_indices"].astype(np.int64)
        st_genes = [str(g) for g in st["genes"]]
        assert st_genes == [genes_r[k] for k in orig_idx], f"{i}: STPath gene misalignment"

        # Load all 4 encoder features
        feats = {
            "uni2h": np.load(P1_CACHE / "features" / f"{i}.npy").astype(np.float32),
            "gigapath": np.load(WORK_P1 / i / "gigapath.npy").astype(np.float32),
            "dinov2": np.load(WORK_P1 / i / "dinov2.npy").astype(np.float32),
            "phikon": np.load(WORK_P1 / i / "phikon.npy").astype(np.float32),
        }
        for e, arr in feats.items():
            assert arr.shape[0] == len(C_all) and np.isfinite(arr).all(), f"{i}/{e}: bad shape/nan"

        molf_cols = [molf_idx[g] for g in genes_r]
        molf_5 = 0.5 * (mo["m0"][:, molf_cols].astype(np.float64) + mo["m1"][:, molf_cols].astype(np.float64))
        molf_1 = 0.5 * (mo["s0"][:, molf_cols].astype(np.float64) + mo["s1"][:, molf_cols].astype(np.float64))

        sec_raw[i] = {
            "study": study_of[i],
            "genes": genes_r,
            "orig_idx": orig_idx,
            "C": C_all,
            "total": sp["total"].astype(np.float64),
            "um": sp["um"].astype(np.float64),
            "nuc_frac": sp["nuc_frac"].astype(np.float64),
            "tissue": sp["tissue"].astype(np.float64),
            "molf_5": molf_5,
            "molf_1": molf_1,
            "stpath": st["preds"].astype(np.float64),
            "stpath_others": sto["preds"].astype(np.float64),
            "feats": feats,
        }

    # Prepare LOSO sufficient stats for all 4 encoders
    log("Preparing LOSO sufficient stats for 4 encoders...")
    enc_data = {}
    for e in ENCODERS:
        enc_data[e] = {
            i: prepare_section_stats(sec_raw[i]["study"], sec_raw[i]["feats"][e], sec_raw[i]["C"], sec_raw[i]["genes"], sec_raw[i]["total"])
            for i in sids
        }

    # Run strict nested LOSO Public Ridge for all 6 encoder models
    pub_preds = {i: {} for i in sids}
    nested_info = {}
    training_stats = {}
    for model_name in ENC_MODELS:
        use_pca = model_name.endswith("_pca768")
        base_enc = model_name.replace("_pca768", "")
        nested_info[model_name] = {}
        log(f"Running strict LOSO Public Ridge for {model_name} (PCA768={use_pca})...")
        for st in studies:
            out_sids = [i for i in sids if study_of[i] == st]
            avail = set().union(*(enc_data[base_enc][i]["col"] for i in sids if study_of[i] != st))
            genes = sorted(avail.intersection(set(molf_vocab)))
            pick, curves, (m, sd, W, stats, proj) = outer_loso_ridge(enc_data[base_enc], st, genes, use_pca768=use_pca)
            nested_info[model_name][st] = {"pick": pick, "curves": curves}
            g2j = {g: j for j, g in enumerate(genes)}
            if model_name == "uni2h":
                training_stats[st] = (g2j, stats)
            for i in out_sids:
                c = [g2j[g] for g in sec_raw[i]["genes"]]
                xr = sec_raw[i]["feats"][base_enc].astype(np.float64)
                if proj is not None:
                    xr = xr @ proj
                x = (xr - m) / sd
                pub_preds[i][f"{model_name}_raw"] = (x @ W[0, 0][:, c]).astype(np.float64)
                pub_preds[i][f"{model_name}_cp"] = (x @ W[0, 1][:, c]).astype(np.float64)
            log(f"  {model_name} held={st} pick={pick}")

    # Compute strictly out-of-study reference composition p_ref per held-out study (alpha=0.5)
    log("Scoring all sections & halves (STPath vs MoLF + 4-Encoder dissociation + Yield-Swap + S(t))...")
    halves_out = []
    yield_swaps = defaultdict(list)
    pair_gene_coverage = []

    for i in sids:
        sr = sec_raw[i]
        st = sr["study"]
        orig_idx = sr["orig_idx"]
        genes_paired = [sr["genes"][k] for k in orig_idx]
        pair_gene_coverage.append({"sid": i, "study": st, "n_ridge": len(sr["genes"]), "n_paired": len(genes_paired)})

        # Strictly out-of-study pooled gene counts for G_s reference p_g
        ref_counts = np.zeros(len(genes_paired), dtype=np.float64)
        for o_sid in sids:
            if study_of[o_sid] == st:
                continue
            o_map = {g: k for k, g in enumerate(sec_raw[o_sid]["genes"])}
            o_cs = sec_raw[o_sid]["C"].sum(axis=0)
            for j, g in enumerate(genes_paired):
                if g in o_map:
                    ref_counts[j] += o_cs[o_map[g]]
        p_ref = M.smoothed_reference_composition(ref_counts, alpha=0.5)

        # Matched wrong-gene strata strictly from outer training studies
        g2j_tr, tr_st = training_stats[st]
        st_arr = tr_st[[g2j_tr[g] for g in genes_paired]]
        strata_matched = make_matched_strata(st_arr)

        C_p = sr["C"][:, orig_idx]
        Y_raw = np.log1p(C_p)
        Y_cp_full = M.full_cp(C_p, sr["total"], scale=100.0)
        Y_cp_panel = M.panel_cp10k(C_p)

        # Spatial far halves (200 um gap)
        splits, ax, cut = far_halves(sr["um"], gap=GAP)
        other_coord = sr["um"][:, 1 - ax]

        # Precompute same-section local ridge for all 6 encoder models on both directions
        local_raw = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
        local_cp = {mn: np.full_like(Y_raw, np.nan) for mn in ENC_MODELS}
        for tr, te in splits:
            for mn in ENC_MODELS:
                use_pca = mn.endswith("_pca768")
                base_e = mn.replace("_pca768", "")
                X_enc = sr["feats"][base_e]
                pr, pc, _, _ = local_same_section_ridge(X_enc, Y_raw, Y_cp_full, tr, te, other_coord, pca768=use_pca)
                local_raw[mn][te] = pr
                local_cp[mn][te] = pc

        # Build prediction dict on paired genes
        all_preds = {
            "stpath": sr["stpath"],
            "stpath_others": sr["stpath_others"],
            "molf_5draws": sr["molf_5"][:, orig_idx],
            "molf_1draw": sr["molf_1"][:, orig_idx],
            "hne_density": np.broadcast_to(sr["nuc_frac"][:, None], Y_raw.shape),
            "tissue": np.broadcast_to(sr["tissue"][:, None], Y_raw.shape),
        }
        for mn in ENC_MODELS:
            all_preds[f"{mn}_public"] = pub_preds[i][f"{mn}_raw"][:, orig_idx]
            all_preds[f"{mn}_public_cp"] = pub_preds[i][f"{mn}_cp"][:, orig_idx]
            all_preds[f"{mn}_local"] = local_raw[mn]
            all_preds[f"{mn}_local_cp"] = local_cp[mn]

        # Score each test half
        for h_idx, (tr, te) in enumerate(splits):
            if len(te) < 50:
                continue
            tables = M.build_alloc_tables(C_p[te], sr["um"][te], np.zeros(len(te), dtype=np.int64), n_total=1200, seed=1000 + hash((i, h_idx)) % 100000)
            D_te = sr["nuc_frac"][te]
            h_scores = {}
            for arm_name, P_full in all_preds.items():
                if arm_name.endswith("_cp"):
                    # Keep CP-trained ridge score concise: raw_r against CP100 target + cp_full_r
                    h_scores[arm_name] = {
                        "cp_full_r": float(np.nanmean(M.pearson(P_full[te], Y_cp_full[te]))),
                        "cp_panel_r": float(np.nanmean(M.pearson(P_full[te], Y_cp_panel[te]))),
                    }
                    continue
                h_scores[arm_name] = M.score_section_arm(
                    P_full[te], Y_raw[te], Y_cp_full[te], Y_cp_panel[te],
                    D_te, strata_matched, p_ref=p_ref, counts=C_p[te], tables=tables,
                    seed=2000 + hash((i, h_idx, arm_name)) % 100000,
                )
            # Yield-swap 2x2 checks (log1p predictors on paired genes)
            for pair_name, a_name, b_name in (
                ("stpath_vs_molf5", "stpath", "molf_5draws"),
                ("stpath_vs_uni2h_public", "stpath", "uni2h_public"),
                ("molf5_vs_uni2h_public", "molf_5draws", "uni2h_public"),
                ("stpath_vs_gigapath_public", "stpath", "gigapath_public"),
            ):
                ys = M.yield_swap_analysis(C_p[te], all_preds[a_name][te], all_preds[b_name][te], p_ref, tables=tables)
                yield_swaps[pair_name].append({"sid": i, "h": h_idx, "study": st, "cells": ys})

            halves_out.append({"sid": i, "h": h_idx, "study": st, "n_spots": int(len(te)), "n_genes": int(len(genes_paired)), "arms": h_scores})
        log(f"  scored {i} ({st}) n_genes_paired={len(genes_paired)}/{len(sr['genes'])}")

    # Aggregate to study-equal means + exact sign-flip + study bootstrap CIs
    keys = [(h["sid"], h["h"]) for h in halves_out]
    studies_s, W = study_weights(keys, block_of, study_of)

    def agg_metric(arm, metric):
        vals = np.array([h["arms"][arm].get(metric, np.nan) for h in halves_out], np.float64)
        st_vals = np.array([float(np.nansum(W[st] * vals) / np.maximum(np.sum(W[st][np.isfinite(vals)]), 1e-12)) if np.isfinite(vals[W[st] > 0]).any() else np.nan for st in studies_s])
        return {
            "mean": float(np.nanmean(st_vals)),
            "ci95": M.bootstrap_ci(st_vals, seed=0),
            "p_signflip": M.signflip_p(st_vals),
            "positive_studies": int(np.sum(st_vals > 0)),
            "n_studies": int(np.sum(np.isfinite(st_vals))),
            "studies": {st: float(v) for st, v in zip(studies_s, st_vals)},
        }

    def agg_diff(arm_a, arm_b, metric):
        va = np.array([h["arms"][arm_a].get(metric, np.nan) for h in halves_out], np.float64)
        vb = np.array([h["arms"][arm_b].get(metric, np.nan) for h in halves_out], np.float64)
        st_a = np.array([float(np.nansum(W[st] * va) / np.maximum(np.sum(W[st][np.isfinite(va)]), 1e-12)) for st in studies_s])
        st_b = np.array([float(np.nansum(W[st] * vb) / np.maximum(np.sum(W[st][np.isfinite(vb)]), 1e-12)) for st in studies_s])
        d = st_a - st_b
        return {
            "mean": float(np.nanmean(d)),
            "ci95": M.bootstrap_ci(d, seed=1),
            "p_signflip": M.signflip_p(d),
            "positive_studies": int(np.sum(d > 0)),
            "studies": {st: float(v) for st, v in zip(studies_s, d)},
        }

    PRIMARY_METRICS = (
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
    ARM_LIST = ["stpath", "stpath_others", "molf_5draws", "molf_1draw", "hne_density", "tissue"] + [
        f"{mn}_{kind}" for mn in ENC_MODELS for kind in ("public", "local")
    ]
    summary = {arm: {mt: agg_metric(arm, mt) for mt in PRIMARY_METRICS} for arm in ARM_LIST}
    # Add CP-trained ridge summaries
    cp_summary = {
        f"{mn}_{kind}_cp": {mt: agg_metric(f"{mn}_{kind}_cp", mt) for mt in ("cp_full_r", "cp_panel_r")}
        for mn in ENC_MODELS for kind in ("public", "local")
    }

    # Key head-to-head contrasts
    contrasts = {}
    for a, b in (
        ("stpath", "molf_5draws"), ("stpath", "uni2h_public"), ("stpath", "gigapath_public"),
        ("stpath", "hne_density"), ("stpath", "stpath_others"),
        ("molf_5draws", "uni2h_public"), ("molf_5draws", "hne_density"),
        ("gigapath_public", "dinov2_public"), ("uni2h_public", "dinov2_public"),
        ("phikon_public", "dinov2_public"), ("gigapath_public", "uni2h_public"),
        ("gigapath_local", "dinov2_local"), ("uni2h_local", "dinov2_local"),
        ("phikon_local", "dinov2_local"), ("gigapath_local", "uni2h_local"),
    ):
        contrasts[f"{a}__minus__{b}"] = {
            mt: agg_diff(a, b, mt)
            for mt in ("raw_r", "cp_full_r", "cp_panel_r", "lin_residual", "spl_residual", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "delta_G_s_spatial", "S_t")
        }

    # 4-Encoder Scaling-Transfer Dissociation: (local_e - public_e) - (local_f - public_f)
    dissociation = {}
    DISSOC_METRICS = ("raw_r", "cp_full_r", "lin_delta_id_res_match", "spl_delta_id_res_match", "G_s", "S_t")
    DISSOC_PAIRS = [
        ("gigapath", "dinov2"), ("uni2h", "dinov2"), ("phikon", "dinov2"),
        ("gigapath", "phikon"), ("uni2h", "phikon"), ("gigapath", "uni2h"),
        ("gigapath_pca768", "dinov2"), ("uni2h_pca768", "dinov2"),
        ("gigapath_pca768", "uni2h_pca768"),
    ]
    for e, f in DISSOC_PAIRS:
        row = {}
        for mt in DISSOC_METRICS:
            def st_vec(arm):
                v = np.array([h["arms"][arm].get(mt, np.nan) for h in halves_out], np.float64)
                return np.array([float(np.nansum(W[st] * v) / np.maximum(np.sum(W[st][np.isfinite(v)]), 1e-12)) for st in studies_s])
            gap_e = st_vec(f"{e}_local") - st_vec(f"{e}_public")
            gap_f = st_vec(f"{f}_local") - st_vec(f"{f}_public")
            dd = gap_e - gap_f
            row[mt] = {
                "mean_gap_e": float(np.nanmean(gap_e)),
                "mean_gap_f": float(np.nanmean(gap_f)),
                "diff_in_diff": float(np.nanmean(dd)),
                "ci95": M.bootstrap_ci(dd, seed=7),
                "p_signflip": M.signflip_p(dd),
                "positive_studies": int(np.sum(dd > 0)),
                "studies": {st: float(v) for st, v in zip(studies_s, dd)},
            }
        dissociation[f"{e}_vs_{f}"] = row

    # Aggregate yield-swap tables (study-equal)
    ys_summary = {}
    for pair_name, rows in yield_swaps.items():
        pair_out = {}
        for cell in ("qA_TA", "qA_TB", "qB_TA", "qB_TB"):
            cell_out = {}
            for mt in ("raw_r", "G_s", "S_t", "concordance", "mean_log1p_pred"):
                v = np.array([r["cells"][cell].get(mt, np.nan) for r in rows], np.float64)
                st_v = np.array([float(np.nansum(W[st] * v) / np.maximum(np.sum(W[st][np.isfinite(v)]), 1e-12)) for st in studies_s])
                cell_out[mt] = float(np.nanmean(st_v))
            pair_out[cell] = cell_out
        ys_summary[pair_name] = pair_out

    result = {
        "cohort": "P1_Xenium_external",
        "provenance": "PROVEN_DISJOINT",
        "n_studies": len(studies_s),
        "n_sections": len(sids),
        "n_halves": len(halves_out),
        "studies": studies_s,
        "study_provenance": P1_STUDY_PROVENANCE,
        "gene_coverage": pair_gene_coverage,
        "nested_loso_cv": nested_info,
        "summary": summary,
        "cp_trained_ridge": cp_summary,
        "contrasts": contrasts,
        "scaling_transfer_dissociation": dissociation,
        "yield_swap": ys_summary,
        "elapsed_s": round(time.time() - t0, 1),
    }
    OUT_PATH.write_text(json.dumps(result, indent=1))
    log(f"P1_ANALYSIS_DONE elapsed={result['elapsed_s']}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
