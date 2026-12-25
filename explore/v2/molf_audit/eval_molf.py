#!/usr/bin/env python3
"""Head-to-head evaluation of MoLF (ICML 2026) vs our public & same-section models
on all 39 Partition E external Xenium sections (8 unseen studies).

Evaluates on the EXACT same held-out evaluation halves (far0, far1) and exact (section, half, gene)
intersections, reporting:
  - Raw Pearson r (split-half and full-count on normalized log1p-CP100 and native log1p)
  - Split-half noise-corrected Pearson r
  - Rescaled MSE & R^2 (z-scored, non-negative affine rescaled, and native log1p uncalibrated)
  - Equal-study-weight aggregation under BOTH:
      (1) Connected-component donor/glass-slide block grouping (PROTOCOL_V2.md)
      (2) Historical patient grouping (confirm.py / final.py / finetuned.py)
  - Exact sign-flip p-values (two-sided & one-sided), 95% bootstrap CIs, LOSO ranges.
"""
import argparse
import io
import json
import sys
import tarfile
import zlib
from pathlib import Path

import numpy as np
import torch
import yaml
from scipy import sparse

ROOT = Path(__file__).resolve().parents[3]  # morphot_flow/
sys.path.insert(0, str(ROOT / "explore/vm"))

import confirm  # noqa: E402
import home  # noqa: E402
import ladder as L  # noqa: E402

NEW_DIR = ROOT / "local/explore/new"
RUNS_DIR = ROOT / "local/explore/runs23dec"
MANIFEST_V2 = ROOT / "explore/v2/a1_data_audit/manifest.json"
AUDIT_DIR = Path(__file__).resolve().parent


def pearson_cols(A, B):
    """Column-wise Pearson correlation in float64."""
    A = np.asarray(A, dtype=np.float64)
    B = np.asarray(B, dtype=np.float64)
    Ac = A - A.mean(axis=0, keepdims=True)
    Bc = B - B.mean(axis=0, keepdims=True)
    d = np.sqrt((Ac * Ac).sum(axis=0) * (Bc * Bc).sum(axis=0))
    return np.where(d > 1e-12, (Ac * Bc).sum(axis=0) / np.maximum(d, 1e-12), 0.0)


def zscore_cols(X):
    X = np.asarray(X, dtype=np.float64)
    Xc = X - X.mean(axis=0, keepdims=True)
    sd = np.sqrt((Xc * Xc).mean(axis=0, keepdims=True))
    return np.where(sd > 1e-12, Xc / np.maximum(sd, 1e-12), 0.0)


def compute_mse_r2(pred, target):
    """Return per-gene:
    - mse_z, r2_z: z-scored pred vs z-scored target (unit variance rescaling)
    - mse_pos_affine, r2_pos_affine: non-negative slope affine rescaling on standardized target
      (equals 1 - max(r,0)^2 and max(r,0)^2; strictly penalizes negative correlations!)
    - mse_native, r2_native: direct uncalibrated MSE & R^2 on raw scale
    """
    pred = np.asarray(pred, dtype=np.float64)
    target = np.asarray(target, dtype=np.float64)

    # Z-scored (mean 0, var 1 per gene)
    pz = zscore_cols(pred)
    tz = zscore_cols(target)
    mse_z = ((pz - tz) ** 2).mean(axis=0)
    r2_z = 1.0 - mse_z

    # Optimal non-negative linear rescaling on standardized target: min_{a>=0} E[(tz - a*pz)^2] = 1 - max(r, 0)^2
    r = pearson_cols(pred, target)
    r_pos = np.maximum(r, 0.0)
    r2_pos_affine = r_pos ** 2
    mse_pos_affine = 1.0 - r2_pos_affine

    # Native uncalibrated scale
    mse_native = ((pred - target) ** 2).mean(axis=0)
    var_native = np.maximum(target.var(axis=0), 1e-12)
    r2_native = 1.0 - mse_native / var_native

    return {
        "mse_z": mse_z,
        "r2_z": r2_z,
        "mse_pos_affine": mse_pos_affine,
        "r2_pos_affine": r2_pos_affine,
        "mse_native": mse_native,
        "r2_native": r2_native,
    }


def build_cc_blocks(manifest_path=MANIFEST_V2):
    """Build connected-component donor/glass-slide blocks per PROTOCOL_V2.md §3."""
    man = json.loads(Path(manifest_path).read_text())
    ext = [r for r in man["retained_sections"] if r["sets"] == "external (gate keep)"]
    by_study = {}
    for r in ext:
        by_study.setdefault(r["study"], []).append(r)

    sec_to_block = {}
    study_blocks = {}
    for st, rows in by_study.items():
        n = len(rows)
        adj = [set() for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                same_donor = rows[i]["donor"] not in (None, "", "None") and rows[i]["donor"] == rows[j]["donor"]
                same_slide = rows[i]["glass_slide_key"] not in (None, "", "None") and rows[i]["glass_slide_key"] == rows[j]["glass_slide_key"]
                if same_donor or same_slide:
                    adj[i].add(j)
                    adj[j].add(i)
        seen = set()
        comps = []
        for i in range(n):
            if i not in seen:
                q = [i]
                comp = []
                seen.add(i)
                while q:
                    u = q.pop()
                    comp.append(rows[u]["id"])
                    for v in adj[u]:
                        if v not in seen:
                            seen.add(v)
                            q.append(v)
                comp = sorted(comp)
                comps.append(comp)
                bname = f"{st}|CC:{'+'.join(comp)}"
                for sid in comp:
                    sec_to_block[sid] = bname
        study_blocks[st] = comps
    return sec_to_block, study_blocks


def average_hierarchy(items):
    """Equal study weight: genes -> halves -> sections -> group (block/patient) -> studies.
    items: list of (study, group, section_id, value)
    Returns {study: mean_value}
    """
    tree = {}
    for st, grp, sid, val in items:
        if np.isfinite(val):
            tree.setdefault(st, {}).setdefault(grp, {}).setdefault(sid, []).append(float(val))
    return {
        st: float(np.mean([np.mean([np.mean(halves) for halves in secs.values()]) for secs in grps.values()]))
        for st, grps in tree.items()
    }


def signflip_exact(d):
    """Exact sign-flip test on study differences d. Returns (p_one_sided_gt0, p_two_sided)."""
    d = np.asarray(d, dtype=np.float64)
    n = len(d)
    signs = 1 - 2 * ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1)
    sums = signs @ d
    obs = d.sum()
    p_one = float((sums >= obs - 1e-12).mean())
    p_two = float((np.abs(sums) >= abs(obs) - 1e-12).mean())
    return p_one, p_two


def boot_ci(vals, draws=10000, seed=0):
    vals = np.asarray(vals, dtype=np.float64)
    idx = np.random.default_rng(seed).integers(len(vals), size=(draws, len(vals)))
    means = vals[idx].mean(axis=1)
    return [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]


def contrast_stats(a_by_study, b_by_study, studies):
    a = np.array([a_by_study[s] for s in studies], dtype=np.float64)
    b = np.array([b_by_study[s] for s in studies], dtype=np.float64)
    d = a - b
    p_one, p_two = signflip_exact(d)
    loso = [float(np.delete(d, i).mean()) for i in range(len(studies))]
    ratio = float(a.mean() / b.mean()) if abs(b.mean()) > 1e-9 else float("nan")
    return {
        "mean_a": float(a.mean()),
        "mean_b": float(b.mean()),
        "diff": float(d.mean()),
        "diff_ci95": boot_ci(d),
        "ratio_a_over_b": ratio,
        "wins_a_gt_b": int((d > 0).sum()),
        "n_studies": len(studies),
        "p_one_sided": p_one,
        "p_two_sided": p_two,
        "loso_diff": [min(loso), max(loso)],
    }


def load_archived_baselines(keep_ids):
    """Load exact per-gene correlations from local H21 (o_new) and H24 (h24) archives."""
    o_new = {}
    h24 = {}
    with tarfile.open(RUNS_DIR / "method_runs.tgz") as tf:
        members = {Path(m.name).name: m for m in tf.getmembers() if "o_new/" in m.name}
        scales = json.loads(tf.extractfile(members["scales.json"]).read().decode())
        for sid in keep_ids:
            z = np.load(io.BytesIO(tf.extractfile(members[f"{sid}.npz"]).read()))
            o_new[sid] = {k: z[k] for k in z.files}
    with tarfile.open(RUNS_DIR / "last_runs.tar") as tf:
        for sid in keep_ids:
            z = np.load(io.BytesIO(tf.extractfile(f"w/h24/{sid}.npz").read()))
            h24[sid] = {k: z[k] for k in z.files}
    return o_new, h24, scales


def precompute_hest_public_weights(T_hest, candidate_genes, alpha=1e6):
    """Precompute single-penalty HEST pooled ridge weights ONCE for all candidate genes."""
    who = list(T_hest)
    groups = {}
    for g in candidate_genes:
        ids = tuple(i for i in who if g in T_hest[i]["col"])
        if ids:
            groups.setdefault(ids, []).append(g)
    eye = torch.eye(512, dtype=L.F) * alpha
    W_map = {}
    for ids, gs in groups.items():
        A = sum(T_hest[i]["gram"] for i in ids) + eye
        C = sum(T_hest[i]["cross"][:, [T_hest[i]["col"][g] for g in gs]] for i in ids)
        W = torch.linalg.solve(A, C).numpy()  # (512, len(gs))
        for k, g in enumerate(gs):
            W_map[g] = W[:, k]
    return W_map


def fit_within_ridge_fast(Z_tr_t, Y_tr_t, Z_te_t, alpha=1e5):
    """Single-penalty same-section ridge fit."""
    z = L.centre(Z_tr_t)
    y = L.zscore(Y_tr_t)
    A = z.T @ z + alpha * torch.eye(z.shape[1], dtype=L.F)
    W = torch.linalg.solve(A, z.T @ y)
    return (L.centre(Z_te_t) @ W).numpy()


def pseudo_spot_aggregate(um_te, Y_raw_te, pred_dict, bin_um=100.0, min_cells=3, min_bins=20):
    """Spatially aggregate held-out te cells into 100 um x 100 um pseudo-Visium spots
    to test whether eliminating single-cell count sparsity closes the cross-study gap.
    """
    gx = np.floor(um_te[:, 0] / bin_um).astype(np.int64)
    gy = np.floor(um_te[:, 1] / bin_um).astype(np.int64)
    keys = gx * 1_000_000 + gy
    _, inv, counts = np.unique(keys, return_inverse=True, return_counts=True)
    valid_mask = counts >= min_cells
    n_b = int(valid_mask.sum())
    if n_b < min_bins:
        return None
    remap = np.full(len(counts), -1, dtype=np.int64)
    remap[valid_mask] = np.arange(n_b)
    cell_bin = remap[inv]
    keep_c = cell_bin >= 0
    cb = cell_bin[keep_c]
    bin_counts = counts[valid_mask].astype(np.float64)[:, None]

    # Fast CSR indicator matrix multiply instead of slow 2D np.add.at
    n_keep = int(keep_c.sum())
    M = sparse.csr_matrix((np.ones(n_keep, dtype=np.float64), (cb, np.arange(n_keep))), shape=(n_b, n_keep))
    Y_spot = M @ Y_raw_te[keep_c].astype(np.float64)
    y_spot_log1p = np.log1p(Y_spot)
    y_spot_norm = np.log1p(100.0 * Y_spot / np.maximum(Y_spot.sum(axis=1, keepdims=True), 1.0))

    out = {"n_bins": n_b, "median_cells_per_bin": float(np.median(counts[valid_mask])), "r_spot_norm": {}, "r_spot_log1p": {}}
    for k, P in pred_dict.items():
        Ps = (M @ P[keep_c].astype(np.float64)) / bin_counts
        out["r_spot_norm"][k] = float(pearson_cols(Ps, y_spot_norm).mean())
        out["r_spot_log1p"][k] = float(pearson_cols(Ps, y_spot_log1p).mean())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--preds_dir", required=True, help="Local directory containing unpacked molf_preds/")
    ap.add_argument("--genes_yaml", required=True, help="Path to Hallmark_n_HVG50_genes.yaml")
    ap.add_argument("--out_json", default=str(AUDIT_DIR / "results.json"))
    ap.add_argument("--out_per_sec", default=str(AUDIT_DIR / "per_section_details.json"))
    args = ap.parse_args()

    preds_dir = Path(args.preds_dir)
    molf_genes = yaml.safe_load(Path(args.genes_yaml).read_text())["genes"]
    molf_idx = {g: i for i, g in enumerate(molf_genes)}
    assert len(molf_genes) == 1386

    keep_ids = json.loads((NEW_DIR / "gate.json").read_text())["keep"]
    assert len(keep_ids) == 39

    sec_to_cc, study_blocks = build_cc_blocks()
    o_new, h24, scales = load_archived_baselines(keep_ids)
    T_hest = home.sums(confirm.ENC)
    print("Precomputing HEST pooled public ridge weights once for MoLF 1,386 genes...", flush=True)
    W_pub_map = precompute_hest_public_weights(T_hest, molf_genes, alpha=float(L.ALPHAS[5]))
    print(f"Precomputed {len(W_pub_map)} HEST public gene weight vectors.", flush=True)

    # MoLF prediction variants to evaluate
    molf_variants = [
        "molf_s0_matched",
        "molf_s1_matched",
        "molf_ens_matched",
        "molf_s0_matched_s1",
        "molf_s1_matched_s1",
        "molf_ens_matched_s1",
        "molf_s0_matched_g3",
        "molf_s1_matched_g3",
        "molf_ens_matched_g3",
        "molf_s0_matched_spatial",
        "molf_s1_matched_spatial",
        "molf_ens_matched_spatial",
        "molf_s0_unknown",
        "molf_s1_unknown",
        "molf_ens_unknown",
    ]
    baseline_arms = [
        "frozen_public",
        "mlp_public",
        "lora_public",
        "frozen_ridge_300",
        "frozen_both_300",
        "lora_ridge_300",
        "frozen_within",
        "lora_within",
    ]

    def load_all_molf_preds(sid):
        out = {}
        for suf in ("matched", "matched_s1", "matched_g3", "matched_spatial", "unknown"):
            p0 = np.load(preds_dir / f"split0_{suf}" / f"{sid}.npy").astype(np.float32)
            p1 = np.load(preds_dir / f"split1_{suf}" / f"{sid}.npy").astype(np.float32)
            out[f"molf_s0_{suf}"] = p0
            out[f"molf_s1_{suf}"] = p1
            out[f"molf_ens_{suf}"] = 0.5 * (p0 + p1)
        return out

    # Collectors: rows of per-(section, half) scores
    h2h_rows = []         # Exact (section, half, gene) intersection of MoLF 1386 & HEST rel>=0.10
    all_rel_rows = []     # All (panel ∩ MoLF 1386) with rel >= 0.10 (regardless of HEST)
    all_unfilt_rows = []  # All (panel ∩ MoLF 1386) with nonzero test variance
    spot_rows = []        # 100 um pseudo-Visium spatial spot aggregation check
    max_ridge_verify_diff = 0.0

    for sid in keep_ids:
        info = json.loads((NEW_DIR / f"x/{sid}.json").read_text())
        cells = np.load(NEW_DIR / f"x/{sid}.cells.npz")
        keep_mask = ~cells["dense"]
        Y_raw = sparse.load_npz(NEW_DIR / f"x/{sid}.counts.npz")[np.flatnonzero(keep_mask)].toarray()
        B_raw_cnt = np.random.default_rng([zlib.crc32(sid.encode()), 9]).binomial(Y_raw, 0.5)
        y_norm = L.scale(Y_raw).astype(np.float64)
        B_norm = L.scale(B_raw_cnt).astype(np.float64)
        C_norm = L.scale(Y_raw - B_raw_cnt).astype(np.float64)
        y_log1p = np.log1p(Y_raw.astype(np.float64))
        B_log1p = np.log1p(B_raw_cnt.astype(np.float64))
        C_log1p = np.log1p((Y_raw - B_raw_cnt).astype(np.float64))
        genes_list = [str(g) for g in cells["genes"]]
        s = dict(
            id=sid,
            study=info["study"],
            organ=info["organ"],
            um=cells["um"][keep_mask],
            genes=genes_list,
            col={g: j for j, g in enumerate(genes_list)},
            patient=f"{info['study']}|{info['patient']}",
            Z=torch.tensor(np.load(NEW_DIR / f"features/{confirm.ENC}/{sid}.npy")[keep_mask]).to(L.F),
            y=torch.tensor(y_norm, dtype=torch.float32),
        )

        # Load all MoLF variant predictions for this section once
        preds = load_all_molf_preds(sid)
        for v, arr in preds.items():
            assert arr.shape == (len(y_norm), 1386), f"{sid} {v}: shape {arr.shape} != {(len(y_norm), 1386)}"
            assert np.isfinite(arr).all(), f"{sid} {v}: non-finite values"

        study = s["study"]
        cc_block = sec_to_cc[sid]
        hist_pat = s["patient"]

        for h, (tr, te) in enumerate(L.halves(s, "far")):
            if min(len(tr), len(te)) < L.MIN_TEST:
                continue
            on = o_new[sid]
            h2 = h24[sid]
            if f"{h}|genes" not in on:
                continue

            # Exact H21/H24 gene list and reliabilities
            base_genes = [str(g) for g in on[f"{h}|genes"]]
            h24_genes = [str(g) for g in h2[f"shift|{h}|genes"]]
            assert base_genes == h24_genes, f"{sid} h{h}: o_new vs h24 gene mismatch"
            rel_base = on[f"{h}|rel"].astype(np.float64)

            # Verify our freshly computed B_norm/C_norm reliability matches stored o_new exactly
            col_base = [s["col"][g] for g in base_genes]
            rel_check = pearson_cols(B_norm[te][:, col_base], C_norm[te][:, col_base])
            assert np.abs(rel_check - rel_base).max() < 1e-5, f"{sid} h{h}: rel mismatch"

            # 1) Exact head-to-head intersection: base_genes ∩ molf_genes
            ix_b = [i for i, g in enumerate(base_genes) if g in molf_idx]
            h2h_genes = [base_genes[i] for i in ix_b]
            h2h_s_col = [s["col"][g] for g in h2h_genes]
            h2h_m_col = [molf_idx[g] for g in h2h_genes]
            h2h_rel = rel_base[ix_b]
            h2h_rt = np.sqrt(h2h_rel)

            # Direct frozen ridge predictions on h2h_genes (for MSE/R^2 + exact verification against o_new)
            W_pub_mat = np.column_stack([W_pub_map[g] for g in h2h_genes])  # (512, G)
            Z_te_c = L.centre(s["Z"][te]).numpy()
            P_fpub = Z_te_c @ W_pub_mat
            P_fwth = fit_within_ridge_fast(s["Z"][tr], s["y"][tr][:, h2h_s_col].to(L.F), s["Z"][te], alpha=float(L.ALPHAS[scales["within"]]))
            r_fpub_direct = 0.5 * (pearson_cols(P_fpub, B_norm[te][:, h2h_s_col]) + pearson_cols(P_fpub, C_norm[te][:, h2h_s_col]))
            r_fwth_direct = 0.5 * (pearson_cols(P_fwth, B_norm[te][:, h2h_s_col]) + pearson_cols(P_fwth, C_norm[te][:, h2h_s_col]))
            d_pub = float(np.abs(r_fpub_direct - on[f"{h}|r|public"][0, ix_b]).max())
            d_wth = float(np.abs(r_fwth_direct - on[f"{h}|r|within"][scales["within"], ix_b]).max())
            max_ridge_verify_diff = max(max_ridge_verify_diff, d_pub, d_wth)
            assert max(d_pub, d_wth) < 1e-5, f"{sid} h{h}: ridge verification failed: {d_pub}, {d_wth}"

            # Native log1p(Y) within-section ridge reference on same h2h_genes
            P_fwth_log1p = fit_within_ridge_fast(s["Z"][tr], torch.tensor(y_log1p[tr][:, h2h_s_col], dtype=L.F), s["Z"][te], alpha=float(L.ALPHAS[scales["within"]]))
            rel_log1p_h2h = pearson_cols(B_log1p[te][:, h2h_s_col], C_log1p[te][:, h2h_s_col])

            row = {
                "id": sid,
                "study": study,
                "organ": s["organ"],
                "cc_block": cc_block,
                "hist_patient": hist_pat,
                "half": h,
                "n_train": int(len(tr)),
                "n_test": int(len(te)),
                "n_genes_h2h": int(len(h2h_genes)),
                "median_rel_h2h": float(np.median(h2h_rel)),
                "arms": {},
            }

            # Store baseline arms from archived o_new and h24
            archived_raw = {
                "frozen_public": on[f"{h}|r|public"][0, ix_b],
                "frozen_within": on[f"{h}|r|within"][scales["within"], ix_b],
                "frozen_ridge_300": on[f"{h}|r|ridge_300"][scales["ridge_300"], ix_b],
                "frozen_both_300": on[f"{h}|r|both_300"][scales["both_300"], ix_b],
                "lora_public": h2[f"shift|{h}|r|public"][0, ix_b],
                "lora_within": h2[f"shift|{h}|r|within"][scales["within"], ix_b],
                "lora_ridge_300": h2[f"shift|{h}|r|ridge_300"][scales["ridge_300"], ix_b],
                "mlp_public": h2[f"mlp|{h}|public"][ix_b],
            }
            for arm_name, r_half in archived_raw.items():
                arm_d = {
                    "r_raw": float(r_half.mean()),
                    "r_corr": float((r_half / h2h_rt).mean()),
                }
                if arm_name == "frozen_public":
                    mr = compute_mse_r2(P_fpub, y_norm[te][:, h2h_s_col])
                    arm_d.update({
                        "r_full_norm": float(pearson_cols(P_fpub, y_norm[te][:, h2h_s_col]).mean()),
                        "r_full_log1p": float(pearson_cols(P_fpub, y_log1p[te][:, h2h_s_col]).mean()),
                        "mse_z": float(mr["mse_z"].mean()),
                        "r2_z": float(mr["r2_z"].mean()),
                        "mse_pos_affine": float(mr["mse_pos_affine"].mean()),
                        "r2_pos_affine": float(mr["r2_pos_affine"].mean()),
                    })
                elif arm_name == "frozen_within":
                    mr = compute_mse_r2(P_fwth, y_norm[te][:, h2h_s_col])
                    arm_d.update({
                        "r_full_norm": float(pearson_cols(P_fwth, y_norm[te][:, h2h_s_col]).mean()),
                        "r_full_log1p": float(pearson_cols(P_fwth, y_log1p[te][:, h2h_s_col]).mean()),
                        "r_full_log1p_native_fit": float(pearson_cols(P_fwth_log1p, y_log1p[te][:, h2h_s_col]).mean()),
                        "mse_z": float(mr["mse_z"].mean()),
                        "r2_z": float(mr["r2_z"].mean()),
                        "mse_pos_affine": float(mr["mse_pos_affine"].mean()),
                        "r2_pos_affine": float(mr["r2_pos_affine"].mean()),
                    })
                row["arms"][arm_name] = arm_d

            # Score all MoLF variants on the EXACT same h2h_genes
            for v in molf_variants:
                P_m = preds[v][te][:, h2h_m_col].astype(np.float64)
                r_half = 0.5 * (pearson_cols(P_m, B_norm[te][:, h2h_s_col]) + pearson_cols(P_m, C_norm[te][:, h2h_s_col]))
                r_full_n = pearson_cols(P_m, y_norm[te][:, h2h_s_col])
                r_full_l = pearson_cols(P_m, y_log1p[te][:, h2h_s_col])
                r_half_l = 0.5 * (pearson_cols(P_m, B_log1p[te][:, h2h_s_col]) + pearson_cols(P_m, C_log1p[te][:, h2h_s_col]))
                ok_l = rel_log1p_h2h >= 0.10
                mr_norm = compute_mse_r2(P_m, y_norm[te][:, h2h_s_col])
                mr_log1p = compute_mse_r2(P_m, y_log1p[te][:, h2h_s_col])
                row["arms"][v] = {
                    "r_raw": float(r_half.mean()),
                    "r_corr": float((r_half / h2h_rt).mean()),
                    "r_full_norm": float(r_full_n.mean()),
                    "r_full_log1p": float(r_full_l.mean()),
                    "r_corr_log1p": float((r_half_l[ok_l] / np.sqrt(rel_log1p_h2h[ok_l])).mean()) if ok_l.sum() >= 5 else float("nan"),
                    "mse_z": float(mr_norm["mse_z"].mean()),
                    "r2_z": float(mr_norm["r2_z"].mean()),
                    "mse_pos_affine": float(mr_norm["mse_pos_affine"].mean()),
                    "r2_pos_affine": float(mr_norm["r2_pos_affine"].mean()),
                    "mse_native_log1p": float(mr_log1p["mse_native"].mean()),
                    "r2_native_log1p": float(mr_log1p["r2_native"].mean()),
                    "r2_pos_affine_log1p": float(mr_log1p["r2_pos_affine"].mean()),
                }

            h2h_rows.append(row)

            # 1b) 100 um pseudo-Visium spot aggregation on exact same te cells & h2h_genes
            sp = pseudo_spot_aggregate(
                s["um"][te],
                Y_raw[te][:, h2h_s_col],
                {
                    "molf_ens_matched": preds["molf_ens_matched"][te][:, h2h_m_col].astype(np.float64),
                    "molf_s0_matched": preds["molf_s0_matched"][te][:, h2h_m_col].astype(np.float64),
                    "frozen_public": P_fpub,
                    "frozen_within": P_fwth,
                    "frozen_within_log1p": P_fwth_log1p,
                },
                bin_um=100.0,
                min_cells=3,
                min_bins=20,
            )
            if sp is not None:
                spot_rows.append({
                    "id": sid, "study": study, "cc_block": cc_block, "hist_patient": hist_pat, "half": h,
                    **sp,
                })

            # 2) All-overlap (panel ∩ MoLF_1386), regardless of HEST membership
            ov = [(j, molf_idx[g], g) for j, g in enumerate(s["genes"]) if g in molf_idx]
            ov_s = [x[0] for x in ov]
            ov_m = [x[1] for x in ov]
            ov_rel = pearson_cols(B_norm[te][:, ov_s], C_norm[te][:, ov_s])
            ok_ov = ov_rel >= 0.10
            nz_ov = y_norm[te][:, ov_s].std(axis=0) > 1e-12

            for v_key in ("molf_s0_matched", "molf_s1_matched", "molf_ens_matched", "molf_ens_unknown"):
                P_ov = preds[v_key][te][:, ov_m].astype(np.float64)
                rh_ov = 0.5 * (pearson_cols(P_ov, B_norm[te][:, ov_s]) + pearson_cols(P_ov, C_norm[te][:, ov_s]))
                rf_ov = pearson_cols(P_ov, y_norm[te][:, ov_s])
                rl_ov = pearson_cols(P_ov, y_log1p[te][:, ov_s])
                if ok_ov.sum() >= 5:
                    all_rel_rows.append({
                        "id": sid, "study": study, "cc_block": cc_block, "hist_patient": hist_pat, "half": h,
                        "arm": v_key, "n_genes": int(ok_ov.sum()),
                        "r_raw": float(rh_ov[ok_ov].mean()),
                        "r_corr": float((rh_ov[ok_ov] / np.sqrt(ov_rel[ok_ov])).mean()),
                        "r_full_norm": float(rf_ov[ok_ov].mean()),
                        "r_full_log1p": float(rl_ov[ok_ov].mean()),
                    })
                all_unfilt_rows.append({
                    "id": sid, "study": study, "cc_block": cc_block, "hist_patient": hist_pat, "half": h,
                    "arm": v_key, "n_genes": int(nz_ov.sum()),
                    "r_raw": float(rh_ov[nz_ov].mean()),
                    "r_full_norm": float(rf_ov[nz_ov].mean()),
                    "r_full_log1p": float(rl_ov[nz_ov].mean()),
                })
        print(f"  scored {sid} ({study})", flush=True)

    print(f"Verified direct ridge vs archived o_new max_abs_diff = {max_ridge_verify_diff:.2e}")

    studies = sorted({r["study"] for r in h2h_rows})
    assert len(studies) == 8

    all_arms = molf_variants + baseline_arms
    metrics_list = [
        "r_corr", "r_raw", "r_full_norm", "r_full_log1p",
        "mse_z", "r2_z", "mse_pos_affine", "r2_pos_affine",
        "mse_native_log1p", "r2_native_log1p", "r2_pos_affine_log1p",
        "r_corr_log1p", "r_full_log1p_native_fit",
    ]

    summary = {}
    for grouping_name, grp_field in (("cc_block", "cc_block"), ("hist_patient", "hist_patient")):
        grp_out = {"arms": {}, "contrasts": {}, "by_study": {}}
        for metric in metrics_list:
            grp_out["arms"][metric] = {}
            grp_out["by_study"][metric] = {}
            for arm in all_arms:
                items = [
                    (r["study"], r[grp_field], r["id"], r["arms"][arm][metric])
                    for r in h2h_rows
                    if arm in r["arms"] and metric in r["arms"][arm] and np.isfinite(r["arms"][arm][metric])
                ]
                if not items:
                    continue
                by_st = average_hierarchy(items)
                if len(by_st) == len(studies):
                    vals = [by_st[st] for st in studies]
                    grp_out["arms"][metric][arm] = {
                        "mean": float(np.mean(vals)),
                        "sd": float(np.std(vals, ddof=1)),
                        "ci95": boot_ci(vals),
                        "min": float(np.min(vals)),
                        "max": float(np.max(vals)),
                    }
                    grp_out["by_study"][metric][arm] = by_st

        # Key head-to-head contrasts
        key_pairs = [
            ("frozen_within_vs_molf_ens", "frozen_within", "molf_ens_matched"),
            ("frozen_within_vs_molf_s0", "frozen_within", "molf_s0_matched"),
            ("frozen_within_vs_molf_s1", "frozen_within", "molf_s1_matched"),
            ("lora_within_vs_molf_ens", "lora_within", "molf_ens_matched"),
            ("frozen_public_vs_molf_ens", "frozen_public", "molf_ens_matched"),
            ("frozen_public_vs_molf_s0", "frozen_public", "molf_s0_matched"),
            ("mlp_public_vs_molf_ens", "mlp_public", "molf_ens_matched"),
            ("lora_public_vs_molf_ens", "lora_public", "molf_ens_matched"),
            ("frozen_ridge300_vs_molf_ens", "frozen_ridge_300", "molf_ens_matched"),
            ("molf_ens_matched_vs_unknown", "molf_ens_matched", "molf_ens_unknown"),
            ("molf_ens_s5_vs_s1", "molf_ens_matched", "molf_ens_matched_s1"),
            ("molf_ens_g3_vs_g2", "molf_ens_matched_g3", "molf_ens_matched"),
            ("molf_ens_spatial_vs_orig", "molf_ens_matched_spatial", "molf_ens_matched"),
            ("frozen_within_vs_frozen_public", "frozen_within", "frozen_public"),
            ("lora_within_vs_lora_public", "lora_within", "lora_public"),
        ]
        for metric in ("r_corr", "r_raw", "r_full_norm", "r_full_log1p", "r2_pos_affine", "mse_z"):
            grp_out["contrasts"][metric] = {}
            for cname, a_arm, b_arm in key_pairs:
                bs = grp_out["by_study"].get(metric, {})
                if a_arm in bs and b_arm in bs:
                    grp_out["contrasts"][metric][cname] = contrast_stats(bs[a_arm], bs[b_arm], studies)

        # Also test MoLF > 0 directly
        for metric in ("r_corr", "r_raw", "r_full_norm", "r_full_log1p"):
            zero = {st: 0.0 for st in studies}
            for arm in ("molf_ens_matched", "molf_s0_matched", "molf_s1_matched", "molf_ens_unknown"):
                bs = grp_out["by_study"].get(metric, {})
                if arm in bs:
                    grp_out["contrasts"][metric][f"{arm}_vs_zero"] = contrast_stats(bs[arm], zero, studies)

        summary[grouping_name] = grp_out

    # All-overlap summaries (not restricted to HEST genes)
    overlap_summary = {}
    for label, rows_src, mlist in (
        ("all_overlap_rel010", all_rel_rows, ("r_corr", "r_raw", "r_full_norm", "r_full_log1p")),
        ("all_overlap_unfiltered", all_unfilt_rows, ("r_raw", "r_full_norm", "r_full_log1p")),
    ):
        overlap_summary[label] = {}
        for grp_name, grp_field in (("cc_block", "cc_block"), ("hist_patient", "hist_patient")):
            overlap_summary[label][grp_name] = {}
            for arm in ("molf_s0_matched", "molf_s1_matched", "molf_ens_matched", "molf_ens_unknown"):
                overlap_summary[label][grp_name][arm] = {}
                for m in mlist:
                    by_st = average_hierarchy([
                        (r["study"], r[grp_field], r["id"], r[m]) for r in rows_src if r["arm"] == arm
                    ])
                    vals = [by_st[st] for st in studies]
                    overlap_summary[label][grp_name][arm][m] = {
                        "mean": float(np.mean(vals)),
                        "by_study": by_st,
                    }

    # 100 um pseudo-spot summary
    pseudo_spot_summary = {}
    for grp_name, grp_field in (("cc_block", "cc_block"), ("hist_patient", "hist_patient")):
        pseudo_spot_summary[grp_name] = {}
        for mkey in ("r_spot_norm", "r_spot_log1p"):
            pseudo_spot_summary[grp_name][mkey] = {}
            for arm in ("molf_ens_matched", "molf_s0_matched", "frozen_public", "frozen_within", "frozen_within_log1p"):
                by_st = average_hierarchy([
                    (r["study"], r[grp_field], r["id"], r[mkey][arm]) for r in spot_rows
                ])
                if len(by_st) == len(studies):
                    vals = [by_st[st] for st in studies]
                    pseudo_spot_summary[grp_name][mkey][arm] = {
                        "mean": float(np.mean(vals)),
                        "ci95": boot_ci(vals),
                        "by_study": by_st,
                    }

    # Gene count stats per study
    study_meta = {}
    for st in studies:
        srows = [r for r in h2h_rows if r["study"] == st]
        ov_rows = [r for r in all_unfilt_rows if r["study"] == st and r["arm"] == "molf_ens_matched"]
        ov_rel_rows = [r for r in all_rel_rows if r["study"] == st and r["arm"] == "molf_ens_matched"]
        study_meta[st] = {
            "organ": srows[0]["organ"],
            "n_sections": len({r["id"] for r in srows}),
            "n_halves": len(srows),
            "n_cc_blocks": len(study_blocks[st]),
            "cc_blocks": study_blocks[st],
            "n_hist_patients": len({r["hist_patient"] for r in srows}),
            "median_genes_h2h": float(np.median([r["n_genes_h2h"] for r in srows])),
            "median_genes_all_overlap_rel010": float(np.median([r["n_genes"] for r in ov_rel_rows])),
            "median_genes_all_overlap_unfilt": float(np.median([r["n_genes"] for r in ov_rows])),
            "median_rel_h2h": float(np.median([r["median_rel_h2h"] for r in srows])),
        }

    out = {
        "protocol": {
            "cohort": "Partition E (8 unseen external Xenium studies, 39 sections, 78 halves)",
            "molf_repo": "https://github.com/susuhu/MoLF",
            "molf_hf": "https://huggingface.co/HuSusu/MoLF",
            "molf_genes_total": 1386,
            "hest_overlap_external_studies": "0/8 (verified absent from HEST v1.1.0)",
            "max_ridge_verify_diff": max_ridge_verify_diff,
            "studies": studies,
        },
        "study_meta": study_meta,
        "summary": summary,
        "overlap_sensitivity": overlap_summary,
        "pseudo_spot_100um": {
            "n_halves": len(spot_rows),
            "median_bins_per_half": float(np.median([r["n_bins"] for r in spot_rows])) if spot_rows else 0.0,
            "median_cells_per_bin": float(np.median([r["median_cells_per_bin"] for r in spot_rows])) if spot_rows else 0.0,
            "summary": pseudo_spot_summary,
        },
    }
    Path(args.out_json).write_text(json.dumps(out, indent=2))
    Path(args.out_per_sec).write_text(json.dumps(h2h_rows, indent=2))
    print(f"Wrote {args.out_json} and {args.out_per_sec}")

    # Concise console summary
    print("\n=== HEADLINE RESULTS (CC-BLOCK GROUPING, EQUAL STUDY WEIGHT, 8 STUDIES) ===")
    cc = summary["cc_block"]["arms"]
    for arm in [
        "molf_s0_matched_s1", "molf_s0_matched", "molf_s1_matched", "molf_ens_matched",
        "molf_ens_matched_g3", "molf_ens_matched_spatial", "molf_ens_unknown",
        "frozen_public", "mlp_public", "lora_public",
        "frozen_ridge_300", "lora_ridge_300", "frozen_within", "lora_within",
    ]:
        rc = cc["r_corr"].get(arm, {}).get("mean", float("nan"))
        rr = cc["r_raw"].get(arm, {}).get("mean", float("nan"))
        rn = cc["r_full_norm"].get(arm, {}).get("mean", float("nan"))
        rl = cc["r_full_log1p"].get(arm, {}).get("mean", float("nan"))
        r2 = cc["r2_pos_affine"].get(arm, {}).get("mean", float("nan"))
        mz = cc["mse_z"].get(arm, {}).get("mean", float("nan"))
        print(f"  {arm:26s} | r_corr={rc:.4f} | r_raw={rr:.4f} | r_norm={rn:.4f} | r_log1p={rl:.4f} | R2_aff={r2:.4f} | MSE_z={mz:.4f}")

    print("\n=== KEY CONTRASTS (CC-BLOCK, r_corr) ===")
    for k, v in summary["cc_block"]["contrasts"]["r_corr"].items():
        print(f"  {k:32s} | diff={v['diff']:+.4f} CI=[{v['diff_ci95'][0]:+.4f},{v['diff_ci95'][1]:+.4f}] ratio={v['ratio_a_over_b']:.2f}x wins={v['wins_a_gt_b']}/8 p2={v['p_two_sided']:.4f}")


if __name__ == "__main__":
    main()
