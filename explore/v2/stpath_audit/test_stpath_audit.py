"""Unit & integration tests for Phase 2 Stream 2B (STPath + 4-Encoder Audit).

Runs cleanly offline with 0 skips. Verifies:
1. STPath ORF-case mapping & exact gene counts (1,357 L; 1,364 B-V/B-HD/H; 0 Ensembl collisions)
2. STPath organ/tech vocab exactness (catches "Ovary" vs "ovary" case bug)
3. Full-section [0, 100] coordinate rescaling & degenerate-axis guard
4. Exact G_s constant-composition zero, spot-scale invariance, and yield-swap invariance (G_s & S(t) invariant, raw r flips)
5. Linear & spline orthogonal decomposition identity (r == r_shared + r_residual)
6. Zero-leakage LOSO ridge (including training-only PCA-768)
7. Strict provenance separation & zero sealed GSE250346 dependency across stpath_audit/
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
V2 = HERE.parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import audit_config as CFG  # noqa: E402
import metrics as M  # noqa: E402
import stpath_wrapper as SW  # noqa: E402
import vm_analyze_p1 as P1A  # noqa: E402
import vm_analyze_p2 as P2A  # noqa: E402


SYM2ENS_PATH = V2 / "phase1_ledger" / "ref" / "stpath" / "utils_data_symbol2ensembl.json"
P2_DIR = V2 / "visium_prospective"


def _load_gene2id():
    s2g = json.loads(SYM2ENS_PATH.read_text(encoding="utf-8"))
    uniq = sorted(set(s2g.values()))
    g2id = {ens: i + 2 for i, ens in enumerate(uniq)}
    return s2g, g2id


def test_stpath_orf_case_and_exact_p2_gene_counts():
    s2g, g2id = _load_gene2id()
    # Explicit ORF fixes must resolve missing uppercase keys to lowercase-orf keys
    assert "C11ORF96" not in s2g and "C11orf96" in s2g
    assert "C1ORF43" not in s2g and "C1orf43" in s2g

    expectations = [
        ("gstar_lung.json", 1357),
        ("gstar_brca_cytassist.json", 1364),
        ("gstar_brca_hd.json", 1364),
        ("gstar_liver.json", 1364),
    ]
    for fname, expected_n in expectations:
        genes = json.loads((P2_DIR / fname).read_text(encoding="utf-8"))["genes"]
        assert len(genes) == expected_n
        mapped, idx, tids, missing, n_coll = SW.map_genes_exact(genes, s2g, g2id)
        assert len(mapped) == expected_n, f"{fname}: missing={missing}"
        assert missing == []
        assert n_coll == 0
        assert len(set(tids)) == expected_n
        assert all(t >= 2 for t in tids)


def test_organ_and_tech_vocab_completeness():
    for sid, org in CFG.P1_SECTION_ORGAN.items():
        assert org in CFG.STPATH_ORGAN_VOC, f"P1 {sid}: invalid organ {org}"
    for sid, org in CFG.P2_SECTION_ORGAN.items():
        assert org in CFG.STPATH_ORGAN_VOC, f"P2 {sid}: invalid organ {org}"
    for c, tech in CFG.P2_COHORT_TECH.items():
        assert tech in CFG.STPATH_TECH_VOC, f"P2 {c}: invalid tech {tech}"
    assert len(CFG.P1_SECTION_ORGAN) == 39
    assert len(CFG.P2_SECTION_ORGAN) == 33
    # Verify prostate vs breast distinction in B-HD (GSM10279704/705 are Prostate!)
    assert CFG.P2_SECTION_ORGAN["GSM10279703"] == "Breast"
    assert CFG.P2_SECTION_ORGAN["GSM10279704"] == "Prostate"
    assert CFG.P2_SECTION_ORGAN["GSM10279705"] == "Prostate"


def test_full_section_coordinate_rescaling():
    rng = np.random.default_rng(42)
    coords = np.column_stack([rng.uniform(100, 1100, 200), rng.uniform(500, 2500, 200)])
    sc = SW.rescale_coords_full_section(coords, new_max=100.0)
    assert sc.shape == coords.shape
    assert np.allclose(sc.min(axis=0), [0.0, 0.0], atol=1e-5)
    assert np.allclose(sc.max(axis=0), [100.0, 100.0], atol=1e-5)
    # Full-section differs from per-batch subset rescaling
    sub_full = sc[:50]
    sub_batch = SW.rescale_coords_full_section(coords[:50], new_max=100.0)
    assert np.max(np.abs(sub_full - sub_batch)) > 1.0
    # Degenerate axis raises ValueError
    bad = np.column_stack([np.full(10, 5.0), np.arange(10, dtype=float)])
    with pytest.raises(ValueError):
        SW.rescale_coords_full_section(bad)


def test_gs_constant_composition_and_scale_invariance():
    rng = np.random.default_rng(7)
    n, G = 80, 15
    counts = rng.poisson(lam=3.0, size=(n, G)).astype(np.float64)
    p_ref = M.smoothed_reference_composition(rng.poisson(lam=3.0, size=(120, G)), alpha=0.5)

    # 1. Exact zero when prediction composition equals reference
    Q_ref = np.broadcast_to(p_ref[None, :], (n, G))
    assert abs(M.conditional_composition_gain(counts, Q_ref, p_ref)) < 1e-14

    # 2. Exact spot-wise multiplicative scale invariance
    R = np.exp(rng.normal(0, 0.8, size=(n, G)))
    scales = rng.uniform(0.1, 25.0, size=(n, 1))
    g1 = M.conditional_composition_gain(counts, M.composition_from_rates(R), p_ref)
    g2 = M.conditional_composition_gain(counts, M.composition_from_rates(R * scales), p_ref)
    assert abs(g1 - g2) < 1e-13

    # 3. Spatially-matching composition beats shuffled control
    true_q = (counts + 0.5) / (counts.sum(axis=1, keepdims=True) + 0.5 * G)
    res = M.gs_with_controls(counts, true_q * 50.0, p_ref, seed=1)
    assert res["G_s"] > res["G_s_shuf"] + 0.05
    assert res["delta_G_s_spatial"] > 0.05
    assert abs(res["G_s_ref_check"]) < 1e-14
    assert res["G_s_best_T"] >= res["G_s"] - 1e-12


def test_yield_swap_invariance_and_raw_r_flip():
    rng = np.random.default_rng(123)
    n, G = 120, 20
    # True spot total varies strongly across spots; true composition has gene-specific variation
    true_tot = np.exp(rng.normal(2.5, 0.9, size=(n, 1)))
    latent = rng.normal(0, 0.8, size=(n, G))
    true_q = np.exp(latent) / np.exp(latent).sum(axis=1, keepdims=True)
    counts = rng.poisson(true_tot * true_q).astype(np.float64)
    p_ref = M.smoothed_reference_composition(counts.sum(axis=0), alpha=0.5)

    # Model A: GREAT composition (true_q), WRONG/constant yield
    Ra = true_q * 10.0
    pred_a = np.log1p(Ra)
    # Model B: FLAT composition (bad!), GREAT yield (true_tot)
    Rb = np.full((n, G), 1.0 / G) * true_tot
    pred_b = np.log1p(Rb)

    um = rng.uniform(0, 1000, size=(n, 2))
    tables = M.build_alloc_tables(counts, um, np.zeros(n, dtype=np.int64), n_total=400, seed=9)
    ys = M.yield_swap_analysis(counts, pred_a, pred_b, p_ref, tables=tables)

    # G_s and S(t) MUST be strictly invariant to swapping yield!
    assert abs(ys["qA_TA"]["G_s"] - ys["qA_TB"]["G_s"]) < 1e-12
    assert abs(ys["qB_TA"]["G_s"] - ys["qB_TB"]["G_s"]) < 1e-12
    assert abs(ys["qA_TA"]["S_t"] - ys["qA_TB"]["S_t"]) < 1e-10
    assert abs(ys["qB_TA"]["S_t"] - ys["qB_TB"]["S_t"]) < 1e-10
    # Model A beats Model B strongly on G_s and S(t)
    assert ys["qA_TA"]["G_s"] > ys["qB_TB"]["G_s"]
    assert ys["qA_TA"]["S_t"] > ys["qB_TB"]["S_t"]
    # Giving Model A Model B's yield sharply raises raw_r (while G_s & S(t) stay identical!)
    assert ys["qA_TB"]["raw_r"] > ys["qA_TA"]["raw_r"] + 0.1
    # Flat composition + constant yield is strictly constant -> Pearson r is NaN (undefined)
    assert np.isnan(ys["qB_TA"]["raw_r"])
    assert ys["qB_TB"]["raw_r"] > 0.3


def test_linear_and_spline_decomposition_identity():
    rng = np.random.default_rng(99)
    n, G = 150, 12
    D = rng.normal(size=n)
    Y = 0.7 * D[:, None] + 0.3 * np.sin(D)[:, None] + rng.normal(size=(n, G))
    P = 0.5 * D[:, None] + rng.normal(size=(n, G))
    for sm in ("linear", "spline"):
        Q = M.projector_basis(D, smoother=sm)
        d = M.decompose(P, Y, Q)
        gap = np.nanmax(np.abs(d["r"] - d["shared"] - d["residual"]))
        assert gap < 1e-10, f"{sm} identity gap {gap}"


def test_zero_leakage_loso_ridge_and_pca768():
    rng = np.random.default_rng(11)
    studies = ["S0", "S1", "S2", "S3"]
    genes = [f"G{j}" for j in range(12)]
    d = 30
    def make_data(perturb_held=False):
        data = {}
        for k, st in enumerate(studies):
            r_s = np.random.default_rng(100 + k)
            X = r_s.normal(size=(40, d))
            C = r_s.poisson(2.0, size=(40, len(genes))).astype(np.float64)
            if perturb_held and st == "S3":
                X = X * 100.0 + 999.0
                C = C * 50.0 + 7.0
            tot = C.sum(axis=1) + 5.0
            data[st] = P1A.prepare_section_stats(st, X, C, genes, tot)
        return data

    d1 = make_data(perturb_held=False)
    d2 = make_data(perturb_held=True)
    for use_pca in (False, True):
        pick1, info1, (m1, sd1, W1, B1, st1, p1) = P1A.outer_loso_ridge(
            d1, "S3", genes, use_pca768=use_pca, target_mode="log1p", scale_pcs=False
        )
        pick2, info2, (m2, sd2, W2, B2, st2, p2) = P1A.outer_loso_ridge(
            d2, "S3", genes, use_pca768=use_pca, target_mode="log1p", scale_pcs=False
        )
        assert pick1 == pick2
        assert info1["curves"] == info2["curves"]
        assert np.array_equal(m1, m2)
        assert np.array_equal(sd1, sd2)
        assert np.array_equal(W1, W2)
        assert np.array_equal(B1, B2)
        assert np.array_equal(st1, st2)

    # Also test PCA subspace dimensionality reduction when d > pca_dim
    d_big = {st: P1A.prepare_section_stats(st, rng.normal(size=(30, 20)), rng.poisson(2.0, size=(30, 6)).astype(float), [f"G{j}" for j in range(6)], np.full(30, 20.0)) for st in studies[:3]}
    proj, rank, k = P1A._weighted_pca_basis(d_big, pca_dim=8, return_info=True)
    assert proj.shape == (20, 8)
    assert k == 8 and rank >= 8
    assert np.allclose(proj.T @ proj, np.eye(8), atol=1e-10)


def test_p1_public_ridge_log1p_intercept_restores_scale():
    rng = np.random.default_rng(31)
    genes = [f"G{j}" for j in range(8)]
    d = 12
    # Strong gene-specific positive mean offsets on log1p scale
    lam_genes = np.array([0.2, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 20.0])
    data = {}
    for k, st in enumerate(["S0", "S1", "S2"]):
        rs = np.random.default_rng(200 + k)
        X = rs.normal(loc=0.5, scale=1.0, size=(60, d))
        C = rs.poisson(lam=lam_genes[None, :], size=(60, len(genes))).astype(np.float64)
        tot = C.sum(axis=1) + 10.0
        data[st] = P1A.prepare_section_stats(st, X, C, genes, tot)
    m, sd, W, B, _, _ = P1A.fit_public_ridge(data, genes, [(10.0, 10.0)], target_mode="log1p")
    # Evaluate on pooled training X -> mean prediction MUST equal study-equal mean log1p(C)
    expected_mu_y = np.mean([data[st]["y_mean"][:, 0] for st in data], axis=0)
    expected_mu_x = np.mean([data[st]["mean"] for st in data], axis=0)
    pred_at_mux = ((expected_mu_x - m) / sd) @ W[0, 0] + B[0, 0]
    assert np.allclose(pred_at_mux, expected_mu_y, atol=1e-10)
    # Z-score mode has strictly zero intercept
    _, _, _, Bz, _, _ = P1A.fit_public_ridge(data, genes, [(10.0, 10.0)], target_mode="zscore")
    assert np.allclose(Bz, 0.0)


def test_pca768_centered_unscaled_and_rank_cap():
    rng = np.random.default_rng(55)
    # Create deliberately low-rank matrix (rank = 25) with > 768 dims
    n, d, r_true = 80, 800, 25
    U = rng.normal(size=(n, r_true))
    V = rng.normal(size=(r_true, d))
    X = U @ V  # rank <= 25 << 768
    Y_raw = rng.normal(size=(n, 5))
    Y_cp = rng.normal(size=(n, 5))
    tr = np.arange(n) < 60
    te = ~tr
    other = np.linspace(0, 2000, n)

    # 1. Public ridge PCA basis caps rank < 768 and sets sd == 1.0 (unscaled PCs!)
    data = {
        "S0": P1A.prepare_section_stats("S0", X[:30], rng.poisson(2.0, (30, 5)).astype(float), [f"G{j}" for j in range(5)], np.full(30, 20.0)),
        "S1": P1A.prepare_section_stats("S1", X[30:60], rng.poisson(2.0, (30, 5)).astype(float), [f"G{j}" for j in range(5)], np.full(30, 20.0)),
    }
    proj, rank, k = P1A._weighted_pca_basis(data, pca_dim=768, return_info=True)
    assert rank <= r_true and k == rank and k < 768
    _, sd_pc, _, _, _, _ = P1A.fit_public_ridge(data, [f"G{j}" for j in range(5)], [(10.0, 10.0)], proj=proj, target_mode="log1p", scale_pcs=False)
    assert np.allclose(sd_pc, 1.0), "Centered PCA must NOT divide PCs by their std!"

    # 2. Local P1 & P2 PCA-768 log rank < 768 and return finite predictions with zero leak from te
    rlog_p1 = []
    pr1, _, lr1, _ = P1A.local_same_section_ridge(X, Y_raw, Y_cp, tr, te, other, pca768=True, rank_log=rlog_p1, tag="t")
    assert np.isfinite(pr1).all() and len(rlog_p1) > 0 and all(ev["rank"] <= r_true for ev in rlog_p1)
    assert lr1 in P1A.LAM_LOCAL_PCA

    rlog_p2 = []
    pr2, lr2 = P2A.ridge_direction_gpu_or_cpu(X, Y_raw, tr, te, other, pca768=True, rank_log=rlog_p2, tag="t")
    assert np.isfinite(pr2).all() and len(rlog_p2) > 0 and all(ev["rank"] <= r_true for ev in rlog_p2)
    assert lr2 in P2A.LAMBDAS_PCA

    # Perturbing test half X[te] must NOT change local PCA basis or rank log for outer train
    X2 = X.copy()
    X2[te] = X2[te] * 50.0 + 100.0
    rlog_p2b = []
    P2A.ridge_direction_gpu_or_cpu(X2, Y_raw, tr, te, other, pca768=True, rank_log=rlog_p2b, tag="t")
    assert rlog_p2 == rlog_p2b


def test_ratio_retention_and_suppression():
    # Normal positive denominator
    r1 = M.ratio_retention_summary([0.40, 0.20], [0.20, 0.10])
    assert abs(r1["raw_mean"] - 0.30) < 1e-12
    assert abs(r1["shuf_mean"] - 0.15) < 1e-12
    assert abs(r1["diff"] - 0.15) < 1e-12
    assert abs(r1["ret_pct"] - 50.0) < 1e-12
    assert r1["suppressed"] is False

    # Suppressed nonpositive / tiny denominator (<= 0.02)
    for bad_raw in ([-0.0388, -0.01], [0.01, 0.02]):
        rb = M.ratio_retention_summary(bad_raw, [0.01, 0.01])
        assert rb["ret_pct"] is None and rb["suppressed"] is True

    # Paired finite masking: NaN in shuf excludes that entry from raw mean too
    rp = M.ratio_retention_summary([0.40, 0.99], [0.20, np.nan])
    assert rp["n_paired"] == 1
    assert abs(rp["raw_mean"] - 0.40) < 1e-12
    assert abs(rp["ret_pct"] - 50.0) < 1e-12


def test_marginal_bias_and_stable_seed():
    P = np.array([[-1.0, 0.5, 2.0], [-0.5, 0.5, 2.5], [0.0, 0.5, 3.0]])
    Y = np.array([[0.0, 0.4, 1.9], [0.0, 0.5, 2.4], [0.1, 0.6, 2.9]])
    diag = M.marginal_bias_diagnostics(P, Y, floor=1e-3)
    # Only P <= log1p(1e-3) (~0.001) hit the floor: -1.0, -0.5, 0.0 -> 3/9 = 1/3
    assert abs(diag["frac_at_floor_1e3"] - (3.0 / 9.0)) < 1e-12
    assert abs(diag["mean_pred_log1p"] - float(P.mean())) < 1e-12
    assert abs(diag["mean_true_log1p"] - float(Y.mean())) < 1e-12
    expected_gmc = float(np.corrcoef(P.mean(0), Y.mean(0))[0, 1])
    assert abs(diag["gene_mean_corr"] - expected_gmc) < 1e-12

    s1 = M.stable_seed("p1_tables", "NB01", 0)
    s2 = M.stable_seed("p1_tables", "NB01", 0)
    s3 = M.stable_seed("p1_tables", "NB01", 1)
    assert s1 == s2 and s1 != s3 and isinstance(s1, int) and s1 >= 0

    # Ensure zero salted Python hash(...) calls remain in vm_analyze_p1.py, vm_analyze_p2.py, metrics.py (AST check)
    import ast
    for fname in ("metrics.py", "vm_analyze_p1.py", "vm_analyze_p2.py"):
        tree = ast.parse((HERE / fname).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "hash":
                raise AssertionError(f"Salted hash() call still found in {fname}")
    # Ensure P2 LODO gene-order assertion is present
    p2_txt = (HERE / "vm_analyze_p2.py").read_text(encoding="utf-8")
    assert 'secs[o_sid]["genes"] == s["genes"]' in p2_txt


def test_provenance_separation_and_zero_sealed_access():
    # P1: all 8 studies strictly PROVEN_DISJOINT
    assert len(CFG.P1_STUDY_PROVENANCE) == 8
    assert all(v == "PROVEN_DISJOINT" for v in CFG.P1_STUDY_PROVENANCE.values())
    # P2: exact Astra provenance split
    assert CFG.P2_COHORT_PROVENANCE["B-V"] == "PROVEN_DISJOINT"
    assert CFG.P2_COHORT_PROVENANCE["B-HD"] == "PROVEN_DISJOINT"
    assert CFG.P2_COHORT_PROVENANCE["L"] == "NO_MATCHING_IDENTIFIER_FOUND"
    assert CFG.P2_COHORT_PROVENANCE["H"] == "NO_MATCHING_IDENTIFIER_FOUND"

    # Zero reference to sealed GSE250346 or phase2_lung_sealed in any code file
    forbidden = ["GSE250346", "phase2_lung_sealed"]
    for py in HERE.glob("*.py"):
        if py.name == "test_stpath_audit.py":
            continue
        txt = py.read_text(encoding="utf-8")
        for tok in forbidden:
            assert tok not in txt, f"Forbidden sealed token {tok} found in {py.name}"
    for sh in HERE.glob("*.sh"):
        txt = sh.read_text(encoding="utf-8")
        for tok in forbidden:
            assert tok not in txt, f"Forbidden sealed token {tok} found in {sh.name}"
