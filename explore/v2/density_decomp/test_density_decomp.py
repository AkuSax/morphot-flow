"""python -m pytest -q test_density_decomp.py
Synthetic checks always run. Checks on real artefacts read local/ (small sections copied from the bucket) and results.json, and fail if those are missing."""
import ast
import json
import os
from pathlib import Path

import numpy as np
import pytest

import decomp as D

HERE = Path(__file__).parent
LOCAL = Path(os.environ.get("P1", HERE.parents[2] / "local/explore/density_decomp"))
rng = np.random.default_rng(0)


def counts(n=400, G=30, extra=50, seed=0):
    r = np.random.default_rng(seed)
    N = r.gamma(2, 5, n)
    return r.poisson(N[:, None] * r.gamma(1, .3, G + extra)), N


# ---------- denominator ----------
def test_full_panel_denominator():
    C, _ = counts()
    t = C.sum(1)
    want = np.log1p(100 * C[:, :30] / np.maximum(t, 1)[:, None])
    assert np.allclose(D.cp100_target(C[:, :30], t), want)
    old = np.log1p(100 * C[:, :30] / np.maximum(C[:, :30].sum(1), 1)[:, None])           # the eval_molf.py bug
    assert np.abs(want - old).max() > .1


def test_denominator_independent_of_the_selected_genes():
    """A gene's target must be the same whichever other genes pass a (test-half) reliability filter."""
    C, _ = counts()
    t = C.sum(1)
    full = D.cp100_target(C[:, :30], t)
    for keep in (np.arange(5), rng.permutation(30)[:11]):
        assert np.array_equal(D.cp100_target(C[:, keep], t), full[:, keep])


def test_wrong_denominator_is_refused():
    C, _ = counts()
    with pytest.raises(ValueError):
        D.cp100_target(C, C[:, :10].sum(1))
    with pytest.raises(ValueError):
        D.cp100_target(C, C[:, :10])


def test_universe_uses_panels_only():
    panels = dict(a=["g1", "g2", "g3", "g4"], b=["g2", "g3"], c=["g4"])
    study = dict(a="S", b="T", c="S")
    assert D.gene_universe(panels, "a", study, ["g1", "g2", "g4"]) == ["g2"]              # g4 only within the same study, g1 nowhere else, g3 not in MoLF
    import inspect
    assert list(inspect.signature(D.gene_universe).parameters) == ["panels", "sid", "study", "molf_genes"]
    for f in ("vm_ridge.py", "vm_eval.py"):                                              # no reliability filter anywhere in the scoring code
        names = {n.id for n in ast.walk(ast.parse((HERE / f).read_text())) if isinstance(n, ast.Name)}
        assert not names & {"rel", "reliability", "MIN_REL"}


# ---------- decomposition ----------
@pytest.mark.parametrize("k", [1, 3])
def test_linear_identity_is_exact(k):
    C, N = counts()
    Y, P = D.raw_target(C), rng.normal(size=C.shape) + N[:, None] * .1
    d = np.c_[N, rng.normal(size=(len(N), 2))][:, :k]
    s = D.split_linear(P, Y, d)
    corr = lambda a, b: np.corrcoef(a, b)[0, 1] if a.std() > 0 and b.std() > 0 else 0.0     # the convention for a gene without counts
    r = np.array([corr(P[:, g], Y[:, g]) for g in range(C.shape[1])])
    assert np.abs(s["r"] - r).max() < 1e-12
    assert np.abs(s["shared"] + s["residual"] - s["r"]).max() < 1e-12
    if k == 1:                                                                          # for a scalar D the shared part is r(P,D) r(D,Y)
        q = [corr(P[:, g], N) * corr(Y[:, g], N) for g in range(C.shape[1])]
        assert np.abs(s["shared"] - q).max() < 1e-12


def test_pergene_agrees_with_common():
    C, N = counts()
    Y, P = D.raw_target(C), rng.normal(size=C.shape)
    DD = np.log1p(C.sum(1, keepdims=True) - C)
    s = D.split_linear_pergene(P, Y, DD)
    assert np.abs(s["shared"] + s["residual"] - s["r"]).max() < 1e-12
    for g in (0, 7):
        o = D.split_linear(P[:, [g]], Y[:, [g]], DD[:, g])
        assert all(abs(o[q][0] - s[q][g]) < 1e-12 for q in o)


def test_known_cases():
    C, N = counts(3000)
    Y = D.raw_target(C)
    a = D.split_linear(np.repeat(N[:, None], C.shape[1], 1), Y, N)                       # a map of D has no residual part
    assert np.abs(a["residual"]).max() < 1e-12 and a["r"].mean() > .3
    E, n0 = D.centre(rng.normal(size=(3000, 4))), D.centre(N[:, None])
    E -= n0 * (n0.T @ E) / (n0 ** 2).sum()
    b = D.split_linear(E, E + N[:, None], N)                                            # a map orthogonal to D has no shared part
    assert np.abs(b["shared"]).max() < 1e-12 and b["residual"].min() > .1


def test_estimated_conditional_means():
    n = 3000
    um, d = rng.uniform(0, 6000, (n, 2)), rng.normal(size=n)
    P, Y = np.c_[d ** 2, d] + rng.normal(size=(n, 2)) * .5, np.c_[d ** 2, d] + rng.normal(size=(n, 2)) * .5
    f = D.spatial_folds(um)
    s = D.split_given(P, Y, D.oof(d, P, f), D.oof(d, Y, f))
    assert np.abs(s["shared"] + s["residual"] + s["error"] - s["r"]).max() < 1e-12       # the error term closes the identity
    assert np.abs(s["error"]).max() < .03 and s["shared"][0] > .7
    assert abs(D.split_linear(P, Y, d)["shared"][0]) < .1                                # the line misses the quadratic, the spline does not
    b = np.floor(um / 500).astype(int) @ [1000, 1]
    assert all(len(set(f[b == u])) == 1 for u in np.unique(b))                           # blocks are never divided


def test_oof_never_sees_its_fold():
    d, V, f = rng.normal(size=300), rng.normal(size=(300, 2)), np.arange(300) % 5
    a = D.oof(d, V, f)
    V2 = V.copy()
    V2[f == 0] += 100
    assert np.allclose(a[f == 0], D.oof(d, V2, f)[f == 0])


# ---------- shuffled genes ----------
def test_shuffled_is_the_mean_over_wrong_pairs():
    C, N = counts(G=8, extra=0)
    Y, P = D.raw_target(C), rng.normal(size=C.shape) + N[:, None] * .1
    M = np.corrcoef(P.T, Y.T)[:8, 8:]
    want = (M.sum(0) - np.diag(M)) / 7
    assert np.abs(D.shuffled(P, Y) - want).max() < 1e-12
    draws = [D.pearson(P[:, D.derangement(8, rng)], Y).mean() for _ in range(4000)]
    assert abs(np.mean(draws) - want.mean()) < .005


def test_shuffled_residual_is_the_mean_over_wrong_pairs():
    C, N = counts(G=6, extra=0)
    Y, P = D.raw_target(C), rng.normal(size=C.shape) + N[:, None] * .1
    want = [np.mean([D.split_linear(P[:, [k]], Y[:, [g]], N)["residual"][0] for k in range(6) if k != g]) for g in range(6)]
    assert np.abs(D.shuffled_residual(P, Y, N) - want).max() < 1e-12


def test_shuffled_separates_common_from_specific_maps():
    C, N = counts()
    Y = D.raw_target(C)
    common = np.repeat(N[:, None], C.shape[1], 1)
    assert abs(D.shuffled(common, Y).mean() - D.pearson(common, Y).mean()) < 1e-12       # one map for all genes: names do not matter
    own = rng.normal(size=(2000, 20))
    assert D.pearson(own, own).mean() > .999 and abs(D.shuffled(own, own).mean()) < .02


def test_constant_profile_scores_zero():
    C, _ = counts()
    r = D.pearson(np.tile(np.arange(C.shape[1]) * 1.1, (len(C), 1)), D.raw_target(C))
    assert (r == 0).all()


# ---------- H&E-only density ----------
def test_hne_density_needs_no_rna(monkeypatch):
    """nuclear_density gets an image file only; its module functions read neither the transcript table nor counts."""
    import cv2
    import vm_build as B
    im = np.full((224, 224, 3), 235, np.uint8)
    yy, xx = np.mgrid[:224, :224]
    P = []
    for n in (0, 9, 36):
        a, r = im.copy(), int(np.sqrt(n))
        for u in range(r):
            for v in range(r):
                a[(yy - 20 - 30 * u) ** 2 + (xx - 20 - 30 * v) ** 2 < 49] = (90, 60, 140)
        P.append(a)
    with monkeypatch.context() as ctx:
        ctx.setattr(B.np, "load", lambda *args, **kwargs: np.stack(P))
        out = B.density(("memory", 0, 3, .3, (255, 255, 255)))
    assert out[:, 1].tolist() == [0, 9, 36] and out[0, 0] == 0 and abs(out[2, 0] / out[1, 0] - 4) < .1
    src = (HERE / "vm_build.py").read_text()
    fn = {n.name: ast.get_source_segment(src, n) for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)}
    for k in ("hematoxylin", "otsu", "density", "nuclear_density", "tissue", "patch", "row"):
        assert not any(w in fn[k] for w in ("parquet", "feature_name", "cells", "polars", "counts", "total"))


def test_density_part_ignores_the_target_gene():
    """Changing the RNA of a gene changes neither the density nor its projection of other genes and of the map."""
    C, N = counts()
    P, Q = rng.normal(size=C.shape) + N[:, None], D.basis(N)
    C2 = C.copy()
    C2[:, 0] = rng.poisson(50, len(C))
    a, b = D.split_linear(P, D.raw_target(C), N), D.split_linear(P, D.raw_target(C2), N)
    assert np.array_equal(a["shared"][1:], b["shared"][1:]) and np.array_equal(Q, D.basis(N))
    t, t2 = C.sum(1), C2.sum(1)
    assert np.array_equal((t[:, None] - C)[:, 0], (t2[:, None] - C2)[:, 0])               # total RNA without gene 0 does not move with gene 0


# ---------- halves, aggregation ----------
def test_far_halves():
    um = np.stack(np.meshgrid(np.arange(30) * 100., np.arange(10) * 100.), -1).reshape(-1, 2)
    (a, b), (c, d) = D.far_halves(um)
    assert um[b, 0].min() - um[a, 0].max() >= 200 and np.array_equal(a, d) and np.array_equal(b, c)


def test_blocks_and_study_weight():
    rows = [dict(id="a", study="S", donor="1", slide="x"), dict(id="b", study="S", donor="2", slide="x"), dict(id="c", study="S", donor="2", slide="y"),
            dict(id="d", study="S", donor=None, slide="z"), dict(id="e", study="T", donor="1", slide="x")]
    b = D.blocks(rows)
    assert b["a"] == b["b"] == b["c"] and len({b["a"], b["d"], b["e"]}) == 3
    v = {("a", 0): 0, ("a", 1): 2, ("b", 0): 4, ("c", 0): 1, ("d", 0): 7, ("e", 0): 9}
    assert D.by_study(v, b, {r["id"]: r["study"] for r in rows}) == dict(S=4.5, T=9.0)
    assert D.signflip([1] * 8) == 2 / 256


# ---------- real artefacts ----------
def scores():
    f = sorted((LOCAL / "scores").glob("*.npz"))
    assert f, f"no score files in {LOCAL}"
    return f


def test_real_additivity_and_finiteness():
    for p in scores():
        z = np.load(p)
        assert all(np.isfinite(z[k]).all() for k in z.files if k != "genes"), p
        for k in z.files:
            if k.endswith("|r"):
                for c in ("hne", "hne3", "cells", "rna"):
                    assert np.abs(z[k] - z[k[:-1] + f"lin_{c}_shared"] - z[k[:-1] + f"lin_{c}_residual"]).max() < 1e-10, (p.name, k, c)
                for c in ("hne", "cells"):
                    assert np.abs(z[k[:-1] + f"bin_{c}_error"]).max() < 1e-5


def test_real_totals_and_independent_rescore():
    """From the count matrices: full-panel totals, then the density and count scores again with np.corrcoef and own code."""
    from scipy import sparse
    done = 0
    for p in sorted((LOCAL / "spots").glob("*.counts.npz")):
        i = p.name[:4]
        q, X, z = np.load(LOCAL / f"spots/{i}.npz"), sparse.load_npz(p).tocsc(), np.load(LOCAL / f"scores/{i}.npz")
        assert X.shape[1] == len(q["genes"]) and np.array_equal(np.asarray(X.sum(1)).ravel(), q["total"])
        at = {g: k for k, g in enumerate(q["genes"])}
        C = X[:, [at[g] for g in z["genes"]]].toarray().astype(float)
        um = q["um"]
        ax = int(np.ptp(um[:, 1]) > np.ptp(um[:, 0]))
        for h in (0, 1):
            cut = np.median(um[:, ax])
            te = um[:, ax] > cut + 100 if h == 0 else um[:, ax] < cut - 100
            Y = dict(raw=np.log(1 + C[te]), cp=np.log(1 + 100 * C[te] / np.maximum(q["total"][te], 1)[:, None]))
            for k, y in Y.items():
                for a, d in dict(hne_density=q["nuc_frac"], cell_count=np.log1p(q["n_cells"])).items():
                    for g in range(0, len(at) and y.shape[1], 37):
                        r = np.corrcoef(d[te], y[:, g])[0, 1] if y[:, g].std() > 0 else 0
                        assert abs(r - z[f"{h}|{k}|{a}|r"][g]) < 1e-9
                        done += 1
    assert done > 100


def test_archived_results_match_scores():
    R = json.loads((HERE / "archive_v1.json").read_text())
    S = R["sections"]
    block = D.blocks([dict(id=i, **{k: s[k] for k in ("study", "donor", "slide")}) for i, s in S.items()])
    study = {i: s["study"] for i, s in S.items()}
    for t in ("raw", "cp"):
        for a in ("molf", "within", "public", "hne_density", "cell_count"):
            for m in ("r", "lin_cells_shared", "lin_hne_residual", "shuf"):
                v = {(p.name[:4], h): z[f"{h}|{t}|{a}|{m}"].mean(dtype=np.float64) for p in scores() for z in [np.load(p)] for h in (0, 1) if f"{h}|{t}|{a}|{m}" in z.files}
                assert abs(np.mean(list(D.by_study(v, block, study).values())) - R["summary"][t][a][m]["mean"]) < 1e-9


@pytest.mark.parametrize("sample,n", [([255]*3,4000), ([0]*3,4000), ([40,20,55],4000), ([210]*3,49)])
def test_invalid_glass(sample,n):
    import vm_build as B
    with pytest.raises(ValueError):
        B.glass_reference([sample]*n)


def test_beige_glass_with_padding_and_pale_tissue():
    import vm_build as B
    glass = [205,201,184]
    pale = [202,170,184]
    w = B.glass_reference([[255]*3]*3700 + [glass]*100 + [pale]*200)
    assert np.array_equal(w,glass)
    assert B.tissue(B.balance(np.tile(glass,(224,224,1)),w)) == 0
    assert B.tissue(B.balance(np.tile(pale,(224,224,1)),w)) == 1


def test_outer_study_cannot_change_fit():
    import vm_ridge as R
    g = np.random.default_rng(42)
    grid = np.indices((10,10)).reshape(2,-1).T
    def study(j,x,c):
        return R.prepare(j,x,c,list("abcd"),c.sum(1),grid)
    data = {j:study(j,g.normal(size=(100,6)),g.poisson(2,(100,4))) for j in range(8)}
    held_counts = g.poisson(2,(100,4))
    data[0] = study(0,g.normal(size=(100,6)),held_counts)
    original = R.outer(data,0,list("abcd"))
    for c in [held_counts,g.poisson(999,(100,4))]:
        data[0] = study(0,g.normal(size=(100,6))*1e12,c)
        changed = R.outer(data,0,list("abcd"))
        assert original[:2] == changed[:2]
        assert all(a.tobytes()==b.tobytes() for a,b in zip(original[2],changed[2]))


def test_grid_interior():
    grid = np.indices((3,3)).reshape(2,-1).T
    t = np.ones(9)
    t[0] = .49
    masks = D.interior(grid,t)
    assert np.flatnonzero(masks["grid4"]).tolist()==[4]
    assert not masks["grid8"].any()


def test_restricted_identity_against_pairs():
    g = np.random.default_rng(1)
    p,y = g.normal(size=(2,50,16))
    d = g.normal(size=50)
    for keep in [np.arange(16),np.arange(2,12)]:
        groups = D.strata(g.random((len(keep),3)))
        stats = D.identity_scores(p[:,keep],y[:,keep],{"hne":D.basis(d)},groups)
        for name,bins in groups.items():
            pairs = [D.split_linear(p[:,keep[c[c!=j]]], np.repeat(y[:,[keep[j]]],len(c)-1,1),d)
                     for c in bins for j in c]
            for metric in ("r","partial","residual"):
                key = "r" if metric=="r" else "hne_"+metric
                assert stats[key+"_"+name] == pytest.approx(np.mean([a[metric].mean() for a in pairs]),abs=1e-12)


def test_fixed_results_and_coverage():
    import gzip
    from summarize import MODELS, ARMS
    with gzip.open(HERE/"halves.json.gz") as f:
        data = json.load(f)
    R = json.loads((HERE/"results.json").read_text())
    assert R["eligible"] == 101968
    assert len(data["sections"]) == 39
    assert len(R["nested"]["fits"]) == 8
    for study,fit in R["nested"]["fits"].items():
        assert set(fit["curves"]) == set(R["nested"]["fits"]) - {study}
        assert np.array_equal(np.array(R["nested"]["grid"])[np.mean(list(fit["curves"].values()),0).argmax(0)],fit["pick"])
    base = R["arms"]["baseline"]
    assert (base["spots"],base["halves"],base["sections"],base["blocks"]) == (97726,78,39,26)
    old = json.loads((HERE/"archive_v1.json").read_text())
    for target in ("raw","cp"):
        for a in ("molf","molf_5draws","molf_composition","hne_density","cell_count","within"):
            assert abs(base[target][a]["r"]["mean"] - old["summary"][target][a]["r"]["mean"]) < 1e-9
    for arm in ARMS:
        v = R["arms"][arm]
        assert len(v["studies"]) == 8
        halves = {(i,h):x for i,s in data["sections"].items() for h,x in s["arms"].get(arm,{}).items()}
        assert sum(x["n"] for x in halves.values()) == v["spots"]
        block = D.blocks(list(data["metadata"].values()))
        study = {i:s["study"] for i,s in data["metadata"].items()}
        for target in ("raw","cp"):
            for a in MODELS:
                scores = {k:x[target][a] for k,x in halves.items()}
                for metric in ("r","hne_residual_delta_prevalence","hne_partial_delta_spatial"):
                    z = D.by_study({k:s[metric] for k,s in scores.items()},block,study)
                    assert v[target][a][metric]["studies"] == pytest.approx(z,abs=1e-12)
                for s in scores.values():
                    assert np.isfinite(list(s.values())).all()
                    for c in ("joint","hne","cells"):
                        assert abs(s["r"]-s[c+"_shared"]-s[c+"_residual"])<1e-9
                    for m in ("r","hne_residual","hne_partial"):
                        for g in ("prevalence","spatial","all"):
                            assert abs(s[m]-s[m+"_"+g]-s[m+"_delta_"+g])<1e-12


def test_frozen_inputs():
    import gzip
    import hashlib
    with gzip.open(HERE/"halves.json.gz") as f:
        data=json.load(f)
    assert data["build"] == hashlib.sha256((HERE/"vm_build.py").read_bytes()).hexdigest()
    for i,s in data["sections"].items():
        assert len(s["hashes"])==7
        config=dict(patch_um=112,step_um=100,side=224,tissue_min=.50,color_gt=15,
                    blocks=14,white_samples=4000,white_pixels=32,white_quantile=.98,hashes=s["hashes"])
        assert s["binding"]==hashlib.sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()
        for name,digest in s["hashes"].items():
            if name.startswith("spots/") and (LOCAL/name).exists():
                assert hashlib.sha256((LOCAL/name).read_bytes()).hexdigest()==digest
