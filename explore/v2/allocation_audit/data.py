"""Read-only access to the saved Priority 1 and Priority 2 outputs.  Nothing here writes outside ALLOC_DATA.

Layout under ALLOC_DATA (copied from gs://agrosbio-morphot-data/experiments/):
  p1/{spots,molf,ridge,features}, p1/sections.json, p1/genes.yaml      density_decomp/
  p2/<sid>/{units,molf,nuclei}.npz, meta.json, score.json, features.npy visium_prospective/run/sections/
  work/                                                                everything derived here (prep.py)
The frozen modules decomp.py, vm_ridge.py, score_p2.py, common.py are imported unchanged, with bytecode writing off so
that nothing is created inside their folders.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
V2 = Path(os.environ.get("ALLOC_REPO", HERE.parent))
DATA = Path(os.environ.get("ALLOC_DATA", "/ssd/alloc"))
P1, P2D, WORK = DATA / "p1", DATA / "p2", DATA / "work"
os.environ.setdefault("P1", str(P1))
for p in (V2 / "density_decomp", V2 / "visium_prospective", V2 / "visium_prospective" / "run"):
    sys.path.append(str(p))

import common as C2  # noqa: E402
import decomp as D  # noqa: E402
import score_p2 as S2  # noqa: E402

SEALED = "GSE" + "250346"                              # never a permitted input
P2_COHORTS = ("L", "B-V", "B-HD", "H")
GAP_UM = 200.0


def guard(path):
    s = str(path)
    if SEALED in s or "phase2_lung_sealed" in s:
        raise RuntimeError("sealed input refused: " + s)
    return path


def load_json(path):
    return json.loads(Path(guard(path)).read_text())


def vocab_genes():
    import yaml
    return [str(g) for g in yaml.safe_load(guard(P1 / "genes.yaml").read_text())["genes"]]


# ----------------------------------------------------------------------------- Priority 1
def p1_meta():
    return load_json(P1 / "sections.json")


def p1_ids():
    return sorted(p.stem for p in (P1 / "ridge").glob("*.npz"))


def p1_study(sid):
    return p1_meta()[sid]["study"]


def p1_blocks():
    meta = p1_meta()
    return D.blocks([meta[i] for i in p1_ids()])


def p1_counts(sid, genes):
    """Counts of the listed genes (spots x genes, float) and the spot table."""
    q = dict(np.load(guard(P1 / f"spots/{sid}.npz")))
    X = sparse.load_npz(guard(P1 / f"spots/{sid}.counts.npz"))
    col = np.searchsorted(q["genes"], genes)
    assert np.array_equal(q["genes"][col], genes)
    return X.tocsc()[:, col].toarray().astype(np.float64), q


def halves_labels(um):
    lab = np.full(len(um), -1)
    for h, (_, te) in enumerate(D.far_halves(um)):
        lab[te] = h
    return lab


def p1_section(sid):
    """One Xenium section on the spots of the two far halves (the only spots every model has predictions for).

    maps_orig : the published P1 maps (ridge maps are in within-section z units)
    maps      : the same predictors on the log1p count scale, used for rates.  Ridge z maps are inverted with gene mean
                and SD of log1p counts from TRAINING data only: the seven other studies (public) or the opposite spatial
                half (same-section)."""
    strict = np.load(guard(WORK / f"p1_strict/{sid}.npz"))
    genes = strict["genes"]
    old = np.load(guard(P1 / f"ridge/{sid}.npz"))
    assert np.array_equal(old["genes"], genes)
    C, q = p1_counts(sid, genes)
    half = halves_labels(q["um"])
    keep = np.flatnonzero(half >= 0)
    far = D.far_halves(q["um"])

    vocab = vocab_genes()
    cols = [vocab.index(g) for g in genes]
    m = np.load(guard(P1 / f"molf/{sid}.npz"))
    s0, s1 = m["s0"].astype(np.float64), m["s1"].astype(np.float64)
    one = (s0 + s1) / 2
    five = (m["m0"].astype(np.float64) + m["m1"].astype(np.float64)) / 2
    clip = np.expm1(np.maximum(one, 0))
    comp_log = np.log1p(100 * clip / np.maximum(clip.sum(1, keepdims=True), 1e-6))      # P1 pipeline, full vocabulary

    within_z = old["within_raw"].astype(np.float64)
    within = np.full(C.shape, np.nan)
    Y = np.log1p(C)
    for h, (tr, te) in enumerate(far):
        within[te] = Y[tr].mean(0) + Y[tr].std(0) * within_z[te]
    public_z = strict["public_raw"].astype(np.float64)
    public = strict["mu"] + strict["sigma"] * public_z

    orig = dict(molf1=one[:, cols], molf5=five[:, cols], molf_composition=comp_log[:, cols], public=public_z,
                fixed=strict["fixed_raw"].astype(np.float64), within=within_z)
    maps = dict(molf1=one[:, cols], molf5=five[:, cols], public=public, within=within)
    orig = {k: v[keep] for k, v in orig.items()}
    maps = {k: v[keep] for k, v in maps.items()}
    for k, v in maps.items():
        assert np.isfinite(v).all(), (sid, k)

    totals = np.load(guard(WORK / f"p1_totals/{sid}.npz"))
    stats = strict["stats"]
    groups = D.strata(stats)["prevalence"]
    lab = np.empty(len(genes), np.int64)
    for k, c in enumerate(groups):
        lab[c] = k
    ab = np.searchsorted(np.quantile(stats[:, 0], [1 / 3, 2 / 3]), stats[:, 0], side="right")
    meta = p1_meta()[sid]
    return dict(sid=sid, cohort="P1", unit=meta["study"], study=meta["study"], genes=genes, C=C[keep], T=q["total"][keep].astype(np.float64),
                um=q["um"][keep].astype(float), half=half[keep], density=q["nuc_frac"][keep].astype(np.float64),
                od=q["h_mean"][keep].astype(np.float64), maps=maps, orig=orig, stats=stats, groups=groups, strata=lab,
                abundance=ab, p_hist=totals["p_hist"], M_common=totals["M_common"][keep], M_density=totals["M_density"][keep],
                eligible=len(half), comp_log=comp_log[:, cols][keep], molf_full_one=one[keep])


# ----------------------------------------------------------------------------- Priority 2
def p2_specs():
    """Primary sections of the four cohorts that the frozen scorer kept and for which both halves carry an A4 map."""
    out = []
    for s in C2.sections():
        if s["role"] != "primary":
            continue
        f = P2D / s["sid"] / "score.json"
        sc = load_json(f)
        sets = sc["variants"]["primary"]["targets"]["raw"]["sets"]
        if sc.get("low_signal_excluded") or sc["h4_excluded_E_gap_lt_300"] or "skipped" in sets["E_full_gap"]:
            continue
        out.append(s)
    return out


def p2_geometry(sid, mpp, units):
    """Same split as run/score.py: cut at the median of the longer axis, 200 um on either side dropped."""
    xy = np.c_[units["px"], units["py"]] * mpp
    axis = int(np.argmax(np.ptp(xy, 0)))
    c = xy[:, axis]
    med = float(np.median(c))
    half = np.where(c < med - GAP_UM, 0, np.where(c > med + GAP_UM, 1, -1))
    return xy, half, xy[:, 1 - axis]


def p2_strata(genes):
    st = load_json(V2 / "visium_prospective" / "gene_strata.json")
    st = st.get("strata", st.get("genes", st))
    return np.array([str(st.get(g, "NA")) for g in genes], dtype=object)


def p2_section(spec):
    sid = spec["sid"]
    d = P2D / sid
    meta = load_json(d / "meta.json")
    u = dict(np.load(guard(d / "units.npz")))
    nuc = dict(np.load(guard(d / "nuclei.npz")))
    mo = dict(np.load(guard(d / "molf.npz")))
    genes = np.array(meta["genes"])
    a = np.load(guard(WORK / f"p2/{sid}.npz"))
    xy, half, _ = p2_geometry(sid, meta["mpp"], u)
    keep = np.flatnonzero(half >= 0)
    molf = 0.5 * (mo["s0"].astype(np.float64) + mo["s1"].astype(np.float64))
    clip = np.expm1(np.maximum(molf, 0))
    comp_log = np.log1p(100 * clip / np.maximum(clip.sum(1, keepdims=True), 1e-6))      # over G* (vocabulary not stored)
    A4 = a["A4"]
    maps = dict(molf=molf[keep], within=A4[keep])
    for k, v in maps.items():
        assert np.isfinite(v).all(), (sid, k)
    st = p2_strata(genes)
    merged = S2.merge_small_groups(st, np.ones(len(genes), bool))
    codes = {v: k for k, v in enumerate(sorted(set(merged.tolist()), key=str))}
    lab = np.array([codes[v] for v in merged], np.int64)
    ab = np.array([int(v[1]) if v.startswith("E") else -1 for v in st], np.int64)
    C = u["C"].astype(np.float64)
    return dict(sid=sid, cohort=spec["cohort"], unit=spec["donor"], donor=spec["donor"], genes=genes, C=C[keep],
                T=u["T"][keep].astype(np.float64), um=xy[keep], half=half[keep], density=np.log1p(nuc["N"].astype(np.float64))[keep],
                od=nuc["od"].astype(np.float64)[keep], maps=maps, strata=lab, strata_raw=st, abundance=ab, p_hist=a["p_hist"],
                M_common=a["M_common"][keep], eligible=len(half), comp_log=comp_log[keep],
                extra=dict(A1=np.log1p(nuc["N"].astype(np.float64))[keep], A2=np.log1p(np.maximum(u["T"][:, None] - C, 0))[keep],
                           molf0=mo["s0"].astype(np.float64)[keep], molf1=mo["s1"].astype(np.float64)[keep]))


def coexpression_partners(genes, study=None, top=10):
    """Top training-set co-expression partners of every gene, from the Xenium studies other than `study`
    (all eight for Priority 2).  Returns a list of index arrays into `genes`; empty where no partner is known."""
    z = np.load(guard(WORK / "coexpr.npz"), allow_pickle=False)
    studies = [str(s) for s in z["studies"]]
    use = [k for k, s in enumerate(studies) if s != study]
    voc = {str(g).upper(): j for j, g in enumerate(z["genes"])}
    at = np.array([voc.get(str(g).upper(), -1) for g in genes])
    have = np.flatnonzero(at >= 0)
    stack = z["corr"][use][:, at[have]][:, :, at[have]].astype(np.float64)
    n = np.isfinite(stack).sum(0)
    R = np.where(n > 0, np.nansum(stack, 0) / np.maximum(n, 1), np.nan)
    np.fill_diagonal(R, np.nan)
    R = np.where(np.isfinite(R) & (R > 0), R, -np.inf)
    order = np.argsort(-R, axis=1, kind="stable")[:, :top]
    partners = [np.zeros(0, np.int64)] * len(genes)
    for a, g in enumerate(have):
        sel = order[a][np.isfinite(R[a, order[a]])]
        partners[g] = have[sel].astype(np.int64)
    return partners
