"""Experiment 7A (yield swaps, binomial thinning) and the allocation-score audit on the saved Priority 1 and 2 outputs.

  python yield_swap_and_thinning.py calib [workers]     temperature curves (training tables only)
  python yield_swap_and_thinning.py score [workers]     one JSON per section under ALLOC_DATA/work/sections
  python yield_swap_and_thinning.py aggregate           results.json and tables.md next to this file
All section-level work uses the same tables for every predictor.  Analysis is exploratory: every count used here has
been scored before by Priority 1 or 2, so none of it is prospective.
"""
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import expit, ndtri
from scipy.stats import rankdata

import allocation as A
import data as X

D, S2 = X.D, X.S2
HERE = Path(__file__).resolve().parent
OUT = X.WORK / "sections"
N_MAIN, N_CAL = 100_000, 20_000
N_INV = 20_000
FRACTIONS = (8, 4, 2, 1)
FIELDS = ("uniform", "density_up", "density_down", "smooth_field")
THIN_SEEDS = 5
THIN_STRENGTH = 1.5                  # slope of logit(keep probability) on a standard-normal field
FIELD_UM = 500.0
MODELS = {"P1": ("molf1", "molf5", "public", "within"), "P2": ("molf", "within")}
SPOT_ONLY = ("A1", "A1p", "sep")
COMP = ("comp_exact", "comp_pipeline", "comp_pseudocount", "comp_log_as_lograte")
TAG = {A.FLOORS[0]: "f1e-4", A.FLOORS[1]: "f1e-3", A.FLOORS[2]: "f1e-2"}
PRIMARY = TAG[A.PRIMARY_FLOOR]


def kind(s):
    return "P1" if s["cohort"] == "P1" else "P2"


def all_sections():
    return [("P1", i) for i in X.p1_ids()] + [("P2", s) for s in X.p2_specs()]


def load(item):
    return X.p1_section(item[1]) if item[0] == "P1" else X.p2_section(item[1])


def sid_of(item):
    return item[1] if item[0] == "P1" else item[1]["sid"]


def partners_of(s):
    return X.coexpression_partners(s["genes"], study=s.get("study"))


def tables_for(s, n, purpose, partners):
    smp = A.sample_tables(s["um"], s["half"], len(s["genes"]), s["strata"], partners, n, A.seed_for(s["sid"], purpose))
    return smp, A.Tables(s["C"], smp["i"], smp["j"], smp["g"], smp["h"])


def log_rate_matrix(s, name, floor):
    """Log rates of one predictor (spots x genes)."""
    G = len(s["genes"])
    if name in MODELS[kind(s)]:
        return np.log(A.rates_from_log1p(s["maps"][name], floor))
    if name == "A1":
        return np.broadcast_to(np.log(A.rates_from_log1p(s["density"], floor))[:, None], s["C"].shape)
    if name == "A1p":
        return np.broadcast_to(np.log(A.rates_from_log1p(s["od"], floor))[:, None], s["C"].shape)
    if name == "sep":                                         # total x fixed historical gene proportions
        return np.log(np.maximum(s["M_common"], 1e-9))[:, None] + np.log(np.maximum(s["p_hist"], 1e-12))[None, :]
    base = "molf1" if kind(s) == "P1" else "molf"
    if name == "comp_log_as_lograte":                         # log1p(composition) wrongly used as a log rate
        return s["comp_log"]
    R = A.rates_from_log1p(s["maps"][base], floor)
    if name == "comp_exact":                                  # exact positive row rescaling of the floored rates
        return np.log(R * (100.0 / R.sum(1, keepdims=True)))
    if name == "comp_pipeline":                               # published map: clip at 0, normalise, log1p, then floor
        return np.log(A.rates_from_log1p(s["comp_log"], floor))
    if name == "comp_pseudocount":                            # a pseudocount added after the division
        return np.log(100.0 * R / R.sum(1, keepdims=True) + floor)
    raise KeyError(name)


# ----------------------------------------------------------------------------- stage 1: temperature curves
def calib_one(item):
    s = load(item)
    smp, T = tables_for(s, N_CAL, "calibration", partners_of(s))
    st = A.Strata(A.cell_codes(smp), T.informative)
    w = 1.0 / (st.n[st.k] * st.K)                             # equal weight over sampling strata
    out = {}
    for f in A.FLOORS:
        for name in MODELS[kind(s)]:
            t = T.log_odds(log_rate_matrix(s, name, f))
            out[f"{name}|{TAG[f]}"] = A.temperature_curve(T, t, weights=w).tolist()
    if kind(s) == "P1":                                       # nested public maps: trained without study k and this one
        studies = X.load_json(X.WORK / "p1_nested_record.json")["studies"]
        q = np.load(X.P1 / f"spots/{s['sid']}.npz")
        keep = np.flatnonzero(X.halves_labels(q["um"]) >= 0)
        for k, held in enumerate(studies):
            if held == s["study"]:
                continue
            z = np.load(X.WORK / f"p1_nested/{k}__{s['sid']}.npz")
            pred = np.full(s["C"].shape, 0.0)
            pred[:, z["ok"]] = z["pred"][keep]
            ok = z["ok"][smp["g"]] & z["ok"][smp["h"]]
            wk = np.where(ok, w, 0.0)
            wk /= wk.sum()
            for f in A.FLOORS:
                t = np.where(ok, T.log_odds(np.log(A.rates_from_log1p(pred, f))), 0.0)
                out[f"public@{held}|{TAG[f]}"] = A.temperature_curve(T, t, weights=wk).tolist()
    (X.WORK / "calib").mkdir(parents=True, exist_ok=True)
    (X.WORK / f"calib/{s['sid']}.json").write_text(json.dumps(dict(cohort=s["cohort"], unit=s["unit"], curves=out)))
    return s["sid"]


def pooled_curve(rows, key, block=None):
    """Sections -> blocks (P1) -> studies or donors; studies / donors weigh the same."""
    tree = {}
    for sid, r in rows.items():
        if key(sid, r) is None:
            continue
        tree.setdefault(r["unit"], {}).setdefault(block[sid] if block else sid, []).append(np.asarray(r["curves"][key(sid, r)]))
    return np.mean([np.mean([np.mean(v, 0) for v in b.values()], 0) for b in tree.values()], 0)


def temperatures():
    """Temperature of every (scope, predictor, floor).  Scope = the held-out P1 study, or 'P2' (fitted on all Xenium
    sections and transported), or 'P2lodo:<cohort>:<donor>' (other donors of the cohort; a sensitivity)."""
    rows = {p.stem: json.loads(p.read_text()) for p in (X.WORK / "calib").glob("*.json")}
    p1 = {k: v for k, v in rows.items() if v["cohort"] == "P1"}
    p2 = {k: v for k, v in rows.items() if v["cohort"] != "P1"}
    block = X.p1_blocks()
    out = {}
    for f in TAG.values():
        for held in sorted({r["unit"] for r in p1.values()}):
            for name in MODELS["P1"]:
                col = f"public@{held}|{f}" if name == "public" else f"{name}|{f}"
                c = pooled_curve(p1, lambda sid, r: None if r["unit"] == held else col, block)
                out[f"{held}|{name}|{f}"] = A.best_temperature(c)
        for name, src in (("molf", "molf5"), ("within", "within")):
            out[f"P2|{name}|{f}"] = A.best_temperature(pooled_curve(p1, lambda sid, r: f"{src}|{f}", block))
            for cohort in sorted({r["cohort"] for r in p2.values()}):
                co = {k: v for k, v in p2.items() if v["cohort"] == cohort}
                for donor in sorted({r["unit"] for r in co.values()}):
                    c = pooled_curve(co, lambda sid, r: None if r["unit"] == donor else f"{name}|{f}")
                    out[f"P2lodo:{cohort}:{donor}|{name}|{f}"] = A.best_temperature(c)
    return out


def temps_of(s, temps, name, f):
    base = name
    if name in COMP:
        base = "molf1" if kind(s) == "P1" else "molf"
    if base in SPOT_ONLY:
        return 1.0
    scope = s["study"] if kind(s) == "P1" else "P2"
    return temps[f"{scope}|{base}|{f}"]


# ----------------------------------------------------------------------------- summaries of per-table values
def summarise(S, st, groups):
    """S per table -> estimates with Monte-Carlo variance, overall and by distance band / pair type / abundance."""
    out = dict(sampled=st.per_sampled(S), informative=st.per_informative(S))
    for gname, (codes, strata) in groups.items():
        out[gname] = {}
        for v, sub in strata.items():
            mask, sub_st = sub
            out[gname][v] = dict(sampled=sub_st.per_sampled(S[mask]), informative=sub_st.per_informative(S[mask]))
    return out


def make_groups(smp, T, abundance):
    codes = A.cell_codes(smp)
    ab = np.minimum(abundance[smp["g"]], abundance[smp["h"]])
    out = {}
    for gname, v in (("band", smp["band"]), ("type", smp["type"]), ("abundance", ab)):
        strata = {}
        for val in np.unique(v):
            m = v == val
            strata[str(int(val))] = (m, A.Strata(codes[m], T.informative[m]))
        out[gname] = (v, strata)
    return out, A.Strata(codes, T.informative)


def concord(t, T, st):
    c = T.concordance(t)
    tie = T.informative & ((t == 0) | (T.cross_sign() == 0))
    return dict(accuracy=st.per_informative(np.nan_to_num(c))[0], tie_fraction=st.per_informative(tie.astype(float))[0],
                zero_t_fraction=st.per_informative((t == 0).astype(float))[0])


# ----------------------------------------------------------------------------- map metrics (raw r, residual, D, CP)
class MapScorer:
    """r, H&E-density residual, matched wrong-gene residual, D and composition CP r of a predicted log1p map, per half
    and averaged.  Priority 1 uses decomp.identity_scores, Priority 2 score_p2, each as frozen."""

    def __init__(self, s, C=None, T=None, common_maps=None, genes=None):
        self.s = s
        C = s["C"] if C is None else C
        T = s["T"] if T is None else T
        self.genes = np.ones(C.shape[1], bool) if genes is None else np.asarray(genes, bool)
        self.Y = np.log1p(C)
        scale = 100.0 if kind(s) == "P1" else 1e4
        self.Ycp = np.log1p(scale * C / np.maximum(T, 1)[:, None])
        self.scale = scale
        self.rows = [np.flatnonzero(s["half"] == h) for h in (0, 1) if (s["half"] == h).sum() >= 2]
        self.Q, self.groups, self.mask = [], [], []
        for r in self.rows:
            if kind(s) == "P1":
                self.Q.append(D.basis(s["density"][r]))
                self.groups.append(D.strata(s["stats"][self.genes]))
                self.mask.append(self.genes)
            else:
                ok = self.genes & ~S2.is_const(self.Y[r])
                for m in (common_maps or [s["maps"]["molf"], s["maps"]["within"]]):
                    ok &= ~S2.is_const(m[r])
                self.Q.append(S2.projector_basis(s["density"][r]))
                self.mask.append(ok)
                self.groups.append(S2.merge_small_groups(s["strata_raw"][ok], np.ones(ok.sum(), bool)))

    def one(self, k, P, cp=True):
        r = self.rows[k]
        Pr, Y = P[r], self.Y[r]
        if kind(self.s) == "P1":
            o = D.identity_scores(Pr[:, self.mask[k]], Y[:, self.mask[k]], dict(hne=self.Q[k]), self.groups[k])
            out = dict(r=o["r"], residual=o["hne_residual"], wrong=o["hne_residual_prevalence"],
                       D=o["hne_residual_delta_prevalence"])
        else:
            m = self.mask[k]
            R, Rr = S2.cross_scores(Pr[:, m], Y[:, m], self.Q[k])
            R, Rr = np.nan_to_num(R), np.nan_to_num(Rr)            # a constant predicted map scores 0
            ok = np.ones(m.sum(), bool)
            _, dres = S2.delta_identity(R, Rr, ok, self.groups[k])
            res = float(np.diag(Rr).mean())
            out = dict(r=float(np.diag(R).mean()), residual=res, wrong=res - float(np.nanmean(dres)),
                       D=float(np.nanmean(dres)))
        if cp:
            R = np.expm1(np.maximum(Pr, 0)) if cp == "clip" else np.expm1(Pr)
            pred = np.log1p(self.scale * R / np.maximum(R.sum(1, keepdims=True), 1e-12))
            v = D.pearson(pred[:, self.mask[k]], self.Ycp[r][:, self.mask[k]])
            out["cp_r"] = float(v.mean())
        return out

    def __call__(self, P, cp=True):
        parts = [self.one(k, P, cp) for k in range(len(self.rows))]
        return {key: float(np.mean([p[key] for p in parts])) for key in parts[0]}

    def linear_D_check(self, P):
        """Largest gap between the frozen D and the linear-time identity of Astra section 2, over halves."""
        gap = 0.0
        for k, r in enumerate(self.rows):
            m = self.mask[k]
            U = A.standardise_then_residualise(P[r][:, m], self.Q[k])
            V = A.standardise_then_residualise(self.Y[r][:, m], self.Q[k])
            if kind(self.s) == "P1":
                groups = self.groups[k]["prevalence"]
            else:
                lab = self.groups[k]
                groups = [np.flatnonzero(lab == v) for v in sorted({x for x in lab}, key=str)]
            a = A.delta_identity_linear(U, V, groups)
            gap = max(gap, abs(a - self.one(k, P, False)["D"]), abs(a - A.delta_identity_explicit(U, V, groups)))
        return gap


def part1_maps(s):
    """Published-convention maps and their scores, the common-mask transform check and the Priority 2 buffered check."""
    out = {}
    if kind(s) == "P1":
        sc = MapScorer(s)
        for name, P in s["orig"].items():
            out[name] = sc(P, cp=False)
            out[name]["linear_D_gap"] = sc.linear_D_check(P)
        # published CP100 column: raw MoLF maps and the CP-fitted ridge maps against the CP100 target
        q = np.load(X.P1 / f"spots/{s['sid']}.npz")
        keep = np.flatnonzero(X.halves_labels(q["um"]) >= 0)
        cp = dict(molf1=s["orig"]["molf1"], molf5=s["orig"]["molf5"], molf_composition=s["orig"]["molf_composition"],
                  public=np.load(X.WORK / f"p1_strict/{s['sid']}.npz")["public_cp"][keep].astype(float),
                  within=np.load(X.P1 / f"ridge/{s['sid']}.npz")["within_cp"][keep].astype(float))
        for name, P in cp.items():
            out[name]["cp100_published"] = float(np.mean([D.pearson(P[r], sc.Ycp[r]).mean() for r in sc.rows]))
        # transform check on an exact common mask: genes non-constant in target, one-draw map and its composition
        common = {}
        for name in ("molf1", "molf_composition"):
            vals = []
            for r in sc.rows:
                m = np.ones(len(s["genes"]), bool)
                for M in (sc.Y, s["orig"]["molf1"], s["orig"]["molf_composition"]):
                    m &= D.norms(D.centre(M[r])) > 0
                o = D.identity_scores(s["orig"][name][r][:, m], sc.Y[r][:, m], dict(hne=D.basis(s["density"][r])),
                                      D.strata(s["stats"][m]))
                vals.append((o["r"], o["hne_residual"], o["hne_residual_prevalence"], o["hne_residual_delta_prevalence"],
                             int(m.sum())))
            v = np.mean(vals, 0)
            common[name] = dict(r=v[0], residual=v[1], wrong=v[2], D=v[3], genes=v[4])
        out["common_mask"] = common
        return out
    sc = MapScorer(s, common_maps=[s["maps"]["molf"], s["maps"]["within"]])
    for name, P in s["maps"].items():
        out[name] = sc(P, cp="clip")
        out[name]["linear_D_gap"] = sc.linear_D_check(P)
    # concatenated halves (the other convention of the Priority 2 H4 comparison), same common mask rule
    rows = np.flatnonzero(s["half"] >= 0)
    m = ~S2.is_const(sc.Y[rows]) & ~S2.is_const(s["maps"]["molf"][rows]) & ~S2.is_const(s["maps"]["within"][rows])
    Q = S2.projector_basis(s["density"][rows])
    lab = S2.merge_small_groups(s["strata_raw"][m], np.ones(m.sum(), bool))
    for name in ("molf", "within"):
        R, Rr = S2.cross_scores(s["maps"][name][rows][:, m], sc.Y[rows][:, m], Q)
        _, dres = S2.delta_identity(R, Rr, np.ones(m.sum(), bool), lab)
        out[name]["D_concatenated"] = float(np.nanmean(dres))
    return out


def p2_reproduction(s):
    """Recompute A3 and A4 on E_full_gap exactly as run/score.py did and compare with score.json (checks A4 refit)."""
    d = X.P2D / s["sid"]
    u = dict(np.load(d / "units.npz"))
    meta = X.load_json(d / "meta.json")
    nuc = dict(np.load(d / "nuclei.npz"))
    sc = X.load_json(d / "score.json")["variants"]["primary"]["targets"]["raw"]["sets"]["E_full_gap"]
    mo = dict(np.load(d / "molf.npz"))
    C, T = u["C"].astype(np.float64), u["T"].astype(np.float64)
    G = C.shape[1]
    s0, s1 = mo["s0"].astype(np.float64), mo["s1"].astype(np.float64)
    Dn = np.log1p(nuc["N"].astype(np.float64))
    _, half, _ = X.p2_geometry(s["sid"], meta["mpp"], u)
    A4 = np.load(X.WORK / f"p2/{s['sid']}.npz")["A4"].astype(np.float64)
    preds = {"A0": np.full((len(T), G), 1.0), "A1": np.repeat(Dn[:, None], G, 1),
             "A1p": np.repeat(nuc["od"].astype(float)[:, None], G, 1), "A2": np.log1p(np.maximum(T[:, None] - C, 0)),
             "A3": 0.5 * (s0 + s1), "A3_0": s0, "A3_1": s1, "A4": np.nan_to_num(A4)}
    strata = X.p2_strata(np.array(meta["genes"]))
    gaps, got = [], {}
    for k, h in enumerate((1, 0)):                                   # score.py lists half B first
        rows = (half == h) & (u["tf"] >= 0.50)
        res = S2.score_section(np.log1p(C), preds, {"density": Dn}, rows, strata)
        mask = res["mask"]
        for arm in ("A3", "A4"):
            r = float(np.nanmean(np.where(mask, res["arms"][arm]["density"]["r"], np.nan)))
            dres = float(np.nanmean(res["arms"][arm]["shuffle_matched"]["delta_residual"]))
            gaps.append(abs(r - sc["halves"][k]["cov"]["density"][arm]["m_total"]))
            gaps.append(abs(dres - sc["halves"][k]["shuffle"][arm]["matched"]["delta_residual"]))
            got.setdefault(arm, []).append(dres)
    return dict(max_gap=max(gaps), delta_res={a: float(np.mean(v)) for a, v in got.items()})


# ----------------------------------------------------------------------------- Part 2: yield-swap factorial
def factorial(s, tables, smp, st):
    G = len(s["genes"])
    p1 = kind(s) == "P1"
    rates = {name: A.rates_from_log1p(s["maps"][name]) for name in MODELS[kind(s)]}
    own = {name: R.sum(1) for name, R in rates.items()}
    comps = {name: R / own[name][:, None] for name, R in rates.items()}
    q = np.maximum(s["p_hist"], 1e-12)
    comps["hist"] = np.broadcast_to(q / q.sum(), s["C"].shape)
    own["hist"] = s["M_common"]
    totals = {"const1": np.ones(len(s["half"])), "constK": np.full(len(s["half"]), np.median(s["M_common"])),
              "common": s["M_common"]}
    if p1:
        totals["density"] = s["M_density"]
    for name in MODELS[kind(s)]:
        totals["of_" + name] = own[name]
    totals["oracle_rna"] = np.maximum(s["C"].sum(1), 1e-3)          # measured total: labelled oracle
    scorer = MapScorer(s)
    sub = slice(None, None, max(1, tables.n // N_INV))
    T = A.Tables(s["C"], smp["i"][sub], smp["j"][sub], smp["g"][sub], smp["h"][sub])
    cells, inv_max = {}, 0.0
    for comp, Q in comps.items():
        ref = T.score(T.log_odds(np.log(Q * own[comp][:, None])))
        cells[comp] = {}
        for tname, M in [("own", own[comp])] + list(totals.items()):
            R = M[:, None] * Q
            cells[comp][tname] = scorer(np.log1p(R), cp=False)
            S = T.score(T.log_odds(np.log(R)))
            diff = float(np.max(np.abs(S - ref))) if len(S) else 0.0
            cells[comp][tname]["S_max_abs_change"] = diff
            cells[comp][tname]["S_mean"] = float(S.mean())
            inv_max = max(inv_max, diff)
        cells[comp]["cp_r"] = scorer(np.log1p(Q * own[comp][:, None]), cp=True)["cp_r"]
    return dict(cells=cells, max_abs_S_change=inv_max)


# ----------------------------------------------------------------------------- Part 3: binomial thinning
def smooth_field(um, rng, length=FIELD_UM, n=400):
    """Gaussian random field with RBF covariance (random Fourier features), standardised over the section."""
    w = rng.normal(size=(n, 2)) / length
    phase = rng.uniform(0, 2 * np.pi, n)
    z = np.sqrt(2 / n) * np.cos(um @ w.T + phase) @ rng.normal(size=n)
    return (z - z.mean()) / (z.std() or 1.0)


def keep_probability(field, s, T, rng):
    """Per-spot keep probability with expected retained molecules 0.5 of the section total."""
    if field == "uniform":
        return np.full(len(T), 0.5)
    if field == "smooth_field":
        z = smooth_field(s["um"], rng)
    else:
        z = ndtri((rankdata(s["density"]) - 0.5) / len(T))
        if field == "density_down":
            z = -z
    lo, hi = -30.0, 30.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if (expit(mid + THIN_STRENGTH * z) * T).sum() > 0.5 * T.sum():
            hi = mid
        else:
            lo = mid
    return expit(mid + THIN_STRENGTH * z)


def thin_counts(C, T, p, rng):
    """Binomial thinning of every molecule: scored genes and the rest of the panel."""
    Ci = np.rint(C).astype(np.int64)
    Cn = rng.binomial(Ci, p[:, None])
    rest = np.maximum(np.rint(T).astype(np.int64) - Ci.sum(1), 0)
    return Cn.astype(np.float64), (Cn.sum(1) + rng.binomial(rest, p)).astype(np.float64)


def thinned_replicates(s):
    """The fixed replicates of every thinning field (seeded, so they can be regenerated)."""
    for field in FIELDS:
        for k in range(THIN_SEEDS):
            rng = np.random.default_rng(A.seed_for(s["sid"], "thin", field, k))
            p = keep_probability(field, s, s["T"], rng)
            yield (field, *thin_counts(s["C"], s["T"], p, rng))


def common_genes(s):
    """Genes whose target is non-constant in every half, in the original and in every thinned replicate."""
    rows = [s["half"] == h for h in (0, 1) if (s["half"] == h).sum() >= 2]
    ok = np.ones(len(s["genes"]), bool)
    for C in [s["C"]] + [c for _, c, _ in thinned_replicates(s)]:
        for r in rows:
            ok &= ~S2.is_const(np.log1p(C[r]))
    return ok


def thinning(s, smp, temps):
    sub = slice(None, None, 2)
    sm = {k: v[sub] for k, v in smp.items()}
    models = ("molf5", "public", "within") if kind(s) == "P1" else ("molf", "within")
    names = models + ("A1", "sep")
    maps = {m: s["maps"][m] for m in models}
    maps["A1"] = np.repeat(s["density"][:, None], len(s["genes"]), 1)
    maps["sep"] = np.log1p(np.exp(log_rate_matrix(s, "sep", A.PRIMARY_FLOOR)))
    F = {m: log_rate_matrix(s, m, A.PRIMARY_FLOOR) for m in names}
    genes = common_genes(s)

    def measure(C, T):
        Tb = A.Tables(C, sm["i"], sm["j"], sm["g"], sm["h"])
        st = A.Strata(A.cell_codes(sm), Tb.informative)
        scorer = MapScorer(s, C=C, T=T, genes=genes)
        var0 = st.per_sampled(Tb.null_moments()[1])[0]
        out = dict(informative_fraction=st.per_sampled(Tb.informative.astype(float))[0], null_variance=var0, models={})
        for m in names:
            o = scorer(maps[m], cp="clip")
            t = Tb.log_odds(F[m])
            for tag, temp in (("uncal", 1.0), ("cal", temps_of(s, temps, m, PRIMARY))):
                S = Tb.score(temp * t)
                o[f"S_{tag}"] = st.per_sampled(S)[0]
                o[f"S_{tag}_informative"] = st.per_informative(S)[0]
                o[f"S_{tag}_per_var"] = o[f"S_{tag}"] / var0 if var0 > 0 else float("nan")
            o["concordance"] = concord(t, Tb, st)["accuracy"]
            out["models"][m] = o
        return out

    result = dict(common_genes=int(genes.sum()), original=measure(s["C"], s["T"]), fields={})
    runs, retained = {}, {}
    for field, C, T in thinned_replicates(s):
        retained.setdefault(field, []).append(T.sum() / s["T"].sum())
        runs.setdefault(field, []).append(measure(C, T))
    for field in FIELDS:
        result["fields"][field] = dict(retained=float(np.mean(retained[field])), mean=tree_mean(runs[field]),
                                       seed_sd=tree_apply(runs[field], lambda v: float(np.std(v))))
    return result


def tree_apply(items, fn):
    if isinstance(items[0], dict):
        return {k: tree_apply([x[k] for x in items], fn) for k in items[0]}
    return fn(items)


def tree_mean(items):
    return tree_apply(items, lambda v: float(np.mean(v)))


# ----------------------------------------------------------------------------- stage 2: one section
def score_one(item):
    t0 = time.time()
    temps = json.loads((X.WORK / "temperatures.json").read_text())
    s = load(item)
    k = kind(s)
    partners = partners_of(s)
    smp, T = tables_for(s, N_MAIN, "main", partners)
    groups, st = make_groups(smp, T, s["abundance"])
    out = dict(sid=s["sid"], cohort=s["cohort"], unit=s["unit"], n_spots=int(len(s["half"])), n_genes=len(s["genes"]),
               n_tables=int(T.n), eligible=int(s["eligible"]))
    var0 = T.null_moments()[1]
    width = np.where(T.informative, T.U - T.L + 1, 1)
    out["support"] = dict(informative=summarise(T.informative.astype(float), st, groups),
                          null_variance=summarise(var0, st, groups), median_width=float(np.median(width[T.informative])),
                          max_width=int(width.max()),
                          strata=int(st.K), genes_with_partners=int(sum(len(p) > 0 for p in partners)),
                          counts_type=np.bincount(smp["type"], minlength=3).tolist(),
                          counts_band=np.bincount(smp["band"], minlength=len(A.BANDS_UM)).tolist())
    names = MODELS[k] + SPOT_ONLY + COMP
    out["S"], out["concordance"] = {}, {}
    keep = {}
    for name in names:
        out["S"][name] = {}
        for f in A.FLOORS:
            if name in ("sep",) and f != A.PRIMARY_FLOOR:
                continue
            tag = TAG[f]
            t = T.log_odds(log_rate_matrix(s, name, f))
            vals = dict(uncal=T.score(t), cal=T.score(temps_of(s, temps, name, tag) * t))
            out["S"][name][tag] = {kk: summarise(v, st, groups) for kk, v in vals.items()}
            out["S"][name][tag]["temperature"] = temps_of(s, temps, name, tag)
            out["S"][name][tag]["max_abs_S"] = float(np.max(np.abs(vals["uncal"])))
            out["S"][name][tag]["max_abs_t"] = float(np.max(np.abs(t)))
            out["concordance"].setdefault(name, {})[tag] = concord(t, T, st)
            if tag == PRIMARY:
                keep[name] = vals
                out.setdefault("floored_fraction", {})[name] = (
                    float((np.expm1(s["maps"][name]) <= f).mean()) if name in MODELS[k] else None)
    # identity of composition rescaling with its base model, table by table
    base = "molf1" if k == "P1" else "molf"
    out["composition_vs_base"] = {c: dict(max_abs=float(np.max(np.abs(keep[c]["uncal"] - keep[base]["uncal"]))),
                                          mean_abs=float(np.mean(np.abs(keep[c]["uncal"] - keep[base]["uncal"]))))
                                  for c in COMP}
    # paired contrasts and nested-subset convergence
    pairs = ([("public", "molf5"), ("within", "public"), ("within", "molf5"), ("molf5", "molf1")] if k == "P1"
             else [("within", "molf")])
    out["contrasts"] = {f"{a}-{b}": {kk: st.per_sampled(keep[a][kk] - keep[b][kk]) for kk in ("uncal", "cal")}
                        for a, b in pairs}
    out["convergence"] = {}
    for fr in FRACTIONS:
        sl = slice(None, None, fr)
        sst = A.Strata(A.cell_codes(smp)[sl], T.informative[sl])
        e = {m: {kk: sst.per_sampled(keep[m][kk][sl]) for kk in ("uncal", "cal")} for m in MODELS[k]}
        e.update({f"{a}-{b}": {kk: sst.per_sampled((keep[a][kk] - keep[b][kk])[sl]) for kk in ("uncal", "cal")}
                  for a, b in pairs})
        out["convergence"][str(int(T.n / fr))] = e
    # independent second sample of tables
    smp2, T2 = tables_for(s, N_MAIN, "replicate", partners)
    st2 = A.Strata(A.cell_codes(smp2), T2.informative)
    out["replicate"] = {}
    for name in MODELS[k]:
        t = T2.log_odds(log_rate_matrix(s, name, A.PRIMARY_FLOOR))
        out["replicate"][name] = dict(uncal=st2.per_sampled(T2.score(t))[0],
                                      cal=st2.per_sampled(T2.score(temps_of(s, temps, name, PRIMARY) * t))[0])
    if k == "P2":                                             # leave-one-donor-out temperature, a sensitivity
        out["lodo"] = {}
        for name in MODELS[k]:
            temp = temps[f"P2lodo:{s['cohort']}:{s['unit']}|{name}|{PRIMARY}"]
            t = T.log_odds(log_rate_matrix(s, name, A.PRIMARY_FLOOR))
            out["lodo"][name] = dict(temperature=temp, S=st.per_sampled(T.score(temp * t)))
        out["reproduction"] = p2_reproduction(s)
    out["maps"] = part1_maps(s)
    out["factorial"] = factorial(s, T, smp, st)
    out["thinning"] = thinning(s, smp, temps)
    out["seconds"] = round(time.time() - t0, 1)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{s['sid']}.json").write_text(json.dumps(out))
    print(s["sid"], out["seconds"], "s", flush=True)
    return s["sid"]


def run_pool(fn, workers):
    items = all_sections()
    if workers <= 1:
        for it in items:
            fn(it)
        return
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(fn, items))


if __name__ == "__main__":
    stage = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    if stage == "calib":
        run_pool(calib_one, workers)
        (X.WORK / "temperatures.json").write_text(json.dumps(temperatures(), indent=1))
    elif stage == "score":
        run_pool(score_one, workers)
    elif stage == "aggregate":
        import aggregate
        aggregate.main()
    else:
        raise SystemExit("stage: calib | score | aggregate")
