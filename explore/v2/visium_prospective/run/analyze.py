"""Donor aggregation, confirmatory tests, sensitivities and trust gates from the per-section outputs in sections/<sid>/.
Writes results.json and tables.md.  All statistics are score_p2's."""
import json
import sys
from pathlib import Path

import numpy as np

import common as C

sys.dont_write_bytecode = True
sys.path.insert(0, str(C.P2))
import score_p2 as S  # noqa: E402

SEC = C.RUN / "sections"
INFER = ("L", "B-V")
HYP = ("H1", "H2", "H3", "H4")
RUNGS = ("G-i", "G-ii", "G-iii", "G-iv", "G-iv'")
ARMS = ("A1", "A1p", "A2", "A3", "A3_0", "A3_1", "A4")
COVS = ("density", "density_linear", "density_bins20", "total_rna", "tissue_fraction", "joint")
SETS = ("E_full", "tf90", "tf95", "interior_eroded")
BV_BLOCKS = [("BC:patient1",), ("BC:patient3",), ("BC:patient4", "BC:patient6"), ("BC:patient7", "BC:patient8", "BC:patient9"), ("BC:patient10",)]


def load():
    specs = {s["sid"]: s for s in C.sections()}
    data = {}
    for sid, s in specs.items():
        f = SEC / sid / "score.json"
        if f.exists():
            data[sid] = dict(spec=s, score=json.loads(f.read_text()))
    return specs, data


def members(data, cohort, group="primary"):
    """Section ids of a cohort under a sensitivity group."""
    out = []
    for sid, d in data.items():
        s = d["spec"]
        if s["cohort"] != cohort or d["score"].get("low_signal_excluded"):
            continue
        keep = s["role"] == "primary"
        if group == "S1":
            keep = keep or sid == "GSM8427435"
        if group == "S5":
            keep = keep or s["role"] == "S5"
        if group == "S4":
            keep = keep or s["role"] == "S4"
        if keep:
            out.append(sid)
    return sorted(out)


def target_block(data, sid, variant, target):
    v = data[sid]["score"]["variants"].get(variant)
    return None if v is None else v["targets"][target]


def get(block, *path):
    for k in path:
        if not isinstance(block, dict) or k not in block:
            return None
        block = block[k]
    return block


def donor_values(data, sids, fn):
    """fn(sid) -> float or None.  Returns ({donor: mean over sections}, sections without a value)."""
    vals, donor, missing = {}, {}, []
    for sid in sids:
        v = fn(sid)
        if v is None or not np.isfinite(v):
            missing.append(sid)
            continue
        vals[sid] = float(v)
        donor[sid] = data[sid]["spec"]["donor"]
    return S.donor_means(vals, donor), missing


def cell(data, sids, variant, target, sset, cov, arm, stat):
    def fn(sid):
        if sset.endswith("_gap") and data[sid]["score"]["h4_excluded_E_gap_lt_300"]:
            return None
        return get(target_block(data, sid, variant, target), "sets", sset, "cov", cov, arm, stat)
    return donor_values(data, sids, fn)


def estimate(dv, cohort):
    """Donor mean with the donor bootstrap interval; no p-value."""
    if not dv:
        return None
    x = np.array([dv[k] for k in sorted(dv)])
    out = {"mean": float(x.mean()), "n_donors": len(x), "positive_donors": int((x > 0).sum()), "donors": {k: float(dv[k]) for k in sorted(dv)}}
    if len(x) >= 3:
        out["ci95"] = list(S.cluster_bootstrap_ci(x, cohort))
    return out


def hypothesis_values(data, sids, variant="primary", sset="E_full", cov="density", arm="A3", a4="A4"):
    """Donor values of H1-H4 on one row set (H4 uses the matching *_gap set)."""
    def h1_parts(sid, what):
        b = target_block(data, sid, variant, "raw")
        if what == "rs":
            return get(b, "sets", sset, "shuffle", arm, "unrestricted", "r_shuffle")
        return get(b, "sets", sset, "cov", "density", arm, "m_total")
    both = [s for s in sids if h1_parts(s, "rs") is not None and h1_parts(s, "rc") is not None]
    rs, _ = donor_values(data, both, lambda s: h1_parts(s, "rs"))
    rc, _ = donor_values(data, both, lambda s: h1_parts(s, "rc"))
    out = {"H1": S.h1_donor_stat(rs, rc)}

    def h2(sid):
        a = get(target_block(data, sid, variant, "raw"), "sets", sset, "cov", "density", arm, "m_total")
        b = get(target_block(data, sid, variant, "cp10k"), "sets", sset, "cov", "density", arm, "m_total")
        return None if a is None or b is None else a - b
    out["H2"], _ = donor_values(data, sids, h2)
    out["H3"], _ = donor_values(data, sids, lambda s: get(target_block(data, s, variant, "raw"), "sets", sset, "shuffle", arm, "matched", "delta_residual"))

    def h4(sid):
        if data[sid]["score"]["h4_excluded_E_gap_lt_300"]:
            return None
        base = get(target_block(data, sid, variant, "raw"), "sets", sset + "_gap", "cov", cov)
        if not base or a4 not in base or arm not in base:
            return None
        return base[a4]["m_residual"] - base[arm]["m_residual"]
    out["H4"], _ = donor_values(data, sids, h4)
    if cov != "density":          # H1-H3 by another projector: only H3/H4 depend on it, and H3 is frozen on density
        out = {"H4": out["H4"]}
    return out


def confirmatory(data, cohort):
    sids = members(data, cohort)
    values = hypothesis_values(data, sids)
    res = S.hypotheses(values, cohort)
    for h in HYP:
        res[h]["donors"] = {k: values[h][k] for k in sorted(values[h])}
    res["sections"] = sids
    ab = lambda what: donor_values(data, sids, lambda s: get(target_block(data, s, "primary", "raw"), "sets", "E_full", *what))[0]
    res["r_correct_A3"] = float(np.mean(list(ab(("cov", "density", "A3", "m_total")).values())))
    res["r_shuffle_A3"] = float(np.mean(list(ab(("shuffle", "A3", "unrestricted", "r_shuffle")).values())))
    return res


def replication(conf):
    out = {}
    for h in HYP:
        rej = {c: bool(conf[c]["holm"][h]["reject"]) for c in INFER}
        sign = {c: int(np.sign(conf[c][h]["mean"])) for c in INFER}
        if all(rej.values()) and sign["L"] == sign["B-V"]:
            verdict = "replicated"
        elif sum(rej.values()) == 1:
            verdict = "cohort-specific (%s)" % next(c for c in INFER if rej[c])
        else:
            verdict = "not supported"
        out[h] = {"verdict": verdict, "rejected": rej, "sign": sign, "sign_agrees_with_stated_positive": {c: sign[c] > 0 for c in INFER}}
    return out


def decomposition_tables(data, cohort):
    out = {}
    sids = members(data, cohort)
    for variant in ("primary", "hds1", "hds2"):
        if variant != "primary" and cohort not in ("B-HD", "H"):
            continue
        for target in ("raw", "cp10k"):
            for sset in [x for s in SETS for x in (s, s + "_gap")] + ["E_full_unknown_label", "E_full_gap_concatenated"]:
                for cov in COVS:
                    for arm in ARMS + ("A3unk",):
                        row = {}
                        for stat in ("m_total", "m_shared", "m_residual", "m_partial"):
                            dv, _ = cell(data, sids, variant, target, sset, cov, arm, stat)
                            if dv:
                                row[stat] = estimate(dv, cohort) if cov in ("density", "total_rna") and sset in ("E_full", "E_full_gap") \
                                    else {"mean": float(np.mean(list(dv.values()))), "n_donors": len(dv)}
                        if not row:
                            continue
                        mt = row.get("m_total", {}).get("mean")
                        if mt is not None and mt >= 0.05 and "m_shared" in row:
                            row["shared_fraction"] = row["m_shared"]["mean"] / mt
                        out[f"{variant}|{target}|{sset}|{cov}|{arm}"] = row
    return out


def retained(data, cohort):
    rows = {}
    for sid in members(data, cohort, "S5" if cohort != "H" else "S4"):
        r = data[sid]["score"]["variants"]["primary"]["retained"]
        rows[sid] = dict({k: v["n"] for k, v in r.items()}, donor=data[sid]["spec"]["donor"], role=data[sid]["spec"]["role"])
    return rows


def h4_gene_sensitivity(data, cohort):
    """Added after unsealing (exploratory).  Where the ridge lost its veto, A3 and A4 are averaged over different genes: H4 on the
    genes defined for both, and with an undefined A4 map scored 0, from the per-gene arrays (averaged over the two halves)."""
    out = {}
    sids = members(data, cohort)
    for name in ("genes_defined_for_both", "undefined_A4_scored_0"):
        def fn(sid):
            z = np.load(SEC / sid / "genes.npz")
            a3, a4 = z["raw|E_full_gap|density|A3|residual"].astype(float), z["raw|E_full_gap|density|A4|residual"].astype(float)
            if name == "genes_defined_for_both":
                m = np.isfinite(a3) & np.isfinite(a4)
                return float(a4[m].mean() - a3[m].mean())
            m = np.isfinite(a3)
            return float(np.where(np.isfinite(a4[m]), a4[m], 0.0).mean() - a3[m].mean())
        out[name] = estimate(donor_values(data, sids, fn)[0], cohort)
    return out


def secondary(data, cohort):
    sids = members(data, cohort)
    out = {}
    for target in ("raw", "cp10k"):
        for name, a, b in (("A1_minus_A3", "A1", "A3"), ("A1p_minus_A3", "A1p", "A3"), ("A3_0_minus_A3_1", "A3_0", "A3_1")):
            x, _ = cell(data, sids, "primary", target, "E_full", "density", a, "m_total")
            y, _ = cell(data, sids, "primary", target, "E_full", "density", b, "m_total")
            out[f"{name}|{target}"] = estimate({k: x[k] - y[k] for k in x}, cohort)
    interior = {}
    for sset in SETS:
        v = hypothesis_values(data, sids, sset=sset)
        interior[sset] = {h: estimate(v[h], cohort) for h in HYP}
        interior[sset]["sections_scored"] = sum(1 for s in sids if get(target_block(data, s, "primary", "raw"), "sets", sset, "cov") is not None)
    out["hypotheses_by_set"] = interior
    arms = {}
    for arm in ("A3_0", "A3_1", "A1", "A1p", "A2"):
        v = hypothesis_values(data, sids, arm=arm)
        arms[arm] = {h: estimate(v[h], cohort) for h in HYP}
    out["hypotheses_by_arm"] = arms
    out["H4_linear_in_D"] = estimate(hypothesis_values(data, sids, cov="density_linear")["H4"], cohort)
    out["H4_bins20"] = estimate(hypothesis_values(data, sids, cov="density_bins20")["H4"], cohort)
    for cov in ("density_linear", "density_bins20"):
        x, _ = cell(data, sids, "primary", "raw", "E_full", cov, "A3", "m_residual")
        out[f"A3_residual_{cov}"] = estimate(x, cohort)

    def h4cat(sid):
        d = get(target_block(data, sid, "primary", "raw"), "sets", "E_full_gap_concatenated", "cov", "density")
        return None if d is None or data[sid]["score"]["h4_excluded_E_gap_lt_300"] else d["A4"]["m_residual"] - d["A3"]["m_residual"]
    out["H4_concatenated_halves"] = estimate(donor_values(data, sids, h4cat)[0], cohort)

    unk = {}
    for what, path in (("m_total", ("cov", "density", "A3unk", "m_total")), ("m_residual", ("cov", "density", "A3unk", "m_residual")),
                       ("r_shuffle", ("shuffle", "A3unk", "unrestricted", "r_shuffle"))):
        unk[what] = estimate(donor_values(data, sids, lambda s: get(target_block(data, s, "primary", "raw"), "sets", "E_full_unknown_label", *path))[0], cohort)
    out["unknown_label"] = unk
    zero = {}
    for arm in ("A1", "A2", "A3"):
        for target in ("raw", "cp10k"):
            zero[f"{arm}|{target}"] = estimate(donor_values(data, sids, lambda s: get(target_block(data, s, "primary", target), "sets", "E_full", "zero_score_m_total", arm))[0], cohort)
    out["zero_score"] = zero
    tert = {}
    for target in ("raw", "cp10k"):
        for t in "012":
            for arm in ("A1", "A2", "A3"):
                tert[f"{target}|T{t}|{arm}"] = estimate(donor_values(data, sids, lambda s: get(target_block(data, s, "primary", target), "density_tertiles", t, "m_r", arm))[0], cohort)
    out["density_tertiles"] = tert
    cf = {}
    for target in ("raw", "cp10k"):
        for arm in ("A1", "A3"):
            for stat in ("m_total", "m_shared", "m_residual", "m_identity_gap"):
                cf[f"{target}|{arm}|{stat}"] = estimate(donor_values(data, sids, lambda s: get(target_block(data, s, "primary", target), "crossfit_density", arm, stat))[0], cohort)
    out["crossfit"] = cf
    return out


def sensitivities(data, cohort):
    """H1-H4 estimates under the section / donor sensitivity sets; p-values are shown only as descriptive numbers."""
    groups = {}

    def add(name, values):
        row = {}
        for h in HYP:
            e = estimate(values[h], cohort)
            if e and cohort in INFER:
                e["p_signflip_descriptive"] = S.sign_flip_p([values[h][k] for k in sorted(values[h])])
            row[h] = e
        groups[name] = row
    base = hypothesis_values(data, members(data, cohort))
    add("primary", base)
    if cohort == "L":
        add("S1_with_LM_SD_6", hypothesis_values(data, members(data, cohort, "S1")))
        comp = C.gates()["cohort_status"]["L"]["donor_slide_components_after_gates"]
        for c in comp:
            add("S3_without_slides_" + "+".join(x.split("-")[-1] for x in c["slides"]),
                {h: {d: v for d, v in base[h].items() if d not in c["donors"]} for h in HYP})
            add("S3_only_slides_" + "+".join(x.split("-")[-1] for x in c["slides"]),
                {h: {d: v for d, v in base[h].items() if d in c["donors"]} for h in HYP})
    if cohort == "B-V":
        for b in BV_BLOCKS:
            add("S2_without_" + "+".join(x.split(":")[1] for x in b), {h: {d: v for d, v in base[h].items() if d not in b} for h in HYP})
    if cohort in ("L", "B-V", "B-HD"):
        add("S5_with_mask_limited", hypothesis_values(data, members(data, cohort, "S5")))
    if cohort == "H":
        add("S4_with_M2_in_M6_M2", hypothesis_values(data, members(data, cohort, "S4")))
    if cohort in ("B-HD", "H"):
        for v in ("hds1", "hds2"):
            add(v.upper().replace("HDS", "HD-S"), hypothesis_values(data, members(data, cohort), variant=v))
    return groups


# ------------------------------------------------------------------ trust gates
def trust_load(data, sids):
    out = {}
    for sid in sids:
        out[sid] = dict(np.load(SEC / sid / "trust.npz"))
    return out


def auroc(score, z):
    from sklearn.metrics import roc_auc_score
    ok = np.isfinite(score)
    return float(roc_auc_score(z[ok], score[ok])) if len(set(z[ok])) == 2 else None


def top10(score, r):
    order = np.argsort(-score, kind="stable")
    return float(r[order][: max(1, int(np.ceil(0.1 * len(r))))].mean())


def map_set(T, c):
    """Maps used for every rung of one checkpoint: defined outcome and defined history (identical rows across rungs)."""
    return T["outcome_ok"].astype(bool) & np.isfinite(T[f"c{c}|r"]) & np.isfinite(T[f"c{c}|hist_mean"])


def trust_cohort(data, cohort):
    sids = members(data, cohort)
    tr = trust_load(data, sids)
    donor = {s: data[s]["spec"]["donor"] for s in sids}
    out = {"sections": sids, "checkpoints": {}}
    contrasts = {}
    for c in (0, 1):
        per = {k: {r: {} for r in RUNGS} for k in ("auac", "auroc", "top10")}
        pooled = {r: [] for r in RUNGS}
        R, D, P, gvalid, mean_r = [], [], [], {}, {}
        for sid in sids:
            T = tr[sid]
            m = map_set(T, c)
            r = T[f"c{c}|r"][m]
            z = (r >= 0.15).astype(int)
            gvalid[sid] = bool(T[f"c{c}|gii_valid"])
            mean_r[sid] = float(r.mean())
            for rung in RUNGS:
                sc = T[f"c{c}|score|{rung}"][m]
                assert np.isfinite(sc).all(), "rung score undefined on the common map set"
                per["auac"][rung][sid] = S.auac(sc, r)
                per["auroc"][rung][sid] = auroc(sc, z)
                per["top10"][rung][sid] = top10(sc, r)
                pooled[rung].append(sc)
            R.append(r)
            D += [donor[sid]] * len(r)
            P.append(T[f"c{c}|score|G-vi_clf"][m])
        r_all = np.concatenate(R)
        ck = {"n_maps": len(r_all), "gii_valid": gvalid, "mean_r_all_maps": float(r_all.mean()), "rungs": {}}
        for rung in RUNGS:
            sc = np.concatenate(pooled[rung])
            row = {}
            for k in ("auac", "auroc", "top10"):
                dv, _ = donor_values(data, sids, lambda s: per[k][rung][s])
                row[k] = estimate(dv, cohort)
            row.update(auac_pooled_maps=S.auac(sc, r_all), auroc_pooled_maps=auroc(sc, (r_all >= 0.15).astype(int)), top10_pooled_maps=top10(sc, r_all))
            ck["rungs"][rung] = row
        for name, a, b in (("G-iv'_minus_G-iv", "G-iv'", "G-iv"), ("G-iv_minus_G-i", "G-iv", "G-i")):
            x, _ = donor_values(data, sids, lambda s: per["auac"][a][s])
            y, _ = donor_values(data, sids, lambda s: per["auac"][b][s])
            d = S.mean_isolation_contrast(x, y)
            res = S.test_contrast(d, cohort)
            res["donors"] = d
            res["pooled_maps_difference"] = ck["rungs"][a]["auac_pooled_maps"] - ck["rungs"][b]["auac_pooled_maps"]
            contrasts[f"c{c}|{name}"] = res
        prob, z, dn = np.concatenate(P), (r_all >= 0.15).astype(float), np.array(D)
        ck["calibration"] = {str(t): S.calibration_report(prob, z, dn, t) for t in (0.80, 0.90)}
        ck["base_rate_z"] = float(z.mean())
        out["checkpoints"][str(c)] = ck
    out["contrasts"] = contrasts
    out["holm"] = S.holm({k: v["p_signflip"] for k, v in contrasts.items()})
    out["lodo_gv_exploratory"] = lodo_gv(data, tr, sids, cohort)
    return out


def lodo_gv(data, tr, sids, cohort):
    """Exploratory: gates on the ensemble maps fitted after unsealing, leave-one-donor-out inside the cohort (target r of A3)."""
    donor = {s: data[s]["spec"]["donor"] for s in sids}
    keys = ("hist_mean", "pred_sd", "pred_mean", "pred_prev", "disagree")
    maps = {}
    for sid in sids:
        T = tr[sid]
        m = T["outcome_ok"].astype(bool) & np.isfinite(T["ens|r"]) & np.isfinite(T["ens|hist_mean"]) & np.isfinite(T["ens|disagree"])
        maps[sid] = dict({k: T[f"ens|{k}"][m] for k in keys}, r=T["ens|r"][m])
    rungs = ("G-i", "G-iv", "G-iv'", "G-v")
    per = {r: {} for r in rungs}
    for held in sorted(set(donor.values())):
        train = [s for s in sids if donor[s] != held]
        F = {k: np.concatenate([maps[s][k] for s in train]) for k in keys}
        y = np.concatenate([maps[s]["r"] for s in train])
        for rung in rungs:
            g = S.Gate(rung, task="reg", seed=0).fit(F, y)
            for s in sids:
                if donor[s] == held:
                    per[rung][s] = S.auac(g.score(maps[s]), maps[s]["r"])
    dv = {r: donor_values(data, sids, lambda s: per[r][s])[0] for r in rungs}
    out = {r: estimate(dv[r], cohort) for r in rungs}
    out["G-v_minus_G-iv'"] = estimate({d: dv["G-v"][d] - dv["G-iv'"][d] for d in dv["G-v"]}, cohort)
    return out


# ------------------------------------------------------------------ tables
def f(x, n=3):
    return "–" if x is None else f"{x:+.{n}f}" if x < 0 else f"{x:.{n}f}"


def est(e, n=3):
    if not e:
        return "–"
    ci = f" [{f(e['ci95'][0], n)}, {f(e['ci95'][1], n)}]" if "ci95" in e else ""
    return f"{f(e['mean'], n)}{ci}"


def tables(res):
    L = ["# P2 prospective evaluation: tables", "", "Generated by `analyze.py` from `sections/`. Donor-weighted means; intervals are 95% donor-cluster bootstrap. No pooling across cohorts.", ""]
    L += ["## Confirmatory H1–H4", "", "| cohort | hypothesis | donors | estimate | 95% CI | positive donors | exact p | Holm threshold | reject |", "|---|---|---|---|---|---|---|---|---|"]
    for c in INFER:
        r = res["confirmatory"][c]
        for h in HYP:
            v, hm = r[h], r["holm"][h]
            L.append(f"| {c} | {h} | {v['n_donors']} | {f(v['mean'], 4)} | [{f(v['ci95_cluster_bootstrap'][0], 4)}, {f(v['ci95_cluster_bootstrap'][1], 4)}] | {v['positive_donors']}/{v['n_donors']} | {v['p_signflip']:.5f} | {hm['threshold']:.5f} | {'yes' if hm['reject'] else 'no'} |")
    L += ["", "| hypothesis | replication verdict |", "|---|---|"] + [f"| {h} | {v['verdict']} |" for h, v in res["replication"].items()]
    L += ["", "Secondary contrasts (exploratory, intervals only):", "", "| cohort | quantity | raw | CP10K |", "|---|---|---|---|"]
    for c in C.ORDER:
        for name in ("A1_minus_A3", "A1p_minus_A3", "A3_0_minus_A3_1"):
            L.append(f"| {c} | {name} | {est(res['secondary'][c][name + '|raw'])} | {est(res['secondary'][c][name + '|cp10k'])} |")
    L += ["", "H4 with matched genes (added after unsealing): " + "; ".join(f"{c}: both-defined {est(res['h4_gene_sensitivity'][c]['genes_defined_for_both'], 4)}, A4-undefined=0 {est(res['h4_gene_sensitivity'][c]['undefined_A4_scored_0'], 4)}" for c in INFER)]
    L += ["", "## Per-donor confirmatory values", "", "| cohort | donor | H1 | H2 | H3 | H4 |", "|---|---|---|---|---|---|"]
    for c in INFER:
        r = res["confirmatory"][c]
        for d in sorted(r["H1"]["donors"]):
            L.append(f"| {c} | {d} | " + " | ".join(f(r[h]['donors'].get(d), 4) for h in HYP) + " |")
    for c in ("B-HD", "H"):
        L += ["", f"## {c} (descriptive only): per donor", "", "| variant | donor | H1 quantity | H2 quantity | H3 quantity | H4 quantity |", "|---|---|---|---|---|---|"]
        for name, row in res["sensitivities"][c].items():
            donors = sorted({d for h in HYP if row[h] for d in row[h]["donors"]})
            for d in donors:
                L.append(f"| {name} | {d} | " + " | ".join(f(row[h]['donors'].get(d), 4) if row[h] else "–" for h in HYP) + " |")
    L += ["", "## Decomposition on E_full (covariate = H&E density D, or total RNA T)", "",
          "| cohort | target | arm | total r | shared (D) | residual (D) | shared fraction (D) | shared (T) | residual (T) |", "|---|---|---|---|---|---|---|---|---|"]
    for c in C.ORDER:
        t = res["decomposition"][c]
        for target in ("raw", "cp10k"):
            for arm in ("A1", "A1p", "A2", "A3", "A3_0", "A3_1"):
                a, b = t.get(f"primary|{target}|E_full|density|{arm}", {}), t.get(f"primary|{target}|E_full|total_rna|{arm}", {})
                L.append(f"| {c} | {target} | {arm} | {est(a.get('m_total'))} | {est(a.get('m_shared'))} | {est(a.get('m_residual'))} | {f(a.get('shared_fraction'), 2)} | {est(b.get('m_shared'))} | {est(b.get('m_residual'))} |")
    L += ["", "## E_full_gap (rows shared with the same-section ridge; halves averaged)", "", "| cohort | target | arm | total r | shared (D) | residual (D) |", "|---|---|---|---|---|---|"]
    for c in C.ORDER:
        for target in ("raw", "cp10k"):
            for arm in ("A1", "A2", "A3", "A4"):
                a = res["decomposition"][c].get(f"primary|{target}|E_full_gap|density|{arm}", {})
                L.append(f"| {c} | {target} | {arm} | {est(a.get('m_total'))} | {est(a.get('m_shared'))} | {est(a.get('m_residual'))} |")
    L += ["", "## Interior controls (A3, raw unless stated)", "", "| cohort | set | sections scored | donors (H1) | H1 quantity | H2 quantity | H3 quantity | H4 quantity (donors) |", "|---|---|---|---|---|---|---|---|"]
    for c in C.ORDER:
        for s, row in res["secondary"][c]["hypotheses_by_set"].items():
            L.append(f"| {c} | {s} | {row['sections_scored']} | {row['H1']['n_donors'] if row['H1'] else 0} | {est(row['H1'], 4)} | {est(row['H2'], 4)} | {est(row['H3'], 4)} | {est(row['H4'], 4)} ({row['H4']['n_donors'] if row['H4'] else 0}) |")
    L += ["", "## Covariate variants for A3, raw, on each set (donor means of m_shared / m_residual)", "", "| cohort | set | covariate | shared | residual | donors |", "|---|---|---|---|---|---|"]
    for c in C.ORDER:
        for s in SETS:
            for cov in COVS:
                a = res["decomposition"][c].get(f"primary|raw|{s}|{cov}|A3")
                if a:
                    L.append(f"| {c} | {s} | {cov} | {f(a['m_shared']['mean'])} | {f(a['m_residual']['mean'])} | {a['m_total']['n_donors']} |")
    L += ["", "## Sensitivity sets (H1–H4 quantities)", "", "| cohort | set | H1 | H2 | H3 | H4 |", "|---|---|---|---|---|---|"]
    for c in C.ORDER:
        for name, row in res["sensitivities"][c].items():
            L.append(f"| {c} | {name} | " + " | ".join((f"{f(row[h]['mean'], 4)} (n={row[h]['n_donors']})" if row[h] else "–") for h in HYP) + " |")
    L += ["", "## Single-checkpoint trust gates (L, B-V)", "", "| cohort | checkpoint | rung | AUAC (donor mean) | AUAC pooled maps | AUROC Z pooled | top-10% mean r pooled |", "|---|---|---|---|---|---|---|"]
    for c in INFER:
        t = res["trust"][c]
        for k, ck in t["checkpoints"].items():
            for rung, row in ck["rungs"].items():
                L.append(f"| {c} | {k} | {rung} | {est(row['auac'], 4)} | {f(row['auac_pooled_maps'], 4)} | {f(row['auroc_pooled_maps'])} | {f(row['top10_pooled_maps'])} |")
    L += ["", "| cohort | contrast | estimate | 95% CI | positive donors | exact p | Holm reject |", "|---|---|---|---|---|---|---|"]
    for c in INFER:
        t = res["trust"][c]
        for k, v in t["contrasts"].items():
            L.append(f"| {c} | {k.replace('|', ' ')} | {f(v['mean'], 4)} | [{f(v['ci95_cluster_bootstrap'][0], 4)}, {f(v['ci95_cluster_bootstrap'][1], 4)}] | {v['positive_donors']}/{v['n_donors']} | {v['p_signflip']:.5f} | {'yes' if t['holm'][k]['reject'] else 'no'} |")
    L += ["", "## Calibration of G-vi (frozen classifier)", "", "| cohort | ckpt | tau | base rate | coverage | accepted maps | accepted donors | max donor share | precision pooled | precision donor | mean p accepted | shortfall | ECE | Brier | failure | transfers |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in INFER:
        for k, ck in res["trust"][c]["checkpoints"].items():
            for tau, v in ck["calibration"].items():
                L.append(f"| {c} | {k} | {tau} | {f(ck['base_rate_z'])} | {f(v['coverage'])} | {v['n_accepted']} | {v['accepted_donors']} | {f(v['max_donor_share'], 2)} | {f(v['precision_pooled'])} | {f(v['precision_donor_weighted'])} | {f(v['mean_predicted_prob_accepted'])} | {f(v['shortfall_pred_minus_obs'])} | {f(v['ece'])} | {f(v['brier'])} | {', '.join(v['calibration_failure']) or 'none'} | {v['absolute_precision_transfers']} |")
    L += ["", "## Exploratory: leave-one-donor-out gates on the ensemble (includes G-v disagreement)", "", "| cohort | G-i | G-iv | G-iv' | G-v | G-v − G-iv' |", "|---|---|---|---|---|---|"]
    for c in INFER:
        g = res["trust"][c]["lodo_gv_exploratory"]
        L.append(f"| {c} | " + " | ".join(est(g[k], 4) for k in ("G-i", "G-iv", "G-iv'", "G-v", "G-v_minus_G-iv'")) + " |")
    L += ["", "## Retained units per section", "", "| cohort | section | donor | role | E_full | tf90 | tf95 | eroded interior | E_full_gap |", "|---|---|---|---|---|---|---|---|---|"]
    for c in C.ORDER:
        for sid, r in res["retained"][c].items():
            L.append(f"| {c} | {sid} | {r['donor']} | {r['role']} | {r['E_full']} | {r['tf90']} | {r['tf95']} | {r['interior_eroded']} | {r['E_full_gap']} |")
    return "\n".join(L) + "\n"


def main():
    specs, data = load()
    res = {"sections_expected": sorted(specs), "sections_scored": sorted(data),
           "low_signal_excluded": sorted(s for s, d in data.items() if d["score"].get("low_signal_excluded"))}
    res["confirmatory"] = {c: confirmatory(data, c) for c in INFER}
    res["replication"] = replication(res["confirmatory"])
    res["decomposition"] = {c: decomposition_tables(data, c) for c in C.ORDER}
    res["secondary"] = {c: secondary(data, c) for c in C.ORDER}
    res["sensitivities"] = {c: sensitivities(data, c) for c in C.ORDER}
    res["h4_gene_sensitivity"] = {c: h4_gene_sensitivity(data, c) for c in C.ORDER}
    res["retained"] = {c: retained(data, c) for c in C.ORDER}
    res["trust"] = {c: trust_cohort(data, c) for c in INFER}
    res["section_qc"] = {s: {"split": d["score"]["split"], "h4_excluded": d["score"]["h4_excluded_E_gap_lt_300"],
                             "shuffle_mc": {t: d["score"]["variants"]["primary"]["targets"][t].get("shuffle_mc") for t in ("raw", "cp10k")},
                             "ridge_lambda": {t: {k: v.get("lambda") for k, v in d["score"]["variants"]["primary"]["targets"][t]["ridge"].items()} for t in ("raw", "cp10k")}}
                         for s, d in data.items()}
    qc = C.RUN / "qc.json"
    if qc.exists():
        res["image_qc"] = json.loads(qc.read_text())
    (C.RUN / "results.json").write_text(json.dumps(res, indent=1, default=float))
    (C.RUN / "tables.md").write_text(tables(res), encoding="utf-8")
    print("sections", len(data), "of", len(specs))
    for c in INFER:
        for h in HYP:
            v = res["confirmatory"][c][h]
            print(c, h, v["n_donors"], round(v["mean"], 4), [round(x, 4) for x in v["ci95_cluster_bootstrap"]], v["positive_donors"],
                  round(v["p_signflip"], 5), res["confirmatory"][c]["holm"][h]["reject"])
    print({h: v["verdict"] for h, v in res["replication"].items()})


if __name__ == "__main__":
    main()
