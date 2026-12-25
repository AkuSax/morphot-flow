"""Aggregate the per-section JSON files into results.json and tables.md (python aggregate.py [sections_dir]).

Priority 1: halves -> sections -> donor/slide blocks -> studies, the eight studies weigh the same.
Priority 2: sections -> donors, donors weigh the same inside a cohort.
`mc_se` is the Monte-Carlo standard error from the finite number of sampled tables; `unit_se` is the standard error
over studies (P1) or donors (P2) of the same quantity.  The counts are not new, so every number is exploratory.
"""
import json
import sys
from pathlib import Path

import numpy as np

import data as X

HERE = Path(__file__).resolve().parent
COHORTS = ("P1", "L", "B-V", "B-HD", "H")
F1 = "f1e-3"
FLOOR_TAGS = ("f1e-4", "f1e-3", "f1e-2")
MODELS = {"P1": ["molf1", "molf5", "public", "within"], "P2": ["molf", "within"]}
CONTROLS = ["A1", "A1p", "sep"]
COMP = ["comp_exact", "comp_pipeline", "comp_pseudocount", "comp_log_as_lograte"]


def family(c):
    return "P1" if c == "P1" else "P2"


class Cohort:
    def __init__(self, name, sections, block):
        self.name = name
        self.sec = sections
        ids = sorted(sections)
        tree = {}
        for i in ids:
            tree.setdefault(sections[i]["unit"], {}).setdefault(block.get(i, i), []).append(i)
        self.units = sorted(tree)
        self.W = np.zeros((len(self.units), len(ids)))
        for u, unit in enumerate(self.units):
            blocks = tree[unit]
            for members in blocks.values():
                for i in members:
                    self.W[u, ids.index(i)] = 1 / len(blocks) / len(members)
        self.ids = ids
        self.w = self.W.mean(0)

    def values(self, fn):
        return np.array([fn(self.sec[i]) for i in self.ids], float)

    def est(self, fn, var=None, keep_units=False):
        """Mean over units; unit values and SE; Monte-Carlo SE if a per-section variance function is given."""
        u = self.W @ self.values(fn)
        out = dict(mean=float(u.mean()), unit_se=float(u.std(ddof=1) / np.sqrt(len(u))) if len(u) > 1 else None,
                   positive=int((u > 0).sum()), n_units=len(u))
        if var is not None:
            out["mc_se"] = float(np.sqrt(self.w ** 2 @ self.values(var)))
        if keep_units:
            out["units"] = dict(zip(self.units, u.tolist()))
            if var is not None:
                out["unit_mc_se"] = dict(zip(self.units, np.sqrt(self.W ** 2 @ self.values(var)).tolist()))
        return out

    def pair(self, fn_pair, keep_units=False):
        """fn_pair(section) -> (estimate, MC variance)."""
        return self.est(lambda s: fn_pair(s)[0], lambda s: fn_pair(s)[1], keep_units)


def s_block(C, name, tag, temp, which="sampled"):
    return lambda s: s["S"][name][tag][temp][which]


def leaderboard(C, fam):
    out = {}
    for name in MODELS[fam] + CONTROLS + COMP:
        row = out[name] = {}
        for tag in FLOOR_TAGS:
            if tag not in C.sec[C.ids[0]]["S"][name]:
                continue
            r = row[tag] = {}
            for temp in ("uncal", "cal"):
                r[temp] = dict(per_sampled=C.pair(s_block(C, name, tag, temp), keep_units=tag == F1),
                               per_informative=C.pair(s_block(C, name, tag, temp, "informative")))
            r["temperature"] = float(np.mean(C.values(lambda s: s["S"][name][tag]["temperature"])))
            r["temperature_range"] = [float(f(C.values(lambda s: s["S"][name][tag]["temperature"]))) for f in (np.min, np.max)]
            r["max_abs_S"] = float(C.values(lambda s: s["S"][name][tag]["max_abs_S"]).max())
            r["max_abs_t"] = float(C.values(lambda s: s["S"][name][tag]["max_abs_t"]).max())
            r["concordance"] = {k: C.est(lambda s: s["concordance"][name][tag][k], keep_units=(k == "accuracy" and tag == F1))
                                for k in ("accuracy", "tie_fraction", "zero_t_fraction")}
        if name in MODELS[fam]:
            row["floored_fraction"] = float(np.mean(C.values(lambda s: s["floored_fraction"][name])))
    return out


def strata_tables(C, fam):
    out = {}
    for gname in ("band", "type", "abundance"):
        keys = sorted({k for s in C.sec.values() for k in s["support"]["informative"][gname]}, key=int)
        out[gname] = {}
        for k in keys:
            have = {i: s for i, s in C.sec.items() if k in s["support"]["informative"][gname]}
            sub = Cohort(C.name, have, C.block)
            row = out[gname][k] = dict(
                sections=len(have),
                informative_fraction=sub.est(lambda s: s["support"]["informative"][gname][k]["sampled"][0])["mean"],
                models={})
            for name in MODELS[fam]:
                row["models"][name] = {
                    temp: {w: sub.pair(lambda s: s["S"][name][F1][temp][gname][k][w])["mean"] for w in ("sampled", "informative")}
                    for temp in ("uncal", "cal")}
    return out


def support(C):
    out = dict(sections=len(C.ids), units=len(C.units),
               informative=C.est(lambda s: s["support"]["informative"]["sampled"][0], keep_units=True),
               null_variance=C.est(lambda s: s["support"]["null_variance"]["sampled"][0]),
               median_width=float(np.median(C.values(lambda s: s["support"]["median_width"]))),
               max_width=int(C.values(lambda s: s["support"]["max_width"]).max()),
               spots=int(C.values(lambda s: s["n_spots"]).sum()), tables=int(C.values(lambda s: s["n_tables"]).sum()),
               genes_median=float(np.median(C.values(lambda s: s["n_genes"]))),
               genes_with_partners_median=float(np.median(C.values(lambda s: s["support"]["genes_with_partners"]))))
    return out


def contrasts(C):
    out = {}
    for key in C.sec[C.ids[0]]["contrasts"]:
        a, b = key.split("-")
        out[key] = {}
        for temp in ("uncal", "cal"):
            e = C.pair(lambda s: s["contrasts"][key][temp], keep_units=True)
            e["mc_over_unit_se"] = e["mc_se"] / e["unit_se"] if e.get("unit_se") else None
            u, m = np.array(list(e["units"].values())), np.array(list(e["unit_mc_se"].values()))
            e["units_stable"] = int((np.abs(u) > 2 * m).sum())
            out[key][temp] = e
    return out


def convergence(C):
    out = {}
    sizes = sorted({int(k) for s in C.sec.values() for k in s["convergence"]})
    ordered = {i: sorted(s["convergence"], key=int) for i, s in C.sec.items()}
    for pos in range(len(next(iter(ordered.values())))):
        n = int(np.mean([int(o[pos]) for o in ordered.values()]))
        row = out[str(n)] = {}
        for name in next(iter(C.sec.values()))["convergence"][ordered[C.ids[0]][pos]]:
            row[name] = {}
            for temp in ("uncal", "cal"):
                get = lambda s: s["convergence"][sorted(s["convergence"], key=int)[pos]][name][temp]
                e = C.pair(get)
                row[name][temp] = dict(mean=e["mean"], mc_se=e["mc_se"], unit_se=e["unit_se"],
                                       mc_over_unit_se=e["mc_se"] / e["unit_se"] if e["unit_se"] else None)
    assert sizes
    return out


def replicate(C, fam):
    return {name: {temp: dict(main=C.pair(s_block(C, name, F1, temp))["mean"],
                              replicate=C.est(lambda s: s["replicate"][name][temp])["mean"])
                   for temp in ("uncal", "cal")} for name in MODELS[fam]}


def map_tables(C, fam):
    names = ["molf1", "molf5", "molf_composition", "public", "within"] if fam == "P1" else ["molf", "within"]
    out = {}
    for name in names:
        keys = C.sec[C.ids[0]]["maps"][name]
        out[name] = {k: C.est(lambda s: s["maps"][name][k], keep_units=k in ("D", "residual", "r"))
                     for k in keys if k != "linear_D_gap"}
        out[name]["linear_D_gap"] = float(C.values(lambda s: s["maps"][name]["linear_D_gap"]).max())
    return out


def transform_check(C):
    """One-draw MoLF against its own composition transform, published convention and exact common mask."""
    out = {}
    for convention, get in (("published", lambda s, n: s["maps"][n]), ("common_mask", lambda s, n: s["maps"]["common_mask"][n])):
        out[convention] = {}
        for k in ("r", "residual", "wrong", "D"):
            d = C.W @ C.values(lambda s: get(s, "molf_composition")[k] - get(s, "molf1")[k])
            out[convention][k] = dict(mean_change=float(d.mean()), studies_up=int((d > 0).sum()), studies_down=int((d < 0).sum()),
                                      base=float((C.W @ C.values(lambda s: get(s, "molf1")[k])).mean()),
                                      composition=float((C.W @ C.values(lambda s: get(s, "molf_composition")[k])).mean()))
    return out


def a4_minus_a3(C):
    """Astra's Priority 2 buffered identity comparison: matched residual lift, A4 minus A3."""
    out = {}
    for key, get in (("within_halves", lambda s, n: s["maps"][n]["D"]), ("concatenated", lambda s, n: s["maps"][n]["D_concatenated"])):
        a, b = C.est(lambda s: get(s, "molf")), C.est(lambda s: get(s, "within"))
        d = C.est(lambda s: get(s, "within") - get(s, "molf"), keep_units=True)
        out[key] = dict(A3=a["mean"], A4=b["mean"], diff=d["mean"], positive=d["positive"], n=d["n_units"], donors=d["units"])
    r = {a: C.est(lambda s: s["reproduction"]["delta_res"][a])["mean"] for a in ("A3", "A4")}
    out["frozen_scorer_recomputed"] = dict(**r, diff=C.est(lambda s: s["reproduction"]["delta_res"]["A4"] - s["reproduction"]["delta_res"]["A3"])["mean"],
                                          max_gap_to_score_json=float(C.values(lambda s: s["reproduction"]["max_gap"]).max()))
    return out


def factorial(C, fam):
    first = C.sec[C.ids[0]]["factorial"]["cells"]
    cells, units = {}, {}
    for comp, row in first.items():
        cells[comp] = {"cp_r": C.est(lambda s: s["factorial"]["cells"][comp]["cp_r"])["mean"]}
        for total in row:
            if total == "cp_r":
                continue
            cells[comp][total] = {}
            for k in ("r", "residual", "D", "S_mean", "S_max_abs_change"):
                v = C.values(lambda s: s["factorial"]["cells"][comp][total][k])
                if k == "S_max_abs_change":
                    cells[comp][total][k] = float(v.max())
                else:
                    u = C.W @ v
                    cells[comp][total][k] = float(u.mean())
                    if k == "r":
                        units[comp, total] = u
    # does a pure change of totals flip which of two models has the higher raw r?
    models = MODELS[fam]
    totals = [t for t in first[models[0]] if t not in ("cp_r", "oracle_rna")]
    flips = {}
    for i, a in enumerate(models):
        for b in models[i + 1:]:
            base = units[a, "own"] - units[b, "own"]
            grid = []
            for ta in totals:
                for tb in totals:
                    d = units[a, ta] - units[b, tb]
                    grid.append(dict(total_a=ta, total_b=tb, pooled=float(d.mean()),
                                     pooled_flip=bool(np.sign(d.mean()) != np.sign(base.mean())),
                                     units_flipped=int((np.sign(d) != np.sign(base)).sum())))
            named = {"both_common": ("common", "common"), "both_constant": ("constK", "constK"),
                     "totals_exchanged": ("of_" + b, "of_" + a), "a_takes_b_total": ("of_" + b, "own"),
                     "b_takes_a_total": ("own", "of_" + a)}
            flips[f"{a}-{b}"] = dict(
                own=dict(pooled=float(base.mean()), units_positive=int((base > 0).sum()), n=len(base)),
                named={k: next(g for g in grid if (g["total_a"], g["total_b"]) == v) for k, v in named.items() if v[0] in totals and v[1] in totals},
                grid_cells=len(grid), grid_pooled_flips=sum(g["pooled_flip"] for g in grid),
                grid_any_unit_flip=sum(g["units_flipped"] > 0 for g in grid))
    control = {}
    for total in ("common", "density", "constK"):
        if ("hist", total) in units:
            control[total] = dict(hist_r=float(units["hist", total].mean()),
                                  beats={m: dict(pooled=bool(units["hist", total].mean() > units[m, "own"].mean()),
                                                 units=int((units["hist", total] > units[m, "own"]).sum()))
                                         for m in models})
    return dict(cells=cells, rank_flips=flips, separable_vs_own=control,
                max_abs_S_change=float(C.values(lambda s: s["factorial"]["max_abs_S_change"]).max()))


THIN_KEYS = ("r", "residual", "D", "cp_r", "S_uncal", "S_cal", "S_uncal_informative", "S_cal_informative",
             "S_uncal_per_var", "S_cal_per_var", "concordance")


def thinning(C, fam):
    first = C.sec[C.ids[0]]["thinning"]
    models = list(first["original"]["models"])
    fields = ["original"] + list(first["fields"])
    get = lambda s, f: s["thinning"]["original"] if f == "original" else s["thinning"]["fields"][f]["mean"]
    out = dict(models={}, support={}, ranking={})
    units = {}
    for f in fields:
        out["support"][f] = dict(
            informative_fraction=C.est(lambda s: get(s, f)["informative_fraction"])["mean"],
            retained=1.0 if f == "original" else C.est(lambda s: s["thinning"]["fields"][f]["retained"])["mean"])
    for m in models:
        out["models"][m] = {}
        for k in THIN_KEYS:
            row = out["models"][m][k] = {}
            for f in fields:
                v = np.array([get(C.sec[i], f)["models"][m].get(k, np.nan) for i in C.ids], float)
                u = C.W @ np.nan_to_num(v)
                units[m, k, f] = u
                row[f] = float(u.mean())
                if f != "original":
                    d = u - units[m, k, "original"]
                    row[f + "_change"] = dict(mean=float(d.mean()), units_up=int((d > 0).sum()), n=len(d))
    ranked = [m for m in models if m not in ("A1", "sep")]
    for k in ("r", "D", "cp_r", "S_uncal", "S_cal", "S_cal_per_var", "concordance"):
        out["ranking"][k] = {}
        for f in fields[1:]:
            same = total = pooled_same = pooled_total = 0
            for i, a in enumerate(ranked):
                for b in ranked[i + 1:]:
                    d0, d1 = units[a, k, "original"] - units[b, k, "original"], units[a, k, f] - units[b, k, f]
                    same += int((np.sign(d0) == np.sign(d1)).sum())
                    total += len(d0)
                    pooled_same += int(np.sign(d0.mean()) == np.sign(d1.mean()))
                    pooled_total += 1
            out["ranking"][k][f] = dict(unit_orderings_kept=same, of=total, pooled_orderings_kept=pooled_same,
                                        pooled_of=pooled_total)
    return out


def build(directory):
    sections = {p.stem: json.loads(p.read_text()) for p in sorted(Path(directory).glob("*.json"))}
    block = X.p1_blocks()
    out = dict(sections_scored=len(sections), primary_floor=1e-3, cohorts={})
    for name in COHORTS:
        sec = {i: s for i, s in sections.items() if s["cohort"] == name}
        if not sec:
            continue
        C = Cohort(name, sec, block if name == "P1" else {})
        C.block = block if name == "P1" else {}
        fam = family(name)
        res = out["cohorts"][name] = dict(
            support=support(C), leaderboard=leaderboard(C, fam), strata=strata_tables(C, fam), contrasts=contrasts(C),
            convergence=convergence(C), replicate=replicate(C, fam), maps=map_tables(C, fam), factorial=factorial(C, fam),
            thinning=thinning(C, fam),
            composition_vs_base={c: dict(max_abs=float(C.values(lambda s: s["composition_vs_base"][c]["max_abs"]).max()),
                                         mean_abs=float(C.values(lambda s: s["composition_vs_base"][c]["mean_abs"]).mean()))
                                 for c in COMP})
        if name == "P1":
            res["transform_check"] = transform_check(C)
        else:
            res["a4_minus_a3"] = a4_minus_a3(C)
            res["lodo"] = {m: dict(S=C.pair(lambda s: s["lodo"][m]["S"]),
                                   temperature=float(np.mean(C.values(lambda s: s["lodo"][m]["temperature"])))) for m in MODELS[fam]}
    return out


def published_p1_check(out):
    """Compare the recomputed Priority 1 numbers with the frozen results.json."""
    pub = X.load_json(X.V2 / "density_decomp" / "results.json")["arms"]["baseline"]
    keys = dict(r="r", residual="hne_residual", wrong="hne_residual_prevalence", D="hne_residual_delta_prevalence")
    rows = {}
    for mine, theirs in (("molf1", "molf"), ("molf5", "molf_5draws"), ("molf_composition", "molf_composition"),
                         ("public", "public"), ("within", "within")):
        m = out["cohorts"]["P1"]["maps"][mine]
        rows[mine] = {k: dict(recomputed=m[k]["mean"], published=pub["raw"][theirs][v]["mean"]) for k, v in keys.items()}
        rows[mine]["cp100"] = dict(recomputed=m["cp100_published"]["mean"], published=pub["cp"][theirs]["r"]["mean"])
    out["p1_published_check"] = dict(rows=rows, max_abs_gap=max(abs(v["recomputed"] - v["published"]) for r in rows.values() for v in r.values()))


# ----------------------------------------------------------------------------- tables.md
def md(header, rows):
    return ["| " + " | ".join(header) + " |", "|" + "|".join(["---"] + ["---:"] * (len(header) - 1)) + "|"] + \
           ["| " + " | ".join(str(c) for c in r) + " |" for r in rows] + [""]


def f(v, d=5):
    return "—" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.{d}f}"


def tables(out):
    L = ["# Allocation audit: all tables", "",
         "S is in nats per sampled 2 × 2 table (all tables) unless marked informative. MC SE comes from the finite table sample. "
         "Unit SE is over studies (P1) or donors (P2). Floor 1e-3 is primary. Everything is exploratory.", ""]
    C = out["cohorts"]
    L += ["## Support", ""] + md(
        ["Cohort", "Sections", "Units", "Spots", "Tables", "Informative fraction", "Lowest unit", "Median support size", "Max support", "Null Var(X)"],
        [[n, v["support"]["sections"], v["support"]["units"], v["support"]["spots"], v["support"]["tables"],
          f(v["support"]["informative"]["mean"], 3), f(min(v["support"]["informative"]["units"].values()), 3),
          f(v["support"]["median_width"], 0), v["support"]["max_width"], f(v["support"]["null_variance"]["mean"], 3)] for n, v in C.items()])
    for n, v in C.items():
        L += [f"## {n}: S leaderboard (floor 1e-3)", ""]
        rows = []
        for m, r in v["leaderboard"].items():
            a, b = r[F1]["uncal"]["per_sampled"], r[F1]["cal"]["per_sampled"]
            rows.append([m, f(a["mean"], 6), f(a["mc_se"], 6), f(a["unit_se"], 6), f"{a['positive']}/{a['n_units']}",
                         f(r[F1]["uncal"]["per_informative"]["mean"], 6), f(r[F1]["temperature"], 3), f(b["mean"], 6), f(b["unit_se"], 6),
                         f"{b['positive']}/{b['n_units']}", f(r[F1]["cal"]["per_informative"]["mean"], 6),
                         f(r[F1]["concordance"]["accuracy"]["mean"], 4), f(r[F1]["concordance"]["tie_fraction"]["mean"], 3)])
        L += md(["Predictor", "S uncal", "MC SE", "Unit SE", "Units >0", "S per informative", "T", "S cal", "Unit SE", "Units >0",
                 "Cal per informative", "Concordance", "Tie fraction"], rows)
        L += [f"## {n}: floor sensitivity (S per sampled)", ""] + md(
            ["Predictor", "uncal 1e-4", "uncal 1e-3", "uncal 1e-2", "cal 1e-4", "cal 1e-3", "cal 1e-2", "T 1e-4", "T 1e-3", "T 1e-2",
             "Floored share at 1e-3"],
            [[m] + [f(v["leaderboard"][m][t][k]["per_sampled"]["mean"], 6) for k in ("uncal", "cal") for t in FLOOR_TAGS]
             + [f(v["leaderboard"][m][t]["temperature"], 3) for t in FLOOR_TAGS] + [f(v["leaderboard"][m].get("floored_fraction"), 3)]
             for m in MODELS[family(n)]])
        L += [f"## {n}: paired contrasts and Monte-Carlo error", ""] + md(
            ["Contrast", "Temperature", "Difference", "MC SE", "Unit SE", "MC / unit SE", "Units >0", "Units with |diff| > 2 MC SE"],
            [[k, t, f(e["mean"], 6), f(e["mc_se"], 6), f(e["unit_se"], 6), f(e["mc_over_unit_se"], 3), f"{e['positive']}/{e['n_units']}",
              f"{e['units_stable']}/{e['n_units']}"] for k, r in v["contrasts"].items() for t, e in r.items()])
        L += [f"## {n}: convergence with the number of tables per section (calibrated)", ""]
        sizes = list(v["convergence"])
        names = list(v["convergence"][sizes[0]])
        L += md(["Quantity"] + [f"{s} tables: estimate / MC÷unit SE" for s in sizes],
                [[m] + [f"{v['convergence'][s][m]['cal']['mean']:.6f} / {f(v['convergence'][s][m]['cal']['mc_over_unit_se'], 3)}" for s in sizes]
                 for m in names])
        L += [f"## {n}: independent table sample", ""] + md(
            ["Predictor", "uncal main", "uncal replicate", "cal main", "cal replicate"],
            [[m, f(r["uncal"]["main"], 6), f(r["uncal"]["replicate"], 6), f(r["cal"]["main"], 6), f(r["cal"]["replicate"], 6)]
             for m, r in v["replicate"].items()])
        for g, lab in (("band", "distance band (0: ≤150 µm, 1: 150–400, 2: 400–1000, 3: 1000–2500)"),
                       ("type", "gene-pair type (0: random, 1: matched abundance, 2: co-expressed)"),
                       ("abundance", "training abundance tertile of the rarer gene (-1: unknown)")):
            ms = MODELS[family(n)]
            L += [f"## {n}: by {lab}", ""] + md(
                ["Stratum", "Sections", "Informative fraction"] + [f"{m} cal S (sampled)" for m in ms] + [f"{m} cal S (informative)" for m in ms],
                [[k, r["sections"], f(r["informative_fraction"], 3)] + [f(r["models"][m]["cal"]["sampled"], 6) for m in ms]
                 + [f(r["models"][m]["cal"]["informative"], 6) for m in ms] for k, r in v["strata"][g].items()])
        L += [f"## {n}: composition variants against their base model, table by table (uncalibrated, 1e-3)", ""] + md(
            ["Variant", "Max |ΔS|", "Mean |ΔS|"], [[c, f"{r['max_abs']:.2e}", f"{r['mean_abs']:.2e}"] for c, r in v["composition_vs_base"].items()])
        L += [f"## {n}: published-convention map scores", ""]
        cols = [k for k in v["maps"][next(iter(v["maps"]))] if k != "linear_D_gap"]
        L += md(["Map"] + cols + ["linear-D gap"],
                [[m] + [f(r[k]["mean"]) if k in r else "—" for k in cols] + [f"{r['linear_D_gap']:.1e}"] for m, r in v["maps"].items()])
        F = v["factorial"]
        totals = [t for t in next(iter(F["cells"].values())) if t != "cp_r"]
        allt = list(dict.fromkeys(t for r in F["cells"].values() for t in r if t != "cp_r"))
        for k, lab in (("r", "raw log1p r"), ("D", "D (matched residual lift)"), ("residual", "correct residual")):
            L += [f"## {n}: yield swap, {lab} (rows = composition, columns = total)", ""] + md(
                ["Composition"] + allt, [[c] + [f(r[t][k], 4) if t in r else "—" for t in allt] for c, r in F["cells"].items()])
        L += [f"Composition CP r (unaffected by totals): " + ", ".join(f"{c} {r['cp_r']:.4f}" for c, r in F["cells"].items()) + ".",
              f"Largest change of any table's S under a total swap: {F['max_abs_S_change']:.2e} nats.", ""]
        L += [f"## {n}: raw-r ranking flips from totals alone", ""] + md(
            ["Pair (a-b)", "own r(a) − r(b)", "both common", "both constant", "totals exchanged", "a takes b's total", "b takes a's total",
             "Grid cells with pooled flip"],
            [[k, f(r["own"]["pooled"], 4)] + [f"{r['named'][s]['pooled']:.4f} ({r['named'][s]['units_flipped']}/{r['own']['n']} units flip)"
                                              if s in r["named"] else "—" for s in ("both_common", "both_constant", "totals_exchanged", "a_takes_b_total", "b_takes_a_total")]
             + [f"{r['grid_pooled_flips']}/{r['grid_cells']}"] for k, r in F["rank_flips"].items()])
        T = v["thinning"]
        fields = list(T["support"])
        L += [f"## {n}: binomial thinning (about 50% of molecules kept)", ""] + md(
            ["Condition", "Retained", "Informative fraction"],
            [[x, f(r["retained"], 3), f(r["informative_fraction"], 3)] for x, r in T["support"].items()])
        for k in ("r", "residual", "D", "cp_r", "S_uncal", "S_cal", "S_cal_informative", "S_cal_per_var", "concordance"):
            L += [f"### {n}: {k} under thinning", ""] + md(
                ["Model"] + fields, [[m] + [f(r[k][x]) for x in fields] for m, r in T["models"].items()])
        L += [f"### {n}: model orderings kept after thinning (unit level; pooled)", ""] + md(
            ["Metric"] + fields[1:],
            [[k] + [f"{r[x]['unit_orderings_kept']}/{r[x]['of']}; {r[x]['pooled_orderings_kept']}/{r[x]['pooled_of']}" for x in fields[1:]]
             for k, r in T["ranking"].items()])
        if n == "P1":
            L += ["## P1: one-draw MoLF against its composition transform", ""] + md(
                ["Convention", "Quantity", "One draw", "Composition", "Change", "Studies up", "Studies down"],
                [[c, k, f(r["base"]), f(r["composition"]), f(r["mean_change"]), r["studies_up"], r["studies_down"]]
                 for c, q in v["transform_check"].items() for k, r in q.items()])
            L += ["## P1: per study, calibrated and uncalibrated S (floor 1e-3)", ""]
            ms = MODELS["P1"]
            units = list(v["support"]["informative"]["units"])
            L += md(["Study", "Informative"] + [f"{m} uncal" for m in ms] + [f"{m} cal" for m in ms],
                    [[u, f(v["support"]["informative"]["units"][u], 3)]
                     + [f(v["leaderboard"][m][F1][t]["per_sampled"]["units"][u], 6) for t in ("uncal", "cal") for m in ms] for u in units])
        else:
            a = v["a4_minus_a3"]
            L += [f"## {n}: A4 − A3 matched residual lift on buffered rows (exact common mask)", ""] + md(
                ["Convention", "A3", "A4", "A4 − A3", "Positive donors"],
                [[k, f(a[k]["A3"]), f(a[k]["A4"]), f(a[k]["diff"]), f"{a[k]['positive']}/{a[k]['n']}"] for k in ("within_halves", "concatenated")])
            r = a["frozen_scorer_recomputed"]
            L += [f"Frozen scorer recomputed: A3 {r['A3']:.5f}, A4 {r['A4']:.5f}, difference {r['diff']:.5f}; largest gap to score.json "
                  f"{r['max_gap_to_score_json']:.1e}.", ""]
            L += [f"Leave-one-donor-out temperature (sensitivity): " + ", ".join(
                f"{m} S {e['S']['mean']:.6f} (mean T {e['temperature']:.2f})" for m, e in v["lodo"].items()) + ".", ""]
    if "p1_published_check" in out:
        p = out["p1_published_check"]
        L += ["## P1 recomputation against the frozen results.json", "", f"Largest absolute gap: {p['max_abs_gap']:.2e}.", ""] + md(
            ["Map", "r", "residual", "wrong", "D", "CP100"],
            [[m] + [f"{r[k]['recomputed']:.5f} / {r[k]['published']:.5f}" for k in ("r", "residual", "wrong", "D", "cp100")] for m, r in p["rows"].items()])
    return "\n".join(L) + "\n"


def main(directory=None):
    out = build(directory or X.WORK / "sections")
    if "P1" in out["cohorts"]:
        published_p1_check(out)
    out["temperatures"] = X.load_json(X.WORK / "temperatures.json")
    (X.WORK / "results.json").write_text(json.dumps(out, indent=1))
    (X.WORK / "tables.md").write_text(tables(out), encoding="utf-8")
    print("aggregate done", out["sections_scored"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
