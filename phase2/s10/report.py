"""s10: donor-level summary and the frozen decision rule.  python -B -m phase2.s10.report"""
import json
import pickle

import numpy as np
from scipy import stats as st

from phase2.s09.prepare import CLEAN, ROOT
from phase2.s10 import core

OUT = ROOT / "local/phase2/s10"
KEYS = ("r", "base_r", "r_sub", "r_swap", "r_perm", "plant0.02", "plant0.05", "plant0.1")


def donor_table(rows):
    """Genes, then types, equally; seeds averaged within donor."""
    out = {}
    for d in CLEAN:
        per_seed = []
        for s in sorted({r["seed"] for r in rows}):
            every = [r for r in rows if r["donor"] == d and r["seed"] == s]
            x = [r for r in every if len(r["genes"])]
            if not x:
                continue
            v = {k: np.mean([r[k].mean() for r in x if k in r]) for k in KEYS if any(k in r for r in x)}
            v["ceiling"] = np.sqrt(max(np.mean([r["rel"].mean() for r in x]), 0))
            sw = [r for r in x if "r_swap" in r]
            if sw:
                v["excess"] = np.mean([(r["r_sub"] - r["r_swap"]).mean() for r in sw])
            v.update(types=len(x), pairs=sum(len(r["genes"]) for r in x), cells=sum(r["n"] for r in x),
                     lost=1 - sum(len(r["genes"]) for r in x) / max(sum(r["n_det"] for r in every), 1))
            per_seed.append(v)
        if per_seed:
            out[d] = {k: float(np.mean([v[k] for v in per_seed if k in v]))
                      for k in sorted({k for v in per_seed for k in v})}
    return out


def summarise(table):
    col = lambda k: [v[k] for v in table.values() if k in v]
    s = {k: core.t_summary(col(k)) for k in KEYS + ("ceiling", "excess", "lost", "types", "pairs", "cells")
         if col(k)}
    s["ratio"] = core.t_summary([v["r"] / v["ceiling"] for v in table.values() if v["ceiling"] > 0])
    if "r_perm" in s:
        s["r_minus_perm"] = core.t_summary([v["r"] - v["r_perm"] for v in table.values()])
    if "excess" in s:
        s["excess_share"] = float(s["excess"]["mean"] / s["r_sub"]["mean"]) if s["r_sub"]["mean"] > 0 else 0.0
    return s


def per_type(rows, names):
    out = {}
    for t, name in enumerate(names):
        x = donor_table([r for r in rows if r["type"] == t])
        if not x:
            continue
        s = summarise(x)
        v = [d["r"] for d in x.values()]
        s["p"] = float(st.ttest_1samp(v, 0, alternative="greater").pvalue) if len(v) >= 7 else None
        out[name] = s
    tested = sorted((n for n in out if out[n]["p"] is not None), key=lambda n: out[n]["p"])
    worst = 0.0
    for i, n in enumerate(tested):
        worst = max(worst, min(1.0, out[n]["p"] * (len(tested) - i)))
        out[n]["p_holm"] = worst
    return out


def per_gene(rows, names, genes):
    acc = {}
    for r in rows:
        for i, g in enumerate(r["genes"]):
            nan = np.full(len(r["genes"]), np.nan)
            v = acc.setdefault((r["type"], int(g)), {}).setdefault(r["donor"], [])
            v.append((r["r"][i], r["rel"][i], r.get("r_swap", nan)[i], r.get("r_sub", nan)[i]))
    res = []
    for (t, g), donors in acc.items():
        if len(donors) < 7:
            continue
        m = np.array([np.mean(v, 0) for v in donors.values()])
        p = st.ttest_1samp(m[:, 0], 0, alternative="greater").pvalue
        ex = m[:, 3] - m[:, 2]
        ex = ex[np.isfinite(ex)]
        res.append(dict(type=names[t], gene=str(genes[g]), donors=len(donors), r=float(m[:, 0].mean()),
                        above=int((m[:, 0] > 0).sum()), ceiling=float(np.sqrt(max(m[:, 1].mean(), 0))),
                        excess=float(ex.mean()) if len(ex) else None, p=float(p)))
    res.sort(key=lambda x: x["p"])
    q, m = 1.0, len(res)
    for i in range(m - 1, -1, -1):
        q = min(q, res[i]["p"] * m / (i + 1))
        res[i]["q"] = q
    return res


def report():
    with open(OUT / "rows.pkl", "rb") as f:
        d = pickle.load(f)
    tables = {v: donor_table(r) for v, r in d["rows"].items()}
    sums = {v: summarise(t) for v, t in tables.items() if t}
    p = sums["both"]
    ceiling = p["ceiling"]["mean"]
    detected = {rho: core.positive(p[f"plant{rho}"]) for rho in (0.02, 0.05, 0.1)}
    planted_ok = any(ok and rho <= 0.10 * ceiling for rho, ok in detected.items())
    verdict = core.verdict(p["r"], p["ratio"], p.get("excess", dict(lo=None, above=0, n=0)),
                           p.get("excess_share", 0), p["r_minus_perm"], ceiling, planted_ok)
    genes = per_gene(d["rows"]["both"], core.TYPES, d["genes"])
    clf = {c: {k: float(np.mean([s[c][k] for s in d["clf"]])) for k in ("balanced_accuracy", "chance", "types")}
           for c in CLEAN}
    out = dict(verdict=verdict, primary=p, variants=sums, per_type=per_type(d["rows"]["both"], core.TYPES),
               per_type_broad=per_type(d["rows"]["broad"], core.BROAD), donors=tables["both"],
               planted_detected=detected, planted_ok=planted_ok, type_from_image=clf,
               gene_pairs_tested=len(genes), gene_pairs_q05=sum(g["q"] < 0.05 for g in genes),
               top_genes=genes[:25], typing_seed0=d["typing"])
    (ROOT / "phase2/s10/summary.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    print("VERDICT", verdict)
    for v, s in sums.items():
        print(v, {k: (round(s[k]["mean"], 4), s[k]["above"], s[k]["n"]) for k in ("r", "ceiling", "ratio")})


if __name__ == "__main__":
    report()
