"""The gap gene by gene, against the number of public studies that measured the gene. Exploratory: written after H19 and H20 were read.

python strata.py hest|new OUT.json PART N    per-gene scores of every section, all penalties fixed on HEST
python strata.py report RESULT.json OUT_DIR  bins, averaged over genes, halves, sections, patients and units or studies

The genes of a section keep their H19 definition, so the mean over all genes must repeat the H19 rows (new) or the base rows of robust.py (HEST).
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
import torch

import confirm
import home
import ladder as L
from ladder import F, centre, corr, halves, solver, zscore
from stats import units

PEN = dict(within=4, all_public=5, adapted_300=4)
BINS = {"1-2": (1, 2), "3-5": (3, 5), "6-10": (6, 10), "11-15": (11, 15), "16+": (16, 99)}


def one(s, T, draws):
    """Per-gene scores of both halves. T: public sums without the unit of this section."""
    titles = {}
    for t in T.values():
        for g in t["col"]:
            titles.setdefault(g, set()).add(t["study"])
    out = []
    for h, (tr, te) in enumerate(halves(s, "far")):
        if min(len(te), len(tr)) < L.MIN_TEST:
            continue
        rel = corr(s["B"][te].to(F), s["C"][te].to(F))
        good = [g for g, r in zip(s["genes"], rel.tolist()) if r >= L.MIN_REL and g in titles]
        if len(good) < L.MIN_GENES:
            continue
        col = [s["col"][g] for g in good]
        rt, Z = rel[col].sqrt(), centre(s["Z"][te])
        B, C, y = s["B"][te][:, col].to(F), s["C"][te][:, col].to(F), s["y"][:, col].to(F)
        score = lambda W: ((corr(Z @ W, B) + corr(Z @ W, C)) / 2 / rt)
        W0 = home.pooled(T, list(T), good)[PEN["all_public"]]
        r = {"within": score(L.fit([(s, tr)], good)[PEN["within"]]), "all_public": score(W0)}
        got = []
        for p in draws(h, tr):
            z = centre(s["Z"][p])
            got.append(score(W0 + solver(z.T @ z, z.T @ (zscore(y[p]) - z @ W0))[PEN["adapted_300"]]))
        r["adapted_300"] = torch.stack(got).mean(0)
        out.append(dict(half=h, genes=good, titles=[len(titles[g]) for g in good], rel=rel[col].tolist(), r={a: v.tolist() for a, v in r.items()}))
    return out


def run(kind, out, first, step):
    T, rows = home.sums("uni2h_56"), []
    U = units(T)
    ids = home.IDS if kind == "hest" else json.loads((confirm.NEW / "gate.json").read_text())["keep"]
    old = [] if kind == "hest" else json.loads((confirm.NEW / "H19.rows.json").read_text())["rows"]
    base = json.loads((home.HOME.parent / "paper/robust2.json").read_text())["base"]["rows"] if kind == "hest" else []
    for i in ids[first::step]:
        if kind == "hest":
            s, pool = home.section(i, "uni2h_56"), {j: t for j, t in T.items() if U[j] != U[i]}

            def draws(h, tr):
                rng = np.random.default_rng([home.IDS.index(i), h])
                return [rng.permutation(tr)[:300] for _ in range(5)]
        else:
            s, pool = confirm.new_section(i), T

            def draws(h, tr):
                rng = np.random.default_rng([zlib.crc32(i.encode()), h])
                return [rng.permutation(tr)[:300] for _ in range(5)]
        for x in one(s, pool, draws):
            ref = next(q for q in base + old if q["id"] == i and q["half"] == x["half"])
            worst = max(abs(np.mean(v) - ref["r"][a][PEN[a]]) for a, v in x["r"].items())
            if worst > 1e-6:
                raise ValueError(f"{i}: the mean over genes does not repeat the stored score ({worst})")
            rows.append(dict(x, id=i, unit=U[i] if kind == "hest" else s["study"], patient=s["patient"] or i, n_all=len(s["genes"])))
        print(i, flush=True)
    Path(out).write_text(json.dumps(rows))


def average(items):
    """Halves, sections, patients, units: [(unit, patient, id, value)]."""
    tree = {}
    for u, p, i, v in items:
        tree.setdefault(u, {}).setdefault(p, {}).setdefault(i, []).append(v)
    return {u: float(np.mean([np.mean([np.mean(h) for h in s.values()]) for s in ps.values()])) for u, ps in tree.items()}


def bins(rows, pick, least=5):
    """pick(titles, rel) -> mask. Units with at least `least` such genes in a half."""
    t, n = {}, []
    for a in PEN:
        items = []
        for x in rows:
            k = pick(np.array(x["titles"]), np.array(x["rel"]))
            if k.sum() >= least:
                items.append((x["unit"], x["patient"], x["id"], float(np.array(x["r"][a])[k].mean())))
                n.append(int(k.sum()))
        t[a] = average(items)
    v = {a: float(np.mean(list(t[a].values()))) if t[a] else None for a in t}
    if not t["within"]:
        return None
    gap = v["within"] - v["all_public"]
    return dict(units=len(t["within"]), genes=float(np.median(n)), r=v, ratio=v["within"] / v["all_public"], gap=gap, closes_300=(v["adapted_300"] - v["all_public"]) / gap,
                wins_same=float(np.mean([t["within"][u] > t["all_public"][u] for u in t["within"]])), wins_300=float(np.mean([t["adapted_300"][u] > t["all_public"][u] for u in t["within"]])), by_unit=t)


def report(result, folder):
    out = {}
    for kind in ("hest", "new"):
        rows = sum((json.loads(p.read_text()) for p in sorted(Path(folder).glob(f"strata_{kind}_*.json"))), [])
        out[kind] = {b: bins(rows, lambda t, r, lo=lo, hi=hi: (t >= lo) & (t <= hi)) for b, (lo, hi) in BINS.items()}
        out[kind]["all"] = bins(rows, lambda t, r: t > 0)
        wide = [x for x in rows if x["n_all"] > 1000]   # the same sections for both groups of genes
        out[kind]["wide panels, 1-10"], out[kind]["wide panels, 11+"] = (bins(wide, f) for f in (lambda t, r: t <= 10, lambda t, r: t > 10))
    Path(result).write_text(json.dumps(out, indent=1))
    for kind, d in out.items():
        for b, m in d.items():
            print(kind, b, m and {k: (round(v, 3) if isinstance(v, float) else v) for k, v in m.items() if k not in ("by_unit", "r")}, m and {k: round(v, 3) for k, v in m["r"].items()})


if __name__ == "__main__":
    if sys.argv[1] == "report":
        report(*sys.argv[2:4])
    else:
        run(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
