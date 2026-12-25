"""python report.py    .cache/rows, plan, checks -> results.json, and the tables of the report on the screen"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CACHE = HERE / ".cache"
SIX, NEAR = ("TENX132", "NE04", "NE05", "NE06", "NE07", "NE08"), ("NE01", "NE02", "NE03")
RIVALS = ("random", "mix_target", "mix_section", "s2_full", "s2_balance", "kmeans", "kmedoids", "tissue", "distance", "same_tissue", "vopt_gamma")


def average(items):
    """Halves, sections, donors, studies: {study: value}."""
    tree = {}
    for u, p, i, v in items:
        tree.setdefault(u, {}).setdefault(p, {}).setdefault(i, []).append(v)
    return {u: float(np.mean([np.mean([np.mean(h) for h in s.values()]) for s in ps.values()])) for u, ps in tree.items()}


def signflip(d):
    """One-sided exact test that the mean is above zero."""
    d = np.asarray(d, float)
    signs = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((signs @ d >= d.sum() - 1e-12).mean())


def table(rows, field="r", level="study"):
    """{arm: {unit: mean}}; unit = study or section."""
    key = (lambda o: (o["study"], o["patient"], o["id"])) if level == "study" else (lambda o: (o["id"],) * 3)
    out = {a: average([(*key(o), o[field][a]) for o in rows]) for a in rows[0][field]}
    if field == "r":
        out.update({a: average([(*key(o), o[a]) for o in rows]) for a in ("public", "whole_side")})
    return out


def compare(t, arm="vopt", rivals=None):
    us = sorted(t[arm])
    out = {}
    for a in rivals or [a for a in RIVALS if a in t]:
        d = np.array([t[arm][u] - t[a][u] for u in us])
        out[a] = dict(gain=float(d.mean()), wins=int((d > 0).sum()), of=len(d), p=signflip(d) if len(d) >= 5 else None, least=float(d.min()), by={u: float(x) for u, x in zip(us, d)})
    return out


def summary(rows, level):
    t = table(rows, "r", level)
    mean = {a: float(np.mean(list(v.values()))) for a, v in t.items()}
    gap = mean["whole_side"] - mean["public"]
    out = dict(halves=len(rows), sections=len({o["id"] for o in rows}), studies=len({o["study"] for o in rows}), r=mean, by_unit=t, vopt_minus=compare(t),
               share_of_gap={a: (v - mean["public"]) / gap for a, v in mean.items()})
    for f in ("cells", "per_window", "tissue", "far", "empty"):
        out[f] = {a: float(np.mean(list(average([(o["study"], o["patient"], o["id"], o[f][a]) for o in rows]).values()))) for a in rows[0][f]}
    out["median_cells"] = {a: float(np.median([o["cells"][a] for o in rows])) for a in rows[0]["cells"]}
    out["full_density_cells"] = {u: {a: [float(f([o["cells"][a] / o["share"] for o in rows if o["study"] == u])) for f in (np.min, np.median, np.max)] for a in ("vopt", "random", "mix_target", "s2_full")} for u in sorted({o["study"] for o in rows})}
    out["cached_cells"] = {u: [float(f([o["cells"]["random"] for o in rows if o["study"] == u])) for f in (np.min, np.median, np.max)] for u in sorted({o["study"] for o in rows})}
    out["area_share_of_side"] = float(np.median([4 * o["side"] ** 2 / 1e6 / o["tissue_mm2"] for o in rows]))
    out["candidates"] = [int(np.min([o["candidates"] for o in rows])), float(np.median([o["candidates"] for o in rows]))]
    out["ms"] = {a: float(np.median([o["ms"][a] for o in rows if a in o["ms"]])) for a in rows[0]["ms"]}
    e = [o for o in rows if o["equal"]]
    if e:
        q = table(e, "equal", level)
        out["equal"] = dict(halves=len(e), cells=float(np.median([o["equal_cells"] for o in e])), r={a: float(np.mean(list(v.values()))) for a, v in q.items()}, vopt_minus=compare(q, rivals=[a for a in q if a != "vopt"]))
    if rows[0]["alt"]:
        out["calibration_scale"] = {s: compare({a: average([(*((o["study"], o["patient"], o["id"]) if level == "study" else (o["id"],) * 3), o["alt"][a][s]) for o in rows]) for a in rows[0]["alt"]},
                                               rivals=["random", "mix_target", "s2_full", "s2_balance"]) for s in rows[0]["alt"]["vopt"]}
    if "a=auto" in rows[0]["r"]:
        def same(o, a):
            x, y = o["chosen"]["vopt"], o["chosen"][a]
            return sum(max(o["side"] - abs(p[0] - q[0]), 0) * max(o["side"] - abs(p[1] - q[1]), 0) for p in x for q in y) / 4 / o["side"] ** 2
        out["ablation"] = {a: dict(r=mean[a], over_random=compare(t, a, ["random"])["random"], over_mix_target=compare(t, a, ["mix_target"])["mix_target"], over_s2_full=compare(t, a, ["s2_full"])["s2_full"],
                                   area_shared_with_default=float(np.mean([same(o, a) for o in rows]))) for a in mean if a.startswith("a=") or a in ("vopt", "vopt_gamma")}
    return out


def show(name, s):
    print(f"\n== {name}: {s['halves']} halves, {s['sections']} sections, {s['studies']} studies; public {s['r']['public']:.4f}, whole side {s['r']['whole_side']:.4f}; windows cover {s['area_share_of_side']:.0%} of the side; candidates {s['candidates']}")
    for a, v in s["r"].items():
        if a in s["cells"] and (not a.startswith("a=")):
            m = s["vopt_minus"].get(a)
            print(f"  {a:12s} r {v:.4f} gap {s['share_of_gap'][a]:5.0%} cells {s['cells'][a]:6.0f} (med {s['median_cells'][a]:5.0f}) tissue {s['tissue'][a]:.2f} far {s['far'][a]:5.0f}" + (f" | vopt minus {m['gain']:+.4f} wins {m['wins']}/{m['of']} p {m['p']} least {m['least']:+.4f}" if m else ""))
    if "equal" in s:
        print("  equal cells", round(s["equal"]["cells"]), "halves", s["equal"]["halves"], {a: (round(m["gain"], 4), f"{m['wins']}/{m['of']}", m["p"]) for a, m in s["equal"]["vopt_minus"].items()})
    for q, c in s.get("calibration_scale", {}).items():
        print("  scale", q, {a: (round(m["gain"], 4), f"{m['wins']}/{m['of']}") for a, m in c.items()})
    for a, m in s.get("ablation", {}).items():
        print(f"  {a:11s} r {m['r']:.4f} over random {m['over_random']['gain']:+.4f} ({m['over_random']['wins']}) mix {m['over_mix_target']['gain']:+.4f} ({m['over_mix_target']['wins']}) s2 {m['over_s2_full']['gain']:+.4f} ({m['over_s2_full']['wins']}) same area {m['area_shared_with_default']:.0%}")


def main():
    rows = sum((json.loads(p.read_text()) for p in sorted((CACHE / "rows").glob("*.json"))), [])
    done, res = {o["id"] for o in rows}, {}
    ok = [o for o in rows if o.get("r")]
    pick = lambda g, side, f: [o for o in ok if (o["geometry"], o["side"]) == (g, side) and f(o["id"])]
    for g, side in (("lattice", 250), ("lattice", 300), ("lattice", 500), ("fov", 300), ("fov", 500)):
        for name, f in (("six complete", lambda i: i in SIX), ("five image-only complete", lambda i: i in SIX[1:]), ("nine sections, at least 83% of the cells", lambda i: i in SIX + NEAR)):
            v = pick(g, side, f)
            if v:
                res[f"pilot 1 | {name} | {g} {side}"] = summary(v, "section")
    for g, side in (("lattice", 300), ("lattice", 500), ("lattice", 800), ("fov", 300), ("fov", 500)):
        v = pick(g, side, lambda i: i != "TENX132")
        if v:
            res[f"pilot 2 | {g} {side}"] = summary(v, "study")
    out = dict(sections=sorted(done), skipped=[{k: o.get(k) for k in ("id", "half", "geometry", "side", "candidates", "skipped")} for o in rows if "skipped" in o], results=res,
               plan=json.loads((CACHE / "plan.json").read_text()), checks=[json.loads(p.read_text()) for p in sorted(CACHE.glob("check_*.json"))],
               clock=json.loads((CACHE / "clock.json").read_text()) if (CACHE / "clock.json").exists() else None)
    main, small = res.get("pilot 2 | lattice 500"), {k: res[k] for k in res if k.startswith("pilot 1 | five") and "lattice" in k}
    loo = lambda m: {u: [float(np.mean(v)), signflip(v)] for u in m["by"] for v in [[x for w, x in m["by"].items() if w != u]]}
    out["gate"] = dict(
        pilot2_main={a: {**{k: m[k] for k in ("gain", "wins", "of", "p")}, "without_one_study": loo(m), "every_geometry": {k: [s["vopt_minus"][a][q] for q in ("gain", "wins", "of", "p")] for k, s in res.items() if k.startswith("pilot 2")}}
                     for a, m in main["vopt_minus"].items() if a in ("random", "distance", "same_tissue", "mix_target", "s2_balance", "s2_full")},
        learned_gamma_over_identity={k: [-s["vopt_minus"]["vopt_gamma"]["gain"], s["vopt_minus"]["vopt_gamma"]["of"] - s["vopt_minus"]["vopt_gamma"]["wins"], s["vopt_minus"]["vopt_gamma"]["of"],
                                         signflip([-x for x in s["vopt_minus"]["vopt_gamma"]["by"].values()])] for k, s in res.items() if k.startswith("pilot 2")},
        pilot1_five={k: {a: [s["vopt_minus"][a][q] for q in ("gain", "wins", "of", "p")] for a in ("random", "mix_target", "s2_balance", "s2_full")} for k, s in small.items()},
        eligible_cells=int(sum({o["id"]: round(np.load(CACHE / f"{o['id']}.npz")["eligible"].item()) for o in rows if o["id"] != "TENX132"}.values())))
    if len(done) == 40:
        (HERE / "results.json").write_text(json.dumps(out, indent=1))
    print(len(done), "sections; skipped", len(out["skipped"]))
    for k, s in res.items():
        show(k, s)
    print(json.dumps(out["gate"], indent=1))


if __name__ == "__main__":
    main()
