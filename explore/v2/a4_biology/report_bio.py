"""python report_bio.py audit | results | showcase [PART N]    writes audit.json, results.json, showcase/*.csv.gz and showcase/index.json. Rules: PLAN.md"""
import csv
import gzip
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bio_eval as E
import ontology as O

ARMS, OUT = E.ARMS, HERE / "cache/out"


def flip(d):
    """Exact one-sided sign flip."""
    d = np.asarray(d, float)
    s = 1 - 2 * ((np.arange(2 ** len(d))[:, None] >> np.arange(len(d))) & 1)
    return float((s @ d >= d.sum() - 1e-12).mean())


def units(items):
    """[(unit, patient, id, {arm: value})] -> {unit: {arm: mean over halves, sections, patients}}"""
    tree = {}
    for u, p, i, v in items:
        tree.setdefault(u, {}).setdefault(p, {}).setdefault(i, []).append([v[a] for a in v])
    names = list(items[0][3]) if items else []
    return {u: dict(zip(names, np.mean([np.mean([np.mean(h, 0) for h in s.values()], 0) for s in ps.values()], 0).tolist())) for u, ps in tree.items()}


def summary(items):
    if not items:
        return None
    t = units(items)
    us = sorted(t)
    v = {a: np.array([t[u][a] for u in us]) for a in t[us[0]]}
    p, r = v["public"], v["reference"]
    b = np.random.default_rng(0).integers(len(us), size=(4000, len(us)))
    out = dict(studies=len(us), sections=len({x[2] for x in items}), r={a: float(x.mean()) for a, x in v.items()}, gap=float((r - p).mean()), gap_ci=np.percentile((r - p)[b].mean(1), [2.5, 97.5]).tolist(),
               kept_by_public=float(p.mean() / r.mean()), gain_vopt=float((v["vopt"] - p).mean()), gain_random=float((v["random"] - p).mean()))
    out["readable"] = bool(out["gap"] >= .02 and out["gap_ci"][0] > 0)
    for a in ("random", "vopt", "full_method"):
        if a in v and out["readable"]:
            with np.errstate(all="ignore"):
                out[f"rescue_{a}"] = float((v[a] - p).mean() / (r - p).mean())
                out[f"rescue_{a}_ci"] = np.percentile((v[a] - p)[b].mean(1) / (r - p)[b].mean(1), [2.5, 97.5]).tolist()
    out.update(p_vopt_public=flip(v["vopt"] - p), p_vopt_random=flip(v["vopt"] - v["random"]), p_reference_public=flip(r - p),
               wins_public=int((v["vopt"] > p).sum()), wins_random=int((v["vopt"] > v["random"]).sum()), by_study={u: {a: round(x, 4) for a, x in t[u].items()} for u in us})
    return out


def load(new):
    ids = [i for i, m in E.META.items() if m["new"] == new]
    return [json.loads((OUT / f"{i}.json").read_text()) for i in ids]


def e1(D):
    leaf = {k: [] for k in ["All genes", *O.GROUP, *O.LEAF, "Not in ontology", "1-5 HEST titles", "6-15 HEST titles", "16+ HEST titles"]}
    seen, excess, genes, adj = {k: {} for k in leaf}, {k: [] for k in leaf}, {}, []
    for d in D:
        for x in d["halves"]:
            q = x["e1"]
            g, t = np.array(q["genes"]), np.array(q["titles"])
            r = {a: np.array(v) for a, v in q["r"].items()}
            L, G = np.array([O.LEAF_OF.get(n, "Not in ontology") for n in g]), np.array([O.GROUP_OF.get(n, "") for n in g])
            for k in leaf:
                m = {"All genes": t > 0, "1-5 HEST titles": t <= 5, "6-15 HEST titles": (t > 5) & (t < 16), "16+ HEST titles": t >= 16}.get(k)
                m = (G == k if k in O.GROUP else L == k) if m is None else m
                if m.sum() < 3:
                    continue
                who = (d["unit"], d["patient"], d["id"])
                leaf[k].append((*who, {a: float(v[m].mean()) for a, v in r.items()}))
                for n in g[m]:
                    seen[k].setdefault(n, set()).add(d["unit"])
                if (~m).sum() >= 3:
                    excess[k].append((*who, dict(gap=float((r["reference"] - r["public"])[m].mean() - (r["reference"] - r["public"])[~m].mean()), gain=float((r["vopt"] - r["public"])[m].mean() - (r["vopt"] - r["public"])[~m].mean()))))
            for j, n in enumerate(g):
                genes.setdefault(n, []).append((d["unit"], d["patient"], d["id"], {a: float(v[j]) for a, v in r.items()}))
            X = np.stack([np.ones(len(g)), np.log(t), q["rel"], np.log(np.array(q["expr"]) + .01), *[(G == k).astype(float) for k in O.GROUP]], 1)
            use = np.r_[True, True, True, True, [(G == k).sum() >= 3 for k in O.GROUP]]
            if len(g) > 40:
                w = np.full(X.shape[1], np.nan)
                w[use] = np.linalg.lstsq(X[:, use], r["reference"] - r["public"], rcond=None)[0]
                adj.append((d["unit"], w[4:]))
    out = {}
    for k in leaf:
        s = summary(leaf[k])
        if s:
            n = {g: len(u) for g, u in seen[k].items()}
            x = units(excess[k]) if excess[k] else {}
            s.update(genes=len(n), genes_in_5_studies=sum(v >= 5 for v in n.values()), ranked=s["studies"] >= 5,
                     **({f"excess_{a}": float(np.mean([v[a] for v in x.values()])) for a in ("gap", "gain")} | {"excess_gap_studies_up": sum(v["gap"] > 0 for v in x.values())} if x else {}))
        out[k] = s
    A = {}
    for u, w in adj:
        A.setdefault(u, []).append(w)
    A = np.array([np.nanmean(v, 0) if len(v) > 1 else v[0] for v in A.values()])
    out["gap_adjusted_for_coverage_reliability_expression"] = {k: dict(mean=float(np.nanmean(A[:, j])), studies_up=int((A[:, j] > 0).sum()), studies=int(np.isfinite(A[:, j]).sum())) for j, k in enumerate(O.GROUP)}
    return out, {n: units(v) for n, v in genes.items()}


def rest(D):
    who = lambda d: (d["unit"], d["patient"], d["id"])
    mean = lambda r: {a: float(np.mean(r[a])) for a in ARMS}
    H = [(who(d), x) for d in D for x in d["halves"]]
    out = {}
    out["e2_total"], out["e2_within"] = (summary([(*w, mean(x["e2"][k])) for w, x in H if "e2" in x]) for k in ("total", "within"))
    out["e2_fine_total"], out["e2_fine_within"] = (summary([(*w, mean(x["e2_fine"][k])) for w, x in H if "e2_fine" in x]) for k in ("total", "within"))
    near = [(who(d), x) for d in D if (HERE / f"cache/local/{d['id']}.json").exists() for x in json.loads((HERE / f"cache/local/{d['id']}.json").read_text())]
    out["e2_local_total"], out["e2_local_within"] = (summary([(*w, x[k]) for w, x in near]) for k in ("total", "within"))
    out["e2_genes"] = float(np.median([len(x["e2"]["genes"]) for _, x in H if "e2" in x]))
    out["e2_cells"] = {c: float(np.mean([x["cells"][c] / sum(x["cells"].values()) for _, x in H])) for c in H[0][1]["cells"]}
    for c in O.COMPARTMENT:
        out[f"e2_{c}"] = summary([(*w, x["e2_each"][c]["r"]) for w, x in H if c in x.get("e2_each", {})])
    for kind in ("cell", "bin"):
        out[f"e3_{kind}"] = summary([(*w, {a: float(np.mean([v[kind][a] for v in x["e3"].values() if kind in v])) for a in ARMS}) for w, x in H if any(kind in v for v in x["e3"].values())])
        for s in O.SIGNATURE:
            out[f"e3_{kind}|{s}"] = summary([(*w, x["e3"][s][kind]) for w, x in H if kind in x["e3"].get(s, {})])
    A = [(w, x["e4a"]) for w, x in H if "e4a" in x]
    out["e4a"], out["e4a_corrected"] = summary([(*w, mean(x["r"])) for w, x in A]), summary([(*w, x["corrected"]) for w, x in A])
    out["e4a_control"] = {k: {a: float(np.mean([v[a] for v in units([(*w, x[k]) for w, x in A]).values()])) for a in ARMS} for k in ("mirrored", "moran_of_map")}
    out["e4a_control"].update(moran_of_half_B=float(np.mean([np.mean(x["moran"]) for _, x in A])), half_B_to_half_C=float(np.mean([x["half_B"] for _, x in A])))
    for m in ("ari", "nmi"):
        for k in map(str, E.KS):
            out[f"e4b_{m}_{k}"] = summary([(*w, x["e4b"][m][k]) for w, x in H])
    return out


def holm(R):
    keys = dict(E1=R["e1"]["All genes"], E2=R["e2_within"], E3=R["e3_cell"], E4a=R["e4a"], E4b=R["e4b_ari_6"])
    p = {f"{k} vopt > {b}": v[f"p_vopt_{b}"] for k, v in keys.items() for b in ("public", "random")}
    out, top = {}, 0
    for j, (k, v) in enumerate(sorted(p.items(), key=lambda x: x[1])):
        top = max(top, min(1, v * (len(p) - j)))
        out[k] = dict(p=v, holm=top)
    return out


def named(new, hest):
    """Order from HEST, values from the new studies."""
    rows = []
    for g, h in hest.items():
        n = new.get(g, {})
        if len(h) >= 5 and len(n) >= 4:
            m = lambda t, a: float(np.mean([v[a] for v in t.values()]))
            rows.append(dict(gene=g, leaf=O.LEAF_OF.get(g, ""), hest_units=len(h), hest_gain=m(h, "vopt") - m(h, "public"), studies=len(n), studies_up=sum(v["vopt"] > v["public"] for v in n.values()), **{a: round(m(n, a), 3) for a in ARMS}, gain=m(n, "vopt") - m(n, "public"), gap=m(n, "reference") - m(n, "public")))
    rows.sort(key=lambda r: -r["hest_gain"])
    c = np.corrcoef([r["hest_gain"] for r in rows], [r["gain"] for r in rows])[0, 1]
    top = lambda t: dict(genes=len(t), mean_gain_new=float(np.mean([r["gain"] for r in t])), up=sum(r["gain"] > 0 for r in t)) if t else None
    known = [r for r in rows if r["leaf"]]
    return dict(rule="ordered by gain on HEST", genes=len(rows), correlation_of_gains_HEST_new=float(c), all=top(rows), top20_check=top(rows[:20]), top25=rows[:25], bottom15=rows[-15:], top20_ontology=known[:20], bottom10_ontology=known[-10:], all_ontology=known)


def results(which=("new", "hest")):
    R = {}
    G = {}
    for name, new in ((n, n == "new") for n in which):
        D = load(new)
        q, G[name] = e1(D)
        R[name] = dict(sections=len(D), halves=sum(len(d["halves"]) for d in D), repeats_frozen_scores_within=max(x["repeat"] for d in D for x in d["halves"]), e1=q, **rest(D))
        R[name]["primary_tests"] = holm(R[name])
    if len(which) == 1:
        return show(R, which)
    R["named_genes"] = named(G["new"], G["hest"])
    R["plan_written"] = (HERE / "cache/plan_time.txt").read_text().strip()
    (HERE / "results.json").write_text(json.dumps(R, indent=1))
    show(R, which)
    n = R["named_genes"]
    print({k: v for k, v in n.items() if not isinstance(v, list)})
    for k in ("top25", "top20_ontology", "bottom10_ontology"):
        print(k, [(r["gene"], r["studies"], r["studies_up"], r["public"], r["vopt"], r["reference"]) for r in n[k]])


def show(R, which):
    for n in which:
        r = R[n]
        print("\n==", n, r["sections"], r["halves"], r["repeats_frozen_scores_within"])
        line = lambda k, s: print(f"{k:30s}", "none" if s is None else f"st {s['studies']:2d} sec {s['sections']:2d} g {s.get('genes', 0):4d} pub {s['r']['public']:.3f} rnd {s['r']['random']:.3f} vopt {s['r']['vopt']:.3f} ref {s['r']['reference']:.3f} gap {s['gap']:.3f} resc rnd {s.get('rescue_random', np.nan):.2f} vopt {s.get('rescue_vopt', np.nan):.2f} {np.round(s.get('rescue_vopt_ci', [np.nan] * 2), 2).tolist()} p {s['p_vopt_public']:.4f} {s['p_vopt_random']:.4f} wins {s['wins_public']} {s['wins_random']} xgap {s.get('excess_gap', np.nan):+.3f} ({s.get('excess_gap_studies_up', '')})")
        for k, s in r["e1"].items():
            print(k, s) if k.startswith("gap_") else line(k, s)
        for k, s in r.items():
            if k[:2] in ("e2", "e3", "e4"):
                line(k, s) if s is None or (isinstance(s, dict) and "studies" in s) else print(k, s)
        print({k: (round(v["p"], 4), round(v["holm"], 4)) for k, v in r["primary_tests"].items()})


def audit():
    """Which genes of the ontology were measured where, before any quality filter."""
    G = {}
    for i, m in E.META.items():
        root = E.EXPLORE / ("new/x" if m["new"] else "h11/features/x")
        for g in np.load(root / f"{i}.cells.npz")["genes"]:
            G.setdefault(str(g), []).append(i)
    count = lambda g, new, key: len({E.META[i][key] if key != "id" else i for i in G.get(g, []) if E.META[i]["new"] == new})
    new = {g for g in G if count(g, True, "id")}
    hest = {g for g in G if count(g, False, "id")}
    out = dict(sections=dict(hest=sum(not m["new"] for m in E.META.values()), new=sum(m["new"] for m in E.META.values())), genes=dict(hest=len(hest), new=len(new), both=len(new & hest)), leaf={})
    for k, v in O.LEAF.items():
        t = [dict(gene=g, new_studies=count(g, True, "study"), new_sections=count(g, True, "id"), hest_units=count(g, False, "unit"), hest_titles=count(g, False, "study"), hest_sections=count(g, False, "id")) for g in v]
        n = [x["new_studies"] for x in t]
        per = {}
        for i, m in E.META.items():
            if m["new"]:
                per.setdefault(m["study"], []).append(sum(i in G.get(g, []) for g in v))
        out["leaf"][k] = dict(group=O.GROUP_OF[v[0]], genes=len(v), measured_new=sum(x > 0 for x in n), in_5_or_more_new_studies=sum(x >= 5 for x in n), in_6_or_more=sum(x >= 6 for x in n), median_hest_titles=float(np.median([x["hest_titles"] for x in t])),
                              median_genes_per_study={u: float(np.median(c)) for u, c in per.items()}, studies_with_3_genes=int(sum(np.median(c) >= 3 for c in per.values())), table=t)
    (HERE / "audit.json").write_text(json.dumps(out, indent=1))
    print(out["genes"], out["sections"])
    for k, v in out["leaf"].items():
        print(f"{k:24s}", {a: b for a, b in v.items() if a not in ("table", "median_genes_per_study", "group")}, list(v["median_genes_per_study"].values()))


def pick():
    """Sections and genes of Figure 4 by the rule of PLAN.md."""
    D, S = {d["id"]: d for d in load(True)}, {}
    for d in D.values():
        r = [{a: float(np.mean(v)) for a, v in x["e1"]["r"].items()} for x in d["halves"]]
        S.setdefault(d["unit"], []).append((float(np.mean([x["vopt"] - x["public"] for x in r])), float(np.mean([x["reference"] - x["public"] for x in r])), d["id"]))
    t = units([(d["unit"], d["patient"], d["id"], {a: float(np.mean(v)) for a, v in x["e1"]["r"].items()}) for d in D.values() for x in d["halves"]])
    rows = []
    for u, v in S.items():
        v.sort()
        g, _, i = v[(len(v) - 1) // 2]
        rows.append(dict(study=u, organ=D[i]["organ"], id=i, section_gain=g, study_gain=t[u]["vopt"] - t[u]["public"], study_gap=t[u]["reference"] - t[u]["public"]))
    weak, best = min(rows, key=lambda r: r["study_gain"]), {}
    for r in rows:
        if r["organ"] not in best or r["study_gap"] > best[r["organ"]]["study_gap"]:
            best[r["organ"]] = r
    show = [r for r in sorted(best.values(), key=lambda r: -r["study_gap"]) if r is not weak][:4]
    for role, rs in (("showcase", show), ("weak case", [weak])):
        for r in rs:
            rel = {}
            for x in D[r["id"]]["halves"]:
                for g, q in zip(x["e1"]["genes"], x["e1"]["rel"]):
                    rel.setdefault(g, []).append(q)
            lead = {}
            for g, q in rel.items():
                k = O.LEAF_OF.get(g)
                if k and len(q) == len(D[r["id"]]["halves"]) and (k not in lead or np.mean(q) > lead[k][1]):
                    lead[k] = (g, float(np.mean(q)))
            r.update(role=role, genes={g: dict(leaf=k, reliability=q) for k, (g, q) in sorted(lead.items(), key=lambda x: -x[1][1])[:3]})
            maps = [x["e4a"] for x in D[r["id"]]["halves"]]                              # post hoc: the typical spatial gene, by the median gain
            gain = lambda m, g: m["r"]["vopt"][m["genes"].index(g)] - m["r"]["public"][m["genes"].index(g)]
            both = sorted((float(np.mean([gain(m, g) for m in maps])), g) for g in set.intersection(*(set(m["genes"]) for m in maps)) if g not in r["genes"])
            v, g = both[(len(both) - 1) // 2]
            r["genes"][g] = dict(leaf=O.LEAF_OF.get(g, "none"), rule="median map gain among spatial genes", map_gain=v, spatial_genes=len(both), reliability=float(np.mean(rel[g])))
    return show + [weak], rows


def showcase(part=0, n=1):
    """One row per cell: every half predicted by models that saw only the other half. Predictions and truth are in z-score units of their half."""
    (HERE / "showcase").mkdir(exist_ok=True)
    chosen, rows = pick()
    for r in chosen[part::n]:
        s, z0, genes = E.Section(r["id"]), np.load(E.CACHE / f"regions/{r['id']}.npz"), list(r["genes"])
        cols, table, col = np.array([s.names.tolist().index(g) for g in genes]), {}, {g: j for j, g in enumerate(genes)}
        size = len(s.um)
        full = lambda: np.full((size, len(genes)), np.nan)
        V, half, roi, rnd = {k: full() for k in ("truth", "B", "C", *ARMS)}, np.full(size, -1), np.zeros(size, int), np.zeros(size, int)
        for h, (tr, te) in enumerate(s.halves()):
            if f"{h}|genes" not in z0:
                continue
            half[te], (_, near) = h, E.candidates(s, h, tr)
            W, zt = E.weights(s, tr, near, z0, h, cols), s.Z[te] - s.Z[te].mean(0)
            for a in ARMS:
                V[a][te] = zt @ W[a][0]                                              # random: the first of the ten designs
            for a, b in (("truth", "y"), ("B", "B"), ("C", "C")):
                V[a][te] = E.zscore(s.dense(b, te, cols))
            for mark, name in ((roi, "identity"), (rnd, "random")):
                ch = z0[f"{h}|i|4x75|{name}"][:4]
                mark[tr[E.disc_cells(near, ch, len(tr))]] = np.repeat(np.arange(1, 5), 75)
        counts = s.Y[:, s.pub[cols]].toarray()
        with gzip.open(HERE / f"showcase/{r['id']}.csv.gz", "wt", newline="") as f:
            w = csv.writer(f)
            w.writerow(["x_um", "y_um", "he_x", "he_y", "test_half", "vopt_region", "random_region"] + [f"{g}_{k}" for g in genes for k in ("counts", *V)])
            for c in range(size):
                w.writerow([f"{s.um[c, 0]:.1f}", f"{s.um[c, 1]:.1f}", f"{s.he[c, 0]:.1f}", f"{s.he[c, 1]:.1f}", half[c], roi[c], rnd[c]] + [q for j in range(len(genes)) for q in (counts[c, j], *("" if np.isnan(v[c, j]) else f"{v[c, j]:.4f}" for v in V.values()))])
        for j, g in enumerate(genes):
            got = {}
            for h in np.unique(half[half >= 0]):
                m, b = half == h, E.Bins(s.um[half == h])
                rel = E.corr(V["B"][m][:, [j]], V["C"][m][:, [j]])[0]
                got[int(h)] = {a: dict(cell_corrected=float(E.corrected_score(V["B"][m][:, [j]], V["C"][m][:, [j]], rel ** .5)(V[a][m][:, [j]])[0]), map_200um=float(E.corr(b(V[a][m][:, [j]]), b(V["truth"][m][:, [j]]))[0])) for a in ARMS}
            r["genes"][g].update(scores_by_half=got)
        (HERE / f"showcase/{r['id']}.json").write_text(json.dumps(r, indent=1))
        print(r["role"], r["id"], r["organ"], round(r["section_gain"], 3), {g: (v["leaf"], round(v["reliability"], 2), [{a: round(x["map_200um"], 2) for a, x in q.items()} for q in v["scores_by_half"].values()]) for g, v in r["genes"].items()}, flush=True)
    if part == 0:
        (HERE / "showcase/index.json").write_text(json.dumps(dict(rule="PLAN.md, Figure 4 rule", chosen=[{k: v for k, v in r.items()} for r in chosen], median_section_of_every_study=rows, units="z-score within each half; use one color scale per gene for all maps, for example -1 to 2 for binned maps", regions="1-4: labeled discs used to predict the other half"), indent=1))


if __name__ == "__main__":
    a = sys.argv
    {"audit": audit, "results": results, "new": lambda: results(("new",)), "showcase": lambda: showcase(*map(int, a[2:4]))}[a[1]]()
