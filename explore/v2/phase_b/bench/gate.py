"""Aggregation, sensitivities, historical gate, beyond-yield and failure tables of SPEC section 5 from the JSON files of run.py.

python -m explore.v2.phase_b.bench.gate RESULTS_DIR [--links links.csv] [--verified verified.json] [--out DIR]

links.csv: id, study, donor, block, slide, source, unknown (names of the unknown links, separated by ; or ,). Empty cells are unknown links, never guessed.
verified.json: {"NE08": largest difference, "NG01": ...} of the independent code. Two values of at most 1e-6 are needed.
Anything missing gives `blocked`. A mean is written only if every section, direction and study is there.
"""
import argparse
import csv
import itertools
import json
import math
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
GAIN, WINS, LOSS, DRAWS, TOL = .0085, 7, .005, 20, 1e-6
METRICS, PREDICTORS = ("corrected", "raw"), ("lora", "frozen")
RANDOM = [f"random{k}" for k in range(DRAWS)]
MANIFEST = HERE.parents[1] / "a1_data_audit/manifest.json"


def expected(path=MANIFEST):
    """{section: study} of the 39 historical external sections."""
    rows = json.loads(Path(path).read_text(encoding="utf-8"))["retained_sections"]
    return {r["id"]: r["study"] for r in rows if r["sets"] == "external (gate keep)"}


def read_links(path):
    """{id: row}; row["unknown"] is the set of unknown links."""
    if path is None or not Path(path).exists():
        return None
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            r = {k: (v or "").strip() for k, v in r.items() if k}
            named = {x.strip().lower() for x in r.get("unknown", "").replace(",", ";").split(";")} - {"", "none", "no", "0", "false"}
            if named & {"1", "yes", "true", "all"}:
                named |= {"donor", "block", "slide"}
            if r["id"] in out:
                raise ValueError(f"{r['id']} twice in links")
            out[r["id"]] = dict(r, unknown=named | {k for k in ("donor", "block", "slide") if not r.get(k)})
    return out


def clusters(study, links, keys=("donor", "block", "slide")):
    """{section: cluster}: connected sections of one study that share a known link."""
    parent = {i: i for i in study}

    def top(i):
        while parent[i] != i:
            i = parent[i]
        return i
    first = {}
    for i in sorted(study):
        row = (links or {}).get(i, {})
        for k in keys:
            if row.get(k) and k not in row.get("unknown", ()):
                j = first.setdefault((study[i], k, row[k]), i)
                parent[max(top(i), top(j))] = min(top(i), top(j))
    return {i: top(i) for i in study}


def value(d, arm, designs, mode, metric, valid=False):
    """Mean over draws (and subsamples) in one direction, or None. valid: leave failed fits out."""
    if "_index" not in d:                                       # records by arm, design and cells, made once
        d["_index"] = {}
        for x in d["records"]:
            d["_index"].setdefault((x["arm"], x["design"], x["mode"]), []).append(x)
    if arm == "public":
        r = d["_index"].get(("public", "public", "all"))
        return r[0][metric] if r else None
    out = []
    for name in designs:
        r = [x[metric] for x in d["_index"].get((arm, name, mode), ()) if not (valid and x["status"] == "failed")]
        if not r and not valid:
            return None
        if any(v is None or not math.isfinite(v) for v in r):
            return None
        out += [np.mean(r)] if r else []
    return float(np.mean(out)) if out else None


def contrast(d, a, b, metric, valid=False):
    x, y = value(d, *a, metric, valid), value(d, *b, metric, valid)
    return None if x is None or y is None else x - y


def section_value(res, f, valid=False):
    """Mean over both directions. None if one is missing; with valid, over the directions that have a value."""
    v = [f(d) for d in res["directions"]] if res else []
    if valid:
        v = [x for x in v if x is not None]
        return float(np.mean(v)) if v else None
    return float(np.mean(v)) if len(v) == 2 and None not in v else None


def aggregate(values, study, cluster):
    """{study: mean over clusters of means over sections}. A study with a missing section is None."""
    out = {}
    for s in sorted(set(study.values())):
        ids = [i for i in study if study[i] == s]
        if any(values.get(i) is None for i in ids):
            out[s] = None
            continue
        groups = {}
        for i in ids:
            groups.setdefault(cluster[i], []).append(values[i])
        out[s] = float(np.mean([np.mean(g) for g in groups.values()]))
    return out


def average(by_study):
    v = list(by_study.values())
    return float(np.mean(v)) if v and None not in v else None


def signflip(x):
    """Exact two-sided p of the mean under sign flips."""
    x = np.asarray(x, float)
    s = np.array(list(itertools.product((1, -1), repeat=len(x)))) @ x
    return float((np.abs(s) >= abs(x.sum()) - 1e-12 * max(1, np.abs(x).sum())).mean())


def summary(by_study):
    """Mean, 95% t interval over studies, sign-flip p, study values and leave-one-out means. Nothing but the study values if one is missing."""
    v = np.array([np.nan if x is None else x for x in by_study.values()], float)
    out = dict(studies=by_study, n=len(v), mean=average(by_study))
    if out["mean"] is None or len(v) < 2:
        return out
    from scipy.stats import t
    half = float(t.ppf(.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v)))
    out.update(interval=[out["mean"] - half, out["mean"] + half], p=signflip(v), positive=int((v > 0).sum()),
               leave_one_out={s: float(np.delete(v, k).mean()) for k, s in enumerate(by_study)})
    return out


V, R, S, P, E = (("ridge", ["vopt"], "all"), ("ridge", RANDOM, "all"), ("fixed", ["vopt"], "all"), ("public", None, None), ("ridge", ["density"], "all"))
CONTRASTS = {
    "all cells: V-optimal - random": (V, R), "all cells: V-optimal - density": (V, E),
    "equal count: V-optimal - random": (("ridge", ["vopt"], "equal"), ("ridge", RANDOM, "equal")),
    "equal count: V-optimal - density": (("ridge", ["vopt"], "equal"), ("ridge", ["density"], "equal")),
}
EXTERNAL = {
    "all cells: V-optimal - S2-omics": (V, ("ridge", ["s2omics"], "all")),
    "equal count with S2-omics: V-optimal - S2-omics": (("ridge", ["vopt"], "equal_s2"), ("ridge", ["s2omics"], "equal_s2")),
    "equal count with S2-omics: V-optimal - random": (("ridge", ["vopt"], "equal_s2"), ("ridge", RANDOM, "equal_s2")),
    "equal count with S2-omics: V-optimal - density": (("ridge", ["vopt"], "equal_s2"), ("ridge", ["density"], "equal_s2")),
}


def decide(results, study, cluster, reproduced, valid=False):
    """The four conditions. A condition is None if a value that it needs is missing; the verdict is then `blocked`."""
    def by(p, f):
        return aggregate({i: section_value(results.get((i, p)), f, valid) for i in study}, study, cluster)
    c = {p: dict(gain=by(p, lambda d: contrast(d, V, R, "corrected", valid)), fixed=by(p, lambda d: contrast(d, V, S, "corrected", valid)),
                 public=by(p, lambda d: contrast(d, V, P, "corrected", valid))) for p in PREDICTORS}
    gain = c["lora"]["gain"]
    mean, wins = average(gain), None if None in gain.values() else sum(x > 0 for x in gain.values())
    one = None if mean is None else mean >= GAIN and wins >= WINS
    two = None if any(average(c[p]["fixed"]) is None for p in PREDICTORS) else all(average(c[p]["fixed"]) >= 0 for p in PREDICTORS)
    three = None if any(None in c[p]["public"].values() for p in PREDICTORS) else all(min(c[p]["public"].values()) >= -LOSS for p in PREDICTORS)
    complete = all(section_value(results.get((i, p)), lambda d: contrast(d, V, R, "corrected")) is not None for i in study for p in PREDICTORS)
    four = complete and len(study) == 39 and len(set(study.values())) == 8 and reproduced
    verdict = "blocked" if not four or None in (one, two, three) else "pass" if one and two and three else "fail"
    return dict(verdict=verdict, conditions={"1 gain over random": one, "2 not below fixed": two, "3 no loss against public": three, "4 complete and reproduced": bool(four)},
                gain=mean, wins=wins, values=c)


def failures(results, study):
    """Fits by status, per predictor, mode, arm, section; and dropped folds, empty windows."""
    rows = []
    for (i, p), res in sorted(results.items()):
        if res is None:
            rows.append(dict(id=i, study=study[i], predictor=p, missing=True))
            continue
        for d in res["directions"]:
            if d.get("blocker"):
                rows.append(dict(id=i, study=study[i], predictor=p, half=d["half"], blocker=d["blocker"]))
            seen = {}
            for r in d["records"]:
                if r["arm"] == "public":
                    continue
                g = "V-optimal" if r["design"] == "vopt" else "random" if r["design"].startswith("random") else r["design"]
                x = seen.setdefault((r["mode"], r["arm"], g), dict(fitted=0, zero=0, failed=0, dropped_folds=0, empty_windows=0))
                x[r["status"]] += 1
                x["dropped_folds"] += len(r["failures"])
                x["empty_windows"] += sum(c == 0 for c in r["cells"])
            rows += [dict(id=i, study=study[i], predictor=p, half=d["half"], mode=k[0], arm=k[1], design=k[2], **x) for k, x in seen.items()]
    return rows


def load(folder, study):
    out, stamps = {}, set()
    for i in study:
        for p in PREDICTORS:
            f = Path(folder) / f"{i}.{p}.json"
            out[i, p] = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
            if out[i, p]:
                if (out[i, p]["id"], out[i, p]["predictor"], out[i, p]["study"]) != (i, p, study[i]):
                    raise ValueError(f"{f}: another section, predictor or study")
                stamps.add(json.dumps([out[i, p]["code"], out[i, p]["options"]], sort_keys=True))
    return out, len(stamps)


def evaluate(results, study, links=None, verified=None, stamps=1):
    ok = sorted(i for i, v in (verified or {}).items() if i in study and isinstance(v, (int, float)) and abs(v) <= TOL)
    reproduced = len(ok) >= 2 and stamps <= 1
    main = clusters(study, links)
    ways = {"clusters": main, "donors only": clusters(study, links, ("donor",)), "sections directly": {i: i for i in study}}
    gate = {k: decide(results, study, c, reproduced) for k, c in ways.items()}
    gate["jointly valid fits only"] = decide(results, study, main, reproduced, valid=True)
    verdict = gate["clusters"]["verdict"]
    flags = [f"{k}: {g['verdict']}" for k, g in gate.items() if g["verdict"] != verdict]
    flags += [f"{k}: condition {c} differs" for k, g in gate.items() for c, v in g["conditions"].items() if v != gate["clusters"]["conditions"][c]]

    def table(contrasts, ids, metric, p, get=lambda r: r):
        sub = {i: study[i] for i in ids}
        return {n: summary(aggregate({i: section_value(get(results.get((i, p))), lambda d: contrast(d, a, b, metric)) for i in sub}, sub, main)) for n, (a, b) in contrasts.items()}
    s2 = [i for i in study if any(results.get((i, p)) and any("s2omics" in d.get("yields", {}) for d in results[i, p]["directions"]) for p in PREDICTORS)]
    has_tiles = lambda r: r["tiles"] if r and r.get("tiles", {}).get("directions") else None
    arms = [("public", None, None)] + [(a, [x] if x != "random" else RANDOM, "all") for a in ("ridge", "fixed", "local", "cap800", "two") for x in ("vopt", "random", "density")] + [
        (a, ["side"], "all") for a in ("side", "side_local")] + [(a, [x] if x != "random" else RANDOM, "equal") for a in ("ridge", "fixed", "local") for x in ("vopt", "random", "density")]
    label = lambda a: a[0] if a[1] is None else f"{a[0]}, {'random' if len(a[1]) > 1 else a[1][0]}, {a[2]}"
    level = lambda get, metric, p, arms: {label(a): (lambda b: dict(studies=b, mean=average(b)))(aggregate({i: section_value(get(results.get((i, p))), lambda d: value(d, *a, metric)) for i in study}, study, main)) for a in arms}
    out = dict(verdict=verdict, flags=flags, gate=gate, reproduced=dict(sections=ok, code_versions=stamps), scope="historical; a pass permits planning only; total gain, yield included",
               missing=[f"{i} {p}" for (i, p), r in results.items() if r is None],
               not_finite_or_blocked=[f"{i} {p} {d['half']}" for (i, p), r in results.items() if r for d in r["directions"] if d.get("blocker") or contrast(d, V, R, "corrected") is None],
               few_genes=[f"{i} {p} {d['half']}" for (i, p), r in results.items() if r for d in r["directions"] if d.get("few_genes")],
               few_cells=[f"{i} {p} {d['half']} m={d['m']}" for (i, p), r in results.items() if r for d in r["directions"] if d.get("few_cells")],
               links=dict(given=links is not None, clusters=main, unknown={i: sorted((links or {}).get(i, {}).get("unknown", {"donor", "block", "slide"})) for i in study
                                                                       if (links or {}).get(i, {}).get("unknown", {"donor"})}),
               levels={m: {p: level(lambda r: r, m, p, arms) for p in PREDICTORS} for m in METRICS},
               beyond_yield={m: {p: table(CONTRASTS, study, m, p) for p in PREDICTORS} for m in METRICS},
               s2omics=dict(sections=s2, tables={m: {p: table(EXTERNAL, s2, m, p) for p in PREDICTORS} for m in METRICS}) if s2 else dict(sections=[]),
               tiles={m: {p: level(has_tiles, m, p, [a for a in arms if a[2] != "equal" and not a[0].startswith("side")]) for p in PREDICTORS} for m in METRICS},
               tile_contrasts={m: {p: table({"V-optimal - random": (V, R), "V-optimal - density": (V, E)}, study, m, p, has_tiles) for p in PREDICTORS} for m in METRICS},
               failures=failures(results, study))
    return out


def markdown(r):
    f = lambda x: "missing" if x is None else f"{x:+.4f}"
    out = [f"# Historical gate: {r['verdict']}", "", f"Scope: {r['scope']}. No claim beyond yield and no claim of equivalence.", ""]
    if r["missing"]:
        out += [f"Missing result files ({len(r['missing'])}): {', '.join(r['missing'])}", ""]
    if r["not_finite_or_blocked"]:
        out += [f"Directions without a score: {', '.join(r['not_finite_or_blocked'])}", ""]
    if r["flags"]:
        out += [f"**Changes under sensitivity:** {'; '.join(r['flags'])}", ""]
    out += ["| Aggregation | Verdict | Mean gain (LoRA) | Studies > 0 | 1 | 2 | 3 | 4 |", "|---|---|---|---|---|---|---|---|"]
    word = {True: "yes", False: "no", None: "missing"}
    out += [f"| {k} | {g['verdict']} | {f(g['gain'])} | {g['wins'] if g['wins'] is not None else 'missing'} | " + " | ".join(word[c] for c in g["conditions"].values()) + " |" for k, g in r["gate"].items()]
    out += ["", "| Contrast (ridge) | Predictor | Metric | Mean | 95% interval | p | Studies > 0 | Leave-one-out range |", "|---|---|---|---|---|---|---|---|"]
    tables = [(f"{n}", p, m, x) for m in METRICS for p in PREDICTORS for n, x in r["beyond_yield"][m][p].items()]
    tables += [(f"{n} ({len(r['s2omics']['sections'])} sections)", p, m, x) for m, t in r["s2omics"].get("tables", {}).items() for p in PREDICTORS for n, x in t[p].items()]
    tables += [(f"tiles: {n}", p, m, x) for m in METRICS for p in PREDICTORS for n, x in r["tile_contrasts"][m][p].items()]
    for n, p, m, x in tables:
        if "interval" in x:
            loo = list(x["leave_one_out"].values())
            out.append(f"| {n} | {p} | {m} | {f(x['mean'])} | {f(x['interval'][0])} to {f(x['interval'][1])} | {x['p']:.3f} | {x['positive']}/{x['n']} | {f(min(loo))} to {f(max(loo))} |")
        else:
            out.append(f"| {n} | {p} | {m} | {f(x['mean'])} | | | | |")
    count = {}
    for x in r["failures"]:
        if "arm" in x:
            c = count.setdefault((x["predictor"], x["mode"], x["arm"], x["design"]), [0] * 5)
            for k, name in enumerate(("fitted", "zero", "failed", "dropped_folds", "empty_windows")):
                c[k] += x[name]
    out += ["", "| Predictor | Cells | Arm | Design | Fitted | Zero | Failed | Dropped folds | Empty windows |", "|---|---|---|---|---|---|---|---|---|"]
    out += ["| " + " | ".join(map(str, (*k, *v))) + " |" for k, v in count.items()]
    out += ["", f"Few genes: {', '.join(r['few_genes']) or 'none'}. Few cells: {', '.join(r['few_cells']) or 'none'}. Sections with unknown links: {', '.join(r['links']['unknown']) or 'none'}."]
    return "\n".join(out) + "\n"


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("results")
    a.add_argument("--links", default=HERE.parent / "audit/links.csv")
    a.add_argument("--verified")
    a.add_argument("--out")
    q = a.parse_args()
    study = expected()
    results, stamps = load(q.results, study)
    verified = json.loads(Path(q.verified).read_text()) if q.verified else None
    r = evaluate(results, study, read_links(q.links), verified, stamps)
    out = Path(q.out or q.results)
    out.mkdir(parents=True, exist_ok=True)
    (out / "results.json").write_text(json.dumps(r, allow_nan=False, indent=1), encoding="utf-8")
    (out / "RESULTS.md").write_text(markdown(r), encoding="utf-8")
    print(r["verdict"], out / "results.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
