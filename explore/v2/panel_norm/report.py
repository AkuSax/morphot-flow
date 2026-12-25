"""cache/ -> results.json: per section, per study and aggregate numbers of both experiments.

python -B report.py
"""
import json

import numpy as np
from scipy.stats import spearmanr

import panel_norm as P
from exp2 import NORMS

CACHE = P.HERE / "cache"
ARMS = ("within", "all_public", "adapted_300")


def metadata():
    man = json.loads((P.ROOT / "explore/v2/a1_data_audit/manifest.json").read_text(encoding="utf-8"))["retained_sections"]
    meta = {}
    for m in man:
        meta[m["id"]] = dict(id=m["id"], study=m["study"], donor=None if m["donor_missing"] else m["donor"], slide=m["glass_slide_key"], genes=m["genes_detected"])
    block = P.blocks(list(meta.values()))
    for i, m in meta.items():
        m["block"] = block[i]
    return meta


META = metadata()


def grouped(items, grouping):
    """items: [(row, value)] -> {unit: mean}. patient: the historical nesting of H19. block: donor + glass slide inside a study.
    block_units: the blocks themselves are the units."""
    key = dict(patient=lambda r: (r["study"], r["patient"] or r["id"], r["id"]), block=lambda r: (r["study"], META[r["id"]]["block"], r["id"]),
               block_units=lambda r: (META[r["id"]]["block"], r["id"]))[grouping]
    return P.aggregate([(key(r), v) for r, v in items], 2 if grouping == "block_units" else 3)


GROUPINGS = ("patient", "block", "block_units")


def signflip(d):
    d = np.asarray(d, float)
    if len(d) <= 16:
        return P.confirm.signflip(d)
    s = np.random.default_rng(0).choice([-1, 1], size=(200_000, len(d)))
    return float(((s @ d >= d.sum() - 1e-12).sum() + 1) / 200_001)


# ---------- experiment 2 ----------
def load_rows(folder, pen):
    """Rows with each arm reduced to the chosen penalty."""
    rows = []
    for p in sorted((CACHE / folder).glob("*.json")):
        for r in json.loads(p.read_text()):
            q = pen[r["norm"]]
            out = {k: v for k, v in r.items() if k != "r"}
            out["v"] = {}
            for arm in ARMS:
                source = arm
                if arm == "adapted_300" and arm not in r["r"]:           # calibration rows hold every base penalty
                    source = f"adapted_base{q['all_public']}"
                got = {}
                for k, v in r["r"][source].items():
                    if isinstance(v, list):
                        v = v[0] if len(v) == 1 else v[q[arm]]
                    got[k] = v
                out["v"][arm] = got
            rows.append(out)
    return rows


def common(rows):
    """Halves where every normalization has a reliable gene set of its own."""
    have = {}
    for r in rows:
        if "own_corr" in r["v"]["all_public"]:
            have.setdefault((r["id"], r["half"]), set()).add(r["norm"])
    return {k for k, v in have.items() if len(v) == len(NORMS)}


def table(rows, field, grouping):
    """within / public / adapted, gap, ratio and share closed, from unit means."""
    rows = [r for r in rows if all(field in r["v"][a] for a in ARMS)]
    by = {a: grouped([(r, r["v"][a][field]) for r in rows], grouping) for a in ARMS}
    units = sorted(by["within"])
    if not units:
        return None                                                  # MSE and R2 exist for the external rows only
    w, p, a = (np.array([by[x][u] for u in units]) for x in ARMS)
    gap = w - p
    boot = np.random.default_rng(0).integers(len(units), size=(10_000, len(units)))
    return dict(units=len(units), halves=len(rows), within=float(w.mean()), public=float(p.mean()), adapted=float(a.mean()), gap=float(gap.mean()),
                gap_ci=np.percentile(gap[boot].mean(1), [2.5, 97.5]).tolist(), ratio=float(w.mean() / p.mean()), relative_gap=float(gap.mean() / w.mean()),
                closes_300=float((a.mean() - p.mean()) / gap.mean()), wins_within=int((w > p).sum()), p_within=signflip(gap),
                by_unit={u: dict(within=float(x), public=float(y), adapted=float(z)) for u, x, y, z in zip(units, w, p, a)})


def panel_size(rows, field):
    """Rank correlation of the gap with the panel size, over sections, studies and blocks."""
    rows = [r for r in rows if all(field in r["v"][a] for a in ARMS)]
    out = {}
    if not rows:
        return None
    for name, key in (("sections", lambda r: r["id"]), ("studies", lambda r: r["study"]), ("blocks", lambda r: META[r["id"]]["block"])):
        units = {}
        for r in rows:
            u = units.setdefault(key(r), {}).setdefault(r["id"], [])
            u.append((r["v"]["within"][field] - r["v"]["all_public"][field], r["v"]["within"][field], r["v"]["all_public"][field], r["size"]))
        v = np.array([np.mean([np.mean(h, 0) for h in secs.values()], 0) for secs in units.values()])
        gap, within, public, size = v.T
        q = lambda y: [float(x) for x in spearmanr(size, y)]
        out[name] = dict(n=len(v), gap=q(gap), relative_gap=q(gap / within), within=q(within), public=q(public))
    return out


def cross_eval(rows, grouping="patient"):
    """Public model trained under each normalization, scored on the repository's targets and genes; and its difference from std."""
    out, base = {}, None
    for kind in NORMS:
        R = [r for r in rows if r["norm"] == kind]
        out[kind] = {}
        for field in ("on_std_raw", "on_std_corr"):
            t = {a: grouped([(r, r["v"][a][field]) for r in R], grouping) for a in ("within", "all_public")}
            out[kind][field] = {a: float(np.mean(list(v.values()))) for a, v in t.items()}
            out[kind][field]["public_by_unit"] = t["all_public"]
    base = out["std"]["on_std_corr"]["public_by_unit"]
    for kind in NORMS[1:]:
        d = [out[kind]["on_std_corr"]["public_by_unit"][u] - base[u] for u in sorted(base)]
        out[kind]["minus_std"] = dict(mean=float(np.mean(d)), wins=int(np.sum(np.array(d) > 0)), units=len(d), p_greater=signflip(d), p_less=signflip([-x for x in d]))
    return out


def reproduce(rows):
    """std rows must equal H19: within and public over the same genes, and 300 cells."""
    old = {(r["id"], r["half"]): r for r in json.loads((P.confirm.NEW / "H19.rows.json").read_text())["rows"]}
    main = json.loads((P.confirm.NEW / "H19.rows.json").read_text())
    pen = main["penalties"]
    mine = {(r["id"], r["half"]): r for r in rows if r["norm"] == "std"}
    worst = {a: 0.0 for a in ARMS}
    for k, o in old.items():
        r = mine[k]
        if r["n_own"] != len(o["genes"]):
            raise ValueError(f"{k}: {r['n_own']} genes, H19 had {len(o['genes'])}")
        for a in ARMS:
            worst[a] = max(worst[a], abs(r["v"][a]["own_corr"] - float(np.mean(o["r"][a][pen[a]]))))
    stored = main["metrics"]
    return dict(halves_h19=len(old), halves_here=len(mine), largest_difference=worst,
                h19=dict(within=stored["r"]["within"], public=stored["r"]["all_public"], adapted=stored["r"]["adapted_300"], gap=stored["gap"], ratio=stored["within_over_public"], closes_300=stored["local_300_closes"]))


def experiment2(folder, pen):
    rows = load_rows(folder, pen)
    keys = common(rows)
    R = [r for r in rows if (r["id"], r["half"]) in keys]
    out = dict(halves_all=len({(r["id"], r["half"]) for r in rows}), halves_common=len(keys), norms={})
    for kind in NORMS:
        X = [r for r in R if r["norm"] == kind]
        med = lambda f: float(np.median([r[f] for r in X]))
        out["norms"][kind] = dict(
            penalties=pen[kind], genes_reliable=med("n_own"), reliability=med("rel_own"), denominator_genes=med("denom"), panel_genes=med("size"),
            tables={f"{field}|{g}": table(X, field, g) for field in ("own_corr", "own_raw", "fixed_raw", "all_raw", "own_r2", "own_mse", "fixed_r2") for g in GROUPINGS},
            panel_size={field: panel_size(X, field) for field in ("own_corr", "own_raw", "fixed_raw", "all_raw", "own_r2")})
    out["cross_eval"] = {g: cross_eval(R, g) for g in ("patient", "block")}
    sections = {}
    for r in rows:
        s = sections.setdefault(r["id"], dict(study=r["study"], block=META[r["id"]]["block"], genes=r["size"], norms={}))
        s["norms"].setdefault(r["norm"], []).append(dict(half=r["half"], n_genes=r["n_own"], denominator=r["denom"], **{
            a: {k: r["v"][a].get(k) for k in ("own_corr", "own_raw", "fixed_raw", "all_raw", "own_r2", "own_mse", "on_std_corr") if k in r["v"][a]} for a in ARMS}))
    out["sections"] = sections
    return out, rows


# ---------- experiment 1 ----------
def category(train, test):
    def kind(x):
        if x == "full":
            return "full"
        if x.startswith("random"):
            return "random350"
        if x in ("immune", "epithelial", "stromal"):
            return "lineage350"
        return "real"
    return f"{kind(train)} -> {kind(test)}"


def experiment1(folder="exp1"):
    rows = []
    for p in sorted((CACHE / folder).glob("*.json")):
        rows += json.loads(p.read_text())
    ARM1 = ("matched", "mismatch", "calibrated", "calibrated_matched")
    for r in rows:
        r["patient"] = next_patient(r["id"])
        r["category"] = category(r["train"], r["test"])
    out = dict(sections=len({r["id"] for r in rows}), studies=len({r["study"] for r in rows}), rows=len(rows), designs={})
    for design in "AB":
        cats = sorted({r["category"] for r in rows if r["design"] == design})
        d = out["designs"][design] = {}
        for cat in cats + ["all mismatched pairs"]:
            X = [r for r in rows if r["design"] == design and (cat == "all mismatched pairs" or r["category"] == cat)]
            c = d[cat] = {}
            for g in GROUPINGS:
                t = c[g] = {}
                for metric in ("r_corr", "r_raw", "r_all", "r2", "mse"):
                    arms = ARM1 if metric.startswith("r_") else ("matched", "mismatch")
                    by = {a: grouped([(r, r["m"][a][metric]) for r in X], g) for a in arms}
                    units = sorted(by["matched"])
                    v = {a: np.array([by[a][u] for u in units]) for a in arms}
                    m = {a: float(x.mean()) for a, x in v.items()}
                    gap = v["matched"] - v["mismatch"]
                    m.update(units=len(units), gap=float(gap.mean()), units_with_positive_gap=int((gap > 0).sum()))
                    if "calibrated" in m and abs(m["gap"]) > 1e-9:
                        m["closes_300"] = float((m["calibrated"] - m["mismatch"]) / m["gap"])
                    if metric == "r_corr":
                        m["by_unit"] = {u: {a: float(v[a][k]) for a in arms} for k, u in enumerate(units)}
                    t[metric] = m
            for f in ("label_agreement", "n_genes", "n_reliable", "size_train", "size_test", "rel"):
                c[f] = float(np.median([r[f] for r in X]))
    sections = {}
    for r in rows:
        k = (r["id"], r["design"], r["train"], r["test"])
        sections.setdefault(k, []).append(r)
    out["per_section"] = {}
    for (i, design, train, test), v in sections.items():
        out["per_section"].setdefault(i, []).append(dict(
            design=design, train=train, test=test, n_genes=v[0]["n_genes"], label_agreement=float(np.mean([r["label_agreement"] for r in v])),
            **{a: round(float(np.mean([r["m"][a]["r_corr"] for r in v])), 5) for a in ARM1}))
    return out


_patients = {}


def next_patient(i):
    """The historical patient label of a section (H19 nesting)."""
    if i not in _patients:
        X = (P.confirm.NEW / "x") if i not in P.home.IDS else P.home.X
        info = json.loads((X / f"{i}.json").read_text())
        p = f"{info['study']}|{info['patient']}"
        _patients[i] = p if i not in P.home.IDS or info["patient"] not in ("nan", "None", "") else None
    return _patients[i]


def main():
    pen = json.loads((CACHE / "penalties.json").read_text())
    e2, rows = experiment2("new", pen)
    out = dict(reproduction=reproduce(rows), penalties=pen, experiment1=experiment1(), experiment2=e2)
    dev, _ = experiment2("hest", pen)
    dev.pop("sections")
    out["experiment2_development_leave_study_out"] = dev
    ext = P.external_ids()
    out["blocks"] = {i: META[i]["block"] for i in ext}
    check = CACHE / "numpy_check.json"
    out["numpy_check"] = json.loads(check.read_text()) if check.exists() else None
    (P.HERE / "results.json").write_text(json.dumps(out, indent=1))
    show(out)


def show(out):
    f = lambda x: round(float(x), 4)
    print("reproduction", out["reproduction"])
    print("penalties", out["penalties"])
    for d, cats in out["experiment1"]["designs"].items():
        for cat, c in cats.items():
            m = c["patient"]["r_corr"]
            print("E1", d, f"{cat:24s}", "matched", f(m["matched"]), "mismatch", f(m["mismatch"]), "gap", f(m["gap"]), "cal", f(m["calibrated"]), "closes", f(m.get("closes_300", np.nan)),
                  "cal_matched", f(m["calibrated_matched"]), "raw gap", f(c["patient"]["r_raw"]["gap"]), "r2 gap", f(c["patient"]["r2"]["gap"]), "block gap", f(c["block"]["r_corr"]["gap"]), "agree", f(c["label_agreement"]))
    for part in ("experiment2", "experiment2_development_leave_study_out"):
        E = out[part]
        print(part, "halves", E["halves_all"], "common", E["halves_common"])
        for field in ("own_corr", "own_raw", "fixed_raw", "all_raw", "own_r2"):
            for kind, v in E["norms"].items():
                for g in ("patient", "block", "block_units"):
                    t = v["tables"][f"{field}|{g}"]
                    if t is None:
                        continue
                    ps = v["panel_size"][field]["sections"]
                    print(f"{field:9s} {kind:6s} {g:11s} n={t['units']:2d} within {t['within']:.4f} public {t['public']:.4f} adapted {t['adapted']:.4f} gap {t['gap']:.4f} ratio {t['ratio']:.3f} closes {t['closes_300']:.3f} wins {t['wins_within']} rho {ps['gap'][0]:.3f} rel_rho {ps['relative_gap'][0]:.3f}")
        for kind, v in E["cross_eval"]["patient"].items():
            print("on std", kind, {k: {a: f(x) for a, x in v[k].items() if a != "public_by_unit"} for k in ("on_std_corr", "on_std_raw")}, v.get("minus_std"))
        print({k: (v["denominator_genes"], v["genes_reliable"], v["reliability"]) for k, v in E["norms"].items()})


if __name__ == "__main__":
    main()
