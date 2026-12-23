"""Every number and figure of the paper, from explore/results alone.

python make.py collect     private outputs -> explore/results/paper/*.json (averages per study only, no cells, no genes)
python make.py             explore/results -> tex/numbers.tex and tex/figs/*.pdf
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES, LOCAL, TEX = HERE.parent / "results", HERE.parents[1] / "local/explore", HERE / "tex"
BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#dddddd"
SEQ = ("#b9d5f6", "#86b6ef", "#4f95e8", "#257de0", "#1559a8", "#0b3566")
read = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))


# ---------- private outputs to averages ----------
def label_units():
    """{unit: short name}: organ, and whether the unit is a group of 10x datasets."""
    sys.path.insert(0, str(HERE.parent / "vm"))
    import home
    from stats import units
    info = {i: read(home.X / f"{i}.json") for i in home.IDS}
    U, out = units(info), {}
    for u in sorted(set(U.values())):
        mine = [i for i in U if U[i] == u]
        organ = {"Bowel": "Bowel", "Lymphoid": "Lymphoid and bone", "Bone": "Lymphoid and bone"}
        name = organ.get(info[mine[0]]["organ"], info[mine[0]]["organ"])
        out[u] = dict(name=name, tenx=any(i.startswith("TENX") for i in mine), sections=len(mine), titles=len({info[i]["study"] for i in mine}))
    return out


def collect():
    P = RES / "paper"
    P.mkdir(exist_ok=True)
    put = lambda name, d: (P / f"{name}.json").write_text(json.dumps(d, indent=1) + "\n", encoding="utf-8", newline="\n")
    s = read(LOCAL / "paper/stats.json")
    sys.path.insert(0, str(HERE.parent / "vm"))
    import home
    from stats import units
    n, U = {i: int((~np.load(home.X / f"{i}.cells.npz")["dense"]).sum()) for i in home.IDS}, units({i: read(home.X / f"{i}.json") for i in home.IDS})
    pool = [sum(n.values()) - sum(n[i] for i in n if U[i] == u) for u in set(U.values())]
    disc = [75 * read(home.X / f"{i}.json")["inside"] / k for i, k in n.items()]
    put("stats", dict(disc_cells=float(np.median(disc)), units=label_units(), rows=s["rows"], spread_cells=sum(n.values()), training_cells=float(np.mean(list(n.values()))) / 2, public_cells=[min(pool), max(pool)]))
    r = read(LOCAL / "paper/robust2.json")
    put("robust", {k: {a: b for a, b in v.items() if a != "rows"} for k, v in r.items()})
    n = read(LOCAL / "paper/nearm.json")
    put("near_merged", dict(metrics=n["metrics"], table=n["table"]))
    g = read(LOCAL / "paper/gapm.json")
    put("gap_merged", dict(metrics=g["metrics"], table=g["table"]))
    put("strata", read(LOCAL / "paper/strata.json"))
    g = read(LOCAL / "new/gate.json")
    put("new_sections", dict(rules=g["rules"], sections=g["lines"]))
    if (LOCAL / "paper/nearn.json").exists():
        n = read(LOCAL / "paper/nearn.json")
        put("near_new", dict(metrics=n["metrics"], table=n["table"]))
    if (LOCAL / "new/H19.secondary.json").exists():
        put("H19.secondary", read(LOCAL / "new/H19.secondary.json"))
    put("final", read(LOCAL / "paper/final.json")), put("encoders", read(LOCAL / "paper/enc.json"))
    q = read(LOCAL / "paper/regions.json")
    put("regions", {k: dict(radius_um=v["4x75 radius um"], chosen_um=v["4x75 distance um"][0], all_um=v["4x75 distance um"][1], halves=v["halves"]) for k, v in q.items()})
    z = np.load(LOCAL / "paper/slide.npz")                                                   # H&E of one section at 3 um per pixel, Zenodo 17508360, CC BY 4.0
    cut = (max(z["train0"][:, 1].max(), z["test1"][:, 1].max()) + min(z["test0"][:, 1].min(), z["train1"][:, 1].min())) / 2
    np.savez_compressed(P / "slide.npz", cut=cut, **{k: z[k] for k in ("img", "lo", "px", "centres0", "radius0")})
    for name in ("shift_hest", "region_hest"):
        if (LOCAL / f"paper/{name}.json").exists():
            put(name, read(LOCAL / f"paper/{name}.json"))
    for name, source in (("method_encoders", "method_enc"), ("pooling", "pooling"), ("sibling_hest", "sibling_hest"), ("followup", "followup"), ("grid", "grid"), ("scales", "scales"), ("h18_curve", "h18_curve")):
        if (LOCAL / f"paper/{source}.json").exists():
            put(name, read(LOCAL / f"paper/{source}.json"))
    print("collected")


# ---------- numbers ----------
class Macros:
    """LaTeX commands. Names hold letters only."""

    def __init__(self):
        self.d = {}

    def __call__(self, name, value, spec="{:.2f}"):
        if not name.isalpha() or name in self.d:
            raise ValueError(name)
        self.d[name] = (spec.format(value) if not isinstance(value, str) else value).replace("-", "$-$")

    def save(self):
        (TEX / "numbers.tex").write_text("% written by make.py; do not edit\n" + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in self.d.items()), encoding="utf-8", newline="\n")


def merged(rows, cut=.10, kind="corrected", unit="merged"):
    return next(r for r in rows if (r["unit"], r["cut"], r["kind"]) == (unit, cut, kind))


WORDS = "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen".split()
CARDS = [f"H{k}" for k in range(11, 25) if (HERE.parent / f"cards/H{k}.json").exists()]


def comma_(x, digits):
    return f"{int(round(x, digits)):,}".replace(",", "{,}")


def claim(ok, what):
    if not ok:
        raise ValueError("the text says this and the data do not: " + what)


def numbers():
    m, pct = Macros(), "{:.0f}"
    # cards, sections, statements without a number of their own in the text
    stage = {i: read(HERE.parent / f"cards/{i}.json")["stage"] for i in CARDS}
    m("nCards", WORDS[len(CARDS)]), m("nFailed", WORDS[sum(v == "killed" for v in stage.values())].capitalize()), m("nPending", str(sum(v not in ("killed", "survived") for v in stage.values())))
    new = read(RES / "paper/new_sections.json")["sections"]
    kept = [x for x in new if x["keep"]]
    m("nNew", str(len(kept))), m("nNewTried", str(len(new))), m("nNewStudies", str(len({x["study"] for x in new}))), m("nCellsNew", f"{sum(x['spread'] for x in kept):,}".replace(",", "{,}")), m("nCellsNewAll", f"{sum(x['cells'] for x in kept) / 1e6:.1f}")
    U = read(RES / "paper/stats.json")["units"]
    m("discCells", comma_(75 * np.median([x["cells"] / x["spread"] for x in kept]), -1)), m("discCellsH", comma_(read(RES / "paper/stats.json")["disc_cells"], -2)), m("kidneyOut", 100 * next(x for x in new if x["id"] == "NH02")["within_3um"], pct)
    m("nVendorTitles", str(sum(u["titles"] for u in U.values() if u["tenx"])))
    claim(sum(u["sections"] for u in U.values() if u["tenx"]) == 53 and sum(not u["tenx"] for u in U.values()) == 2 and sum(u["titles"] for u in U.values()) == 31, "53 vendor sections, two other studies, 31 titles")
    s, h11, h12, h15, h17, h19, h20, st = (read(RES / f"{n}.json") for n in ("paper/stats", "H11", "H12", "H15", "H17", "H19", "H20", "paper/strata"))
    rob, near, gapm = (read(RES / f"paper/{n}.json") for n in ("robust", "near_merged", "gap_merged"))
    ci = lambda name, d, spec="{:.2f}", k=1: (m(name, k * d["value"], spec), m(name + "Lo", k * d["low"], spec), m(name + "Hi", k * d["high"], spec))
    comma = lambda x: f"{x:,}".replace(",", "{,}")
    q = read(RES / "paper/stats.json")
    m("nTrainCells", comma(int(round(q["training_cells"], -2)))), m("nPublicLo", comma(int(round(q["public_cells"][0], -4)))), m("nPublicHi", comma(int(round(q["public_cells"][1], -4))))
    # HEST, merged units, one protocol for everything
    fin = read(RES / "paper/final.json")
    b, bn = fin["hest"]["main"], fin["new"]["main"]
    claim(set(b["by_unit"]["within"]) == set(U) and abs(bn["ratio"] - h19["metrics"]["within_over_public"]) < 1e-9 and abs(bn["closes_300"] - h19["metrics"]["local_300_closes"]) < 1e-9, "the one-protocol run repeats the confirmation")
    m("nUnits", b["units"], pct), m("nHest", sum(u["sections"] for u in U.values()), pct), m("nCellsHest", f"{read(RES / 'paper/stats.json')['spread_cells']:,}".replace(",", "{,}"))
    pair = lambda name, d, w, k=1, spec="{:.2f}": (m(name, k * d[w], spec), m(name + "Lo", k * d["ci"][w.split("_")[0]][0], spec), m(name + "Hi", k * d["ci"][w.split("_")[0]][1], spec))
    pair("hRatio", b, "ratio"), pair("hCloses", b, "closes_300", 100, pct)
    m("hSame", b["r"]["within"]), m("hPublic", b["r"]["all_public"]), m("hPlus", b["r"]["adapted_300"]), m("hAlone", b["r"]["alone_300"])
    claim(b["wins_same"] == b["wins_300"] == b["units"], "in-section and 300 cells win in all units"), claim(b["r"]["alone_300"] < b["r"]["all_public"], "300 cells alone are below the public model on HEST")
    for n, w in ((30, "Thirty"), (100, "Hundred"), (1000, "Thousand")):
        m("a" + w, 100 * b["closes"][f"adapted_{n}"], pct), m("c" + w, 100 * bn["closes"][f"adapted_{n}"], pct)
    m("tRatio", fin["hest"]["titles"]["ratio"]), m("tCloses", 100 * fin["hest"]["titles"]["closes_300"], pct)
    f = fin["hest"]["raw"]
    m("rawSame", f["r"]["within"]), m("rawPublic", f["r"]["all_public"]), m("rawPlus", f["r"]["adapted_300"]), m("rawRatio", f["ratio"]), m("rawCloses", 100 * f["closes_300"], pct)
    cuts = [b] + [v for k, v in fin["hest"].items() if k.startswith("cut ")]
    m("cutRatioLo", min(r["ratio"] for r in cuts)), m("cutRatioHi", max(r["ratio"] for r in cuts)), m("cutClosesLo", 100 * min(r["closes_300"] for r in cuts), pct), m("cutClosesHi", 100 * max(r["closes_300"] for r in cuts), pct)
    m("outHRatio", fin["hest"]["outer"]["ratio"]), m("outNRatio", fin["new"]["outer"]["ratio"]), m("outNWins", fin["new"]["outer"]["wins_same"], pct), m("relH", fin["hest"]["reliability"][0]), m("relN", fin["new"]["reliability"][0])
    for k, v in rob.items():
        m("rob" + k.capitalize() + "Ratio", v["ratio"]["value"]), m("rob" + k.capitalize() + "Closes", 100 * v["closes_300"]["value"], pct)
    m("robRatioLo", min(v["ratio"]["value"] for v in rob.values())), m("robRatioHi", max(v["ratio"]["value"] for v in rob.values()))
    m("robClosesLo", 100 * min(v["closes_300"]["value"] for v in rob.values()), pct), m("robClosesHi", 100 * max(v["closes_300"]["value"] for v in rob.values()), pct)
    claim(abs(rob["base"]["ratio"]["value"] - b["ratio"]) < 2e-3 and abs(rob["base"]["closes_300"]["value"] - b["closes_300"]) < 5e-3, "the sensitivity runs use the main protocol")
    # other encoders
    enc = read(RES / "paper/encoders.json")
    claim(abs(enc["uni2h"]["hest"]["ratio"] - b["ratio"]) < 1e-6 and all(e[k]["wins_same"] == e[k]["wins_300"] == 1 for e in enc.values() for k in ("hest", "new")), "every encoder shows the gap in every unit")
    for e, n in (("virchow2", "Vir"), ("hopt1", "Hop")):
        for k, w in (("hest", "H"), ("new", "N")):
            m(f"e{n}{w}Ratio", enc[e][k]["ratio"]), m(f"e{n}{w}Closes", 100 * enc[e][k]["closes_300"], pct)
    # ladder, titles
    for k, n in (("patient", "Patient"), ("study", "Study"), ("organ", "Organ"), ("other_organ", "Other"), ("all_public", "All")):
        v = h11["table"][k]
        m("lad" + n, 100 / v["ratio"], pct), m("lad" + n + "N", v["studies"], pct)
        m("lad" + n + "Lo", 100 / v["ratio_ci"][1], pct), m("lad" + n + "Hi", 100 / v["ratio_ci"][0], pct)
    m("ladSham", h11["metrics"]["permuted_r"])
    # corrections without RNA, merged units
    names = dict(diag="Diag", coral="Coral", near="Near", near_coral="NearCoral", reweight="Reweight", adapted_30="Thirty", adapted_100="Hundred", adapted_300="Three")
    for k, n in names.items():
        m("fix" + n, 100 * gapm["metrics"]["closes"][k], pct)
    m("fixTitleBest", 100 * h12["metrics"]["image_only_closes"], pct)
    # confirmation
    c = h19["metrics"]
    m("cStudies", c["studies"], pct), m("cRatio", c["within_over_public"]), m("cLead", 100 * (c["within_over_public"] - 1), pct), m("cCloses", 100 * c["local_300_closes"], pct)
    m("cDiag", 100 * c["diag_closes"], pct), m("cCoral", 100 * c["coral_closes"], pct), m("cP", c["local_300_beats_public_p"], "{:.3f}")
    m("cSame", c["r"]["within"]), m("cPublic", c["r"]["all_public"]), m("cPlus", c["r"]["adapted_300"])
    by = h19["by_study"]
    claim(len(by) == 8 and all(v["within"] > v["all_public"] and v["adapted_300"] > v["all_public"] for v in by.values()), "every new study")
    gap, rare = {u: v["within"] - v["all_public"] for u, v in by.items()}, ("brain", "kidney", "head and neck")
    rest = [v for u, v in by.items() if not any(q in u for q in rare)]
    claim(len(rest) == 5, "three rare tissues")
    m("cRareShare", 100 * sum(g for u, g in gap.items() if any(q in u for q in rare)) / sum(gap.values()), pct), m("cRestRatio", sum(v["within"] for v in rest) / sum(v["all_public"] for v in rest))
    for name, (lo, hi) in zip(("cRatio", "cCloses"), boot(by)):
        k, spec = (1, "{:.2f}") if name == "cRatio" else (100, pct)
        m(name + "Lo", k * lo, spec), m(name + "Hi", k * hi, spec)
    loo = c["leave_one_study_out"]
    m("cRatioMin", loo["within_over_public"][0]), m("cRatioMax", loo["within_over_public"][1]), m("cClosesMin", 100 * loo["local_300_closes"][0], pct), m("cClosesMax", 100 * loo["local_300_closes"][1], pct)
    q = read(RES / "paper/H19.secondary.json")
    m("secPool", q["pool with the other new studies"]["within_over_public"]), m("secMin", min(v["within_over_public"] for v in q.values() if isinstance(v, dict) and "gap" in v))
    m("secGenes", q["rank correlation of the gap with genes"][0]), m("secPixel", q["rank correlation of the gap with mpp"][0]), m("secOffset", q["rank correlation of the gap with offset"][0]), m("secContrast", q["rank correlation of the gap with contrast"][0])
    for n, w in ((30, "Thirty"), (1000, "Thousand"), (3000, "ThreeThousand")):
        v = q["cells"]
        m("sec" + w, 100 * (v[f"adapted_{n}"] - v["all_public"]) / (v["within"] - v["all_public"]), pct)
    # coverage
    word = {"1-2": "A", "3-5": "B", "6-10": "C", "11-15": "D", "16+": "E"}
    for kind, q in (("hest", "covH"), ("new", "covN")):
        for k, w in word.items():
            v = fin[kind][f"titles {k}"]
            m(q + w + "Ratio", v["ratio"]), m(q + w + "Closes", 100 * v["closes_300"], pct), m(q + w + "Units", v["units"], pct), m(q + w + "Genes", v["genes"], pct), m(q + w + "Wins", v["wins_300"], pct), m(q + w + "Same", v["wins_same"], pct)
        m(q + "Low", fin[kind]["wide panels, 1-10"]["ratio"]), m(q + "High", fin[kind]["wide panels, 11+"]["ratio"]), m(q + "Best", fin[kind]["wide panels, 16+"]["ratio"]), m(q + "Small", fin[kind]["small panels, 16+"]["ratio"]), m(q + "WideUnits", fin[kind]["wide panels, 11+"]["units"], pct)
        x, y = fin[kind]["wide pool, genes of wide panels only"], fin[kind]["wide pool, genes with 16+ titles"]
        w = "wid" + q[-1]
        m(w + "Rare", x["ratio"]), m(w + "Common", y["ratio"]), m(w + "Added", 100 * y["closes"]["all_public"], pct), m(w + "Titles", fin[kind]["wide pool, titles per gene"][0], pct)
    loss = [100 * (1 - 1 / fin[k][f"titles {b}"]["ratio"]) for k in ("hest", "new") for b in ("1-2", "3-5")]
    m("lossLo", min(loss), pct), m("lossHi", max(loss), pct)
    m("covNEP", fin["new"]["titles 16+"]["p_same"], "{:.2f}")
    # more studies
    m("doubleGain", h15["metrics"]["last_doubling_gain"], "{:.3f}"), m("localGain", h15["metrics"]["local_300_gain"], "{:.3f}"), m("inDoublings", h15["metrics"]["local_300_in_doublings"])
    o, p = h20["more"]["observed"], h20["more"]["predicted"]
    for k, n in ((1, "One"), (4, "Four"), (16, "Sixteen"), ("all", "Full")):
        m("kObs" + n, 100 * o[f"K{k}|n0"] / o["within"], pct), m("kPre" + n, 100 * p[f"K{k}|n0"] / p["within"], pct)
    m("kObsPlus", 100 * o["Kall|n300"] / o["within"], pct), m("kPrePlus", 100 * p["Kall|n300"] / p["within"], pct), m("kObsAlone", 100 * o["K0|n300"] / o["within"], pct), m("kPreAlone", 100 * p["K0|n300"] / p["within"], pct)
    x = h20["metrics"]
    m("thInside", x["inside_error"], "{:.3f}"), m("thRival", x["over_best_rival"]), m("thShare", x["share_error"]), m("thCloses", x["closes_error"]), m("thSimError", "0.09")
    m("thClosesPre", 100 * h20["more"]["closes_300"]["predicted"], pct), m("thClosesObs", 100 * h20["more"]["closes_300"]["observed"], pct)
    m("thLevelPre", h20["more"]["level"]["predicted"]), m("thLevelObs", h20["more"]["level"]["observed"]), m("thFailInside", h17["metrics"]["mae_inside"])
    # nearness and placement
    n = near["metrics"]
    m("nearShort", n["gap_under_500um"], "{:.3f}"), m("nearFar", n["gap_over_1mm"], "{:.3f}"), m("nearKept", 100 * n["gap_over_1mm_vs_under_500um"], pct), m("nearUnits", n["studies"], pct), m("patchUnits", n["patch_studies"], pct)
    claim(fin["hest"]["place"]["units"] == n["patch_studies"], "units with a block")
    for kind, w in (("hest", "H"), ("new", "N")):
        for k, x in (("adapted_300", "Spread"), ("band_300", "Band"), ("spots_300", "Spots"), ("patch_300", "Region"), ("patch_1000", "RegionOne"), ("patch_2000", "RegionTwo")):
            m("place" + w + x, 100 * fin[kind]["place"]["closes"][k], pct)
        m("spot" + w, f"{fin[kind]['spot radius um']['spots_300'] / 1000:.2f}\\,mm")
    n = read(RES / "paper/near_new.json")["metrics"]
    m("newNearKept", 100 * n["gap_over_1mm_vs_under_500um"], pct), m("newNearUnits", n["studies"], pct)
    q = read(RES / "paper/regions.json")
    for kind, w in (("hest", "H"), ("new", "N")):
        m("rad" + w, f"{q[kind]['radius_um'] / 1000:.2f}\\,mm"), m("disC" + w, f"{q[kind]['chosen_um'] / 1000:.1f}"), m("disA" + w, f"{q[kind]['all_um'] / 1000:.1f}")
    # stronger public models
    if (RES / "H18.json").exists():
        h = read(RES / "H18.json")["metrics"]
        a, best = h["arms"], h["arms"][h["best"]]
        m("sBest", NAMES[h["best"]][0].lower() if h["best"] != "lora" else "fine-tuned encoder"), m("sBestGapLeft", 100 * h["best_gap_left"], pct), m("sBestCloses", 100 * h["best_300_closes"], pct), m("sBestP", h["best_300_holm"], "{:.4f}")
        for k, v in a.items():
            n = "s" + k.capitalize()
            m(n, v["public"]), m(n + "Own", v["own"]), m(n + "Plus", v["with_300"]), m(n + "Ratio", v["ratio"]), m(n + "Left", 100 * v["gap_left"], pct), m(n + "Closes", 100 * v["closes_300"], pct), m(n + "Fixed", 100 * v["closes_frozen_gap"], pct), m(n + "P", v["p_over_ridge"], "{:.3f}")
        m("sMinCloses", 100 * min(v["closes_300"] for v in a.values()), pct), m("sMaxCloses", 100 * max(v["closes_300"] for v in a.values()), pct)
        claim(h["best"] == "lora" and all(v["wins_300"] == 1 for v in a.values()), "fine-tuning is best and 300 cells help every public model in every unit")
    # learned prior and choice of regions: HEST (development) and the frozen tests on the new studies
    for k, path in (("H", RES / "paper/shift_hest.json"), ("N", RES / "H21.json")):
        if path.exists():
            v = read(path)["metrics"]
            for a in ("ridge", "features", "genes", "both"):
                for n, w in ((100, "Hundred"), (300, "Three"), (1000, "Thousand")):
                    m(f"p{k}{a.capitalize()}{w}", 100 * v["closes"][f"{a}_{n}"], pct)
            m(f"p{k}Gain", v["gain_points"], pct), m(f"p{k}P", v["gain_p"], "{:.3f}"), m(f"p{k}Wins", v["wins"], pct), m(f"p{k}Studies", v["studies"], pct), m(f"p{k}R", v["r"]["both_300"]), m(f"p{k}RidgeR", v["r"]["ridge_300"])
            for n, w in ((100, "Hundred"), (1000, "Thousand")):
                m(f"p{k}Wins{w}", v["wins_at"][str(n)], pct), m(f"p{k}P{w}", v["p"][str(n)], "{:.3f}")
    b = read(RES / "H21.json")["metrics"]["by_study"]
    win = lambda x, y: sum(b[x][u] > b[y][u] for u in b[x])
    m("abFeaturesWins", win("both_300", "genes_300"), pct), m("abFeaturesAlone", win("features_300", "ridge_300"), pct), m("abGenesAlone", win("genes_300", "ridge_300"), pct), m("abGenesWins", win("both_300", "features_300"), pct)
    m("cWord", WORDS[c["studies"]])
    for k, path in (("H", RES / "paper/region_hest.json"), ("N", RES / "H22.json")):
        if path.exists():
            v = read(path)["metrics"]
            for a, w in RULES.items():
                if f"4x75|{a}|both" in v["closes"]:
                    m(f"g{k}{w}", 100 * v["closes"][f"4x75|{a}|both"], pct), m(f"g{k}{w}Ridge", 100 * v["closes"][f"4x75|{a}|ridge"], pct)
                if f"1x300|{a}|both" in v["closes"]:
                    m(f"o{k}{w}", 100 * v["closes"][f"1x300|{a}|both"], pct)
                if a in v["over"]:
                    m(f"d{k}{w}", v["over"][a], pct), m(f"w{k}{w}", v["wins"][a], pct)
            m(f"g{k}Spread", 100 * v["closes"]["spread|both"], pct), m(f"g{k}P", v["over_random_p"], "{:.3f}"), m(f"g{k}MatchedP", v["over_matched_p"], "{:.3f}"), m(f"g{k}Rule", v["over_best_rule_points"], pct), m(f"g{k}Steps", v["both_steps_points"], pct)
    # the method with other encoders, and weighted pooling, both after the frozen tests
    q = read(RES / "paper/method_encoders.json")
    for e, n in (("virchow2", "Vir"), ("hopt1", "Hop")):
        for kind, w in (("hest", "H"), ("new", "N")):
            v = q[e][kind]
            for a in ("ridge", "both"):
                m(f"x{n}{w}{a.capitalize()}", 100 * v["closes"][f"{a}_300"], pct)
            m(f"x{n}{w}Wins", v["wins"], pct), m(f"x{n}{w}P", v["p"], "{:.3f}"), m(f"x{n}{w}RegionWins", v["region_wins"], pct)
            for a, b in (("Chosen", "chosen|both"), ("Random", "random|both"), ("RandomRidge", "random|ridge")):
                m(f"x{n}{w}{a}", 100 * v["regions"][f"4x75|{b}"], pct)
    q = read(RES / "paper/pooling.json")
    for kind, w in (("hest", "H"), ("new", "N")):
        for n, c in ((100, "Hundred"), (300, "Three"), (1000, "Thousand")):
            m(f"y{w}{c}", 100 * q[kind]["closes"][f"pool_{n}"], pct)
        m(f"y{w}Wins", q[kind]["wins_prior"], pct), m(f"y{w}P", q[kind]["p_prior"], "{:.3f}"), m(f"y{w}Weight", q[kind]["weights"]["pool_300"], pct)
    # after the reviews: size of the gene covariance, more rules for regions, pairs of sections on one glass slide
    q = read(RES / "paper/followup.json")
    for kind, w in (("hest", "H"), ("new", "N")):
        for a, x in (("sigma frozen", "Frozen"), ("sigma capped", "Capped"), ("sigma share", "Share"), ("sigma sqrt", "Root"), ("sigma reliable", "Reliable"), ("rules mix_target", "MixTarget"), ("rules chosen_apart", "Apart"), ("rules random_apart", "RandomApart")):
            m("f" + w + x, 100 * q[kind]["closes"][a], pct)
        t = q[kind]["by_study"]
        for a, b, x in (("sigma capped", "ridge_300", "CappedRidge"), ("sigma capped", "sigma frozen", "CappedFrozen"), ("rules chosen_apart", "rules random_apart", "Apart")):
            m("fw" + w + x, sum(t[a][u] > t[b][u] for u in t[a]), pct)
    claim(max(v for k, v in q["hest"]["closes"].items() if k.startswith("sigma")) == q["hest"]["closes"]["sigma capped"], "the limited gene covariance is the best variant on HEST")
    claim(all(abs(q[k]["closes"]["sigma frozen"] - read(p)["metrics"]["closes"]["both_300"]) < 1e-9 for k, p in (("hest", RES / "paper/shift_hest.json"), ("new", RES / "H21.json"))), "the follow-up repeats the frozen correction")
    f = q["pairs"]
    m("pairSame", 100 * f["GSE312932 systemic sclerosis skin|same slide"]["closes"], pct), m("pairOther", 100 * f["GSE312932 systemic sclerosis skin|other slide"]["closes"], pct)
    m("pairSameR", f["GSE312932 systemic sclerosis skin|same slide"]["both"]), m("pairOtherR", f["GSE312932 systemic sclerosis skin|other slide"]["both"])
    # labels of other slides of the study
    for k, path in (("H", RES / "paper/sibling_hest.json"), ("N", RES / "H23.json")):
        v = read(path)["metrics"]
        m(f"z{k}Units", v["studies"], pct)
        for a, w in (("one_300", "OneThree"), ("one_all", "One"), ("many_300", "ManyThree"), ("many_all", "Many"), ("own_300", "Own"), ("own_300+many", "Plus")):
            m(f"z{k}{w}", 100 * v["closes"][f"both|{a}"], pct), m(f"z{k}{w}Ridge", 100 * v["closes"][f"ridge|{a}"], pct), m(f"z{k}{w}Wins", v["wins"][f"both|{a}"], pct)
        m(f"z{k}P", v["p"]["both|one_all"], "{:.3f}"), m(f"z{k}OwnBeats", sum(v["by_study"]["both|own_300"][u] > v["by_study"]["both|one_all"][u] for u in v["by_study"]["public"]), pct)
    b = v["by_study"]
    d = {u: b["both|one_all"][u] - b["public"][u] for u in b["public"]}
    one = {u: 100 * d[u] / (b["within"][u] - b["public"][u]) for u in d}
    find = lambda w: next(v for u, v in one.items() if w in u)
    for w, x in (("brain", "Brain"), ("head", "Head"), ("lung", "Lung"), ("breast atlas", "Breast"), ("diabetic", "Diabetes"), ("kidney", "Kidney"), ("marrow", "Marrow"), ("sclerosis", "Sclerosis")):
        m("zOne" + x, find(w), pct)
    claim(max(find(w) for w in ("brain", "head", "lung")) < 5 and 25 < min(find("diabetic"), find("breast atlas")) < 45 and min(find(w) for w in ("kidney", "marrow", "sclerosis")) > 100, "shares by study")
    for out, x in ((("kidney",), "Kidney"), (("kidney", "diabetic", "lung"), "Image"), (("kidney", "diabetic", "lung", "sclerosis"), "Glass")):
        us = [u for u in d if not any(w in u for w in out)]
        m("zNo" + x, 100 * sum(d[u] for u in us) / sum(b["within"][u] - b["public"][u] for u in us), pct), m("zNo" + x + "P", signs([d[u] for u in us]), "{:.3f}")
    claim(.45 < next(v for u, v in d.items() if "kidney" in u) / sum(d.values()) < .55, "kidney gives half of the gain")
    # the fine-tuned encoder and the small network on the new studies
    v = read(RES / "H24.json")["metrics"]
    b, r = v["by_study"], v["r"]
    claim(abs(r["frozen|public"] - h19["metrics"]["r"]["all_public"]) < 1e-6 and abs(r["frozen|within"] - h19["metrics"]["r"]["within"]) < 1e-6, "H24 repeats the frozen models")
    for a, x in (("lora|public", "Public"), ("lora|within", "Own"), ("lora|ridge_300", "RidgeR"), ("lora|both_300", "PriorR"), ("mlp|public", "MlpPublic")):
        m("ft" + x, r[a])
    m("ftRatio", v["ratio"]), m("ftLeft", 100 * v["gap_left"], pct), m("ftP", v["ridge_p"], "{:.3f}"), m("ftRegionP", v["method_p"], "{:.3f}"), m("ftPoints", v["method_points"], pct), m("ftRegionWins", v["method_wins"], pct), m("ftGapWins", v["wins_gap"], pct)
    m("ftFixed", 100 * (r["lora|public"] - r["frozen|public"]) / (r["frozen|within"] - r["frozen|public"]), pct), m("ftBetterWins", v["better_public"]["wins"], pct), m("ftBetterP", v["better_public"]["p"], "{:.3f}")
    m("ftMlpLeft", 100 * v["mlp"]["gap_left"], pct), m("ftMlpWins", v["mlp"]["wins"], pct), m("ftMlpRidge", 100 * v["mlp"]["closes"]["ridge_300"], pct), m("ftMlpPrior", 100 * v["mlp"]["closes"]["both_300"], pct)
    m("ftPriorPoints", v["prior"]["points"], pct), m("ftPriorWins", v["prior"]["wins"], pct), m("ftPriorP", v["prior"]["p"], "{:.3f}")
    for a, x in (("ridge_300", "Ridge"), ("both_300", "Prior"), *((f"4x75|{k}|{c}", w + y) for k, w in RULES.items() for c, y in (("both", ""), ("ridge", "Ridge")))):
        if f"lora|{a}" in v["closes"]:
            m("ft" + x, 100 * v["closes"][f"lora|{a}"], pct)
    claim([u for u in b["lora|within"] if b["lora|within"][u] < b["lora|public"][u]] == ["GSE312932 systemic sclerosis skin"], "the fine-tuned public model is ahead in systemic sclerosis only")
    m("ftRidgeWins", sum(b["lora|ridge_300"][u] > b["lora|public"][u] for u in b["lora|public"]), pct)
    # Holm's procedure over the claims about the new studies
    ps = dict(H19=h19["metrics"]["local_300_beats_public_p"], H21=read(RES / "H21.json")["metrics"]["gain_p"], H22=max(read(RES / "H22.json")["metrics"][k] for k in ("over_random_p", "over_matched_p")), H23=read(RES / "H23.json")["metrics"]["one_slide_p"], H24=max(v["ridge_p"], v["method_p"]))
    adj, top = {}, 0
    for n, k in enumerate(sorted(ps, key=ps.get)):
        top = adj[k] = max(top, min(1, ps[k] * (len(ps) - n)))
    claim(abs(adj["H19"] - adj["H22"]) < 1e-9 and max(adj.values()) - min(adj[k] for k in ("H21", "H23", "H24")) < 1e-9, "two groups of adjusted p values")
    m("holmLow", adj["H19"], "{:.3f}"), m("holmHigh", adj["H21"], "{:.3f}")
    # regions chosen from the image alone, on a regular grid of tiles
    v, old = read(RES / "paper/grid.json"), read(RES / "H22.json")["metrics"]
    claim(all(abs(v["closes"][f"4x75|{a}"] - old["closes"][f"4x75|{a}|both"]) < 1e-9 for a in ("chosen", "random")), "the tile analysis compares with the regions of H22")
    for a in ("chosen", "identity", "random"):
        m("i" + RULES[a], 100 * v["closes"][f"tiles {a}|both"], pct), m("i" + RULES[a] + "Ridge", 100 * v["closes"][f"tiles {a}|ridge"], pct)
    m("iWins", v["wins"], pct), m("iP", v["p"], "{:.3f}")
    # the scale of the correction, chosen on the labeled cells of the section
    v, at = read(RES / "paper/scales.json"), lambda a: v["grid"].index(a)
    claim(abs(v["new"]["spread|both"]["curve"][at(1.4e-5)] - read(RES / "H21.json")["metrics"]["closes"]["both_300"]) < 1e-9 and abs(v["tuned"]["spread|ridge"]["curve"][at(2e-5)] - read(RES / "H24.json")["metrics"]["closes"]["lora|ridge_300"]) < 1e-9, "the list of scales contains the frozen ones")
    for k, w in (("hest", "H"), ("new", "N"), ("tuned", "T")):
        b = {a: v[k][a] for a in v[k]}
        for where, x in (("spread", "Spread"), ("chosen", "Chosen"), ("random", "Random")):
            for c, y in (("both", ""), ("ridge", "Ridge")):
                m(f"v{w}{x}{y}", 100 * b[f"{where}|{c}"]["cv"], pct), m(f"v{w}{x}{y}Wins", b[f"{where}|{c}"]["cv_wins"], pct), m(f"v{w}{x}{y}Best", 100 * max(b[f"{where}|{c}"]["curve"]), pct)
        for x, a, c in (("Prior", "spread|both", "spread|ridge"), ("Regions", "chosen|both", "random|both"), ("RegionsRidge", "chosen|ridge", "random|ridge")):
            d = [b[a]["by_study"][u] - b[c]["by_study"][u] for u in b[a]["by_study"]]
            m(f"v{w}{x}Over", sum(q > 0 for q in d), pct), len(d) < 13 and m(f"v{w}{x}P", signs(d), "{:.3f}")

    q = read(RES / "paper/h18_curve.json")
    claim(q["lora+300"][5] > q["lora+300"][3] and q["ridge+300"][5] < q["ridge+300"][3] and max(q["lora+300"]) == q["lora+300"][4] and max(q["ridge+300"]) == q["ridge+300"][4], "the folds of H18 point to a weaker correction for the fine-tuned encoder")
    m("gpuHours", "45")                                              # estimated from the logs of the machines
    return m


NAMES = dict(ridge=("Ridge, frozen features", "Ridge on frozen features"), balanced=("\\quad equal weight per dataset", "Every dataset weighted equally"), organ=("\\quad with organ-specific term", "Organ-specific residual on top"),
             macenko=("\\quad Macenko stain norm.", "Macenko-normalized crops"), reinhard=("\\quad Reinhard stain norm.", "Reinhard-normalized crops"), mlp=("Small network on top", "Small network on frozen features"),
             lora=("Fine-tuned encoder", "Encoder fine-tuned on public RNA"))


RULES = dict(random="Random", kmeans="Kmeans", matched="Matched", nearest="Nearest", mix="Mix", s2omics="Stwo", identity="Identity", chosen="Chosen")


def boot(by, n=10_000, seed=0):
    """95% intervals over studies: same section over public, and the share that 300 cells close."""
    w, p, a = (np.array([v[k] for v in by.values()]) for k in ("within", "all_public", "adapted_300"))
    i = np.random.default_rng(seed).integers(len(w), size=(n, len(w)))
    w, p, a = (x[i].mean(1) for x in (w, p, a))
    return [np.percentile(x, [2.5, 97.5]) for x in (w / p, (a - p) / (w - p))]


def signs(d):
    """One-sided exact sign-flip p."""
    d = np.array(d)
    s = np.array(np.meshgrid(*[[1, -1]] * len(d))).reshape(len(d), -1).T
    return float((s @ d >= d.sum() - 1e-12).mean())


def signflip(t, a, b="all_public"):
    """One-sided exact p of a over b; plain loop version of the one in confirm.py."""
    d = np.array([t[a][u] - t[b][u] for u in t[a]])
    signs = np.array(np.meshgrid(*[[1, -1]] * len(d))).reshape(len(d), -1).T
    return float((signs @ d >= d.sum() - 1e-12).mean())


# ---------- tables ----------
SOURCE = {"GSE351850 breast atlas": ("Breast cancer", "GSE351850, S-BIAD3080"), "GSE311609 lung and breast": ("Lung cancer", "GSE311609"), "GSE349917 brain tumours": ("Gliomas and brain metastases", "GSE349917"),
          "GSE312932 systemic sclerosis skin": ("Skin, systemic sclerosis", "GSE312932"), "GSE335962 bone marrow": ("Bone marrow", "GSE335962"), "GSE300147 head and neck": ("Head and neck cancer", "GSE300147"),
          "Zenodo 15789780 kidney": ("Kidney biopsies", "Zenodo 15789780"), "Zenodo 17508360 diabetic skin": ("Skin, diabetes", "Zenodo 17508360"), "S-BIAD1600 meninges": ("Developing meninges", "S-BIAD1600"),
          "GSE319940 breast fresh frozen": ("Breast, fresh frozen", "GSE319940"), "S-BIAD2339 liver cancer recurrence": ("Liver cancer", "S-BIAD2339")}


def tables():
    span = lambda v, f="{:.2f}": f.format(min(v)) if f.format(min(v)) == f.format(max(v)) else f"{f.format(min(v))}--{f.format(max(v))}"
    new, h19 = read(RES / "paper/new_sections.json")["sections"], read(RES / "H19.json")["by_study"]
    out, by = [], {}
    for x in new:
        by.setdefault(x["study"], []).append(x)
    for u, v in sorted(by.items(), key=lambda t: (t[0] not in h19, t[0])):
        k = [x for x in v if x["keep"]]
        name, acc = SOURCE[u]
        if k:
            r = h19[u]
            row = [name, acc, f"{len(k)}/{len(v)}", span([x["genes"] for x in k], "{:,}").replace(",", "{,}"), span([x["mpp"] for x in k]), span([100 * x["within_3um"] for x in k], "{:.0f}"), *(f"{r[a]:.2f}" for a in ("all_public", "adapted_300", "within"))]
        else:
            why = {"no published cell segmentation": "no cell segmentation in the deposit", "pixel over 0.55 um": "image pixels above 0.55\\,$\\mu$m"}[v[0]["reasons"][0]]
            row = [name, acc, f"0/{len(v)}", rf"\multicolumn{{6}}{{l}}{{excluded: {why}}}"]
        out.append(" & ".join(row) + r" \\")
    (TEX / "tab_new.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    # cards
    h = {i: read(RES / f"{i}.json")["metrics"] for i in CARDS if (RES / f"{i}.json").exists()}
    say = {"H11": ("In-section model leads", "31 titles", (("within_over_organ", "in-section / same organ", ">=", 1.25, 1, ".2f"), ("within_over_all_public", "in-section / all public", ">=", 1.10, 1, ".2f"),
                   ("studies_up_frac_organ", "titles, same organ", ">=", .8, 100, ".0f"), ("studies_up_frac_public", "titles, all public", ">=", .7, 100, ".0f"), ("permuted_r", "score with shuffled RNA", "<=", .03, 1, ".3f"))),
           "H12": ("RNA helps, images do not", "31 titles", (("gap", "gap", ">=", .02, 1, ".3f"), ("image_only_closes", "best of five image corrections closes", "<=", .25, 100, ".0f"), ("local_300_closes", "300 cells close", ">=", .5, 100, ".0f"), ("local_beats_image_frac", "titles in which cells beat images", ">=", .7, 100, ".0f"))),
           "H13": ("Accuracy lies between cell types", "31 titles", (("inside_over_all_within", "score inside cell types / total", "<=", .5, 100, ".0f"), ("state_minus_type_retained", "kept inside types minus kept overall", "<=", -.05, 1, ".3f"))),
           "H14": ("One region is not enough", "30 titles", (("gap", "gap", ">=", .02, 1, ".3f"), ("patch_closes", "region of 2{,}000 cells closes", "<", .5, 100, ".0f"), ("spread_minus_patch", "2{,}000 spread cells minus region", ">=", .3, 100, ".0f"))),
           "H15": ("Cells against datasets", "31 titles", (("local_300_in_doublings", "gain of 300 cells / last doubling of datasets", ">=", 1.5, 1, ".2f"), ("local_wins_frac", "titles in which cells gain more", ">=", .7, 100, ".0f"))),
           "H16": ("More than proximity", "19 and 23 titles", (("gap_over_1mm_vs_under_500um", "gap beyond 1\\,mm / within 0.5\\,mm", ">=", .5, 100, ".0f"), ("band300_minus_patch300", "300 cells of a band minus 300 of a region", ">=", .2, 100, ".0f"), ("band300_minus_patch2000", "300 of a band minus 2{,}000 of a region", ">=", 0, 100, ".0f"))),
           "H17": ("Theory, common covariance", "31 titles", (("mae_inside", "error inside the table", "<=", .05, 1, ".2f"), ("mae_over_best_rival", "error / best rival", "<=", .7, 1, ".2f"), ("patch2000_share_error", "error for a region of 2{,}000", "<=", .15, 1, ".2f"))),
           "H18": ("Gap survives stronger models", "15 units", (("best_gap_left", "gap left by the best of seven", ">=", .5, 100, ".0f"), ("best_300_closes", "300 cells close of it", ">=", .4, 100, ".0f"), ("best_300_holm", "$p$, Holm", "<", .05, 1, ".4f"))),
           "H19": ("Prospective test of the gap", "8 studies", (("studies", "studies", ">=", 6, 1, ".0f"), ("within_over_public", "in-section / all public", ">=", 1.10, 1, ".2f"), ("local_300_closes", "300 cells close", ">=", .5, 100, ".0f"), ("diag_closes", "feature rescaling closes", "<=", .25, 100, ".0f"), ("local_300_beats_public_p", "$p$", "<", .05, 1, ".3f"))),
           "H20": ("Theory, own covariances", "8 studies", (("inside_error", "error inside the table", "<=", .08, 1, ".2f"), ("over_best_rival", "error / best rival", "<", 1, 1, ".2f"), ("share_error", "error for all public data", "<=", .10, 1, ".2f"), ("closes_error", "error for 300 cells", "<=", .15, 1, ".2f"))),
           "H21": ("Shift prior", "8 studies", (("gain_points", "300 cells with prior minus ridge, points", ">=", 5, 1, ".0f"), ("gain_p", "$p$", "<", .05, 1, ".3f"))),
           "H22": ("Choice of regions", "8 studies", (("over_random_points", "chosen minus random regions, points", ">=", 10, 1, ".0f"), ("over_random_p", "$p$", "<", .05, 1, ".3f"), ("over_matched_p", "$p$ against random ones at similar distance", "<", .05, 1, ".3f"), ("over_best_rule_points", "chosen minus best cluster rule, points", ">", 0, 1, ".0f"))),
           "H23": ("Labels of another section", "8 studies", (("one_slide_closes", "all cells of one other section close", ">=", .25, 100, ".0f"), ("one_slide_p", "$p$", "<", .05, 1, ".3f"))),
           "H24": ("Fine-tuned public model", "8 studies", (("gap_left", "gap left by the fine-tuned model", ">=", .5, 100, ".0f"), ("ridge_closes", "300 cells close of it", ">=", .4, 100, ".0f"), ("ridge_p", "$p$", "<", .05, 1, ".3f"), ("method_points", "four chosen regions with prior minus random with ridge, points", ">=", 10, 1, ".0f"), ("method_p", "$p$", "<", .05, 1, ".3f")))}
    out = []
    for i, (title, where, rules) in say.items():
        card = read(HERE.parent / f"cards/{i}.json")
        claim([(r["metric"], r["op"], r["value"]) for r in card["pass"]] == [(k, o, v) for k, _, o, v, _, _ in rules], f"criteria of {i}")
        for a, (k, name, o, v, by, spec) in enumerate(rules):
            unit = r"\%" if by == 100 else ""
            got = "pending"
            if i in h:
                x = h[i][k]
                good = {">=": x >= v, "<=": x <= v, "<": x < v, ">": x > v}[o]
                got = f"${by * x:{spec}}${unit}"
                got = got if good else rf"\textbf{{{got}}}".replace("$", r"\boldmath$", 1)
            verdict = dict(survived="passed", killed="failed").get(card["stage"], card["stage"])
            sign = {">=": r"\ge", "<=": r"\le"}.get(o, o)
            out.append((f"{i} & {title} & {where}" if not a else " & & ") + rf" & {name} & ${sign}{by * v:g}${unit} & {got} & {verdict if not a else ''} " + r"\\")
        out.append(r"\addlinespace[2pt]")
    (TEX / "tab_cards.tex").write_text("\n".join(out[:-1]) + "\n", encoding="utf-8", newline="\n")
    # sensitivity
    fin, rob = read(RES / "paper/final.json")["hest"], read(RES / "paper/robust.json")
    flat = lambda r: (r["r"], r["ratio"], r["ci"]["ratio"], r["closes_300"], r["ci"]["closes"], r["genes"]) if "ci" in r else (r["r"], *(x for k in ("ratio", "closes_300") for x in (r[k]["value"], (r[k]["low"], r[k]["high"]))), r["median_genes"])

    def line(name, d):
        r, ratio, a, closes, c, genes = flat(d)
        claim(list(r)[:3] in (["within", "all_public", "adapted_300"], ["within", "public_titles", "titles_300"]), "order of the columns")
        return " & ".join([name, *(f"{x:.2f}" for x in list(r.values())[:3]), f"{ratio:.2f} ({a[0]:.2f}--{a[1]:.2f})", f"{100 * closes:.0f} ({100 * c[0]:.0f}--{100 * c[1]:.0f})", f"{genes:.0f}"]) + r" \\"
    out = [line("Main analysis, 15 units", fin["main"]), line("31 dataset titles as units", fin["titles"]), line("Raw correlations", fin["raw"]), r"\midrule"]
    out += [line(f"Reliability at least {k[4:]}", v) for k, v in sorted(fin.items()) if k.startswith("cut ")] + [r"\midrule"]
    for k, n in (("nuclear", "Nuclear transcripts only"), ("raw", "Counts without division by depth"), ("shared", "Depth from 83 frequent genes"), ("trainrel", "Genes chosen on the training half"), ("balanced", "Equal weight per public dataset")):
        out.append(line(n, rob[k]))
    out += [r"\midrule", line("Opposite outer thirds of the section", fin["outer"])]
    (TEX / "tab_sens.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    put = lambda name, rows: (TEX / f"{name}.tex").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
    # stronger public models
    if (RES / "H18.json").exists():
        h = read(RES / "H18.json")["metrics"]["arms"]
        put("tab_stronger", [f"{NAMES[k][1]} & {v['public']:.3f} & {v['with_300']:.3f} & {v['own']:.3f} & {v['ratio']:.2f} & {100 * v['gap_left']:.0f} & {100 * v['closes_300']:.0f} & " + ("" if k == "ridge" else "$<$0.001" if v["p_over_ridge"] < .001 else f"{v['p_over_ridge']:.3f}") + r" \\" for k, v in ((k, h[k]) for k in NAMES)])
        put("tab_stronger_main", [f"{NAMES[k][0]} & {v['public']:.2f} & {v['own']:.2f} & {v['ratio']:.2f} & {100 * v['closes_300']:.0f}\\%" + r" \\" for k, v in ((k, h[k]) for k in NAMES)])
    # learned prior and rules for regions
    S, R = ([read(p)["metrics"] for p in q] for q in ((RES / "paper/shift_hest.json", RES / "H21.json"), (RES / "paper/region_hest.json", RES / "H22.json")))
    q = read(RES / "paper/pooling.json")
    out = [" & ".join(["Pooling with weights", *(x for k in ("hest", "new") for x in (*(f"{100 * q[k]['closes'][f'pool_{n}']:.0f}" for n in (100, 300, 1000)), "", str(q[k]["wins_ridge"])))]) + r" \\"]
    for a, name in (("ridge", "None (ridge correction)"), ("features", "Features only"), ("genes", "Genes only"), ("both", "Features and genes")):
        cells = [name]
        for v in S:
            b = v["by_study"]
            cells += [f"{100 * v['closes'][f'{a}_{n}']:.0f}" for n in (100, 300, 1000, "all")] + ["" if a == "ridge" else str(sum(b[f"{a}_300"][u] > b["ridge_300"][u] for u in b["public"]))]
        out.append(" & ".join(cells) + r" \\")
    put("tab_prior", out)
    b = read(RES / "H23.json")["metrics"]["by_study"]
    row = lambda name, get: " & ".join([name, *(f"{get(a):.2f}" for a in ("public", "both|one_300", "both|one_all", "both|many_all", "both|own_300", "both|own_300+many", "within"))]) + r" \\"
    glass = {"Kidney biopsies": "all 3", "Skin, diabetes": "all 4", "Lung cancer": "3 of 4", "Skin, systemic sclerosis": "5 and 3 of 8"}
    line_ = lambda name, get: row(name, get)[:-3] + f" & {glass.get(name, '')}" + r" \\"
    order = sorted(b["public"], key=lambda u: (b["both|one_all"][u] - b["public"][u]) / (b["within"][u] - b["public"][u]))
    out = [line_(SOURCE[u][0], lambda a: b[a][u]) for u in order] + [r"\midrule", line_("Mean", lambda a: np.mean(list(b[a].values())))]
    put("tab_sibling", out)
    out = []
    for a, name in (("random", "Random"), ("kmeans", "$k$-means"), ("matched", "Random, similar distance"), ("nearest", "Nearest"), ("mix", "Cluster mix"), ("s2omics", "S2-omics score"), ("identity", r"Expected error, $\Gamma=I$"), ("chosen", "Expected error (ours)")):
        out.append(" & ".join([name] + [f"{100 * v['closes'][f'{d}|{a}|{c}']:.0f}" if f"{d}|{a}|{c}" in v["closes"] else "" for v in R for d in ("4x75", "1x300") for c in ("both", "ridge")]) + r" \\")
    out += [r"\midrule", " & ".join(["Spread cells"] + [f"{100 * v['closes'][f'spread|{c}']:.0f}" if d else "" for v in R for d in (1, 0) for c in ("both", "ridge")]) + r" \\"]
    put("tab_regions", out)
    out = []
    for a, name in (("random", "4 regions, random"), ("s2omics", "4 regions, S2-omics score"), ("identity", r"4 regions, expected error, $\Gamma=I$"), ("chosen", "4 regions, expected error")):
        out.append(" & ".join([name] + [f"{100 * v['closes'][f'4x75|{a}|{c}']:.0f}" for v in R for c in ("ridge", "both")]) + r" \\")
    put("tab_steps", out + [" & ".join(["Spread over the half"] + [f"{100 * v['closes'][f'spread|{c}']:.0f}" for v in R for c in ("ridge", "both")]) + r" \\"])
    q, out = read(RES / "paper/scales.json"), []
    for where, name in (("spread", "Spread"), ("random", "4 regions, random"), ("chosen", "4 regions, expected error")):
        for c, how, scale in (("ridge", "Ridge", 2e-5), ("both", "Shift prior", 1.4e-5)):
            out.append(" & ".join([name if c == "ridge" else "", how] + [f"{100 * x:.0f}" for k in ("hest", "new", "tuned") for x in (q[k][f"{where}|{c}"]["curve"][q["grid"].index(scale)], q[k][f"{where}|{c}"]["cv"])]) + r" \\")
    put("tab_scale", out)
    r = read(RES / "H24.json")["metrics"]["r"]
    out = []
    for a, own, name in (("frozen", "frozen", "Ridge on frozen features"), ("mlp", "frozen", "Small network on frozen features"), ("lora", "lora", "Encoder fine-tuned on public RNA")):
        lo, hi = r[f"{a}|public"], r[f"{own}|within"]
        q = [r[f"{a}|{c}_300"] for c in ("ridge", "both")]
        out.append(f"{name} & {lo:.3f} & {q[0]:.3f} & {q[1]:.3f} & {hi:.3f} & {100 * (hi - lo) / (r['frozen|within'] - r['frozen|public']):.0f} & " + " & ".join(f"{100 * (x - lo) / (hi - lo):.0f}" for x in q) + r" \\")
    put("tab_tuned", out)
    # secondary analyses of the confirmation
    p = RES / "paper/H19.secondary.json"
    if p.exists():
        q, main = read(p), read(RES / "H19.json")["metrics"]
        names = {"organ in at least 3 HEST sections": "Organs with at least 3 HEST sections", "other organs": "Other organs", "pixel up to 0.364 um": r"Image pixels up to 0.364\,$\mu$m",
                 "with sections excluded only by the pixel rule": "Adding sections excluded only for pixel size", "pool with the other new studies": "Adding the other new studies to the public pool",
                 "penalties chosen on the new sections themselves": "Penalties chosen on the new sections"}
        row = lambda n, v: f"{n} & {v['studies']} & {v['within_over_public']:.2f} & {100 * v['local_300_closes']:.0f} & ${100 * v['diag_closes']:.0f}$ & {v['local_300_beats_public_p']:.3f}" + r" \\"
        out = [row("Frozen test", main), r"\midrule"] + [row(n, q[k]) for k, n in names.items()]
        (TEX / "tab_second.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def bib():
    """tex/refs.bib: the checked list without our reading notes, and without a second link where there is a DOI."""
    out = []
    for e in (HERE / "refs.bib").read_text(encoding="utf-8").split("\n\n"):
        doi = any(l.strip().startswith("doi ") for l in e.splitlines())
        out.append("\n".join(l for l in e.splitlines() if not l.strip().startswith("readlevel") and "according to the arXiv record" not in l and "asks users to cite" not in l and not (doi and l.strip().startswith("url "))))
    (TEX / "refs.bib").write_text("\n\n".join(out) + "\n", encoding="utf-8", newline="\n")


# ---------- figures ----------
def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
                         "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.edgecolor": "#bbbbbb", "axes.linewidth": .6, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": INK, "text.color": INK, "xtick.major.size": 0, "ytick.major.size": 0, "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": .02})
    return plt


def save(fig, name):
    (TEX / "figs").mkdir(exist_ok=True)
    fig.savefig(TEX / f"figs/{name}.pdf", metadata={"CreationDate": None, "Creator": None, "Producer": None})
    fig.savefig(TEX / f"figs/{name}.png", dpi=200)


SHORT = {"GSE351850 breast atlas": "Breast (6)", "GSE311609 lung and breast": "Lung (4)", "GSE349917 brain tumours": "Brain tumors (8)", "GSE312932 systemic sclerosis skin": "Skin, sclerosis (8)",
         "GSE335962 bone marrow": "Bone marrow (3)", "GSE300147 head and neck": "Head and neck (3)", "Zenodo 15789780 kidney": "Kidney (3)", "Zenodo 17508360 diabetic skin": "Skin, diabetes (4)"}


def dumbbells(ax, rows, title):
    """rows: [(name, public, plus 300, same)], drawn from the largest same-section score down, the mean below."""
    rows = sorted(rows, key=lambda r: -r[3])
    rows += [("Mean", *np.mean([r[1:] for r in rows], 0))]
    y = -np.arange(len(rows), dtype=float)
    y[-1] -= .6
    for k, (name, p, a, w) in zip(y, rows):
        ax.plot([p, w], [k, k], color="#d2d2d2", lw=1.6, zorder=1, solid_capstyle="round")
        for v, c, m in ((p, BLUE, "o"), (a, AQUA, "D"), (w, ORANGE, "s")):
            ax.scatter(v, k, s=20 if name != "Mean" else 30, color=c, marker=m, edgecolor="white", linewidth=.6, zorder=3)
    ax.axhline(y[-1] + .8, color=GRID, lw=.6)
    ax.set_yticks(y, [r[0] for r in rows])
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.set_title(title, loc="left")
    ax.set_xlim(0, .53)
    ax.grid(axis="x", color=GRID, lw=.5)
    ax.set_axisbelow(True)
    ax.set_xlabel("Noise-corrected correlation")
    for s in ("left",):
        ax.spines[s].set_visible(False)


def legend(fig, items, y, **kw):
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=c, marker=m, ls=ls, lw=1.4, ms=4.5, mec="white", mew=.6, label=l) for c, m, ls, l in items], loc="upper center", ncol=len(items), bbox_to_anchor=(.5, y), handletextpad=.3, **kw)


def fig_gap(plt):
    fin, U = read(RES / "paper/final.json"), read(RES / "paper/stats.json")["units"]
    t, n = fin["hest"]["main"]["by_unit"], fin["new"]["main"]["by_unit"]
    rows = lambda t, name: [(name(u), t["all_public"][u], t["adapted_300"][u], t["within"][u]) for u in t["within"]]
    fig, ax = plt.subplots(1, 2, figsize=(6.75, 2.75), gridspec_kw=dict(wspace=.42))
    dumbbells(ax[0], rows(t, lambda u: f"{U[u]['name']}{'' if U[u]['tenx'] else '*'} ({U[u]['sections']})"), "(a) Development data, 15 units")
    dumbbells(ax[1], rows(n, SHORT.get), "(b) Prospective test, 8 new studies")
    legend(fig, [(BLUE, "o", "", "Public model"), (AQUA, "D", "", "Public model corrected with 300 cells"), (ORANGE, "s", "", "In-section model")], 1.03)
    save(fig, "gap")


def fig_coverage(plt):
    """How the gap depends on the number of public datasets: over genes (a, b), and for the same genes (c)."""
    fin, h = read(RES / "paper/final.json"), read(RES / "H20.json")["more"]["observed"]
    fig, ax = plt.subplots(1, 3, figsize=(6.75, 1.95), gridspec_kw=dict(wspace=.28))
    names, x = ("1-2", "3-5", "6-10", "11-15", "16+"), np.arange(5)
    for a, kind, title in ((ax[0], "hest", "(a) Development data"), (ax[1], "new", "(b) New studies")):
        v = [fin[kind][f"titles {k}"] for k in names]
        for k, r in enumerate(v):
            a.plot([k, k], [r["r"]["all_public"], r["r"]["within"]], color="#d2d2d2", lw=1.6, zorder=1, solid_capstyle="round")
            for arm, c, m in (("all_public", BLUE, "o"), ("adapted_300", AQUA, "D"), ("within", ORANGE, "s")):
                a.scatter(k, r["r"][arm], s=22, color=c, marker=m, edgecolor="white", linewidth=.6, zorder=3)
            for q, (x_, f_) in enumerate((("ratio", ".2f"), ("units", ".0f"), ("genes", ".0f"))):
                a.text(k, .085 - .045 * q, f"{r[x_]:{f_}}", ha="center", fontsize=6.5, color=MUTED if q else INK)
        a.set_xticks(x, [n.replace("-", "\u2013") for n in names])
        a.set_ylim(-.03, .5), a.set_xlim(-.4, 4.4)
        a.set_xlabel("Public datasets that measured the gene")
        a.set_title(title, loc="left")
        for q, l in enumerate(("ratio", "units", "genes")):
            a.text(-.5, .085 - .045 * q, l, ha="right", fontsize=6, color=MUTED if q else INK)
        a.set_yticks([.2, .3, .4, .5])
    ax[0].set_ylabel("Noise-corrected correlation")
    ks, a = (1, 2, 4, 8, 16, "all"), ax[2]
    a.axhline(100, color=ORANGE, lw=1.4)
    for n, c, m in (("n0", BLUE, "o"), ("n300", AQUA, "D")):
        a.plot(range(6), [100 * h[f"K{k}|{n}"] / h["within"] for k in ks], color=c, marker=m, ms=4.5, lw=1.4, mec="white", mew=.6, zorder=3)
    a.set_xticks(range(6), ["1", "2", "4", "8", "16", "all"])
    a.set_ylim(0, 112)
    a.set_xlabel("Public datasets used for training")
    a.set_ylabel("% of in-section score")
    a.set_title("(c) New studies, same genes", loc="left")
    for q in ax:
        q.grid(axis="y", color=GRID, lw=.5), q.set_axisbelow(True), q.spines["left"].set_visible(False)
    legend(fig, [(BLUE, "o", "-", "Public model"), (AQUA, "D", "-", "Public model corrected with 300 cells"), (ORANGE, "s", "-", "In-section model")], 1.1)
    save(fig, "coverage")


def fig_method(plt):
    """(a) one slide with the chosen regions; (b) share of the gap closed against the number of labeled cells; (c) by the rule that picks the regions."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle
    S, R = ([read(p)["metrics"] for p in q] for q in ((RES / "paper/shift_hest.json", RES / "H21.json"), (RES / "paper/region_hest.json", RES / "H22.json")))
    fig = plt.figure(figsize=(6.75, 2.0))
    at = lambda *b: fig.add_axes(b)
    ax = [at(0, 0, .25, .9), at(.33, .14, .24, .72), at(.76, .14, .24, .72)]
    z = np.load(RES / "paper/slide.npz")
    to = lambda u: (u - z["lo"]) / z["px"]
    ax[0].imshow(z["img"], interpolation="lanczos")
    ax[0].axhline(to(np.array([0, float(z["cut"])]))[1], color=INK, lw=.8, ls=(0, (4, 3)))
    for c, r in zip(to(z["centres0"]), z["radius0"] / z["px"]):
        ax[0].add_patch(Circle(c, r, fill=False, ec=INK, lw=1.3))
    h, w = z["img"].shape[:2]
    ax[0].plot([w * .04, w * .04 + 1000 / z["px"]], [h * .965] * 2, color=INK, lw=1.5), ax[0].text(w * .04, h * .945, "1 mm", fontsize=6)
    ax[0].text(w * .02, h * .10, "regions to measure", fontsize=6.5), ax[0].text(w * .36, h * .90, "tissue to predict", fontsize=6.5, bbox=dict(fc="white", ec="none", alpha=.8, pad=1))
    ax[0].axis("off"), ax[0].set_title("(a) Regions chosen from H&E", loc="left")
    ns = (100, 300, 1000)
    for v, ls, fill in zip(S, ((0, (3, 2)), "-"), (False, True)):
        for arm, c, m in (("both", AQUA, "D"), ("ridge", MUTED, "o")):
            ax[1].plot(ns, [100 * v["closes"][f"{arm}_{n}"] for n in ns], color=c, ls=ls, marker=m, ms=4.5, lw=1.4 if fill else 1, mfc=c if fill else "white", mec="white" if fill else c, mew=.6 if fill else .9, zorder=3 if fill else 2)
    ax[1].axhline(100, color=ORANGE, lw=1)
    ax[1].text(88, 104, "in-section model", fontsize=6.5, color=MUTED)
    ax[1].set_xscale("log"), ax[1].set_xticks(ns, ["100", "300", "1,000"]), ax[1].minorticks_off(), ax[1].set_ylim(0, 130), ax[1].set_xlim(85, 1200)
    ax[1].set_xlabel("Labeled cells, spread"), ax[1].set_ylabel("% of gap closed", labelpad=1), ax[1].set_title("(b) Correction", loc="left")
    rows = (("random", "Random"), ("kmeans", "k-means"), ("nearest", "Nearest"), ("matched", "Random, similar distance"), ("mix", "Cluster mix"), ("s2omics", "S2-omics score"), ("identity", "Expected error, $\\Gamma=I$"), ("chosen", "Expected error"))
    ax[2].axvline(100 * R[1]["closes"]["spread|both"], color=AQUA, lw=1, ls=(0, (3, 2)), zorder=0)
    for y, (k, _) in enumerate(rows):
        h, n = (100 * v["closes"][f"4x75|{k}|both"] for v in R)
        c = AQUA
        ax[2].plot([h, n], [-y, -y], color="#d2d2d2", lw=1.6, zorder=1)
        ax[2].scatter(h, -y, s=18, marker="D", facecolor="white", edgecolor=c, linewidth=.9, zorder=2)
        ax[2].scatter(n, -y, s=22, marker="D", color=c, edgecolor="white", linewidth=.6, zorder=3)
    ax[2].set_yticks(-np.arange(len(rows)), [l for _, l in rows]), ax[2].get_yticklabels()[-1].set_fontweight("bold")
    ax[2].set_xlim(50, 102), ax[2].set_xlabel("% of gap closed, four regions"), ax[2].set_title("(c) Choice of regions", loc="left")
    for a, g in zip(ax[1:], "yx"):
        a.grid(axis=g, color=GRID, lw=.5), a.set_axisbelow(True), a.spines["left"].set_visible(False)
    L = lambda c, m, l, fill=True, ls="": Line2D([], [], color=c, marker=m, ls=ls, lw=1.4, ms=4.5, mfc=c if fill else "white", mec="white" if fill else c, mew=.6 if fill else .9, label=l)
    fig.legend(handles=[L(AQUA, "D", "Shift prior", ls="-"), L(MUTED, "o", "Ridge correction", ls="-"), L(INK, "s", "Filled: new studies"), L(INK, "s", "Open: development data", False)], loc="upper center", ncol=4, bbox_to_anchor=(.66, 1.12), handletextpad=.4, columnspacing=1.2)
    save(fig, "method")


def fig_near(plt):
    """(a) accuracy against distance to the training half; (b) what the same RNA budget buys at different places."""
    n = read(RES / "paper/near_merged.json")["metrics"]
    fig, ax = plt.subplots(1, 2, figsize=(3.25, 1.75), gridspec_kw=dict(wspace=.62, width_ratios=[1.1, 1]))
    b = ("0-500", "500-1000", "1000-2000", "2000+")
    for arm, c, m in (("within", ORANGE, "s"), ("all_public", BLUE, "o")):
        ax[0].plot(range(4), [n["bins"][k][arm] for k in b], color=c, marker=m, ms=4.5, lw=1.4, mec="white", mew=.6)
    ax[0].text(3.15, n["bins"]["2000+"]["within"] + .06, "In-section", ha="right", fontsize=6.5), ax[0].text(3.15, n["bins"]["2000+"]["all_public"] - .055, "Public", ha="right", fontsize=6.5)
    ax[0].set_xticks(range(4), ["<0.5", "0.5\u20131", "1\u20132", ">2"]), ax[0].set_ylim(0, .48)
    ax[0].set_xlabel("Distance to training half (mm)"), ax[0].set_ylabel("Noise-corrected correlation")
    ax[0].set_title("(a)", loc="left")
    place = read(RES / "paper/final.json")["hest"]["place"]["closes"]
    arms = (("adapted_300", "300 spread"), ("band_300", "300 in band"), ("patch_300", "300 in region"), ("patch_1000", "1,000 in region"), ("patch_2000", "2,000 in region"))
    v = [100 * place[k] for k, _ in arms]
    ax[1].barh(-np.arange(5), v, height=.55, color=[AQUA] * 2 + ["#8fdccb"] * 3)
    for k, x in enumerate(v):
        ax[1].text(x + 2, -k, f"{x:.0f}", va="center", fontsize=6.5)
    ax[1].set_yticks(-np.arange(5), [l for _, l in arms]), ax[1].set_xlim(0, 80)
    ax[1].set_xlabel("% of gap closed"), ax[1].set_title("(b)", loc="left")
    for a, g in zip(ax, "yx"):
        a.grid(axis=g, color=GRID, lw=.5), a.set_axisbelow(True), a.spines["left"].set_visible(False)
    save(fig, "near")


def figures():
    plt = style()
    for f in (fig_gap, fig_coverage, fig_near) + ((fig_method,) if (RES / "H22.json").exists() else ()):
        f(plt)
        plt.close("all")


if __name__ == "__main__":
    if sys.argv[1:] == ["collect"]:
        collect()
    else:
        TEX.mkdir(exist_ok=True)
        numbers().save()
        tables()
        bib()
        figures()
