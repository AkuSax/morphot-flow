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
    put("stats", dict(units=label_units(), rows=s["rows"], spread_cells=sum(n.values()), training_cells=float(np.mean(list(n.values()))) / 2, public_cells=[min(pool), max(pool)]))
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
    for name in ("shift_hest", "region_hest"):
        if (LOCAL / f"paper/{name}.json").exists():
            put(name, read(LOCAL / f"paper/{name}.json"))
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


WORDS = "zero one two three four five six seven eight nine ten eleven twelve".split()
CARDS = [f"H{k}" for k in range(11, 23)]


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
    m("secGenes", q["rank correlation of the gap with genes"][0]), m("secPixel", q["rank correlation of the gap with mpp"][0]), m("secOffset", q["rank correlation of the gap with offset"][0])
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
    for k, w in (("spread_300", "SpreadThree"), ("band_300", "BandThree"), ("patch_300", "PatchThree"), ("patch_1000", "PatchOne"), ("patch_2000", "PatchTwo")):
        m("pl" + w, 100 * n["closes"][k], pct)
    if (RES / "paper/near_new.json").exists():
        n = read(RES / "paper/near_new.json")["metrics"]
        m("newNearKept", 100 * n["gap_over_1mm_vs_under_500um"], pct), m("newNearUnits", n["studies"], pct), m("newPatchUnits", n["patch_studies"], pct)
        for k, w in (("spread_300", "SpreadThree"), ("band_300", "BandThree"), ("patch_300", "PatchThree"), ("patch_2000", "PatchTwo")):
            m("newPl" + w, 100 * n["closes"][k], pct)
    # stronger public models
    if (RES / "H18.json").exists():
        h = read(RES / "H18.json")["metrics"]
        a, best = h["arms"], h["arms"][h["best"]]
        m("sBest", NAMES[h["best"]][0].lower() if h["best"] != "lora" else "fine-tuned encoder"), m("sBestGapLeft", 100 * h["best_gap_left"], pct), m("sBestCloses", 100 * h["best_300_closes"], pct), m("sBestP", h["best_300_holm"], "{:.4f}")
        for k, v in a.items():
            n = "s" + k.capitalize()
            m(n, v["public"]), m(n + "Own", v["own"]), m(n + "Plus", v["with_300"]), m(n + "Ratio", v["ratio"]), m(n + "Left", 100 * v["gap_left"], pct), m(n + "Closes", 100 * v["closes_300"], pct), m(n + "Fixed", 100 * v["closes_frozen_gap"], pct), m(n + "P", v["p_over_ridge"], "{:.3f}")
        m("sMinCloses", 100 * min(v["closes_300"] for v in a.values()), pct), m("sMaxCloses", 100 * max(v["closes_300"] for v in a.values()), pct)
        claim(h["best"] == "lora" and all(v["wins_300"] == h["units"] for v in a.values()), "fine-tuning is best and 300 cells help every public model in every unit")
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
    return m


NAMES = dict(ridge=("Ridge", "Ridge on frozen features"), balanced=("Balanced", "Every title weighted equally"), organ=("Organ", "Organ-specific residual on top"), macenko=("Macenko", "Macenko-normalized crops"),
             reinhard=("Reinhard", "Reinhard-normalized crops"), mlp=("Network", "Small network on frozen features"), lora=("Fine-tuned encoder", "Encoder fine-tuned on public RNA"))


RULES = dict(random="Random", kmeans="Kmeans", matched="Matched", nearest="Nearest", mix="Mix", s2omics="Stwo", identity="Identity", chosen="Chosen")


def boot(by, n=10_000, seed=0):
    """95% intervals over studies: same section over public, and the share that 300 cells close."""
    w, p, a = (np.array([v[k] for v in by.values()]) for k in ("within", "all_public", "adapted_300"))
    i = np.random.default_rng(seed).integers(len(w), size=(n, len(w)))
    w, p, a = (x[i].mean(1) for x in (w, p, a))
    return [np.percentile(x, [2.5, 97.5]) for x in (w / p, (a - p) / (w - p))]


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
    say = {"H11": ("Same section leads", r"Same section $\ge1.25\times$ same organ and $\ge1.10\times$ all public data; wins in most titles; shuffled RNA $\le0.03$"),
           "H12": ("Images or RNA", r"Best image-only correction closes $\le25\%$; 300 spread cells $\ge50\%$ and beat it in $\ge70\%$ of titles"),
           "H13": ("Inside cell types", r"Accuracy inside a cell type is $\le50\%$ of the total, and it transfers worse by $\ge5$ points"),
           "H14": ("One patch is not enough", r"A patch of 2{,}000 cells closes $<50\%$, at least 30 points less than spread cells"),
           "H15": ("Cells against studies", r"300 cells gain $\ge1.5\times$ the last doubling of studies, in $\ge70\%$ of titles"),
           "H16": ("Only nearness?", r"Gap beyond 1\,mm $\ge50\%$ of that within 0.5\,mm; 300 band cells beat 300 patch cells by $\ge20$ points and are not behind 2{,}000 patch cells"),
           "H17": ("Theory, one covariance", r"Error inside the table $\le0.05$ and $\le0.7$ of the best rival; patch share within 0.15"),
           "H18": ("Stronger public models", r"Best of seven leaves $\ge50\%$ of the gap; 300 cells close $\ge40\%$ of the rest, Holm $p<0.05$"),
           "H19": ("Confirmation", r"See \cref{tab:confirm}"),
           "H20": ("Theory, own covariances", r"Error inside the table $\le0.08$ and below the best rival; public share within 0.10; closed share within 0.15")}
    n = lambda i: read(RES / f"{i}.json")["metrics"]
    h = {i: n(i) for i in say if (RES / f"{i}.json").exists()}
    got = {"H11": f"{h['H11']['within_over_organ']:.2f}, {h['H11']['within_over_all_public']:.2f}", "H12": rf"${100 * h['H12']['image_only_closes']:.0f}$\%, {100 * h['H12']['local_300_closes']:.0f}\%",
           "H13": rf"\textbf{{{100 * h['H13']['inside_over_all_within']:.0f}\%}}, \textbf{{0 points}}", "H14": rf"\textbf{{{100 * h['H14']['patch_closes']:.0f}\%}}, {100 * h['H14']['spread_minus_patch']:.0f} points",
           "H15": rf"\textbf{{{h['H15']['local_300_in_doublings']:.2f}$\times$}}, \textbf{{{100 * h['H15']['local_wins_frac']:.0f}\%}}",
           "H16": rf"{100 * h['H16']['gap_over_1mm_vs_under_500um']:.0f}\%, {100 * h['H16']['band300_minus_patch300']:.0f} points, \textbf{{${100 * h['H16']['band300_minus_patch2000']:.0f}$ points}}",
           "H17": rf"\textbf{{{h['H17']['mae_inside']:.2f}}}, \textbf{{{h['H17']['mae_over_best_rival']:.1f}}}, \textbf{{{h['H17']['patch2000_share_error']:.2f}}}",
           "H19": f"{h['H19']['within_over_public']:.2f}, {100 * h['H19']['local_300_closes']:.0f}\\%", "H20": rf"{h['H20']['inside_error']:.2f}, {h['H20']['over_best_rival']:.2f}, {h['H20']['share_error']:.2f}, \textbf{{{h['H20']['closes_error']:.2f}}}"}
    if "H18" in h:
        got["H18"] = f"{100 * h['H18']['best_gap_left']:.0f}\\%, {100 * h['H18']['best_300_closes']:.0f}\\%, {h['H18']['best_300_holm']:.4f}"
    stage = {i: json.loads((HERE.parent / f"cards/{i}.json").read_text(encoding="utf-8"))["stage"] for i in say}
    out = [f"{i} & {t} & {r} & {got.get(i, 'running')} & {dict(survived='passed', killed='failed').get(stage[i], stage[i])}" + r" \\" for i, (t, r) in say.items()]
    (TEX / "tab_cards.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    # sensitivity
    s, rob = read(RES / "paper/stats.json")["rows"], read(RES / "paper/robust.json")
    line = lambda name, r, extra="": " & ".join([name, f"{r['r']['within']:.2f}", f"{r['r']['all_public']:.2f}", f"{r['r']['adapted_300']:.2f}", f"{r['ratio']['value']:.2f} ({r['ratio']['low']:.2f}--{r['ratio']['high']:.2f})",
                                                 f"{100 * r['closes_300']['value']:.0f} ({100 * r['closes_300']['low']:.0f}--{100 * r['closes_300']['high']:.0f})", f"{r['median_genes']:.0f}"]) + r" \\"
    out = [line("Main analysis, 15 units", merged(s)), line("31 dataset titles as units", merged(s, unit="title")), line("Raw correlations", merged(s, kind="full")), r"\midrule"]
    out += [line(f"Reliability at least {c:.2f}", merged(s, cut=c)) for c in sorted({r["cut"] for r in s}) if c != .10] + [r"\midrule"]
    for k, n in (("nuclear", "Nuclear transcripts only"), ("raw", "Counts without division by depth"), ("shared", "Depth from 83 frequent genes"), ("trainrel", "Genes chosen on the training half"), ("balanced", "Equal weight per public title")):
        out.append(line(n, rob[k]))
    (TEX / "tab_sens.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
    # stronger public models
    if (RES / "H18.json").exists():
        h = read(RES / "H18.json")["metrics"]["arms"]
        out = [f"{NAMES[k][1]} & {v['public']:.3f} & {v['with_300']:.3f} & {v['own']:.3f} & {v['ratio']:.2f} & {100 * v['gap_left']:.0f} & {100 * v['closes_300']:.0f} & " + ("" if k == "ridge" else f"{v['p_over_ridge']:.3f}") + r" \\" for k, v in ((k, h[k]) for k in NAMES)]
        (TEX / "tab_stronger.tex").write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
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


SHORT = {"GSE351850 breast atlas": "Breast (6)", "GSE311609 lung and breast": "Lung (4)", "GSE349917 brain tumours": "Brain tumours (8)", "GSE312932 systemic sclerosis skin": "Skin, sclerosis (8)",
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


def fig_gap(plt):
    s, new = read(RES / "paper/stats.json"), read(RES / "H19.json")
    t, U = next(r["table"] for r in s["rows"] if r["unit"] == "merged" and r["kind"] == "corrected" and r["cut"] == .10), s["units"]
    hest = [(f"{U[u]['name']}{'' if U[u]['tenx'] else '*'} ({U[u]['sections']})", t["all_public"][u], t["adapted_300"][u], t["within"][u]) for u in t["within"]]
    conf = [(SHORT[u], v["all_public"], v["adapted_300"], v["within"]) for u, v in new["by_study"].items()]
    fig, ax = plt.subplots(1, 2, figsize=(6.75, 2.75), gridspec_kw=dict(wspace=.42))
    dumbbells(ax[0], hest, "(a) HEST, 15 units, used to develop the test")
    dumbbells(ax[1], conf, "(b) 8 new studies, tested once")
    from matplotlib.lines import Line2D
    mark = lambda c, m, l: Line2D([], [], color=c, marker=m, ls="", ms=4.5, label=l)
    fig.legend(handles=[mark(BLUE, "o", "All public studies"), mark(AQUA, "D", "All public studies + 300 cells of the section"), mark(ORANGE, "s", "Same section")], loc="upper center", ncol=3, bbox_to_anchor=(.5, 1.03), handletextpad=.2)
    save(fig, "gap")


def fig_coverage(plt):
    """How the gap depends on the number of public studies: over genes (a, b), and for the same genes (c)."""
    st, h = read(RES / "paper/strata.json"), read(RES / "H20.json")["more"]
    fig, ax = plt.subplots(1, 3, figsize=(6.75, 2.0), gridspec_kw=dict(wspace=.28))
    names = ("1-2", "3-5", "6-10", "11-15", "16+")
    for a, kind, title in ((ax[0], "hest", "(a) HEST"), (ax[1], "new", "(b) New studies")):
        x = np.arange(5)
        for arm, c, m, z in (("within", ORANGE, "s", 2), ("all_public", BLUE, "o", 2), ("adapted_300", AQUA, "D", 3)):
            a.plot(x, [st[kind][k]["r"][arm] for k in names], color=c, marker=m, ms=4.5, lw=1.4, mec="white", mew=.6, zorder=z)
        for k, n in enumerate(names):
            a.text(k, .02, f"{st[kind][n]['ratio']:.2f}\u00d7", ha="center", fontsize=6.5, color=MUTED)
        a.set_xticks(x, [n.replace("-", "\u2013") for n in names])
        a.set_ylim(0, .55), a.set_xlim(-.4, 4.4)
        a.set_xlabel("Public studies that measured the gene")
        a.set_title(title, loc="left")
    ax[0].set_ylabel("Noise-corrected correlation")
    ks, a = (1, 2, 4, 8, 16, "all"), ax[2]
    share = lambda t, n: [100 * t[f"K{k}|{n}"] / t["within"] for k in ks]
    a.axhline(100, color=ORANGE, lw=1.4)
    for n, c, m in (("n0", BLUE, "o"), ("n300", AQUA, "D")):
        a.plot(range(6), share(h["observed"], n), color=c, marker=m, ms=4.5, lw=1.4, mec="white", mew=.6, zorder=3)
        a.plot(range(6), share(h["predicted"], n), color=c, lw=1, ls=(0, (3, 2)), zorder=2)
    a.set_xticks(range(6), ["1", "2", "4", "8", "16", "all"])
    a.set_ylim(0, 112)
    a.set_xlabel("Public studies used, same genes")
    a.set_ylabel("% of same-section score")
    a.set_title("(c) New studies, widely measured genes", loc="left")
    for q in ax:
        q.grid(axis="y", color=GRID, lw=.5), q.set_axisbelow(True), q.spines["left"].set_visible(False)
    from matplotlib.lines import Line2D
    L = lambda c, m, l, ls="-": Line2D([], [], color=c, marker=m, ms=4.5, lw=1.4 if ls == "-" else 1, ls=ls, mec="white", label=l)
    fig.legend(handles=[L(BLUE, "o", "Public studies"), L(AQUA, "D", "Public studies + 300 cells of the section"), L(ORANGE, "s", "Same section"), L(MUTED, "", "Predicted from variance components", (0, (3, 2)))],
               loc="upper center", ncol=4, bbox_to_anchor=(.5, 1.1), handletextpad=.4, columnspacing=1.4)
    save(fig, "coverage")


def fig_near(plt):
    """(a) accuracy against distance to the training half; (b) what the same RNA budget buys at different places."""
    n = read(RES / "paper/near_merged.json")["metrics"]
    fig, ax = plt.subplots(1, 2, figsize=(3.25, 1.75), gridspec_kw=dict(wspace=.62, width_ratios=[1.1, 1]))
    b = ("0-500", "500-1000", "1000-2000", "2000+")
    for arm, c, m in (("within", ORANGE, "s"), ("all_public", BLUE, "o")):
        ax[0].plot(range(4), [n["bins"][k][arm] for k in b], color=c, marker=m, ms=4.5, lw=1.4, mec="white", mew=.6)
    ax[0].text(3.15, n["bins"]["2000+"]["within"] + .06, "Same section", ha="right", fontsize=6.5), ax[0].text(3.15, n["bins"]["2000+"]["all_public"] - .055, "All public", ha="right", fontsize=6.5)
    ax[0].set_xticks(range(4), ["<0.5", "0.5\u20131", "1\u20132", ">2"]), ax[0].set_ylim(0, .48)
    ax[0].set_xlabel("Distance to training half (mm)"), ax[0].set_ylabel("Noise-corrected correlation")
    ax[0].set_title("(a)", loc="left")
    arms = (("spread_300", "300 spread"), ("band_300", "300 in band"), ("patch_300", "300 in patch"), ("patch_1000", "1,000 in patch"), ("patch_2000", "2,000 in patch"))
    v = [100 * n["closes"][k] for k, _ in arms]
    ax[1].barh(-np.arange(5), v, height=.55, color=[AQUA] * 2 + ["#8fdccb"] * 3)
    for k, x in enumerate(v):
        ax[1].text(x + 2, -k, f"{x:.0f}", va="center", fontsize=6.5)
    ax[1].set_yticks(-np.arange(5), [l for _, l in arms]), ax[1].set_xlim(0, 80)
    ax[1].set_xlabel("% of gap closed"), ax[1].set_title("(b)", loc="left")
    for a, g in zip(ax, "yx"):
        a.grid(axis=g, color=GRID, lw=.5), a.set_axisbelow(True), a.spines["left"].set_visible(False)
    save(fig, "near")


def fig_stronger(plt, path=RES / "H18.json"):
    h = read(path)["metrics"]["arms"]
    fig, ax = plt.subplots(figsize=(3.25, 1.95))
    for y, k in enumerate(NAMES):
        v = h[k]
        ax.plot([v["public"], v["own"]], [-y, -y], color="#d2d2d2", lw=1.6, zorder=1, solid_capstyle="round")
        for a, c, m in (("public", BLUE, "o"), ("with_300", AQUA, "D"), ("own", ORANGE, "s")):
            ax.scatter(v[a], -y, s=24, color=c, marker=m, edgecolor="white", linewidth=.6, zorder=3)
        ax.text(.425, -y, f"{v['ratio']:.2f}\u00d7", va="center", ha="right", fontsize=6.5, color=MUTED)
    ax.set_yticks(-np.arange(len(NAMES)), [n[1] for n in NAMES.values()])
    ax.set_xlim(.2, .43), ax.set_ylim(-len(NAMES) + .4, .6)
    ax.set_xlabel("Noise-corrected correlation")
    ax.grid(axis="x", color=GRID, lw=.5), ax.set_axisbelow(True), ax.spines["left"].set_visible(False)
    from matplotlib.lines import Line2D
    mark = lambda c, m, l: Line2D([], [], color=c, marker=m, ls="", ms=4.5, label=l)
    fig.legend(handles=[mark(BLUE, "o", "Public model"), mark(AQUA, "D", "+ 300 cells"), mark(ORANGE, "s", "Same section")], loc="upper center", ncol=3, bbox_to_anchor=(.45, 1.02), handletextpad=.2, columnspacing=1)
    save(fig, "stronger")


def figures():
    plt = style()
    for f in (fig_gap, fig_coverage, fig_near) + ((fig_stronger,) if (RES / "H18.json").exists() else ()):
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
