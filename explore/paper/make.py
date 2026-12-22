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
    put = lambda name, d: (P / f"{name}.json").write_text(json.dumps(d, indent=1) + "\n", encoding="utf-8")
    s = read(LOCAL / "paper/stats.json")
    put("stats", dict(units=label_units(), rows=s["rows"]))
    r = read(LOCAL / "paper/robust2.json")
    put("robust", {k: {a: b for a, b in v.items() if a != "rows"} for k, v in r.items()})
    n = read(LOCAL / "paper/nearm.json")
    put("near_merged", dict(metrics=n["metrics"], table=n["table"]))
    g = read(LOCAL / "paper/gapm.json")
    put("gap_merged", dict(metrics=g["metrics"], table=g["table"]))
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
        (TEX / "numbers.tex").write_text("% written by make.py; do not edit\n" + "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in self.d.items()), encoding="utf-8")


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


def figures():
    plt = style()
    for f in (fig_gap,):
        f(plt)
        plt.close("all")


if __name__ == "__main__":
    collect() if sys.argv[1:] == ["collect"] else figures()
