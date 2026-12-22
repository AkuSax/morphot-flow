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
