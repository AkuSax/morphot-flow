"""The frozen analyses again with merged units: 10x datasets of one organ count as one study, in the public pool, in the choice of penalties
and in the averages. Same functions as the originals; only the study label of every section changes.

python merged.py gap OUT.json          H12: five ways to align images without RNA, and 30 to 3000 cells
python merged.py near OUT.json PART N  H16: distance bins, patch and spread cells (join the parts with near.py join)
python merged.py nearnew OUT.json PART N   the same on the new sections of H19, public pool from HEST (not frozen, run after H19)
"""
import json
import sys
from pathlib import Path

import torch

import home
from stats import units

_sums, _section, _U = home.sums, home.section, {}


def label(enc):
    if not _U:
        _U.update(units(_sums(enc)))
    return _U


def sums(enc):
    T = _sums(enc)
    return {i: dict(t, study=label(enc)[i]) for i, t in T.items()}


def section(i, enc, split=True):
    return dict(_section(i, enc, split), study=label(enc)[i])


if __name__ == "__main__":
    home.sums, home.section = sums, section             # near.py and gap.py read sections through these two
    enc = "uni2h_56"
    if sys.argv[1] == "gap":
        import gap
        S = [section(i, enc) for i in home.IDS]
        gap.thirds(S, home.X, False)
        rows = gap.run(S)
        t = gap.table(rows)
        Path(sys.argv[2]).write_text(json.dumps(dict(metrics=gap.metrics(t), table=t, rows=rows)))
        print(gap.metrics(t))
    elif sys.argv[1] == "nearnew":
        import confirm
        import near
        import surface
        T = _sums(enc)
        home.sums, home.section = lambda e: T, lambda i, e: confirm.new_section(i, e)
        near.patch_cells = lambda i, e: surface.patch_cells(i, e, confirm.NEW)
        home.IDS = json.loads((confirm.NEW / "gate.json").read_text())["keep"]
        first, step = int(sys.argv[3]), int(sys.argv[4])
        Path(sys.argv[2]).write_text(json.dumps(near.run(enc, home.IDS[first::step], log=lambda *a, **k: print(a[0]))))
    else:
        import near
        first, step = int(sys.argv[3]), int(sys.argv[4])
        Path(sys.argv[2]).write_text(json.dumps(near.run(enc, home.IDS[first::step])))
