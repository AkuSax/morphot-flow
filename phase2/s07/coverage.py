"""Overlay the exact B1 kept rectangles on the s06 vote grid without extrapolation."""
import json
import re
from pathlib import Path
import numpy as np
from phase2.s06.geometry.core import confident, PARAMS

ROOT = Path("local/phase2")
HERE = Path(__file__).resolve().parent


def fractions(x,y,field):
    # Work in tenths of a micrometre. Lattice edges are exact.
    known = high = 0
    for i in range(x//1000,(x+543)//1000+1):
        for j in range(y//1000,(y+543)//1000+1):
            a = (min(x+544,(i+1)*1000)-max(x,i*1000)) * (min(y+544,(j+1)*1000)-max(y,j*1000))
            if (i,j) in field:
                known += a
                if field[i,j]>5:
                    high += a
    return known/544**2,high/544**2


def run():
    assert PARAMS["tile_um"]==100
    codes = json.loads((ROOT/"b1-s01/evidence_codes_private.json").read_text())
    rows = json.loads((HERE.parent/"s06/cohorts.json").read_text())["samples"]
    out = {}
    for r in rows:
        if r["group"]!="primary":
            continue
        code = r["code"]
        sample, = [k for k,v in codes.items() if v==code]
        with np.load(ROOT/f"s06/geometry/samples/{code}.tiles.npz") as f:
            data = {k[5:]:f[k] for k in f.files if k.startswith("vote_")}
        mask = confident(data)
        field = {(int(i),int(j)):v for i,j,v in zip(data["tx"][mask],data["ty"][mask],data["mag"][mask])}
        assert len(field)==r["n"] and sum(v>5 for v in field.values())==r["over5"]
        path = ROOT/"b1-s01/vm/run1"/sample/"row_ids.txt"
        values = []
        for line in path.read_text().splitlines():
            x,y = map(int,re.fullmatch(re.escape(sample)+r":x(\d+):y(\d+):s256",line).groups())
            assert x%256==y%256==0
            values.append(fractions(x//256*544,y//256*544,field))
        out[code] = np.array(values)
    assert len(out)==15
    out["all"] = np.concatenate(list(out.values()))
    assert len(out["all"])==28517
    return {code:dict(tiles=len(a),fully_covered=int(sum(a[:,0]==1)),no_coverage=int(sum(a[:,0]==0)),
                      mean_coverage=a[:,0].mean(),mean_high_area=a[:,1].mean(),
                      any_high=int(sum(a[:,1]>0)),all_high=int(sum(a[:,1]==1))) for code,a in out.items()}


if __name__=="__main__":
    (HERE/"coverage.json").write_text(json.dumps(run(),indent=2)+"\n")
