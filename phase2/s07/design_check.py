"""Run from the repository root with ./run.ps1 python -m phase2.s07.design_check."""
import json
import hashlib
from itertools import combinations, product
from collections import defaultdict
from pathlib import Path
import numpy as np
from phase2.s06.audit.frame import tma5_rows, ORIGINAL_MANIFEST, TMA5_MAP
from phase2.s06.audit.score import score, aggregate

HERE = Path(__file__).resolve().parent
CODES = ORIGINAL_MANIFEST.parent / "evidence_codes_private.json"
FIELDS = HERE.parent / "s06/cohorts.json"


def pairs(values, labels):
    groups = [np.flatnonzero(labels == g) for g in ("IPF", "Control")]
    picks = np.array([a+b for a,b in product(*(combinations(g,4) for g in groups))])
    subsets = np.array([a+b for a,b in product(combinations(range(4),2),combinations(range(4,8),2))])
    eight = values[picks]
    delta = eight[:,subsets].mean(axis=2) - eight.mean(axis=1)[:,None,:]
    return delta.reshape(-1, values.shape[1])


def summarize(x):
    return dict(min=float(x.min()),max=float(x.max()),mean=float(x.mean()),
                median_abs=float(np.median(abs(x))),p95_abs=float(np.percentile(abs(x),95)))


def run():
    read = lambda p: json.loads(p.read_text(encoding="utf-8"))
    field = {r["code"]:r for r in read(FIELDS)["samples"] if r["group"]!="other"}
    codes = read(CODES)
    rows = [(codes[s["sample"]],s) for s in read(ORIGINAL_MANIFEST)["samples"]]
    rows += [(f"extra{i}",r) for i,r in enumerate(tma5_rows())]
    result = {}
    for size in (13,19):
        donors = defaultdict(list)
        labels = {}
        for key,s in rows:
            if key not in field or (size==13 and key.startswith("extra")):
                continue
            r = field[key]
            d = s["donor"]
            assert r["diagnosis"]==s["diagnosis"]==labels.setdefault(d,s["diagnosis"])
            assert 0<=r["over5"]<=r["n"] and r["n"]>0
            donors[d].append([r["over5"]/r["n"],float(key.startswith("extra"))])
        assert len(donors)==size
        assert sum(map(len,donors.values()))==size+2
        values = np.array([np.mean(v,axis=0) for v in donors.values()])
        groups = np.array(list(labels.values()))
        delta = pairs(values,groups)
        result[size] = dict(nested_pairs=len(delta),risk_difference=summarize(delta[:,0]),
                            tma5_difference=summarize(delta[:,1]),
                            group_mean={g:float(values[groups==g,0].mean()) for g in np.unique(groups)},
                            two_panels=all(sum(groups==g)>=8 for g in ("Control","IPF")))
    result["audit"]=aggregate(score())
    result["sha256"]={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in (CODES,ORIGINAL_MANIFEST,TMA5_MAP,FIELDS)}
    return result


if __name__=="__main__":
    (HERE/"design_check.json").write_text(json.dumps(run(),indent=2)+"\n",encoding="utf-8")
