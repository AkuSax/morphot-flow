"""The learned prior and the choice of regions with the features of another encoder. Written after H21 and H22 were read, so not a test.

python other_encoders.py ENC halves OUT PART N              as in shift.py and region.py, whose code it runs
python other_encoders.py ENC learn OUT UNIT_NUMBER          0 to 14: without that HEST unit; 15: from all units, for the new sections
python other_encoders.py ENC shift hest|new OUT PART N
python other_encoders.py ENC scales OUT                     best scales on HEST, for the new sections and for the regions
python other_encoders.py ENC region hest|new OUT PART N
python other_encoders.py report RESULT.json ENC=OUT ...

OUT holds halves/, learned/, shift_hest/, shift_new/, region_hest/, region_new/ and scales.json. Everything but the features and the scales stays as in the tests.
"""
import json
import sys
from pathlib import Path

import numpy as np

import confirm
import home
import region
import shift
from final import new_ids
from stats import units


def use(enc):
    shift.ENC = enc
    load = lambda i: ((confirm.new_section(i, enc) if i not in home.IDS else home.section(i, enc)), None)
    shift.load = region.load = load
    shift.frozen = lambda *a: None                                   # the guard belongs to the frozen runs


def report(result, jobs):
    res = {}
    for job in jobs:
        enc, out = job.split("=")
        pen, res[enc] = json.loads((Path(out) / "scales.json").read_text()), {}
        for kind, ids in (("hest", home.IDS), ("new", new_ids())):
            R = shift.rows(Path(out) / f"shift_{kind}", ids)
            if kind == "hest":                                       # every unit gets the scales that are best on the others
                best = {a: {u: int(np.mean([r[3][a] for r in R if a in r[3] and r[0] != u], 0).argmax()) for u in {r[0] for r in R}} for a in pen}
            else:
                best = {a: {u: k for u in {r[0] for r in R}} for a, k in pen.items()}
            t = {a: shift.average([(u, p, i, float(v[a][best[a][u]])) for u, p, i, v in R if a in v]) for a in pen}
            us = sorted(t["within"])
            v = {a: np.array([x[u] for u in us]) for a, x in t.items() if set(x) == set(us)}
            g = (v["within"] - v["public"]).mean()
            q = region.table(Path(out) / f"region_{kind}", ids)
            w = {a: np.array([x[u] for u in us]) for a, x in q.items()}
            res[enc][kind] = dict(units=len(us), closes={a: float((x - v["public"]).mean() / g) for a, x in v.items()}, wins=int((v["both_300"] > v["ridge_300"]).sum()), p=shift.signflip(v["both_300"] - v["ridge_300"]),
                                  regions={a: float((x - v["public"]).mean() / g) for a, x in w.items() if a.startswith("4x75")}, region_wins=int((w["4x75|chosen|both"] > w["4x75|random|both"]).sum()),
                                  region_p=shift.signflip(w["4x75|chosen|both"] - w["4x75|random|both"]))
            c = res[enc][kind]
            print(enc, kind, {a: round(c["closes"][a], 3) for a in ("ridge_300", "features_300", "genes_300", "both_300")}, c["wins"], round(c["p"], 4), {a[5:]: round(x, 3) for a, x in c["regions"].items() if a.endswith("both") or "random" in a}, c["region_wins"])
    Path(result).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "report":
        report(a[1], a[2:])
        sys.exit()
    use(a[0])
    if a[1] == "halves":
        shift.half_sums(Path(a[2]) / "halves", int(a[3]), int(a[4]))
    elif a[1] == "learn":
        us, k = sorted(set(units(home.sums(a[0])).values())), int(a[3])
        (Path(a[2]) / "learned").mkdir(parents=True, exist_ok=True)
        shift.learn(Path(a[2]) / "halves", Path(a[2]) / f"learned/{k}.npz", (us + ["none"])[k])
    elif a[1] == "shift":
        shift.run(a[2], Path(a[3]) / "learned", Path(a[3]) / f"shift_{a[2]}", int(a[4]), int(a[5]))
    elif a[1] == "scales":
        (Path(a[2]) / "scales.json").write_text(json.dumps(shift.report(Path(a[2]) / "shift_hest")))
    elif a[1] == "region":
        s = json.loads((Path(a[3]) / "scales.json").read_text())
        region.SCALE = {n: shift.SCALES[s[f"{n}_300"]] for n in ("both", "ridge")}
        region.run(a[2], Path(a[3]) / "learned", Path(a[3]) / f"region_{a[2]}", int(a[4]), int(a[5]))
