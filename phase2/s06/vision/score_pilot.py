"""Score s06 vision-pilot judgments against the sealed key, using PILOT_CRITERIA.md as frozen.

    python phase2/s06/vision/score_pilot.py KEY.json [REVIEWER ...]

Reads phase2/s06/machine_judgments/pilot/<reviewer>/raw.jsonl (never modified) and writes
phase2/s06/machine_judgments/pilot/<reviewer>/score.json plus baselines.json.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
MJ = ROOT / "phase2/s06/machine_judgments/pilot"


def load(path):
    rows, bad = {}, 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            r = json.loads(line)
            if not isinstance(r,dict) or r.get("correspondence") not in ("match","no_match","uncertain"):
                raise ValueError("Invalid judgment")
            if r["file"] in rows:
                raise ValueError("Duplicate judgment")
            rows[r["file"]] = r
        except (json.JSONDecodeError, KeyError):
            bad += 1
    return rows, bad


def dist(a, b):
    return float(np.hypot(a[0] - b[0], a[1] - b[1]))


def metrics(items, verdict, coords):
    """verdict: item -> 'match'|'no_match'|'uncertain'|None ; coords: item -> tx xy or None."""
    by = {c: [i for i in items if i["condition"] == c] for c in "GCDM"}
    acc = {c: sum(verdict.get(i["item"]) == "match" for i in v) for c, v in by.items()}
    rej = {c: sum(verdict.get(i["item"]) == "no_match" for i in v) for c, v in by.items()}
    abst = {c: len(by[c]) - acc[c] - rej[c] for c in by}
    g_err = [dist(coords[i["item"]], i["tx_truth_um"]) for i in by["G"] if coords.get(i["item"])]
    g_ctr = [dist((10, 10), i["tx_truth_um"]) for i in by["G"] if coords.get(i["item"])]
    all_err = [dist(coords[i["item"]], i["tx_truth_um"]) for i in items
               if i["condition"] in "GC" and coords.get(i["item"])]
    return dict(accept=acc, reject=rej, abstain=abst,
                false_accept_neg=acc["D"] + acc["M"], accept_pos=acc["G"] + acc["C"],
                g_tx_coord_n=len(g_err),
                g_tx_coord_median_err_um=float(np.median(g_err)) if g_err else None,
                g_centre_baseline_median_err_um=float(np.median(g_ctr)) if g_ctr else None,
                pos_tx_coord_median_err_um=float(np.median(all_err)) if all_err else None)


def criteria(m, receipt_ok):
    p = dict(P1=receipt_ok >= 31, P2=m["false_accept_neg"] <= 2, P3=m["accept_pos"] >= 10,
             P4=m["accept"]["D"] <= 1, P5=m["accept"]["G"] >= 5)
    e, c = m["g_tx_coord_median_err_um"], m["g_centre_baseline_median_err_um"]
    coords_reliable = e is not None and e <= 2.5 and e < c
    return p, all(p.values()), coords_reliable


def score(key_path, reviewer):
    key = json.loads(Path(key_path).read_text(encoding="utf-8"))
    items = key["items"]
    renders = {r["file"]: r for r in key["renders"][reviewer]}
    rows, bad = load(MJ / reviewer / "raw.jsonl")
    if bad or set(rows)-set(renders): raise ValueError('Invalid or unknown rows')
    verdict, coords, receipt_ok, per = {}, {}, 0, []
    for f, r in renders.items():
        j = rows.get(f)
        it = next(i for i in items if i["item"] == r["item"])
        ok = bool(j) and str(j.get("receipt", "")).strip().upper() == r["token"]
        receipt_ok += ok
        v = j.get("correspondence") if j else None
        verdict[r["item"]] = v
        tx = j.get("tx_center_um") if j else None
        coords[r["item"]] = tx if isinstance(tx, list) and len(tx) == 2 else None
        per.append(dict(item=r["item"], condition=it["condition"], expected=it["expected"], verdict=v,
                        receipt_ok=ok, confidence=j.get("confidence") if j else None,
                        usable=j.get("usable") if j else None,
                        tx_err_um=round(dist(coords[r["item"]], it["tx_truth_um"]), 2) if coords[r["item"]] else None,
                        centre_err_um=round(dist((10, 10), it["tx_truth_um"]), 2)))
    m = metrics(items, verdict, coords)
    p, passed, reliable = criteria(m, receipt_ok)
    out = dict(reviewer=reviewer, lines=len(rows), unparsable_lines=bad, missing=len(set(renders) - set(rows)),
               receipt_ok=receipt_ok, metrics=m, criteria=p, pilot_pass=passed, coords_reliable=reliable,
               per_item=sorted(per, key=lambda x: x["item"]))
    (MJ / reviewer / "score.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def baselines(key_path):
    items = json.loads(Path(key_path).read_text(encoding="utf-8"))["items"]
    res = {}
    for name, v, c in (("always_match_centre", "match", [10.0, 10.0]), ("always_no_match", "no_match", None)):
        m = metrics(items, {i["item"]: v for i in items}, {i["item"]: c for i in items})
        p, passed, rel = criteria(m, 32)
        res[name] = dict(metrics=m, criteria=p, pilot_pass=passed, coords_reliable=rel)
    (MJ / "baselines.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res


if __name__ == "__main__":
    kp = sys.argv[1]
    b = baselines(kp)
    print(json.dumps({k: (v["pilot_pass"], v["metrics"]["accept"]) for k, v in b.items()}))
    for rv in sys.argv[2:]:
        s = score(kp, rv)
        print(json.dumps({k: s[k] for k in ("reviewer", "lines", "missing", "receipt_ok", "criteria",
                                             "pilot_pass", "coords_reliable")}))
        print(json.dumps(s["metrics"]))

