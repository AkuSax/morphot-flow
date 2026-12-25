"""Compare two result files record by record and print every mismatch. Format: README.md.

    ./run.ps1 python -m explore.v2.phase_b.verify.compare_runs MINE.json OTHER.json
    ./run.ps1 python -m explore.v2.phase_b.verify.compare_runs MINE.json --pilot local/review/ne08-b1

--pilot reads the earlier NE08 run (ridge, all cells, V-optimal and random) and compares that subset only.
Exit code 1 on any mismatch.
"""
import json
import sys
from pathlib import Path

TOL = 1e-6


def key(r):
    return r["predictor"], int(r["direction"]), r["arm"], r["design"], r.get("counts", "all")


def index(records):
    out = {}
    for r in records:
        if key(r) in out:
            raise SystemExit(f"duplicate record {key(r)}")
        out[key(r)] = r
    return out


def pilot(folder):
    folder = Path(folder)
    plan = json.loads((folder / "placement.json").read_text())["sections"][0]
    assert plan["id"] == "NE08"
    records = []
    for predictor in ("lora", "frozen"):
        for half in (0, 1):
            run = json.loads((folder / f"{predictor}-{half}.json").read_text())
            direction = plan["plan"]["directions"][half]
            los = direction["candidate_lo_um"]
            base = dict(predictor=predictor, direction=half, counts="all")
            records.append(dict(base, arm="public", design="none", windows=[], cells=[], status="ok", **run["public"]))
            for r in run["records"]:
                chosen = direction["vopt"] if r["arm"] == "vopt" else direction["random"][r["draw"] - 1]
                records.append(dict(base, arm="ridge", design="vopt" if r["arm"] == "vopt" else f"random:{r['draw'] - 1}",
                                    windows=[los[j] for j in chosen], cells=r["cells"], status=r["status"], raw=r["raw"], corrected=r["corrected"]))
    return records


def main(mine, other, subset):
    a, b = index(mine), index(other)
    mismatches, worst, numbers = [], {"raw": 0.0, "corrected": 0.0}, 0
    if subset:
        a = {k: v for k, v in a.items() if k in b or (k[4] == "all" and k[2] in ("public", "ridge") and k[3] != "density")}
    for k in sorted(set(a) | set(b)):
        if k not in a or k not in b:
            mismatches.append(f"{k}: only in the {'first' if k in a else 'second'} file")
            continue
        x, y = a[k], b[k]
        for field in ("windows", "cells", "status"):
            if x[field] != y[field]:
                note = " (same windows, another order)" if field == "windows" and sorted(x[field]) == sorted(y[field]) else ""
                mismatches.append(f"{k} {field}: {x[field]} != {y[field]}{note}")
        for field in ("raw", "corrected"):
            u, v = x[field], y[field]
            if u is None or v is None:
                if u != v:
                    mismatches.append(f"{k} {field}: {u} != {v}")
                continue
            numbers += 1
            worst[field] = max(worst[field], abs(u - v))
            if not abs(u - v) <= TOL:
                mismatches.append(f"{k} {field}: {u!r} != {v!r} (difference {u - v:.3g})")
    for line in mismatches:
        print(line)
    print(f"records {len(a)} and {len(b)}, scores compared {numbers}, mismatches {len(mismatches)}, "
          f"largest difference raw {worst['raw']:.2e}, corrected {worst['corrected']:.2e}")
    return 1 if mismatches else 0


if __name__ == "__main__":
    args = sys.argv[1:]
    mine = json.loads(Path(args[0]).read_text())["records"]
    if len(args) == 3 and args[1] == "--pilot":
        raise SystemExit(main(mine, pilot(args[2]), True))
    if len(args) != 2:
        raise SystemExit(__doc__)
    raise SystemExit(main(mine, json.loads(Path(args[1]).read_text())["records"], False))
