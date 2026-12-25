"""NE08 on the old cache against local/review/ne08-b1: ridge, V-optimal and 20 random, both predictors. Prints and returns the largest difference."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]


def difference(folder, tolerance=None, i="NE08"):
    worst = 0
    for p in ("lora", "frozen"):
        new = json.loads((Path(folder) / f"{i}.{p}.json").read_text(encoding="utf-8"))
        for h in (0, 1):
            old, d = json.loads((ROOT / f"local/review/ne08-b1/{p}-{h}.json").read_text()), new["directions"][h]
            assert old["genes"] == d["genes"], (p, h, "genes")
            get = {(r["arm"], r["design"]): r for r in d["records"] if r["mode"] == "all"}
            pairs = [(old["public"], get["public", "public"])]
            for r in old["records"]:
                n = get["ridge", "vopt" if r["arm"] == "vopt" else f"random{r['draw'] - 1}"]
                assert (r["cells"], r["transcripts"], r["status"]) == (n["cells"], n["transcripts"], n["status"]), (p, h, r["draw"])
                pairs.append((r, n))
            worst = max(worst, *(abs(a[k] - b[k]) for a, b in pairs for k in ("raw", "corrected")))
    assert tolerance is None or worst < tolerance, worst
    return worst


def summary(folder, i="NE08"):
    """Section means of every arm, design and count mode, with statuses. Development numbers, old cache."""
    import numpy as np
    out = dict(scope="NE08 on the old cache; development only, no gate decision", difference_to_ne08_b1=difference(folder))
    for p in ("lora", "frozen"):
        d = json.loads((Path(folder) / f"{i}.{p}.json").read_text(encoding="utf-8"))
        x = out[p] = dict(seconds=d["seconds"], peak_mb=d["peak_mb"], missing_designs=d["missing_designs"], options=d["options"], code=d["code"],
                          directions=[{k: q[k] for k in ("half", "genes", "targets", "side_cells", "m", "few_cells", "few_genes")} for q in d["directions"]])
        for part, where in (("cells", d["directions"]), ("tiles", d["tiles"].get("directions", []))):
            group = {}
            for q in where:
                for r in q["records"]:
                    g = "random" if r["design"].startswith("random") else r["design"]
                    group.setdefault(f"{r['arm']}, {g}, {r['mode']}", {}).setdefault(q["half"], []).append(r)
            x[part] = {k: dict(corrected=float(np.mean([np.mean([r["corrected"] for r in v]) for v in h.values()])), raw=float(np.mean([np.mean([r["raw"] for r in v]) for v in h.values()])),
                               status={s: sum(r["status"] == s for v in h.values() for r in v) for s in ("fitted", "zero", "failed", "public")}) for k, h in group.items()}
        x["tiles_note"] = d["tiles"].get("skipped")
    return out


if __name__ == "__main__":
    import sys
    print(difference(sys.argv[1], 1e-6))
    if len(sys.argv) > 2:
        Path(sys.argv[2]).write_text(json.dumps(summary(sys.argv[1]), indent=1, allow_nan=False), encoding="utf-8")
