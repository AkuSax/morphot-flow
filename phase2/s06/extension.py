"""Optional exact cohort screen. Use only after a prospective amendment."""
import json
from collections import defaultdict
from pathlib import Path
from .sensitivity import miss


def plan(frame, first, seed, n=7):
    import random
    rng = random.Random(seed)
    by = defaultdict(list)
    for row in frame:
        by[row["sample"]].append(row["code"])
    if len(by)!=30 or len(first)!=60 or len({c for cs in by.values() for c in cs})!=360:
        raise ValueError("Unexpected frame")
    result = []
    for k,cs in sorted(by.items()):
        rest = sorted(set(cs)-set(first))
        if len(cs)!=12 or len(rest)!=10 or not 2<=n<=12:
            raise ValueError("Invalid allocation")
        result.extend(rng.sample(rest,n-2))
    rng.shuffle(result)
    return result


if __name__=="__main__":
    import sys
    if sys.argv[1:]:
        raise SystemExit("Analysis only. No extension authorized.")
    out = {n:{str(s):miss(3,n,s) for s in (1,.95,.9,.8,.7)} for n in range(2,13)}
    Path(__file__).with_name("extension.json").write_text(json.dumps(out,indent=2)+"\n")
