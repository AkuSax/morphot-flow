"""Plan balanced training draws without reading measurements."""
from itertools import combinations, product
from math import comb
from random import Random


def plan(ipf, controls, development, final, *, draws=5, seed=0):
    """Return counts and nested draws. Never relax an infeasible split."""
    groups = []
    for ids in (ipf, controls, development, final):
        if isinstance(ids, str):
            raise ValueError("Supply donor lists")
        ids = tuple(ids)
        if any(not isinstance(x, str) or not x.strip() or x != x.strip() for x in ids):
            raise ValueError("Invalid donor ID")
        if len(set(ids)) != len(ids):
            raise ValueError("Duplicate donor")
        groups.append(set(ids))
    cases, healthy, dev, test = groups
    if cases & healthy or dev & test:
        raise ValueError("Donor overlap")
    for group in (dev, test):
        if len(group) != 4 or any(len(group & g) != 2 for g in (cases, healthy)):
            raise ValueError("Reserve two donors per diagnosis in each evaluation group")
    if type(draws) is not int or draws < 1:
        raise ValueError("Invalid draw count")
    pools = [sorted(g - dev - test) for g in (cases, healthy)]
    a, b = map(len, pools)
    n4 = comb(a, 2) * comb(b, 2)
    n8 = comb(a, 4) * comb(b, 4)
    result = dict(four=n4, eight=n8, nested=n8 * 36, feasible=False, draws=[])
    if not n8 or n4 < draws:
        return result
    rng = Random(seed)
    options = list(product(*(combinations(g, 2) for g in pools)))
    for pair in rng.sample(options, draws):
        small = pair[0] + pair[1]
        extra = [x for g in pools for x in rng.sample(sorted(set(g) - set(small)), 2)]
        result["draws"].append((small, small + tuple(extra)))
    result["feasible"] = True
    return result

def main():
    """Print aggregate readiness only. Keep donor IDs out of logs."""
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    data = json.loads(args.manifest.read_text(encoding="utf-8-sig"))
    result = plan(**data)
    result["selected_draw_count"] = len(result.pop("draws"))
    print(json.dumps(result, sort_keys=True))
    return 0 if result["feasible"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
