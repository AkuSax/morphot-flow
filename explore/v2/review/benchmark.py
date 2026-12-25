"""Make two disjoint review contexts. Keep the key with the coordinator."""
import argparse
import math
import random
from .harness import ROOT, HERE, read, require, save


def build(out, seed):
    cases = read(HERE / "cases.json")
    require(len({c["id"] for c in cases}) == len(cases) == 6, "six pairs")
    rng = random.Random(seed)
    groups, key = [[], []], {}
    for c in cases:
        require(c["evidence"] in (ROOT / c["source"]).read_text(encoding="utf8"), c["id"])
        require(c["clean"] != c["altered"], "identical passages")
        side = rng.randrange(2)
        for altered in (False, True):
            token = f"{rng.getrandbits(64):016x}"
            groups[side ^ altered].append(dict(token=token, passage=c["altered" if altered else "clean"],
                source=c["source"], locator=c["locator"], evidence=c["evidence"]))
            key[token] = dict(id=c["id"], altered=altered, source=c["source"])
    out.mkdir(parents=True, exist_ok=False)
    for name, group in zip(("a", "b"), groups):
        rng.shuffle(group)
        save(out / f"{name}.json", group)
    save(out / "key.json", key)


def score(key, answers):
    require(set(key) == set(answers), "missing or extra answers")
    totals = dict(found=0, false_alarms=0, unsupported_edits=0, regressions=0,
                  author_minutes=0, cost=0, missed=[])
    for token, truth in key.items():
        answer = answers[token]
        flag = answer["error"]
        require(type(flag) is bool, "error flag")
        if truth["altered"]:
            if flag and answer.get("source") == truth["source"]:
                totals["found"] += 1
            else:
                totals["missed"].append(truth["id"])
        elif flag:
            totals["false_alarms"] += 1
        for field in ("unsupported_edits", "regressions", "author_minutes", "cost"):
            value = answer[field]
            require(type(value) in (int, float) and math.isfinite(value) and value >= 0, field)
            if field in ("unsupported_edits", "regressions"):
                require(type(value) is int, field)
            totals[field] += value
    return totals


if __name__ == "__main__":
    from pathlib import Path
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--seed", type=int, default=20261224)
    parser.add_argument("--answers", type=Path)
    args = parser.parse_args()
    if args.answers:
        print(score(read(args.out / "key.json"), read(args.answers)))
    else:
        build(args.out, args.seed)
