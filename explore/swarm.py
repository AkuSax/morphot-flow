"""Hypothesis funnel. State lives in cards/*.json, never in a chat. See README.md.

python -m explore.swarm board                    one-screen status, cheapest thing to read first
python -m explore.swarm next [K]                 K cards to work on: best scores plus one random pick
python -m explore.swarm brief ID scout|prober|skeptic   the whole prompt for one worker
python -m explore.swarm set ID field=value ...   edit a card before it is frozen
python -m explore.swarm freeze ID                lock claim, probe and pass rule before any result exists
python -m explore.swarm record ID [RUN]          read results/RUN.json and apply the frozen rule
python -m explore.swarm spend ID ROLE TOKENS     log worker tokens
python -m explore.swarm sham ID                  coordinator only: make a blinded shuffled-label run
python -m explore.swarm confirm ID P             log one sealed-data test under online FDR control
"""
import hashlib
import json
import math
import operator
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CARDS, RESULTS = HERE / "cards", HERE / "results"
PRIVATE = HERE.parent / "local/explore"  # ignored by Git
LEDGER = HERE / "ledger.jsonl"
OPS = {">=": operator.ge, "<=": operator.le, ">": operator.gt, "<": operator.lt}
LOCKED = ("claim", "probe", "pass")
STAGES = ("idea", "scouted", "frozen", "survived", "killed", "confirmed", "parked")
FDR, ROUND_TOKENS = 0.10, 1_000_000


def load(i):
    return json.loads((CARDS / f"{i}.json").read_text(encoding="utf-8"))


def save(c):
    if c["stage"] not in STAGES:
        raise ValueError(f"unknown stage {c['stage']}")
    (CARDS / f"{c['id']}.json").write_text(json.dumps(c, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def cards():
    return [load(p.stem) for p in sorted(CARDS.glob("*.json"))]


def digest(c):
    return hashlib.sha256(json.dumps({k: c[k] for k in LOCKED}, sort_keys=True).encode()).hexdigest()[:16]


def log(**row):
    with LEDGER.open("a", encoding="utf-8") as f:
        f.write(json.dumps(dict(time=time.strftime("%Y-%m-%dT%H:%M:%S"), **row)) + "\n")


def ledger(kind):
    if not LEDGER.exists():
        return []
    rows = [json.loads(x) for x in LEDGER.read_text(encoding="utf-8").splitlines() if x]
    return [r for r in rows if r["kind"] == kind]


def score(c):
    """Expected value per 100k tokens. A rough sort key, not a forecast."""
    return c["p"] * c["novelty"] * c["value"] / max(c["ktokens"], 10) * 100


def pick(k, rng=random):
    """Agents rank ideas poorly, so one slot in every pick is random."""
    live = sorted((c for c in cards() if c["stage"] in ("idea", "scouted")), key=score, reverse=True)
    top, rest = live[:max(k - 1, 1)], live[max(k - 1, 1):]
    return top + (rng.sample(rest, 1) if rest and k > 1 else [])


def judge(c, metrics):
    """Apply the frozen rule. A missing or non-finite metric fails."""
    out = []
    for r in c["pass"]:
        v = metrics.get(r["metric"])
        ok = isinstance(v, (int, float)) and math.isfinite(v) and OPS[r["op"]](v, r["value"])
        out.append((bool(ok), f"{r['metric']} {r['op']} {r['value']}: got {v}"))
    return out


def lond(p_values, alpha=FDR):
    """LOND online FDR (Javanmard and Montanari). Valid for independent or positively dependent p."""
    out, hits = [], 0
    for t, p in enumerate(p_values, 1):
        level = alpha * 6 / (math.pi ** 2 * t ** 2) * (hits + 1)
        hit = p <= level
        hits += hit
        out.append((level, hit))
    return out


def brief(i, role):
    c = load(i)
    rules = "; ".join(f"{r['metric']} {r['op']} {r['value']}" for r in c["pass"])
    head = f"Card {i}: {c['title']}\nClaim: {c['claim']}\nIf true: {c['payoff']}\n"
    if role == "scout":
        return head + (
            f"Closest work known: {c['prior']}\n"
            "Task: try to show this is already done. At most 6 searches and 3 page reads. Report the closest "
            "paper, exactly what it takes, and what is left. Name pages you could not read. "
            f"Write explore/results/{i}.scout.md (at most 200 words, with links). Return at most 80 words: "
            "novelty 0 to 1, closest paper, one risk.")
    if role == "prober":
        if c["stage"] != "frozen":
            raise SystemExit(f"{i} is {c['stage']}; freeze it first")
        run = c.get("run", i)
        return head + (
            f"Probe: {c['probe']}\nPass rule (frozen, do not edit): {rules}\nRun name: {run}\n"
            f"Task: write explore/probes/{i}.py, at most 150 lines, using explore/data.py with run='{run}'. "
            f"Save explore/results/{run}.json as {{\"metrics\": {{...}}, \"notes\": \"...\"}} with every metric in the rule. "
            "Add one negative control. Report all valid results regardless of outcome; a clean null is a full success. "
            "Never read other cards or tune until it passes. Return at most 100 words: metrics, one caveat, one deviation.")
    if role == "skeptic":
        return head + (
            f"Probe: {c['probe']}\nPass rule: {rules}\nCode: explore/probes/{i}.py. "
            f"Result: explore/results/{c.get('run', i)}.json.\n"
            "Task: find the most likely boring explanation (leakage, shared slide, spillover, depth, tuning) and run the "
            f"one test that would expose it. Write explore/results/{i}.skeptic.md (at most 200 words). "
            "Return at most 80 words: verdict holds, weaker or broken, with the number that decides it.")
    raise SystemExit("role is scout, prober or skeptic")


def main(a):
    cmd = a[0] if a else "board"
    if cmd == "board":
        spent = sum(r["tokens"] for r in ledger("spend"))
        print(f"tokens logged {spent:,} (round cap {ROUND_TOKENS:,}) | sealed tests {len(ledger('confirm'))}")
        for c in sorted(cards(), key=lambda c: (STAGES.index(c["stage"]), -score(c))):
            print(f"{c['id']} {c['stage']:<9} {score(c):5.1f}  {c['title'][:70]}" + (f"  [{c['verdict'][:60]}]" if c.get("verdict") else ""))
    elif cmd == "next":
        for c in pick(int(a[1]) if len(a) > 1 else 4):
            print(f"{c['id']} {c['stage']:<8} {score(c):5.1f}  {c['title']}  -> {'scout' if c['stage'] == 'idea' else 'freeze, then prober'}")
    elif cmd == "brief":
        print(brief(a[1], a[2]))
    elif cmd == "set":
        c = load(a[1])
        for kv in a[2:]:
            k, v = kv.split("=", 1)
            if k in LOCKED and c.get("sha"):
                raise SystemExit(f"{k} is frozen on {a[1]}; open a new card instead")
            try:
                c[k] = json.loads(v)
            except json.JSONDecodeError:
                c[k] = v
        save(c)
    elif cmd == "freeze":
        c = load(a[1])
        run = c.get("run", c["id"])
        if (RESULTS / f"{run}.json").exists():
            raise SystemExit("a result already exists; freezing now would be post hoc")
        if not c["pass"]:
            raise SystemExit("no pass rule")
        c.update(stage="frozen", sha=digest(c))
        save(c)
        log(kind="freeze", id=c["id"], sha=c["sha"])
        print(c["id"], "frozen", c["sha"])
    elif cmd == "record":
        c = load(a[1])
        run = a[2] if len(a) > 2 else c.get("run", c["id"])
        if c.get("sha") != digest(c):
            raise SystemExit("card changed after freezing")
        rows = judge(c, json.loads((RESULTS / f"{run}.json").read_text(encoding="utf-8"))["metrics"])
        won = all(ok for ok, _ in rows)
        for ok, line in rows:
            print("PASS" if ok else "FAIL", line)
        sham = PRIVATE / "sham.json"
        is_sham = sham.exists() and run in json.loads(sham.read_text())
        log(kind="result", id=c["id"], run=run, passed=won, sham=is_sham)
        if is_sham:
            print("SHAM RUN:", "FALSE POSITIVE. Stop and find out why." if won else "correctly null")
            return
        c.update(stage="survived" if won else "killed", verdict="; ".join(line for ok, line in rows if not ok) or "all rules met")
        save(c)
        print(c["id"], c["stage"])
    elif cmd == "spend":
        log(kind="spend", id=a[1], role=a[2], tokens=int(a[3]))
    elif cmd == "sham":
        PRIVATE.mkdir(parents=True, exist_ok=True)
        f = PRIVATE / "sham.json"
        have = json.loads(f.read_text()) if f.exists() else []
        run = f"{a[1]}-{random.randrange(16 ** 4):04x}"
        f.write_text(json.dumps(have + [run]))
        print("blinded run name:", run)
    elif cmd == "confirm":
        c = load(a[1])
        if c["stage"] != "survived":
            raise SystemExit("only surviving cards may touch sealed data")
        past = [r["p"] for r in ledger("confirm")]
        level, hit = lond(past + [float(a[2])])[-1]
        log(kind="confirm", id=c["id"], p=float(a[2]), level=level, passed=hit)
        c.update(stage="confirmed" if hit else "killed", verdict=f"sealed p {a[2]} against level {level:.4f}")
        save(c)
        print(c["verdict"], "->", c["stage"])
    else:
        print(__doc__)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1:])
