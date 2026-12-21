"""Prepare an isolated data packet for a second, independent reader. No distribution."""
import hashlib
import json
from pathlib import Path
import random
import secrets
import shutil
from .audit.frame import AUDIT_ROOT as SOURCE
from .ui.session import load_queue,load_practice

DEST = SOURCE.parent/"second_reader"


def prepare():
    if DEST.exists():
        raise FileExistsError("Preserve the existing review packet")
    q = load_queue(SOURCE,"reduced")
    dest = DEST/"overlays"
    dest.mkdir(parents=True)
    seed = secrets.randbits(63)
    rng = random.Random(seed)
    items = list(q.items)
    # Preserve repeat gaps by reversing the entire queue.
    items.reverse()
    out = []
    link = {}
    for row in items:
        token = f"{rng.getrandbits(80):020x}"
        link[token] = row.item
        shutil.copyfile(SOURCE/row.png,dest/(token+".png"))
        out.append(dict(item=token,png=f"overlays/{token}.png"))
    path = DEST/"queue_reduced.json"
    data = json.loads((SOURCE/path.name).read_text())
    data["items"] = out
    path.write_text(json.dumps(data,indent=1))
    rec = dict(mode="reduced",n_items=len(out),queue_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (DEST/"build_receipt.json").write_text(json.dumps(dict(queues=[rec])))
    (DEST/"practice").mkdir()
    for p in [Path("practice/practice.json")]+[Path(x.png) for x in load_practice(SOURCE)]:
        shutil.copyfile(SOURCE/p,DEST/p)
    with (SOURCE.parent/"coordinator_keys/second_link.json").open("x") as f:
        json.dump(dict(seed=seed,link=link),f)
    assert len(load_queue(DEST,"reduced").items)==len(q.items)==len(link)==68
    assert len(load_practice(DEST))==8
    print("Second reader packet verified")


def agreement():
    from .audit.score import live_submissions, load_key, outcome
    import math
    import numpy as np
    link = json.loads((SOURCE.parent/"coordinator_keys/second_link.json").read_text())["link"]
    a = live_submissions(SOURCE,"reduced")
    b = {link[k]:v for k,v in live_submissions(DEST,"reduced").items()}
    key = load_key(SOURCE,"reduced")
    if set(a)!=set(key) or set(b)!=set(key):
        raise ValueError("Both reviews must finish first")
    codes = [k for k,v in key.items() if v["role"]=="random"]
    x,y = [np.array([outcome(rows[k])["cls"] for k in codes]) for rows in (a,b)]
    actual = float((x==y).mean())
    chance = sum((x==c).mean()*(y==c).mean() for c in set(x)|set(y))
    stats = dict(n=len(codes),agreement=actual,kappa=(actual-chance)/(1-chance) if chance<1 else None)
    for panel in ("he_um","tx_um"):
        d = [math.dist(a[k][panel],b[k][panel]) for k in codes
             if a[k].get(panel) and b[k].get(panel)]
        stats[panel]=dict(n=len(d),median_p95=np.percentile(d,[50,95]).tolist() if d else [])
    return stats


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["agreement"]:
        print(json.dumps(agreement()))
    else:
        prepare()

