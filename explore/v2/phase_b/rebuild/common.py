"""Paths and helpers shared by the Phase B rebuild. On the VMs: code in /data/code, stored 10,000-cell caches in /data/stored, $PB = /data/b."""
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

DATA = Path(os.environ.get("PB_DATA", "/data"))
PB, STORED, CODE, RAW, WORK, Q = DATA / "b", DATA / "stored", DATA / "code", DATA / "raw", DATA / "work", DATA / "q"
sys.path.insert(0, str(CODE / "vm"))
SIDE, UM, BLOCKS = 448, .25, 7


def manifest():
    """The 39 sections of SPEC section 1, and nothing else. newsec.py reads its manifest from /tmp."""
    M = {m["id"]: m for m in json.loads((STORED / "manifest.json").read_text())}
    A = json.loads((STORED / "a1_manifest.json").read_text())["retained_sections"]
    ids = [r["id"] for r in A if r["sets"] == "external (gate keep)"]
    if len(ids) != 39:
        raise SystemExit("not the 39 sections")
    Path("/tmp/manifest.json").write_text(json.dumps([M[i] for i in ids]))
    return {i: M[i] for i in ids}, {r["id"]: r for r in A if r["id"] in ids}


def align(i):
    return json.loads((STORED / f"align/{i}.align.json").read_text())


def stored(i):
    return np.load(STORED / f"x/{i}.cells.npz"), json.loads((STORED / f"x/{i}.json").read_text())


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while b := f.read(16 << 20):
            h.update(b)
    return h.hexdigest()


def savez(p, **kw):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name("." + p.name + ".tmp.npz")
    np.savez(t, **kw)
    t.rename(p)


def save(p, a):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name("." + p.name + ".tmp.npy")
    np.save(t, a)
    t.rename(p)


def write(p, text):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name("." + p.name + f".{os.getpid()}")
    t.write_text(text)
    t.rename(p)


def lattice(px, W, H):
    """vm/grid.py: tile step w (56 um), read side big (112 um), centres from big in steps of w, row by row."""
    w, big = SIDE / 2 * UM / px, SIDE * UM / px
    return w, big, np.arange(big, W - big, w), np.arange(big, H - big, w)


def local(image):
    """A copy of an image on the machine's local SSD, made once."""
    import fcntl
    if image.startswith("/raw/"):                 # /raw is a link to the data disk on the data machine only
        image = str(RAW / image[5:])
    d = Path("/ssd/img")
    d.mkdir(parents=True, exist_ok=True)
    p = d / Path(image).name
    with open(d / (p.name + ".lock"), "w") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        if not p.exists():
            shutil.copyfile(image, str(p) + ".part")
            Path(str(p) + ".part").rename(p)
    return str(p)
