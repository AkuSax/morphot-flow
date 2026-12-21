"""s06 vision v2: small independent replication of the v1 pilot with the M defect corrected.

    python phase2/s06/vision2/build_v2.py --key-dir KEYDIR [--seed 20261221]

v1 (phase2/s06/vision/, unchanged) drew its M items with the SAME offset in both panels, so the
foreign transcript landmark landed on the H&E landmark nucleus and M did not test positional or
content mismatch. v2 changes only what is needed:

  * 20 NEW base overlays from local/phase2/b1-s01/vm/overlays: none of the 40 overlays used
    by v1 (bases or M donors), one overlay per sample, drawn only from samples whose automated
    registration peak is (0, 0) µm (3 TMA1 samples with 2-4 µm peaks are excluded up front so
    designed displacements are not added to a known offset).
  * Every base gives three items (60 per reviewer):
      S  same-frame control: one random offset shared by both panels          -> match
      D  signed axis displacement d = tx_offset - he_offset of 3/4/5/6/7 µm,
         4 signs (+x, -x, +y, -y) x 5 magnitudes = 20 items, one per base
         (|d| <= 4 -> match, 5 -> boundary/report only, >= 6 -> no_match)
      M  mismatch: H&E of this base, transcripts of another base (another sample, derangement),
         each panel with its OWN independently drawn offset                    -> no_match
  * Rendering, cropping, file naming and receipt tokens reuse v1 code (imported, not copied).

Each reviewer gets its own render of every item (own random file name, own visible 5-character
receipt token, own order). Nothing in a file name, token or pixel carries sample, donor,
disease, slide, condition, offset or answer. The private key goes to --key-dir only.
"""
import argparse
import csv
import hashlib
import json
import secrets
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from phase2.s06.vision import build_pilot as v1  # noqa: E402  (v1 file is read, never modified)

SRC = ROOT / "local/phase2/b1-s01/vm/overlays"
SRC_KEY = ROOT / "local/phase2/b1-s01/vm/overlay_key.json"
RUN1 = ROOT / "local/phase2/b1-s01/vm/run1"
V1_KEY = ROOT / "local/phase2/s06/vision/pilot_key.json"
OUT = ROOT / "local/phase2/s06/vision2"
REVIEWERS = ("haiku-5-5", "gpt-6-luna")
N_BASE = 20
LEVELS = (3, 4, 5, 6, 7)
SIGNS = ("+x", "-x", "+y", "-y")
MAX_OFF = v1.MAX_OFF  # 5 µm


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def eligible(src_key):
    """Overlay codes per sample, minus v1 sources, from samples with a (0, 0) automated peak."""
    used = set()
    for it in json.loads(V1_KEY.read_text(encoding="utf-8"))["items"]:
        used.update((it["he_src"], it["tx_src"]))
    zero_peak, nonzero = set(), {}
    for r in sorted(RUN1.glob("*/result.json")):
        p = json.loads(r.read_text(encoding="utf-8"))["criteria"]["registration_peak"]
        (zero_peak.add(r.parent.name) if p["dx_um"] == 0 and p["dy_um"] == 0
         else nonzero.__setitem__(r.parent.name, [p["dx_um"], p["dy_um"]]))
    pool = {}
    for code in sorted(p.stem for p in SRC.glob("*.png")):
        s = src_key[code]["sample"]
        if code not in used and s in zero_peak:
            pool.setdefault(s, []).append(code)
    return pool, sorted(used), nonzero


def design(rng, pool):
    samples = list(rng.permutation(sorted(pool)))[:N_BASE]
    bases = [str(rng.choice(pool[s])) for s in samples]
    # D assignment: each (level, sign) exactly once, randomly paired with bases
    cells = [(L, s) for L in LEVELS for s in SIGNS]
    cells = [cells[int(i)] for i in rng.permutation(len(cells))]
    # M donors: random derangement (no fixed point) over bases -> always another sample
    while True:
        der = rng.permutation(N_BASE)
        if not np.any(der == np.arange(N_BASE)):
            break
    items = []

    def add(cond, b, tx_src, oh, ot, extra=None):
        oh, ot = np.round(np.asarray(oh, float), 2), np.round(np.asarray(ot, float), 2)
        it = dict(item=f"V{len(items):02d}", condition=cond, he_src=b, tx_src=tx_src,
                  he_offset_um=oh.tolist(), tx_offset_um=ot.tolist(),
                  tx_truth_um=np.round(10 - ot, 2).tolist(), he_ref_um=np.round(10 - oh, 2).tolist(),
                  landmark_sep_um=round(float(np.hypot(*(ot - oh))), 2))
        it.update(extra or {})
        items.append(it)

    for k, b in enumerate(bases):
        o = rng.uniform(-MAX_OFF, MAX_OFF, 2)
        add("S", b, b, o, o, dict(level_um=0, expected="match"))
        L, sign = cells[k]
        ax = 0 if sign[1] == "x" else 1
        d = np.zeros(2)
        d[ax] = L if sign[0] == "+" else -L
        c = rng.uniform(-MAX_OFF, MAX_OFF, 2)
        c[ax] = rng.uniform(-MAX_OFF + L / 2, MAX_OFF - L / 2)
        exp = "match" if L <= 4 else ("boundary" if L == 5 else "no_match")
        add("D", b, b, c - d / 2, c + d / 2,
            dict(level_um=L, sign=sign, d_um=d.tolist(), expected=exp))
        add("M", b, bases[int(der[k])], rng.uniform(-MAX_OFF, MAX_OFF, 2),
            rng.uniform(-MAX_OFF, MAX_OFF, 2), dict(level_um=None, expected="no_match"))
    return samples, bases, items


def build(key_dir, seed):
    rng = np.random.default_rng(seed)
    src_key = json.loads(SRC_KEY.read_text(encoding="utf-8"))
    pool, used, nonzero = eligible(src_key)
    samples, bases, items = design(rng, pool)
    assert len(set(bases)) == N_BASE and not set(bases) & set(used)
    assert all(src_key[i["he_src"]]["sample"] != src_key[i["tx_src"]]["sample"]
               for i in items if i["condition"] == "M")
    priv = dict(seed=seed, items=items, renders={}, excluded_v1_sources=used,
                excluded_nonzero_peak_samples=nonzero, eligible_samples=sorted(pool))
    cache = {}

    def panel(code, which):
        if (code, which) not in cache:
            cache[(code, which)] = v1.panel(SRC / f"{code}.png", which)
        return cache[(code, which)]

    for rev in REVIEWERS:
        d = OUT / rev
        d.mkdir(parents=True, exist_ok=True)
        if any(d.iterdir()):
            raise SystemExit(f"{d} is not empty; refusing to overwrite a sealed packet")
        order = rng.permutation(len(items))
        manifest = []
        for pos, j in enumerate(order):
            it = items[int(j)]
            he = v1.sub(panel(it["he_src"], "he"), it["he_offset_um"])
            tx = v1.sub(panel(it["tx_src"], "tx"), it["tx_offset_um"])
            name = secrets.token_hex(5)
            token = "".join(secrets.choice(v1.TOKEN_ALPHABET) for _ in range(5))
            f = d / f"{name}.png"
            v1.render(f, he, tx, token)
            h = sha(f)
            manifest.append(dict(position=pos + 1, file=f.name, sha256=h))
            priv["renders"].setdefault(rev, []).append(
                dict(file=f.name, item=it["item"], token=token, sha256=h, position=pos + 1))
        with open(d / "manifest.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["position", "file", "sha256"])
            w.writeheader()
            w.writerows(manifest)
    key_dir = Path(key_dir)
    key_dir.mkdir(parents=True, exist_ok=True)
    kp = key_dir / "v2_key.json"
    kp.write_text(json.dumps(priv, indent=1), encoding="utf-8")
    return dict(items=len(items), bases=N_BASE, reviewers=list(REVIEWERS), key=str(kp), key_sha256=sha(kp),
                manifests={r: sha(OUT / r / "manifest.csv") for r in REVIEWERS},
                n_eligible_samples=len(pool), n_excluded_v1_sources=len(used),
                excluded_nonzero_peak_samples=len(nonzero))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--key-dir", required=True)
    p.add_argument("--seed", type=int, default=20261221)
    a = p.parse_args(argv)
    print(json.dumps(build(a.key_dir, a.seed), indent=1))


if __name__ == "__main__":
    main()
