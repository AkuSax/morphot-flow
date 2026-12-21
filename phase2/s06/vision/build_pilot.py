"""s06 Workstream C: blinded vision-model pilot built from the existing B1 overlay PNGs.

    python phase2/s06/vision/build_pilot.py --key-dir KEYDIR [--seed 20261220]

The original overlays (phase2/b1/overlays.py) put the landmark exactly at the window centre
(15, 15) µm in both panels, so "answer the centre" is a shortcut. The pilot removes it: each
item shows a 20 µm sub-window cut from the 30 µm panels at a random offset, with the old grid
removed and a new frame drawn. Conditions (8 each, frozen before scoring):

  G  genuine, jittered:  same random offset in both panels            -> expected match
  C  centred control:    offset 0 in both panels (original framing)    -> expected match
  D  displaced:          panels offset by 8-10 µm relative to each other -> expected no match
  M  mismatched:         transcript panel from a different sample        -> expected no match

Every reviewer gets its own render of every item, with its own random file name, its own
random visible receipt token (to prove the pixels were received) and its own order. No file
name, token or pixel carries sample, donor, disease, slide, condition or offset. The private
key is written to --key-dir only (keep it away from reviewers until judgments are in).
"""
import argparse
import csv
import hashlib
import json
import secrets
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "local/phase2/b1-s01/vm/overlays"
SRC_KEY = ROOT / "local/phase2/b1-s01/vm/overlay_key.json"
OUT = ROOT / "local/phase2/s06/vision/pilot"
REVIEWERS = ("haiku-5-5", "gpt-6-luna")

# Axes boxes (x0, y0, x1, y1) in the 880x440 overlay PNGs, from the deterministic matplotlib
# layout of phase2.b1.overlays.render; each spans exactly 0..30 µm.
BOX = {"he": (46.5694, 29.4896, 422.0625, 404.9826), "tx": (478.3194, 29.4896, 853.8125, 404.9826)}
PPU = 20                  # resampled pixels per µm
FULL, SUB = 30.0, 20.0    # µm
MAX_OFF = (FULL - SUB) / 2
TOKEN_ALPHABET = "ACDEFHJKLMNPRTUVWXY34679"   # no look-alikes


def panel(png, which):
    """Return the 30x30 µm plot area of one panel at PPU px/µm, with the old grid removed."""
    im = Image.open(png).convert("RGB")
    n = int(FULL * PPU)
    arr = np.asarray(im.transform((n, n), Image.Transform.EXTENT, BOX[which], Image.Resampling.BICUBIC),
                     dtype=np.float32)
    if which == "tx":        # black dots on white: drop light-grey grid by thresholding
        dark = arr.mean(2) < 160
        arr = np.where(dark[..., None], arr, 255.0)
        return arr.astype(np.uint8)
    for g in range(5, 30, 5):     # inpaint grid lines (drawn above the image) by interpolation
        c = g * PPU
        lo, hi = c - 4, c + 4
        for k in range(lo + 1, hi):
            t = (k - lo) / (hi - lo)
            arr[:, k] = (1 - t) * arr[:, lo] + t * arr[:, hi]
            arr[k, :] = (1 - t) * arr[lo, :] + t * arr[hi, :]
    return np.clip(arr, 0, 255).astype(np.uint8)


def sub(arr, off):
    x0, y0 = int(round((MAX_OFF + off[0]) * PPU)), int(round((MAX_OFF + off[1]) * PPU))
    n = int(SUB * PPU)
    return arr[y0:y0 + n, x0:x0 + n]


def render(path, he, tx, token):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(8, 4.3), dpi=110)
    for a, img, t in zip(ax, (he, tx), ("H&E", "nuclear transcripts")):
        a.imshow(img, extent=(0, SUB, SUB, 0), interpolation="bilinear")
        a.set_xlim(0, SUB)
        a.set_ylim(SUB, 0)
        a.set_aspect("equal")
        a.set_xticks(range(0, 21, 5))
        a.set_yticks(range(0, 21, 5))
        a.grid(alpha=0.3)
        a.set_title(t + " (µm)", fontsize=9)
    fig.text(0.5, 0.015, f"receipt {token}", ha="center", fontsize=9, family="monospace")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path)
    plt.close(fig)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def design(rng, codes, src_key):
    """Draw 32 base overlays + 8 mismatch donors (different sample) and per-item offsets."""
    perm = list(rng.permutation(sorted(codes)))
    bases, rest = perm[:32], perm[32:]
    conds = ["G"] * 8 + ["C"] * 8 + ["D"] * 8 + ["M"] * 8
    items = []
    for i, (b, cond) in enumerate(zip(bases, conds)):
        if cond == "C":
            oh = ot = (0.0, 0.0)
        elif cond in ("G", "M"):
            oh = tuple(rng.uniform(-MAX_OFF, MAX_OFF, 2).round(2))
            ot = oh
        else:   # D: relative displacement of 8-10 µm, random direction, both offsets in range
            while True:
                mag, ang = rng.uniform(8, 10), rng.uniform(0, 2 * np.pi)
                d = np.array([np.cos(ang), np.sin(ang)]) * mag
                lo, hi = -MAX_OFF + np.abs(d) / 2, MAX_OFF - np.abs(d) / 2
                if np.all(lo <= hi):
                    c = rng.uniform(np.minimum(lo, hi), np.maximum(lo, hi))
                    oh, ot = tuple((c - d / 2).round(2)), tuple((c + d / 2).round(2))
                    break
        tx_src = b
        if cond == "M":
            pool = [r for r in rest if src_key[r]["sample"] != src_key[b]["sample"]]
            tx_src = pool[0]
            rest.remove(tx_src)
        items.append(dict(item=f"P{i:02d}", condition=cond, he_src=b, tx_src=tx_src,
                          he_offset_um=[float(v) for v in oh], tx_offset_um=[float(v) for v in ot]))
    return items


def build(key_dir, seed):
    rng = np.random.default_rng(seed)
    src_key = json.loads(SRC_KEY.read_text(encoding="utf-8"))
    codes = [p.stem for p in SRC.glob("*.png")]
    items = design(rng, codes, src_key)
    for it in items:
        it["expected"] = "match" if it["condition"] in ("G", "C") else "no_match"
        # landmark sits at (15,15) in the 30 µm frame -> (10-ox, 10-oy) in the 20 µm frame
        it["tx_truth_um"] = [round(10 - it["tx_offset_um"][0], 2), round(10 - it["tx_offset_um"][1], 2)]
        it["he_ref_um"] = [round(10 - it["he_offset_um"][0], 2), round(10 - it["he_offset_um"][1], 2)]
        it["panel_displacement_um"] = round(float(np.hypot(
            *(np.array(it["he_offset_um"]) - np.array(it["tx_offset_um"])))), 2)
    priv = {"seed": seed, "items": items, "renders": {}}
    for rev in REVIEWERS:
        d = OUT / rev
        d.mkdir(parents=True, exist_ok=True)
        if any(d.iterdir()):
            raise SystemExit(f"{d} is not empty; refusing to overwrite a sealed packet")
        order = rng.permutation(len(items))
        manifest = []
        for pos, j in enumerate(order):
            it = items[int(j)]
            he = sub(panel(SRC / f"{it['he_src']}.png", "he"), it["he_offset_um"])
            tx = sub(panel(SRC / f"{it['tx_src']}.png", "tx"), it["tx_offset_um"])
            name = secrets.token_hex(5)
            token = "".join(secrets.choice(TOKEN_ALPHABET) for _ in range(5))
            f = d / f"{name}.png"
            render(f, he, tx, token)
            h = sha(f)
            manifest.append(dict(position=pos + 1, file=f.name, sha256=h))
            priv["renders"].setdefault(rev, []).append(dict(file=f.name, item=it["item"], token=token,
                                                            sha256=h, position=pos + 1))
        with open(d / "manifest.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["position", "file", "sha256"])
            w.writeheader()
            w.writerows(manifest)
    key_dir = Path(key_dir)
    key_dir.mkdir(parents=True, exist_ok=True)
    kp = key_dir / "pilot_key.json"
    kp.write_text(json.dumps(priv, indent=1), encoding="utf-8")
    return dict(items=len(items), reviewers=list(REVIEWERS), key=str(kp), key_sha256=sha(kp),
                manifests={r: sha(OUT / r / "manifest.csv") for r in REVIEWERS})


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--key-dir", required=True)
    p.add_argument("--seed", type=int, default=20261220)
    a = p.parse_args(argv)
    print(json.dumps(build(a.key_dir, a.seed), indent=1))


if __name__ == "__main__":
    main()
