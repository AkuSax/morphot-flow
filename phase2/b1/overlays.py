"""Blinded overlays for the manual landmark check. Prepares material; reviews nothing.

    python -m phase2.b1.overlays OUT [--per-sample 12] [--seed 0]

For each B1 sample with a pass-1 result, takes up to ``per-sample`` automated landmark
candidates (transcript-derived nucleus centroids, ``landmarks.npy`` columns 2-3, µm), and
renders one PNG per landmark: left, the registered H&E crop; right, nuclear transcripts in the
same 30 µm window on the same axes. No automated centroid, offset, sample, donor, diagnosis
or pass/fail is drawn. Files carry random codes; the key stays in ``key.json`` (private).
A reviewer marks the nucleus centre in both panels in ``review.csv``. Protocol tolerance
stays 5 µm with at least 10 landmarks per sample; nothing here is waived.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path
import secrets

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss

WINDOW_UM = 30.0


def pick(points, n):
    """Evenly spaced deterministic subset of candidate rows."""
    if len(points) <= n:
        return np.arange(len(points))
    return np.linspace(0, len(points) - 1, n).round().astype(int)


def window_px(centre_um, pixel_um, half_um=WINDOW_UM / 2):
    """Integer pixel box [c0, c1) x [r0, r1) around a µm centre (origin 0)."""
    cx, cy = centre_um[0] / pixel_um, centre_um[1] / pixel_um
    h = int(np.ceil(half_um / pixel_um))
    c, r = int(np.floor(cx)), int(np.floor(cy))
    return c - h, c + h + 1, r - h, r + h + 1


def crops_from_tiff(he, boxes, band_rows=256):
    with gzip.open(he, "rb") as f:
        head = f.read(1 << 16)
    hdr = ss.parse_tiff_header(head)
    out = {k: np.zeros((b[3] - b[2], b[1] - b[0], 3), np.uint8) for k, b in boxes.items()}
    with gzip.open(he, "rb") as f:
        for r0, band in ss.iter_bands(f, hdr, band_rows):
            r1 = r0 + band.shape[0]
            for k, (c0, c1, b0, b1) in boxes.items():
                lo, hi = max(b0, r0), min(b1, r1)
                if lo < hi:
                    cc0, cc1 = max(c0, 0), min(c1, hdr["width"])
                    out[k][lo - b0:hi - b0, cc0 - c0:cc1 - c0] = band[lo - r0:hi - r0, cc0:cc1]
    return out


def nuclear_points(transcripts, centres_um, qv_min):
    import pandas as pd
    half = WINDOW_UM / 2
    found = {k: [] for k in centres_um}
    cols = ["overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    for ch in pd.read_csv(transcripts, usecols=cols, chunksize=1_000_000, dtype={"feature_name": str}):
        ok = (ch["qv"].to_numpy(float) >= qv_min) & (ch["overlaps_nucleus"].to_numpy() == 1) \
            & ~ch["feature_name"].map(ss.is_control).to_numpy(bool)
        x, y = ch["x_location"].to_numpy(float)[ok], ch["y_location"].to_numpy(float)[ok]
        for k, (cx, cy) in centres_um.items():
            m = (np.abs(x - cx) <= half) & (np.abs(y - cy) <= half)
            if m.any():
                found[k].append(np.stack([x[m], y[m]], 1))
    return {k: np.concatenate(v) if v else np.empty((0, 2)) for k, v in found.items()}


def render(path, crop, pts, centre_um, pixel_um):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    half = WINDOW_UM / 2
    x0, y0 = centre_um[0] - half, centre_um[1] - half
    fig, ax = plt.subplots(1, 2, figsize=(8, 4), dpi=110)
    ext = (0, crop.shape[1] * pixel_um, crop.shape[0] * pixel_um, 0)
    ax[0].imshow(crop, extent=ext)
    ax[1].scatter(pts[:, 0] - x0, pts[:, 1] - y0, s=3, c="k")
    for a, t in zip(ax, ("H&E", "nuclear transcripts")):
        a.set_xlim(0, WINDOW_UM)
        a.set_ylim(WINDOW_UM, 0)
        a.set_aspect("equal")
        a.set_xticks(range(0, 31, 5))
        a.set_yticks(range(0, 31, 5))
        a.grid(alpha=0.3)
        a.set_title(t + " (µm)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def prepare(out, per_sample, seed):
    out = Path(out)
    manifest = json.loads((out / "manifest.json").read_text(encoding="utf-8"))
    dest = out / "overlays"
    dest.mkdir(exist_ok=True)
    rng = np.random.default_rng(seed)
    key, rows = {}, []
    px = ss.PROTOCOL["pixel_um"]
    for e in manifest["samples"]:
        s = e["sample"]
        lm = out / "run1" / s / "landmarks.npy"
        if not lm.exists():
            key[s] = dict(status="no landmarks", n=0)
            continue
        arr = np.load(lm)
        idx = pick(arr, per_sample)
        centres = {int(i): (float(arr[i, 2]), float(arr[i, 3])) for i in idx}
        boxes = {i: window_px(c, px) for i, c in centres.items()}
        inputs = out / "inputs" / s
        crops = crops_from_tiff(inputs / e["files"]["he"]["name"], boxes)
        pts = nuclear_points(inputs / e["files"]["transcripts"]["name"], centres, ss.PROTOCOL["qv_min"])
        for i in idx:
            code = secrets.token_hex(4)
            render(dest / f"{code}.png", crops[int(i)], pts[int(i)], centres[int(i)], px)
            key[code] = dict(sample=s, landmark_row=int(i), centre_um=centres[int(i)])
            rows.append(code)
        key[s] = dict(status="prepared", n=len(idx), n_candidates=int(len(arr)))
    order = list(rng.permutation(rows))
    with open(dest / "review.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["code", "he_x_um", "he_y_um", "tx_x_um", "tx_y_um", "usable(y/n)", "note"])
        for c in order:
            w.writerow([c, "", "", "", "", "", ""])
    (out / "overlay_key.json").write_text(json.dumps(key, indent=1), encoding="utf-8")
    n = {s: v["n"] for s, v in key.items() if isinstance(v, dict) and "n" in v}
    return dict(samples=len(n), prepared=sum(n.values()), min_per_sample=min(n.values()) if n else 0,
                samples_with_10=sum(v >= 10 for v in n.values()))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out")
    p.add_argument("--per-sample", type=int, default=12)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args(argv)
    print(json.dumps(prepare(a.out, a.per_sample, a.seed)))


if __name__ == "__main__":
    main()
