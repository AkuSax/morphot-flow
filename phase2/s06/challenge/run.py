"""Run a method on the blinded challenge. Reads only blinded/, never the key.

    python -m phase2.s06.challenge.run METHOD [--limit N]

METHOD: verify (phase2.s06.verify.estimate), center, accept_all, abstain_all, centroid_leak,
nearest_blob_leak (post hoc, descriptive).
Writes local/phase2/s06/challenge/predictions/METHOD.json: code -> [dx, dy, confidence, error].
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from phase2.s06.challenge import panels

OUT = Path("local/phase2/s06/challenge")


def centroid_leak(left, right, upp):
    """Shortcut: densest dark-dot blob in the right panel minus the panel centre (ignores H&E)."""
    from scipy import ndimage
    dark = (right.min(axis=2) < 100).astype(float)
    if not dark.any():
        return 0.0, 0.0, 0.0
    blur = ndimage.gaussian_filter(dark, 1.5 / upp)
    r, c = np.unravel_index(int(np.argmax(blur)), blur.shape)
    x, y = panels.pixel_to_um(c, r, panel=1)
    return x - 15.0, y - 15.0, 1.0


def nearest_blob_leak(left, right, upp):
    """Post-hoc descriptive shortcut (added after the first baseline scores, not frozen): the dark-dot
    blob nearest the panel centre, minus the centre. Assumes the H&E nucleus sits at the centre."""
    from scipy import ndimage
    dark = (right.min(axis=2) < 100).astype(float)
    if not dark.any():
        return 0.0, 0.0, 0.0
    blur = ndimage.gaussian_filter(dark, 1.5 / upp)
    peaks = (blur == ndimage.maximum_filter(blur, size=int(4 / upp))) & (blur >= 0.3 * blur.max())
    rr, cc = np.nonzero(peaks)
    xy = np.array([panels.pixel_to_um(c, r, panel=1) for r, c in zip(rr, cc)]) - 15.0
    i = int(np.argmin(np.hypot(*xy.T)))
    return float(xy[i, 0]), float(xy[i, 1]), 1.0


BASELINES = {
    "nearest_blob_leak": nearest_blob_leak,
    "center": lambda L, R, u: (0.0, 0.0, 1.0),
    "accept_all": lambda L, R, u: (0.0, 0.0, 1.0),
    "abstain_all": lambda L, R, u: (0.0, 0.0, 0.0),
    "centroid_leak": centroid_leak,
}


def method_fn(name):
    if name in BASELINES:
        return BASELINES[name], None
    if name == "verify":
        import phase2.s06.verify as v
        return v.estimate, hashlib.sha256(Path(v.__file__).read_bytes()).hexdigest()
    raise ValueError(name)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("method")
    p.add_argument("--limit", type=int)
    a = p.parse_args(argv)
    bdir = OUT / "blinded"
    man_bytes = (bdir / "manifest.json").read_bytes()
    man = json.loads(man_bytes)
    fn, src_sha = method_fn(a.method)
    preds, t0, n = {}, time.time(), 0
    for sh in man["shards"]:
        f = bdir / sh["file"]
        if hashlib.sha256(f.read_bytes()).hexdigest() != sh["sha256"]:
            raise RuntimeError(f"{f} changed")
        with np.load(f) as d:
            codes, left, right = d["codes"], d["left"], d["right"]
        for code, L, R in zip(codes, left, right):
            if a.limit and n >= a.limit:
                break
            try:
                dx, dy, cf = fn(L.copy(), R.copy(), float(man["um_per_pixel"]))
                preds[str(code)] = [float(dx), float(dy), float(cf), None]
            except Exception as e:  # counted as abstention by the scorer
                preds[str(code)] = [None, None, None, f"{type(e).__name__}: {e}"[:200]]
            n += 1
    rec = dict(method=a.method, method_source_sha256=src_sha,
               manifest_sha256=hashlib.sha256(man_bytes).hexdigest(), n=len(preds),
               seconds=round(time.time() - t0, 1),
               utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), preds=preds)
    (OUT / "predictions").mkdir(exist_ok=True)
    dest = OUT / "predictions" / f"{a.method}.json"
    dest.write_text(json.dumps(rec))
    print(json.dumps({k: rec[k] for k in ("method", "n", "seconds", "method_source_sha256")}))


if __name__ == "__main__":
    main()
