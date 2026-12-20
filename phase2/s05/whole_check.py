"""Whole-crop registration diagnostic. Use fixed estimates without refinement."""
import json
from pathlib import Path
import numpy as np
from scipy import signal
from .translation import BASE, STEP, UM, high, stain


def score(img, xy):
    q = np.floor(xy / (STEP * UM)).astype(int)
    h, w = img.shape
    keep = (q[:, 0] >= 0) & (q[:, 1] >= 0) & (q[:, 0] < w) & (q[:, 1] < h)
    coords = q[keep]
    counts = np.bincount(coords[:, 0] + w * coords[:, 1], minlength=h*w).reshape(h,w)
    template = high(np.sqrt(counts.astype("f")))
    surface = signal.fftconvolve(high(img), template[::-1, ::-1], mode="same")
    cy, cx = h//2, w//2
    y,x = np.unravel_index(surface.argmax(), surface.shape)
    return dict(residual_um=[round((x-cx)*STEP*UM,3),round((y-cy)*STEP*UM,3)],
                nuclear_points=len(xy), fraction_in_binned_image=float(keep.mean()))


if __name__=="__main__":
    fits=json.loads((BASE/"candidate_translations.json").read_text())
    results=[]
    for i,fit in enumerate(fits):
        with np.load(BASE/f"{i}.nuclear.npz") as d:
            results.append(score(stain(i),d["xy"]-fit["origin_um"]))
        print(i,results[-1],flush=True)
    (BASE/"whole_check.json").write_text(json.dumps(results,indent=2))
