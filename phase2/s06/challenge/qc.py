"""Construction QC of the built challenge (challenge side; not a verifier, never scored).

    python -m phase2.s06.challenge.qc

For translation cases (|d| <= 10 µm), recovers d by cross-correlation between the right panels
of the case and its zero reference (same points, shifted), checks that the H&E panel is
unchanged, and reports pixel counts per class. Confirms the sign convention and the µm scale.
Writes phase2/s06/challenge/QC.json (aggregates only).
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
OUT = Path("local/phase2/s06/challenge")


def shift_um(a, b, upp):
    """Shift of image b relative to a (µm, x right, y down) by FFT cross-correlation, parabolic sub-pixel."""
    from scipy import ndimage
    fa = ndimage.gaussian_filter((a.min(2) < 100).astype(float), 3)
    fb = ndimage.gaussian_filter((b.min(2) < 100).astype(float), 3)
    fa, fb = fa - fa.mean(), fb - fb.mean()
    F = np.fft.fft2(fa) * np.conj(np.fft.fft2(fb))  # plain cross-correlation (whitening is unstable here)
    c = np.real(np.fft.ifft2(F))
    r, k = np.unravel_index(np.argmax(c), c.shape)
    n = c.shape[0]
    sub = []
    for idx, axis in ((r, 0), (k, 1)):
        m1 = np.take(c, (idx - 1) % n, axis=axis)
        m0 = np.take(c, idx, axis=axis)
        p1 = np.take(c, (idx + 1) % n, axis=axis)
        other = k if axis == 0 else r
        y0, ym, yp = m0[other], m1[other], p1[other]
        den = ym - 2 * y0 + yp
        sub.append(idx + (0.5 * (ym - yp) / den if den else 0.0))
    dy, dx = [(-(v if v <= n / 2 else v - n)) for v in sub]
    return dx * upp, dy * upp


def main():
    man = json.loads((OUT / "blinded" / "manifest.json").read_text())
    key = json.loads((OUT / "key_private.json").read_text())
    upp = man["um_per_pixel"]
    arrays = {}
    for sh in man["shards"]:
        with np.load(OUT / "blinded" / sh["file"]) as d:
            for c, L, R in zip(d["codes"], d["left"], d["right"]):
                arrays[str(c)] = (L, R)
    errs, same_left, rows = [], [], []
    for s in key["cases"]:
        if s["kind"] == "translate" and s["params"]["magnitude"] <= 10 and s.get("ref") and not s.get("degrade"):
            L0, R0 = arrays[s["ref"]]
            L1, R1 = arrays[s["code"]]
            same_left.append(bool(np.array_equal(L0, L1)))
            if (R0.min(2) < 100).sum() > 200:
                dx, dy = shift_um(R0, R1, upp)
                e = float(np.hypot(dx - s["params"]["d"][0], dy - s["params"]["d"][1]))
                errs.append(e)
                rows.append((s["category"], s["params"]["magnitude"], e))
    dark = {}
    for s in key["cases"]:
        dark.setdefault(s["class"], []).append(int((arrays[s["code"]][1].min(2) < 100).sum()))
    res = dict(
        n_cases=len(arrays), um_per_pixel=upp,
        translation_left_panel_unchanged=float(np.mean(same_left)),
        spatial_shift_recovery=dict(n=len(errs), median_um=float(np.median(errs)), p90_um=float(np.percentile(errs, 90)),
                                    within_0_5_um=float(np.mean(np.array(errs) <= 0.5))),
        spatial_dark_pixels_median_by_class={k: float(np.median(v)) for k, v in dark.items()},
        render_offset_um_range=[float(np.min([s["render_offset_um"] for s in key["cases"]])),
                                float(np.max([s["render_offset_um"] for s in key["cases"]]))],
        note="Cross-correlation between spatial panels of the same points; confirms sign and scale of the "
             "injected shifts. Not a verifier result.")
    (HERE / "QC.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
