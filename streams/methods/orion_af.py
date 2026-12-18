"""Autofluorescence correction for the Orion tables, as published with MIPHEI-ViT.

Their pipeline corrects each mIF channel pixelwise with
    corrected = max(raw - lambda * AF1 + bias, 0)
using per-channel constants in `preprocessings/mif_cleaning/lambda_settings/orion.json`
(Sanofi-Public/MIPHEI-ViT, read 2026-12-17), then gates cells on the corrected images.

We hold per-cell mean intensities, not pixels. The transform is affine, so it commutes with the
mean: mean(raw) - lambda * mean(AF1) + bias is exactly the corrected cell mean **before** the clip
at zero. Only the clip does not commute, and it bites on cells whose corrected pixels straddle zero,
that is on negatives. So a corrected cell mean is a close approximation for positives and a mild
overestimate for negatives, which makes this transfer conservative for calling a cell positive.
"""
from __future__ import annotations

import numpy as np

CHANNELS = ("Hoechst", "AF1", "CD31", "CD45", "CD68", "Argo550", "CD4", "FOXP3", "CD8a", "CD45RO",
            "CD20", "PD-L1", "CD3e", "CD163", "E-cadherin", "PD-1", "Ki67", "Pan-CK", "SMA")
LAMBDA_BIAS = {                      # channel index -> (lambda, bias), from orion.json
    0: (1.352941, -485.294118), 1: (0.0, 0.0), 2: (1.117647, -132.352941), 3: (0.555556, -157.407407),
    4: (1.185185, -64.814815), 5: (0.764706, -88.235294), 6: (0.259259, -222.222222),
    7: (0.470588, -176.470588), 8: (0.705882, -102.941176), 9: (1.111111, -157.407407),
    10: (0.30, -203.70), 11: (1.352941, -161.764706), 12: (1.176471, -101.851852),
    13: (0.941176, -132.352941), 14: (0.529412, -161.764706), 15: (0.0, 0.0),
    16: (0.823529, -205.882353), 17: (0.0, -305.555556), 18: (0.941176, -88.235294)}
BY_NAME = {CHANNELS[i]: v for i, v in LAMBDA_BIAS.items()}


def correct(raw, af1, marker):
    """Per-cell corrected mean for one marker. Clipped at zero, as in the published pipeline."""
    if marker not in BY_NAME:
        raise KeyError(marker)
    lam, bias = BY_NAME[marker]
    return np.maximum(np.asarray(raw, float) - lam * np.asarray(af1, float) + bias, 0.0)


def correct_table(values, columns, af_name="AF1"):
    """Corrected copy of the marker columns that have published constants."""
    cols = list(columns); af = values[:, cols.index(af_name)].astype(float)
    out = np.array(values, dtype=float, copy=True)
    done = []
    for m in cols:
        if m in BY_NAME and m != af_name:
            out[:, cols.index(m)] = correct(values[:, cols.index(m)], af, m); done.append(m)
    return out, done
