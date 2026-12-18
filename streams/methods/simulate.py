"""Synthetic slides for calibration. Every output is labelled synthetic; none is evidence about real encoders.

Latent structure per slide: smooth random fields over xy. The first p fields give true composition
T (softmax); the next q give a cell-state latent U. RNA is Y = T B_study + signal * U D + noise.

Scenarios
- "a_noisy_function": E = C M + noise. E depends only on observed C, so the gain should be ~0.
- "b_measurement": C = T + sigma_C noise, E = T M + small noise. E sees true composition better than C
  does. Y has no independent signal. Any gain is spurious "beyond composition" gain from measurement error.
- "c_real_signal": E = T M + U Q + noise, Y includes U. A real gain should be recovered.
"""
from __future__ import annotations

import numpy as np

from streams.methods.evaluator import Slide


def _smooth_fields(xy, n_fields, rng, length=300.0, n_waves=6):
    N = xy.shape[0]
    fields = np.zeros((N, n_fields))
    for f in range(n_fields):
        w = rng.standard_normal((n_waves, 2)) / length
        phase = rng.uniform(0, 2 * np.pi, n_waves)
        amp = rng.standard_normal(n_waves) / np.sqrt(n_waves)
        fields[:, f] = np.cos(xy @ w.T + phase) @ amp
    fields -= fields.mean(axis=0)
    return fields / np.where(fields.std(axis=0) < 1e-12, 1.0, fields.std(axis=0))


def simulate(seed, scenario, *, n_studies=7, slides_per_study=2, n_spots=400, p=10, q=5,
             d=128, n_genes=300, sigma_c=0.3, sigma_e=0.5, sigma_y=1.0, signal=1.0,
             study_shift=0.05, beta=1.5, b_scale=0.15, d_scale=0.2):
    """Return (slides, genes). Slides carry C, E, Y, xy and synthetic IDs."""
    rng = np.random.default_rng(seed)
    genes = np.array([f"SYN{j:05d}" for j in range(n_genes)])
    B = rng.standard_normal((p, n_genes)) * b_scale
    M = rng.standard_normal((p, d))
    Q = rng.standard_normal((q, d))
    D = rng.standard_normal((q, n_genes)) * d_scale
    slides = []
    for st in range(n_studies):
        B_st = B + study_shift * rng.standard_normal((p, n_genes))
        for k in range(slides_per_study):
            xy = rng.uniform(0, 1000, (n_spots, 2))
            F = _smooth_fields(xy, p + q, rng)
            T = np.exp(beta * F[:, :p])
            T /= T.sum(axis=1, keepdims=True)
            T = (T - T.mean(axis=0)) / T.std(axis=0)  # unit-variance true composition signal
            U = F[:, p:]
            if scenario == "a_noisy_function":
                C = T + sigma_c * rng.standard_normal(T.shape)
                E = C @ M + sigma_e * rng.standard_normal((n_spots, d))
                Y = T @ B_st + sigma_y * rng.standard_normal((n_spots, n_genes))
            elif scenario == "b_measurement":
                C = T + sigma_c * rng.standard_normal(T.shape)
                E = T @ M + sigma_e * rng.standard_normal((n_spots, d))
                Y = T @ B_st + sigma_y * rng.standard_normal((n_spots, n_genes))
            elif scenario == "c_real_signal":
                C = T + sigma_c * rng.standard_normal(T.shape)
                E = T @ M + U @ Q + sigma_e * rng.standard_normal((n_spots, d))
                Y = T @ B_st + signal * (U @ D) + sigma_y * rng.standard_normal((n_spots, n_genes))
            else:
                raise ValueError(scenario)
            sid = f"s{st}_{k}"
            slides.append(Slide(
                slide_id=sid, study_id=f"study{st}", donor_id=f"syn_study{st}_donor{st}",
                barcodes=np.array([f"{sid}_BC{j:05d}" for j in range(n_spots)]),
                C=C, E=E, Y=Y, xy=xy,
            ))
    return slides, genes
