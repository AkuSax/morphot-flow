"""Three separate questions about measurement error, run through the Stage 1 pipeline itself.

The published simulation in `correlated_noise.py` answers none of them for Stage 1: it scores with
the EXP-002 linear pipeline and uses the clean composition as the image block. Each mode here runs
`nonlinear_eval` exactly as Stage 1 did, and error can be injected at a different level for each
checkpoint before all 8 studies are refitted together, so the equal weight per study applies by
itself rather than being imposed afterwards.

    A  idealized   image block = the clean composition. The most a perfectly composition-shaped
                   image block could gain from a noisy baseline. An upper bound, not our setting.
    B  sensitivity image block = the real Phikon embeddings. How the measured +0.054 moves when the
                   composition baseline is degraded by a known amount.
    C  null        RNA is generated from the clean composition alone, image block = real Phikon.
                   By construction nothing lies beyond composition, so whatever gain appears is
                   what this pipeline produces from a composition-only world.

No mode yields an attributable fraction of the observed gain. They bound and calibrate; they do not
identify. Attribution needs an independent measurement of composition.
"""
from __future__ import annotations

import numpy as np

from core.eval import zscore
from streams.methods import correlated_noise as cn
from streams.methods import nonlinear_eval as nl
from streams.methods import orion_eval as oe

MODES = ("idealized", "sensitivity", "null")


def checkpoint_of(slides, catalogue):
    """Slide -> checkpoint, from the HEST release that published it (Step 0)."""
    rel = {"v1_0_0": "SAM-H-x40", "v1_1_0": "256-x40"}
    return {s: rel[catalogue.loc[s, "hest_version_added"]] for s in slides}


def calibrate(cells_by, xy_by, slides, kind, target, ell=None):
    """Noise parameter reaching a target fraction reliability on this set of slides."""
    sub = {s: cells_by[s] for s in slides}; sxy = {s: xy_by[s] for s in slides}
    return cn.calibrate_kind(sub, sxy, kind, targets=(target,), ell=ell)[target]


def inject(cells_by, xy_by, spec, seed):
    """Noisy composition per slide. spec: slide -> (kind, param). Returns the z-scored blocks."""
    out = {}
    for sid, cells in cells_by.items():
        kind, param = spec[sid]
        rng = np.random.default_rng([nl.SEED, 21, seed, cn.kind_code(kind)])
        n35, n150 = cn.raw_counts(cells)
        n35n, n150n = cn._perturb(kind, n35, n150, param, xy_by[sid], rng)
        cells_new = cn.rebuild_cells(cells, n35n, n150n)
        out[sid] = zscore(np.asarray(cn.base_blocks(cells_new, xy_by[sid])["combined"], dtype=np.float64))
    return out


def reliability(clean, noisy):
    """Mean squared correlation between clean and noisy columns, averaged over slides."""
    return float(np.mean([oe.agreement(clean[s], noisy[s])[0] for s in clean]))


def synthetic_rna(comp_clean, rows, slides, n_genes, seed, noise=1.0):
    """RNA built from the clean composition alone, with a mapping shared by every slide."""
    rng = np.random.default_rng([nl.SEED, 22, seed])
    p = next(iter(comp_clean.values())).shape[1]
    B = rng.standard_normal((p, n_genes))
    Y = np.zeros((sum(rows[s].stop - rows[s].start for s in slides), n_genes))
    for s in slides:
        sig = comp_clean[s] @ B
        y = sig + noise * sig.std() * rng.standard_normal(sig.shape)
        Y[rows[s]] = y - y.mean(0)
    return Y


def spec_tag(mode, spec, arms, seed, families, n_panel, noise):
    """A cache key covering the whole specification, not a corner of it.

    Every slide's noise kind and parameter, the arms, the families, the panel and the seed all go in,
    so two runs that differ anywhere get different trees.
    """
    import hashlib, json as _json
    body = _json.dumps({"mode": mode, "seed": seed, "noise": noise, "n_panel": n_panel,
                        "families": sorted(families), "arms": sorted(arms),
                        "spec": {s: [k, list(v) if isinstance(v, (tuple, list)) else v] for s, (k, v) in spec.items()}},
                       sort_keys=True)
    return f"{mode}:{hashlib.sha256(body.encode()).hexdigest()}"


def run(mode, data_parts, spec, arms, cache, seed=1, workers=4, families=("ridge", "kernel", "trees"),
        n_panel=nl.N_PANEL, noise=1.0, ckpt=None):
    """One simulation run. data_parts carries the real slides, their RNA and their cell tables."""
    if mode not in MODES:
        raise ValueError(mode)
    slides, rows, study_of, Y_real, cells_by, xy_by, genes, comp_clean = data_parts
    noisy = inject(cells_by, xy_by, spec, seed)
    X = np.vstack([noisy[s] for s in slides])
    if mode == "idealized":
        use_arms = {"clean_composition": {s: comp_clean[s] for s in slides}}
        Y = Y_real; names = genes; panel = n_panel
    elif mode == "sensitivity":
        use_arms = arms
        Y = Y_real; names = genes; panel = n_panel
    else:
        use_arms = arms
        names = [f"synthetic_{i}" for i in range(n_panel)]
        Y = synthetic_rna(comp_clean, rows, slides, n_panel, seed, noise); panel = n_panel
    tag = spec_tag(mode, spec, use_arms, seed, families, panel, noise)
    out = oe.increment(X, Y, use_arms, slides, rows, names, cache, workers=workers, families=families,
                       tag=tag, study_of=study_of, n_panel=panel,
                       comparator="imagenet_dino_vitb16" if "imagenet_dino_vitb16" in use_arms else None)
    out["mode"] = mode
    out["cache_tag"] = tag
    out["achieved_reliability"] = reliability(comp_clean, noisy)
    out["achieved_by_checkpoint"] = {} if not ckpt else {
        c: reliability({s: comp_clean[s] for s in slides if ckpt[s] == c},
                       {s: noisy[s] for s in slides if ckpt[s] == c}) for c in sorted(set(ckpt.values()))}
    out["spec"] = {s: [k, (list(v) if isinstance(v, tuple) else v)] for s, (k, v) in spec.items()}
    return out
