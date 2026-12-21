"""Cache nuclear-transcript geometry for the challenge samples (no gene identities kept).

    python -m phase2.s06.challenge.extract [--jobs 2]

Writes local/phase2/s06/challenge/geometry/<slide>_<sample>.npz with ``xy`` (float32 µm, H&E
frame) and ``cell`` (int32 factorized cell code, -1 unassigned), plus the H&E path and
provenance in ``sources.json``. Filters follow the B1 protocol: qv >= 20, overlaps_nucleus == 1,
technical controls removed. TMA5 reuses the cached s05 geometry with its frozen origin.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss

SEED = 20261220
B1 = Path("local/phase2/b1-s01")
S05 = Path("local/phase2/s05")
OUT = Path("local/phase2/s06/challenge")


def choose():
    """Seeded sample choice frozen in CRITERIA.json: 2 per B1 TMA, 2 of 6 TMA5.

    Input paths come from phase2.s06.geometry.run.inventory() (B1 inputs, pilot downloads and
    the restored GSE250346 supplements). The choice itself does not depend on availability.
    """
    from phase2.s06.geometry.run import inventory
    m = json.loads((B1 / "manifest.json").read_text(encoding="utf-8"))["samples"]
    inv = inventory()
    b1 = dict(zip([e["sample"] for e in m], [r for r in inv if r["cohort"] == "B1"]))
    t5 = [r for r in inv if r["cohort"] == "TMA5"]
    rng = np.random.default_rng(SEED)
    picks = []
    for t in "1234":
        names = sorted(e["sample"] for e in m if e["tma"] == t)
        for s in rng.choice(names, 2, replace=False):
            r = b1[str(s)]
            if r["slide"] != f"TMA{t}" or not r["available"]:
                raise FileNotFoundError(f"inputs for {s} unavailable")
            picks.append(dict(slide=f"TMA{t}", sample=str(s), kind="b1", he=r["he"]["path"],
                              he_sha256=r["he"]["sha256"], transcripts=r["coords"]["path"],
                              transcripts_sha256=r["coords"]["sha256"]))
    for i in sorted(rng.choice(6, 2, replace=False).tolist()):
        r = t5[i]
        picks.append(dict(slide="TMA5", sample=f"extra{i}", kind="tma5", index=i, he=r["he"]["path"],
                          he_sha256=r["he"]["sha256"], nuclear=r["coords"]["path"],
                          nuclear_sha256=r["coords"]["sha256"], origin_um=r["origin_um"]))
    return picks


def _b1(src):
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    parts = []
    prefixes = tuple(ss.PROTOCOL["controls"])
    for ch in pd.read_csv(src["transcripts"], usecols=cols, chunksize=2_000_000,
                          dtype={"cell_id": str, "feature_name": str}):
        ok = (ch["qv"].to_numpy(float) >= ss.PROTOCOL["qv_min"]) \
            & (ch["overlaps_nucleus"].to_numpy() == 1) \
            & ~ch["feature_name"].str.startswith(prefixes).to_numpy(bool)
        parts.append(ch.loc[ok, ["cell_id", "x_location", "y_location"]])
    f = pd.concat(parts, ignore_index=True)
    cell = f["cell_id"].where(f["cell_id"] != "UNASSIGNED")
    ids, _ = pd.factorize(cell, sort=True)
    return f[["x_location", "y_location"]].to_numpy(np.float32), ids.astype(np.int32)


def _tma5(src):
    fits = json.loads((S05 / "coord_probe" / "candidate_translations.json").read_text())
    with np.load(src["nuclear"]) as d:
        xy, groups = d["xy"], d["groups"]
    origin = np.asarray(fits[src["index"]]["origin_um"], float)
    if not np.allclose(origin, src["origin_um"]):
        raise ValueError("TMA5 origin disagrees with inventory")
    src["accession"] = fits[src["index"]]["accession"]
    return (xy - origin).astype(np.float32), groups.astype(np.int32)


def extract(src):
    dest = OUT / "geometry" / f"{src['slide']}_{src['sample']}.npz"
    if not dest.exists():
        xy, cell = (_b1 if src["kind"] == "b1" else _tma5)(src)
        tmp = dest.with_suffix(".tmp.npz")
        np.savez(tmp, xy=xy, cell=cell)
        tmp.replace(dest)
    checks = {}
    for k in ("he", "transcripts", "nuclear"):
        if src.get(k) and src.get(f"{k}_sha256"):
            checks[k] = ss.sha256_file(src[k]) == src[f"{k}_sha256"]
    if not all(checks.values()):
        raise ValueError(f"input hash mismatch for {src['sample']}: {checks}")
    with np.load(dest) as d:
        n = int(len(d["xy"]))
    h = hashlib.sha256(dest.read_bytes()).hexdigest()
    return dict(src, geometry=str(dest), n_nuclear=n, geometry_sha256=h, input_sha256_ok=checks)


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=2)
    a = p.parse_args(argv)
    (OUT / "geometry").mkdir(parents=True, exist_ok=True)
    picks = choose()
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(extract, picks))
    (OUT / "sources.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps([(r["slide"], r["sample"], r["n_nuclear"]) for r in res]))


if __name__ == "__main__":
    main()
