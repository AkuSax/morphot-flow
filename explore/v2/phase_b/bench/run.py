"""One section, both predictors, all designs and arms.

python -m explore.v2.phase_b.bench.run ID [--out DIR] [--predictors lora frozen] [--threads 1]

Writes OUT/ID.PREDICTOR.json and OUT/art/ID.PREDICTOR.HALF.npz. A finished file with the same options and code is kept.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import zlib
from pathlib import Path

import numpy as np

SEED, REPS, FEW_GENES, FEW_CELLS = 20261224, 5, 15, 20
DEFAULT = dict(arms=["ridge", "fixed", "local", "cap800", "two"], equal_arms=["ridge", "fixed", "local", "cap800", "two"], side=True, tiles=True, artefacts=True,
               reps=REPS, need_folds=2, fixed_mask=False, strip_axis="section", old_order=False)


def code():
    here = Path(__file__).resolve().parent
    files = [here / f for f in ("data.py", "place.py", "fit.py", "run.py")]
    files += [here.parent / "windows.py", here.parents[1] / "a2_physical_roi/selector.py", here.parents[1] / "a3_calibration/calibrator.py"]
    return {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


def peak_mb():
    if sys.platform == "win32":
        import psutil
        return psutil.Process().memory_info().peak_wset / 2 ** 20
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def write(path, value):
    part = path.with_suffix(".part")
    part.write_text(json.dumps(value, allow_nan=False, default=lambda x: x.tolist()), encoding="utf-8")
    os.replace(part, path)


def record(arm, design, f, score, **more):
    s = score if isinstance(score, dict) else score(f.D, base=not arm.endswith("local"))
    return dict(arm=arm, design=design, status=f.status, reason=f.reason, failures=f.failures, strength=f.strength, **s, **more)


def light(f, V):
    """The fit as it is stored for the biology, in the features themselves."""
    f.D = None if f.D is None else (f.D if V is None else V @ f.D).astype(np.float32)
    return f


def direction(sec, plan, half, Z, W, panel, o, art=None):
    """Every record of one direction. Target counts are read once, by Score; no fit receives it."""
    from . import fit as F, place
    seed, d, out = SEED + half, plan["directions"][half], []
    base = dict(half=half, seed=seed)
    if "blocker" in d:
        return dict(base, blocker=d["blocker"], records=[])
    side, target = place.sides(plan, half, sec.um)
    if len(target) < 2:
        return dict(base, blocker="fewer than two target cells", records=[])
    cells = {name: place.rows(lo, sec.um) for name, lo in d["designs"].items()}
    size = {name: int(sum(map(len, w))) for name, w in cells.items()}
    m = min(v for k, v in size.items() if k != "s2omics")
    fits = {}

    def run(windows, arms):
        """Fits, their basis and the score in this basis."""
        got, V = F.fit_cells(Z, sec.counts, windows, W, panel, seed, arms, o["need_folds"], o["fixed_mask"])
        return got, V, score.rotated(V)
    score = F.Score(Z, sec.counts, target, panel, seed, W)
    note = lambda w: dict(cells=[len(x) for x in w], transcripts=int(sec.counts[np.concatenate(w)].sum()))
    for name, w in cells.items():
        got, V, scorer = run(w, o["arms"])
        out += [record(a, name, f, scorer, mode="all", rep=None, **note(w)) for a, f in got.items()]
        if "ridge" in got:
            fits[name] = light(got["ridge"], V)
    equal = [("equal", m, [k for k in cells if k != "s2omics"])]
    if "s2omics" in cells:
        equal.append(("equal_s2", min(m, size["s2omics"]), list(cells)))
    for mode, k, names in equal if o["equal_arms"] else ():
        if mode == "equal_s2" and k == m:                       # the same subsamples: only S2-omics is new
            out += [dict(r, mode=mode) for r in out if r["mode"] == "equal"]
            names = ["s2omics"]
        for name in names:
            for rep in range(o["reps"]):
                w = place.subsample(sec.id, half, name, rep, cells[name], k)
                got, V, scorer = run(w, o["equal_arms"])
                out += [record(a, name, f, scorer, mode=mode, rep=rep, **note(w)) for a, f in got.items()]
    strips = None
    if o["side"]:
        axis = plan["axis"] if o["strip_axis"] == "section" else int(np.ptp(sec.um[side, 1]) > np.ptp(sec.um[side, 0]))
        strips = place.strips(side, sec.um, axis)
        got, V, scorer = run(strips, ["ridge", "local"])
        for a, f in got.items():
            out.append(record("side" if a == "ridge" else "side_local", "side", f, scorer, mode="all", rep=None, **note(strips)))
        fits["side"] = light(got["ridge"], V)
    out.append(dict(arm="public", design="public", mode="all", rep=None, status="public", **score()))
    if art is not None:
        names, zero = list(fits), np.zeros(W.shape, np.float32)
        np.savez(art, designs=np.array(names), window_designs=np.array(list(cells)), windows_um=np.stack(list(d["designs"].values())), side_um=place.SIDE_UM, axis=plan["axis"], cut_um=plan["cut_um"],
                 target=target, genes=sec.genes[panel], panel=panel, W_public=W.astype(np.float32), reliability=score.rel,
                 status=np.array([f.status for f in fits.values()]), center=np.stack([np.zeros(len(W)) if f.center is None else f.center for f in fits.values()]).astype(np.float32),
                 D=np.stack([zero if f.D is None else f.D for f in fits.values()]))
    genes = int(score.good.sum())
    area = {k: dict(area_mm2=len(v) * place.SIDE_UM ** 2 / 1e6) for k, v in d["designs"].items()}
    return dict(base, genes=genes, few_genes=genes < FEW_GENES, targets=len(target), side_cells=len(side), yields=size, m=m, few_cells=m < FEW_CELLS,
                windows_um={k: v.tolist() for k, v in d["designs"].items()}, area=area, records=out)


def tiles(sec, p, plan, wide, frozen, Z, W, panel, o):
    """Image-only windows, predictions at tile centres, truth from summed counts. Never part of the gate."""
    from . import fit as F, place
    try:
        z = frozen if p == "frozen" else sec.tilef(p, "wide")
    except FileNotFoundError as error:
        return dict(skipped=str(error))
    use = plan["tile_rows"]
    keep, S, cells = place.tile_truth(sec.he, sec.counts, wide["he"][use], place.a2.TILE / sec.info["px"])
    out = dict(crop="H&E pixel frame", least_cells=5, directions=[])
    for d in plan["directions"]:
        half, seed = d["half"], SEED + d["half"]
        t = np.flatnonzero(np.isin(keep, d["target_tile_rows"]))
        row = dict(half=half, tiles=len(t), blocker=d.get("blocker") or ("fewer than two target tiles" if len(t) < 2 else None), records=[])
        out["directions"].append(row)
        if row["blocker"]:
            continue
        score = F.Score(z[use][keep], S, t, panel, seed, W)
        row.update(genes=int(score.good.sum()), cells=int(cells[t].sum()))
        for name, lo in d["designs"].items():
            w = place.rows(lo, sec.um)
            got, V = F.fit_cells(Z, sec.counts, w, W, panel, seed, o["arms"], o["need_folds"], o["fixed_mask"])
            scorer = score.rotated(V)
            row["records"] += [record(a, name, f, scorer, mode="all", rep=None, cells=[len(x) for x in w]) for a, f in got.items()]
        row["records"].append(dict(arm="public", design="public", mode="all", rep=None, status="public", **score()))
    return out


def run(sec, out, predictors=("lora", "frozen"), **options):
    """sec: data.Section or anything with the same members."""
    from . import data, place
    o, out = dict(DEFAULT, **options), Path(out)
    (out / "art").mkdir(parents=True, exist_ok=True)
    stamp = dict(schema=1, options=o, code=code())
    done = []
    todo = []
    for p in predictors:
        path = out / f"{sec.id}.{p}.json"
        done.append(path)
        if path.exists():
            old = json.loads(path.read_text(encoding="utf-8"))
            if all(old[k] == stamp[k] for k in stamp):
                continue
        todo.append((p, path))
    if not todo:
        return done
    t0, t = time.time(), sec.tiles
    frozen = sec.tilef("frozen")
    plan = place.plan(sec.id, t["um"], frozen, data.tissue_count(t), t.get("nuclei"), sec.external())
    wide = image = None
    replay = dict(skipped="no wide tiles")
    if sec.wide is not None:
        wide = sec.wide
        wf = frozen if wide.get("stand_in") else sec.tilef("frozen", "wide")
        image = place.image_plan(sec.id, wide, wf)
        replay = dict(place.replay(plan, t["um"], image, wide), stand_in=bool(wide.get("stand_in", False)))
    placed = time.time() - t0
    for p, path in todo:
        t1 = time.time()
        panel, W = data.public(sec.genes, p)
        Z = sec.feat(p)
        res = dict(stamp, id=sec.id, study=sec.study, predictor=p, cells=len(sec.um), section_genes=len(sec.genes), panel=len(panel),
                   missing_designs=[k for k in ("density", "s2omics") if not any(k in d.get("designs", {}) for d in plan["directions"])],
                   replay=replay, directions=[])
        for half in (0, 1):
            art = out / f"art/{sec.id}.{p}.{half}.npz" if o["artefacts"] else None
            res["directions"].append(direction(sec, plan, half, Z, W, panel, o, art))
        res["tiles"] = tiles(sec, p, image, wide, wf, Z, W, panel, o) if o["tiles"] and image else dict(skipped="no wide tiles" if not image else "off")
        res.update(seconds=time.time() - t1, placement_seconds=placed, peak_mb=peak_mb())
        write(path, res)
        print(sec.id, p, f"{res['seconds']:.0f} s, {res['peak_mb']:.0f} MB", flush=True)
        del Z
    return done


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("id")
    a.add_argument("--out", default=os.environ.get("PB_OUT", "local/explore/phase_b_bench"))
    a.add_argument("--predictors", nargs="+", default=["lora", "frozen"], choices=["lora", "frozen"])
    a.add_argument("--threads", type=int, default=1)
    a.add_argument("--old-order", action="store_true", help="cells in the order of the old cache, to repeat ne08-b1")
    a.add_argument("--reps", type=int, default=REPS)
    a.add_argument("--no-artefacts", action="store_true")
    q = a.parse_args()
    from threadpoolctl import threadpool_limits

    from . import data
    with threadpool_limits(q.threads):
        run(data.section(q.id, q.old_order), q.out, q.predictors, old_order=q.old_order, reps=q.reps, artefacts=not q.no_artefacts)


if __name__ == "__main__":
    main()
