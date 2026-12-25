"""Phase 3B sensitivity curves: donor scaling at a fixed spot budget, connected coverage.

donors_matched compares 4 donors x 128 spots with 8 donors x 64 spots. Both arms have 512
spots and the same source components, and the 4 donors are a subset of the 8. Component
shares can still differ, because a component with one donor gives 128 spots to one arm and
64 to the other. Every fit records its shares, and the summary reports the shift.

coverage_connected shows each gene in 2 or 4 source components. The masks are nested and
both co-observation graphs are connected. The larger arm also has twice the visible labels.

Fits, forward passes and scores are those of phase3b_curves.py, at T=1. Any overlap between
source and validation stops the run.
"""

import argparse
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import torch

import learning_curves as lc
import manifest as lock
import metrics as m
import models as net
import phase3b_curves as b
import run as phase3

# phase3b_curves.version() of the finished learning curve run. It pins the Phase 3 code too.
PHASE3B_CODE = "cd40c3a349ddf06cc9abbfc220abc141c991fc3496292aa03f681d0d0c7188bd"
DEV_FOLDS = (0, 1, 2)
REPEATS = 10
MATCHED = {4: 128, 8: 64}  # Donors: spots per donor
SPOTS = 512
MAX_COMPONENTS = 4
SIZES = dict(donors_matched=(4, 8), coverage_connected=(2, 4))
FIELDS = (*b.SCORES, "mean_max_q", "mean_entropy")


def version():
    """Checkpoint version: the pinned engine and this file."""
    engine = b.version()
    if engine != PHASE3B_CODE:
        raise ValueError("phase3b_curves.py changed: " + engine)
    return lock.digest(dict(engine=engine, own=Path(__file__).read_text(encoding="utf8")))


# Source draws


def matched_draws(pool, repeats=REPEATS, seed=0):
    """Yield (replicate, donors, row indices), first 4 x 128 and then 8 x 64.

    Donors are taken in turn from each drawn component. The first four therefore cover every
    component, and the eight are as balanced as the donor counts allow. A donor's 64 spots
    are the first half of its 128.
    """
    n_low, n_high = MATCHED
    rows, owner = defaultdict(list), {}
    for i, (component, donor) in enumerate(zip(pool.components, pool.donors)):
        if donor:
            if owner.setdefault(donor, component) != component:
                raise ValueError("Donor in two components")
            rows[donor].append(i)
    eligible = defaultdict(list)
    for donor in sorted(rows):
        if len(rows[donor]) >= max(MATCHED.values()):
            eligible[owner[donor]].append(donor)
    for rep in range(repeats):
        rng = np.random.default_rng([seed, rep])
        chosen = rng.permutation(sorted(eligible)).tolist()[:MAX_COMPONENTS]
        banks = [rng.permutation(eligible[k]).tolist() for k in chosen]
        order = [bank[j] for j in range(n_high) for bank in banks if j < len(bank)][:n_high]
        if len(order) < n_high:
            raise ValueError("Too few eligible donors")
        spots = {d: rng.permutation(rows[d]) for d in order}
        for n in (n_low, n_high):
            yield rep, n, np.concatenate([spots[d][: MATCHED[n]] for d in order[:n]])


def source_draws(pool, genes, design, repeats=REPEATS):
    """Yield (replicate, size, rows or None for all, component x gene mask)."""
    if design == "donors_matched":
        full = np.ones((len(pool.ids), genes), bool)
        for rep, n, idx in matched_draws(pool, repeats):
            yield rep, n, idx, full
    elif design == "coverage_connected":
        blank = np.zeros((len(pool.ids), genes), "f")
        for rep in range(repeats):
            # The seed fixes the study and gene order, so only n differs.
            low, high = [
                lc.coverage(blank, pool.ids, n, rep)[1] for n in SIZES[design]
            ]
            if not (low <= high).all() or (low == high).all():
                raise ValueError("Coverage masks are not strictly nested")
            for n, mask in zip(SIZES[design], (low, high)):
                yield rep, n, None, mask
    else:
        raise ValueError(design)


def allocation(pool, idx):
    """Spots per component, and per known donor for drawn rows."""
    ix = slice(None) if idx is None else idx
    out = dict(spots_per_component=dict(Counter(pool.components[ix].tolist())))
    if idx is not None:
        out["spots_per_donor"] = dict(Counter(pool.donors[ix].tolist()))
    return out


def composition_shift(low, high):
    """Total variation distance between the component shares of two arms."""
    a, c = low["spots_per_component"], high["spots_per_component"]
    return 0.5 * sum(
        abs(a.get(k, 0) / sum(a.values()) - c.get(k, 0) / sum(c.values()))
        for k in {*a, *c}
    )


# Fit and score


def confidence(pred):
    """Mean largest gene probability and mean entropy in nats."""
    q = pred.double()
    q = q / q.sum(1, True)
    return dict(
        mean_max_q=float(q.amax(1).mean()),
        mean_entropy=float(torch.special.entr(q).sum(1).mean()),
    )


def score(scorer, counts, pred, truth, ref):
    """All fields of one section on spots with counts. Without a scorer, NumPy scores."""
    if scorer is None:
        out = b.score_numpy(truth, pred.cpu().numpy(), ref)
    else:
        out = scorer.score(counts, pred)
    return dict(out, **confidence(pred[counts.sum(1) > 0]))


def source(pool, idx, mask):
    device = pool.c.device
    code = pool.code if idx is None else pool.code[idx]
    visible = torch.as_tensor(mask, device=device)[torch.as_tensor(code, device=device)]
    if idx is None:
        return pool.x, pool.c, visible
    return pool.x[idx], pool.c[idx], visible


def run_design(fold, design, repeats=REPEATS):
    """Fit once per (size, replicate) and score every validation section."""
    cfg, rows, pool, device = fold.cfg, fold.cfg["rows"], fold.pool, fold.device
    if fold.overlap:
        raise ValueError("Validation overlaps the source pool")
    scorer = (
        b.CurveScorer(pool.ref, cfg, device) if phase3.use_torch_scoring(device) else None
    )
    fits = []
    for rep, size, idx, mask in source_draws(pool, len(cfg["panel"]), design, repeats):
        t0 = time.perf_counter()
        info = b.diagnostics(pool, idx, mask)
        b.sync(device)
        t1 = time.perf_counter()
        x, c, visible = source(pool, idx, mask)
        head, scale = b.fit_head(x, c, cfg["steps"], rep, visible)
        del x, c, visible
        b.sync(device)
        t2 = time.perf_counter()
        before, scores = m.Scorer.fallbacks, []
        for i in fold.shared:
            query, counts = fold.query(i)
            truth = fold.data[i][1]
            scores.append(
                dict(
                    section=rows[i]["id"],
                    component_id=rows[i]["component_id"],
                    donor=rows[i]["donor"] or "unknown:" + rows[i]["study"],
                    query_spots=len(query),
                    scored_spots=int((truth.sum(1) > 0).sum()),
                    **score(scorer, counts, b.predict(head, scale, query), truth, pool.ref),
                )
            )
        fits.append(
            dict(
                replicate=rep,
                size=size,
                **info,
                **allocation(pool, idx),
                numpy_fallbacks=m.Scorer.fallbacks - before,
                diagnostics_sec=t1 - t0,
                fit_sec=t2 - t1,
                eval_sec=time.perf_counter() - t2,
                scores=scores,
            )
        )
    keys = "diagnostics_sec", "fit_sec", "eval_sec"
    timing = {k: sum(f[k] for f in fits) for k in keys}
    return dict(
        fold=fold.fold,
        design=design,
        fits=fits,
        memory=fold.memory,
        timing=dict(timing, n_fits_executed=len(fits)),
    )


# Checkpoints


def dev_splits(cfg, folds=DEV_FOLDS):
    if set(DEV_FOLDS) & set(cfg["holdout"]):
        raise ValueError("Holdout fold")
    return b.dev_splits(cfg, folds)


def arms(obj):
    """Yield (low, high) fits of each replicate."""
    fits = {(f["replicate"], f["size"]): f for f in obj["fits"]}
    low, high = SIZES[obj["design"]]
    for rep in sorted({r for r, _ in fits}):
        yield fits[rep, low], fits[rep, high]


def check_pair(design, low, high):
    if not all(f["graph"]["connected"] and f["graph"]["n_components"] == 1 for f in (low, high)):
        raise ValueError("Disconnected co-observation graph")
    if set(low["spots_per_component"]) != set(high["spots_per_component"]):
        raise ValueError("Source components differ")
    if design == "coverage_connected":
        ok = all(set(f["studies"]) == {f["size"]} for f in (low, high))
        ok &= low["n_train_rows"] == high["n_train_rows"]
    else:
        ok = set(low["spots_per_donor"]) < set(high["spots_per_donor"])
        for f in (low, high):
            donors = f["spots_per_donor"]
            ok &= len(donors) == f["size"] and set(donors.values()) == {MATCHED[f["size"]]}
            ok &= f["n_train_rows"] == sum(f["spots_per_component"].values()) == SPOTS
    if not ok:
        raise ValueError("Arms are not matched")


def check_complete(cfg, split, design, obj):
    """Check the grid, the matching and the isolation of new and resumed checkpoints."""
    val = [cfg["rows"][i] for i in split[2]]
    expected = Counter(
        (rep, n, r["id"]) for rep in range(REPEATS) for n in SIZES[design] for r in val
    )
    found = Counter(
        (f["replicate"], f["size"], s["section"]) for f in obj["fits"] for s in f["scores"]
    )
    if (
        (obj["fold"], obj["design"]) != (split[0], design)
        or len(obj["fits"]) != REPEATS * 2
        or found != expected
    ):
        raise ValueError("Incomplete checkpoint")
    components, donors = [{r[k] for r in val if r[k]} for k in ("component_id", "donor")]
    for f in obj["fits"]:
        if components & set(f["spots_per_component"]) or donors & set(
            f.get("spots_per_donor", ())
        ):
            raise ValueError("Validation overlaps the source draw")
    for low, high in arms(obj):
        check_pair(design, low, high)


def summarize(objs):
    """Paired comparison of one design over the folds.

    Repeats are averaged within section, sections within donor, donors within component.
    Components have equal weight and are the units of the sign-flip test and bootstrap.
    """
    design = objs[0]["design"]
    values, folds = defaultdict(list), {}
    for obj in objs:
        for pair in arms(obj):
            for a, c in zip(*(f["scores"] for f in pair), strict=True):
                if a["section"] != c["section"]:
                    raise ValueError("Unpaired sections")
                key = a["component_id"], a["donor"], a["section"]
                values[key].append([[s[k] for k in FIELDS] for s in (a, c)])
                if folds.setdefault(a["component_id"], obj["fold"]) != obj["fold"]:
                    raise ValueError("Component in two folds")
    means = m.aggregate([(k, d, np.mean(v, 0)) for (k, d, _), v in sorted(values.items())])
    names = sorted(means)
    table = np.array([means[k] for k in names])  # component x arm x field
    endpoints = {}
    for j, field in enumerate(FIELDS):
        low, high = table[:, :, j].T
        delta, p, ci = m.inference(high - low)
        endpoints[field] = dict(
            low=float(low.mean()),
            high=float(high.mean()),
            delta=float(delta),
            p_sign_flip=float(p),
            ci95=[float(v) for v in ci],
            delta_by_fold={
                str(o["fold"]): float(
                    np.mean([h - w for k, w, h in zip(names, low, high) if folds[k] == o["fold"]])
                )
                for o in objs
            },
            delta_by_component={k: float(h - w) for k, w, h in zip(names, low, high)},
        )
    shift = {str(o["fold"]): [composition_shift(*pair) for pair in arms(o)] for o in objs}
    return dict(
        low=SIZES[design][0],
        high=SIZES[design][1],
        n_components=len(names),
        n_sections=len(values),
        n_repeats=REPEATS,
        endpoints=endpoints,
        component_share_shift={
            k: dict(mean=float(np.mean(v)), max=max(v)) for k, v in shift.items()
        },
        numpy_fallbacks=sum(f["numpy_fallbacks"] for o in objs for f in o["fits"]),
    )


def run_all(cfg, data, out, device="cpu"):
    """Write six checkpoints and the summary. Existing checkpoints are validated and kept.

    data is indexed like cfg["rows"]. It may be None when every checkpoint exists.
    """
    lock.validate(cfg)
    code = version()
    objs, done = defaultdict(list), []
    for split in dev_splits(cfg):
        fold = None
        for design in SIZES:
            path = Path(out) / "sens3b" / f"{split[0]}_{design}.json"
            resumed = path.exists()
            if not resumed:
                if data is None:
                    raise ValueError(f"Missing {path}")
                fold = fold or b.Fold(cfg, data, split, device)
                obj = run_design(fold, design)
                check_complete(cfg, split, design, obj)
                phase3.write_checkpoint(path, obj, cfg, code)
            obj = phase3.read_checkpoint(path, cfg, code)
            check_complete(cfg, split, design, obj)
            objs[design].append(obj)
            done.append(dict(fold=split[0], design=design, resumed=resumed, **obj["timing"]))
            print(json.dumps(dict(checkpoint=str(path), **done[-1])), flush=True)
        del fold
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    report = dict(
        manifest=cfg["sha256"],
        code=code,
        inputs=cfg.get("inputs"),
        note="T=1. Unadjusted p-values. Components of one fold share the same source fits.",
        designs={design: summarize(v) for design, v in objs.items()},
        checkpoints=done,
    )
    phase3.atomic(Path(out) / "sens3b_summary.json", report)
    return report


# Benchmark


def benchmark_one(cfg, data, device="cpu", fold=1):
    """One repeat of one fold, checked on one section against models.fit and NumPy.

    The reference refits on the same device and scores on the CPU. Sections that the torch
    scorer hands to NumPy prove nothing, so at least one case must stay on the torch path.
    """
    device = torch.device(device)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    (split,) = dev_splits(cfg, [fold])
    t0 = time.perf_counter()
    tensors = b.Fold(cfg, data, split, device)
    b.sync(device)
    setup = time.perf_counter() - t0
    runs = {d: run_design(tensors, d, 1) for d in SIZES}
    memory = b.peak_memory(device)

    pool = tensors.pool
    by_size = sorted(tensors.shared, key=lambda i: cfg["rows"][i]["n"])
    i = by_size[len(by_size) // 2]
    name, truth = cfg["rows"][i]["id"], data[i][1]
    query, counts = tensors.query(i)
    scorer = b.CurveScorer(pool.ref, cfg, device)
    gaps, torch_cases = {}, 0
    for design, obj in runs.items():
        draws = source_draws(pool, len(cfg["panel"]), design, 1)
        for (rep, size, idx, mask), fit in zip(draws, obj["fits"], strict=True):
            x, c, visible = source(pool, idx, mask)
            pred = net.fit(x, c, query, "mult", cfg["steps"], rep, visible=visible)
            del x, c, visible
            want = score(None, counts.cpu(), pred.cpu(), truth, pool.ref)
            before = m.Scorer.fallbacks
            direct = score(scorer, counts, pred, truth, pool.ref)
            torch_cases += m.Scorer.fallbacks == before
            (stored,) = [s for s in fit["scores"] if s["section"] == name]
            gaps[f"{design}={size}"] = max(
                abs(got[k] - want[k]) for got in (stored, direct) for k in FIELDS
            )
    worst = max(gaps.values())
    return dict(
        device=torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
        fold=fold,
        query_section=name,
        steps=cfg["steps"],
        setup_sec=setup,
        timing={d: o["timing"] for d, o in runs.items()},
        parity_max=worst,
        parity_by_case=gaps,
        torch_scored_cases=torch_cases,
        parity_ok=worst <= b.TOLERANCE and torch_cases > 0,
        numpy_fallbacks=sum(f["numpy_fallbacks"] for o in runs.values() for f in o["fits"]),
        memory_plan=tensors.memory,
        **memory,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mode", required=True, choices=["benchmark_one", "run"])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--inputs", type=Path, help="Phase 3 inputs.json")
    parser.add_argument(
        "--data", choices=["cached", "synthetic"], default="cached", help="benchmark_one only"
    )
    parser.add_argument("--fold", type=int, choices=DEV_FOLDS, default=1, help="benchmark_one only")
    args = parser.parse_args(argv)
    synthetic = args.data == "synthetic"
    if args.mode == "run" and synthetic:
        parser.error("run uses cached data")
    if not synthetic and args.inputs is None:
        parser.error("Cached data needs --inputs")
    code = version()
    if synthetic:
        cfg, data = b.synthetic(genes=40, spots=130, steps=20, components=20)
    else:
        cfg = lock.load()
        dev_splits(cfg)
        cfg, data = b.load_development(cfg, args.inputs)
    if args.mode == "run":
        report = run_all(cfg, data, args.out, args.device)
        print(json.dumps(dict(done=True, checkpoints=len(report["checkpoints"]))), flush=True)
        return
    report = dict(benchmark_one(cfg, data, args.device, args.fold), data=args.data, code=code)
    print(json.dumps(report), flush=True)
    phase3.atomic(args.out / "sens3b_benchmark.json", report)
    if not report["parity_ok"]:
        raise SystemExit(f"Parity failure: {report['parity_max']}, torch cases {report['torch_scored_cases']}")


if __name__ == "__main__":
    main()
