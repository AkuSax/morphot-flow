"""Phase 3B learning curves with one source fit per (fold, design, size, replicate).

learning_curves.experiment() refits the same model for every query section, because its
source draws, masks and seeds do not depend on the query. This runner fits once and scores
every held-out section. A section whose component or donor occurs in the source pool never
sees the shared fit: it gets its own fit on a pool without those rows.

The forward pass runs once per section, not on concatenated sections. Float32 matrix
products depend on the batch shape in the last bits, so only this matches experiment().

The Phase 3 modules are imported unchanged and checked against their pinned hash.
"""

import argparse
import json
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import torch

import learning_curves as lc
import manifest as lock
import metrics as m
import models as net
import run as phase3

PHASE3_CODE = "249385a95f3c9df88a5caac8b0ecc3ed31e0be8b6e615a25b0c56de466c4c9cd"
# Digest of the inputs.json that the A100 pilot recorded.
PHASE3_INPUTS = "29dc5efd1e47f7a89e761120cb66e9080916870d6b1d0a2a5709044f2df6ded2"
DESIGNS = ("donors", "studies", "coverage")
SCORES = ("G", "equal", "panel")
TOLERANCE = 1e-12
CHUNK = 65536


def version():
    """Checkpoint version: the pinned Phase 3 code and this file."""
    code = phase3.code_hash()
    if code != PHASE3_CODE:
        raise ValueError("Phase 3 code changed: " + code)
    own = Path(__file__).read_text(encoding="utf8")
    return lock.digest(dict(phase3=code, phase3b=own))


# Source pool and query isolation


@dataclass
class Pool:
    """Source rows of one fit group. x, c and ref are None in metadata-only audits."""

    x: torch.Tensor | None
    c: torch.Tensor | None
    components: np.ndarray
    donors: np.ndarray
    ref: np.ndarray | None

    def __post_init__(self):
        # Sorted, so rows of ids match the study order inside lc.coverage.
        self.ids, self.code = np.unique(self.components, return_inverse=True)
        self.known = {d for d in self.donors if d}

    def subset(self, keep):
        ix = torch.as_tensor(np.flatnonzero(keep), device=self.c.device)
        c = self.c[ix]
        return Pool(
            self.x[ix], c, self.components[keep], self.donors[keep], reference(c)
        )


def reference(c):
    """metrics.reference on the device. Float64 sums of integer counts are exact."""
    total = sum(b.sum(0, dtype=torch.float64) for b in c.split(CHUNK))
    ref = total.cpu().numpy() + 0.5
    return ref / ref.sum()


def plan_queries(pool, rows, val):
    """Split queries into those isolated from the pool and those that overlap it."""
    ids = set(pool.ids.tolist())
    shared, overlap = [], []
    for i in val:
        component, donor = rows[i]["component_id"], rows[i]["donor"]
        if not component:
            raise ValueError("Missing query component")
        leaks = component in ids or (donor and donor in pool.known)
        (overlap if leaks else shared).append(i)
    if shared:
        # The check that experiment() makes, for all shared queries at once.
        lc.disjoint(
            (pool.components, pool.donors),
            (
                [rows[i]["component_id"] for i in shared],
                [rows[i]["donor"] for i in shared],
            ),
        )
    return shared, overlap


def isolated_pool(pool, row):
    """The pool without rows that share the query's component or donor."""
    keep = pool.components != row["component_id"]
    if row["donor"]:
        keep &= np.array([d != row["donor"] for d in pool.donors], bool)
    out = pool.subset(keep)
    lc.disjoint(
        (out.components, out.donors), ([row["component_id"]], [row["donor"]])
    )
    return out


# Memory


def free_bytes(device):
    device = torch.device(device)
    if device.type == "cuda":
        reusable = torch.cuda.memory_reserved(device) - torch.cuda.memory_allocated(
            device
        )
        return torch.cuda.mem_get_info(device)[0] + reusable
    try:
        import psutil
    except ImportError:
        return None
    return psutil.virtual_memory().available


def memory_plan(n_train, n_query, largest, dim, genes, free):
    """Decide before allocating whether query sections can stay on the device.

    Fit scratch: a masked count copy plus the mask and its complement. Scoring: about 12
    float64 copies of one section. Both are counted although they never coexist.
    """
    pool = 4 * n_train * (dim + genes + 3)
    scratch = 6 * n_train * genes + 96 * largest * genes
    base = 1.1 * (pool + scratch) + 4 * largest * (dim + genes)
    resident = base + 4 * n_query * (dim + genes)
    if free is not None and base > free:
        raise MemoryError(f"Need {base / 1e9:.1f} GB, {free / 1e9:.1f} GB are free")
    keep = free is not None and resident <= 0.9 * free
    return dict(
        resident_queries=keep,
        required_gb=round((resident if keep else base) / 1e9, 2),
        free_gb=None if free is None else round(free / 1e9, 2),
    )


def peak_memory(device):
    out = dict(peak_vram_gb=None, peak_ram_gb=None)
    if torch.device(device).type == "cuda":
        out["peak_vram_gb"] = round(torch.cuda.max_memory_reserved(device) / 1e9, 3)
    rss = phase3._host_rss_mb()
    if rss is None:
        try:
            import psutil

            info = psutil.Process().memory_info()
            rss = getattr(info, "peak_wset", info.rss) / 1024**2
        except ImportError:
            return out
    out["peak_ram_gb"] = round(rss * 1024**2 / 1e9, 3)
    return out


class Fold:
    """Source pool and held-out sections of one development fold."""

    def __init__(self, cfg, data, split, device):
        self.cfg, self.data, self.device = cfg, data, torch.device(device)
        self.fold, self.train, self.val = split[0], list(split[1]), list(split[2])
        if self.fold in cfg["holdout"]:
            raise ValueError("Holdout fold")
        rows = cfg["rows"]
        if any(rows[i]["fold"] in cfg["holdout"] for i in self.train + self.val):
            raise ValueError("Holdout section")
        n = {i: len(data[i][0]) for i in {*self.train, *self.val}}
        dim, genes = data[self.train[0]][0].shape[1], len(cfg["panel"])
        self.memory = memory_plan(
            sum(n[i] for i in self.train),
            sum(n[i] for i in self.val),
            max(n[i] for i in self.val),
            dim,
            genes,
            free_bytes(device),
        )
        # The same rows and order as the curves mode of run.py, zero-count rows included.
        x, c, _, idx = phase3.join(data, self.train, device, False)
        self.pool = Pool(x, c, *labels(rows, idx), reference(c))
        self.shared, self.overlap = plan_queries(self.pool, rows, self.val)
        self.cache = {}

    def query(self, i):
        if i in self.cache:
            return self.cache[i]
        out = tuple(
            torch.as_tensor(a, device=self.device, dtype=torch.float32)
            for a in self.data[i][:2]
        )
        if self.memory["resident_queries"]:
            self.cache[i] = out
        return out

    def groups(self):
        """Yield (pool, queries, shared). Overlapping queries come one at a time."""
        if self.shared:
            yield self.pool, self.shared, True
        for i in self.overlap:
            yield isolated_pool(self.pool, self.cfg["rows"][i]), [i], False


def labels(rows, idx):
    return (
        np.array([r["component_id"] for r in rows])[idx],
        np.array([r["donor"] for r in rows], object)[idx],
    )


# Source draws and diagnostics


def source_draws(pool, genes, design, spec, repeats, seed=0):
    """Yield (replicate, size, rows or None for all, component x gene mask).

    Same order and random numbers as experiment(). A row's mask depends only on its
    component, so lc.coverage is called with one row per component.
    """
    sizes = spec[design]
    if design == "coverage":
        blank = np.zeros((len(pool.ids), genes), "f")
        for rep in range(repeats):
            for n in sizes:
                yield rep, n, None, lc.coverage(blank, pool.ids, n, seed + rep)[1]
        return
    if design not in DESIGNS:
        raise ValueError(design)
    fixed = spec["fixed_donors"] if design == "studies" else None
    if design == "studies" and fixed is None:
        raise ValueError("Declare fixed donor count")
    full = np.ones((len(pool.ids), genes), bool)
    for rep, n, idx in lc.draws(
        pool.components, pool.donors, sizes, spec["cap"], fixed, repeats, seed
    ):
        yield rep, n, idx, full


def summary(v):
    v = np.asarray(v)
    return dict(
        min=int(v.min()),
        median=float(np.median(v)),
        mean=float(v.mean()),
        max=int(v.max()),
    )


def connectivity(mask):
    """Genes are linked when one training row shows both.

    The softmax loss of a row only constrains ratios between its visible genes. Between
    disconnected gene groups the relative scale is therefore not identified by the data.
    """
    graph = lc.co_observation(mask)
    sizes = np.bincount(graph["gene_components"])
    connected = len(sizes) == 1
    return dict(
        connected=connected,
        n_components=len(sizes),
        largest_component_fraction=float(sizes.max() / sizes.sum()),
        relative_scale_identified=connected,
    ), graph


def diagnostics(pool, idx, mask):
    """Exposure of one fit. The per-gene lists match the fields of experiment()."""
    code = pool.code if idx is None else pool.code[idx]
    donors = pool.donors if idx is None else pool.donors[idx]
    rows = np.bincount(code, minlength=len(pool.ids))
    used = rows > 0
    pairs = {(d, k) for d, k in zip(donors.tolist(), code.tolist()) if d}
    names = {d: j for j, d in enumerate(sorted({d for d, _ in pairs}))}
    owner = np.zeros((len(names), len(pool.ids)), int)
    for d, k in pairs:
        owner[names[d], k] = 1
    visible = mask[used]
    graph, raw = connectivity(visible)
    out = dict(
        n_train_rows=len(code),
        n_train_components=int(used.sum()),
        n_train_donors=len(names),
        n_rows_without_donor=sum(not d for d in donors),
        graph=graph,
        gene_components=raw["gene_components"],
        spots=(rows @ mask).tolist(),
        studies=visible.sum(0).tolist(),
        donors=((owner @ mask) > 0).sum(0).tolist(),
    )
    out["visible_rows_per_gene"] = summary(out["spots"])
    if pool.c is not None:
        device = pool.c.device
        shown = torch.as_tensor(mask, device=device)
        ix = torch.arange(len(pool.c)) if idx is None else torch.as_tensor(idx)
        codes = torch.as_tensor(code, device=device)
        nonzero = sum(
            ((pool.c[a.to(device)] > 0) & shown[k]).sum(0)
            for a, k in zip(ix.split(CHUNK), codes.split(CHUNK))
        ).cpu()
        out["nonzero_rows_per_gene"] = summary(nonzero.numpy())
        out["n_genes_never_detected"] = int((nonzero == 0).sum())
    return out


# Fit and score


def fit_head(x, c, steps, seed, visible, batch=512):
    """models.fit(kind="mult", visible=...) up to its prediction step.

    models.fit does not return the network, so its loop is repeated here. The Phase 3 hash
    pins the original, and a test requires bitwise equal predictions.
    """
    torch.manual_seed(seed)
    c = c.masked_fill(~visible, 0)
    head = net.Head(x.shape[1], c.shape[1]).to(x)
    opt = torch.optim.AdamW(head.parameters(), lr=0.002)
    rng = torch.Generator(device=x.device).manual_seed(seed)
    scale = c.sum(1).mean().clamp_min(1)
    for _ in range(steps):
        i = torch.randint(len(x), (batch,), generator=rng, device=x.device)
        z = head(x[i])[0].masked_fill(~visible[i], -1e9)
        loss = net.count_loss(z, c[i], "mult") / scale
        opt.zero_grad()
        loss.backward()
        opt.step()
    return head, scale


@torch.no_grad()
def predict(head, scale, query):
    return head(query)[0].softmax(1).mul_(scale)


def score_numpy(truth, pred, p):
    """The scoring lines of experiment()."""
    pred = m.positive(pred)
    keep = truth.sum(1) > 0
    score, equal = m.gain(truth, pred, p)
    panel = m.pearson(
        np.log1p(1e4 * m.fractions(pred[keep])),
        np.log1p(1e4 * m.fractions(truth[keep])),
    )
    return dict(G=float(score), equal=float(equal), panel=float(panel))


class CurveScorer(m.Scorer):
    """The three curve endpoints with the guards of metrics.Scorer.

    section_scores() also computes shuffles, programs and full-assay scores, and its panel
    score uses tempered rates. Curves need none of these.
    """

    def score(self, c, r):
        def fallback():
            m.Scorer.fallbacks += 1
            return score_numpy(c.cpu().numpy(), r.cpu().numpy(), self.p)

        rates = r.double().clamp_min(m.FLOOR)
        if not self._safe(c, rates, 1.0):
            return fallback()
        keep = c.sum(1) > 0
        C, R = c[keep].double(), rates[keep]
        mass = C.sum(1, True)
        q = R / R.sum(1, True)
        z = (q / self.P).log_()
        z.masked_fill_(z.abs() < 5e-16, 0)
        s = (C * z).sum(1)
        del z
        condition = []

        def standard(x):
            size = x.abs().amax(0)
            x = x - x.mean(0)
            norm = x.norm(dim=0)
            spread = norm / len(x) ** 0.5
            constant = spread <= 1e-13 * size.clamp_min(1e-3)
            condition.append(torch.where(constant, 0, size / spread).mean())
            return x.div_(torch.where(spread > 1e-9, norm, torch.inf))

        u = standard((1e4 * q).log1p_())
        v = standard((1e4 * (C / mass)).log1p_())
        out = [s.sum() / mass.sum(), (s / mass[:, 0]).mean(), (u * v).sum(0).mean()]
        *values, worst = torch.stack([*out, torch.stack(condition).max()]).tolist()
        if not worst <= m.MAX_CONDITION or not np.isfinite(values).all():
            return fallback()
        return dict(zip(SCORES, values))


def sync(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)


def run_design(fold, design, repeats=None):
    """All fits of one design, each scored on every query it may see."""
    cfg, rows, device = fold.cfg, fold.cfg["rows"], fold.device
    spec = cfg["curves"]
    repeats = spec["repeats"] if repeats is None else repeats
    genes = len(cfg["panel"])
    fits = []
    for pool, queries, shared in fold.groups():
        scorer = (
            CurveScorer(pool.ref, cfg, device)
            if phase3.use_torch_scoring(device)
            else None
        )

        def score(i, head, scale):
            t0 = time.perf_counter()
            query, counts = fold.query(i)
            pred = predict(head, scale, query)
            if scorer is None:
                truth = fold.data[i][1]
                s = score_numpy(truth, pred.numpy(), pool.ref)
            else:
                s = scorer.score(counts, pred)
            return dict(
                section=rows[i]["id"],
                component_id=rows[i]["component_id"],
                donor=rows[i]["donor"] or "unknown:" + rows[i]["study"],
                query_spots=len(query),
                scored_spots=int((fold.data[i][1].sum(1) > 0).sum()),
                **s,
                eval_sec=time.perf_counter() - t0,
            )

        for rep, size, idx, mask in source_draws(pool, genes, design, spec, repeats):
            t0 = time.perf_counter()
            info = diagnostics(pool, idx, mask)
            sync(device)
            t1 = time.perf_counter()
            code = pool.code if idx is None else pool.code[idx]
            visible = torch.as_tensor(mask, device=device)[
                torch.as_tensor(code, device=device)
            ]
            x, c = (pool.x, pool.c) if idx is None else (pool.x[idx], pool.c[idx])
            head, scale = fit_head(x, c, cfg["steps"], rep, visible)
            del x, c, visible
            sync(device)
            t2 = time.perf_counter()
            scores = [score(i, head, scale) for i in queries]
            fits.append(
                dict(
                    replicate=rep,
                    size=size,
                    shared=shared,
                    n_queries=len(queries),
                    **info,
                    diagnostics_sec=t1 - t0,
                    fit_sec=t2 - t1,
                    eval_sec=time.perf_counter() - t2,
                    scores=scores,
                )
            )
        del pool, scorer
    if device.type == "cuda":
        torch.cuda.empty_cache()
    naive = sum(f["n_queries"] for f in fits)
    return dict(
        fold=fold.fold,
        design=design,
        fits=fits,
        fallback_sections=[rows[i]["id"] for i in fold.overlap],
        memory=fold.memory,
        timing=dict(
            diagnostics_sec=sum(f["diagnostics_sec"] for f in fits),
            fit_sec=sum(f["fit_sec"] for f in fits),
            eval_sec=sum(f["eval_sec"] for f in fits),
            n_fits_executed=len(fits),
            n_fits_saved=naive - len(fits),
        ),
    )


def run_fold_curves(cfg, data, split, device="cpu", designs=DESIGNS, repeats=None):
    fold = Fold(cfg, data, split, device)
    return {design: run_design(fold, design, repeats) for design in designs}


def experiment_rows(obj, section):
    """Rows of one section in the layout of learning_curves.experiment()."""
    out = []
    for f in obj["fits"]:
        for s in f["scores"]:
            if s["section"] != section:
                continue
            row = dict(design=obj["design"], replicate=f["replicate"], size=f["size"])
            row.update({k: s[k] for k in SCORES})
            row.update({k: f[k] for k in ("spots", "studies", "donors")})
            if obj["design"] == "coverage":
                row["identifiable"] = f["graph"]["connected"]
                row["gene_components"] = f["gene_components"]
            out.append(row)
    return out


def naive_rows(fold, i, design, repeats=None, pool=None):
    """learning_curves.experiment() for one query, called as run.py calls it."""
    cfg, pool = fold.cfg, pool or fold.pool
    row, spec = cfg["rows"][i], cfg["curves"]
    return list(
        lc.experiment(
            pool.x,
            pool.c,
            pool.components,
            pool.donors,
            torch.as_tensor(fold.data[i][0], device=fold.device, dtype=torch.float32),
            fold.data[i][1],
            pool.ref,
            design,
            spec[design],
            spec["cap"],
            cfg["steps"],
            spec["repeats"] if repeats is None else repeats,
            spec["fixed_donors"],
            query_studies=[row["component_id"]],
            query_donors=[row["donor"]],
        )
    )


def parity(a, b):
    """Largest score difference. Every other field must be equal."""
    if len(a) != len(b) or not a:
        raise ValueError("Row count mismatch")
    worst = 0.0
    for u, v in zip(a, b):
        if u.keys() != v.keys() or any(u[k] != v[k] for k in u if k not in SCORES):
            raise ValueError("Curve metadata mismatch")
        gaps = [abs(float(u[k]) - float(v[k])) for k in SCORES]
        worst = max(worst, *(g if np.isfinite(g) else np.inf for g in gaps))
    return worst


# Checkpoints


def dev_splits(cfg, folds=None):
    dev = [k for k in range(cfg["folds"]) if k not in cfg["holdout"]]
    if folds is not None and not set(folds) <= set(dev):
        raise ValueError(f"Development folds are {dev}")
    return [
        s for s in phase3.splits(cfg) if s[0] in (dev if folds is None else folds)
    ]


def check_complete(cfg, split, design, obj):
    spec = cfg["curves"]
    expected = {
        (rep, n, cfg["rows"][i]["id"])
        for rep in range(spec["repeats"])
        for n in spec[design]
        for i in split[2]
    }
    found = [
        (f["replicate"], f["size"], s["section"])
        for f in obj["fits"]
        for s in f["scores"]
    ]
    if (
        obj["fold"] != split[0]
        or obj["design"] != design
        or len(found) != len(expected)
        or set(found) != expected
    ):
        raise ValueError("Incomplete checkpoint")


def run_all_curves(cfg, data, out, device="cpu", folds=None):
    """Write one checkpoint per fold and design. Existing ones are validated and kept.

    data is indexed like cfg["rows"]. It may be None when every checkpoint exists.
    """
    lock.validate(cfg)
    code = version()
    done = []
    for split in dev_splits(cfg, folds):
        fold = None
        for design in DESIGNS:
            path = Path(out) / "curves3b" / f"{split[0]}_{design}.json"
            resumed = path.exists()
            if not resumed:
                if data is None:
                    raise ValueError(f"Missing {path}")
                fold = fold or Fold(cfg, data, split, device)
                obj = run_design(fold, design)
                check_complete(cfg, split, design, obj)
                phase3.write_checkpoint(path, obj, cfg, code)
            obj = phase3.read_checkpoint(path, cfg, code)
            check_complete(cfg, split, design, obj)
            done.append(
                dict(
                    fold=split[0],
                    design=design,
                    resumed=resumed,
                    fallback_sections=obj["fallback_sections"],
                    disconnected_fits=sum(
                        not f["graph"]["connected"] for f in obj["fits"]
                    ),
                    **obj["timing"],
                )
            )
            print(json.dumps(dict(checkpoint=str(path), **done[-1])), flush=True)
        del fold
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    total = {k: sum(d[k] for d in done) for k in done[0] if k.endswith("_sec")}
    total.update({k: sum(d[k] for d in done) for k in done[0] if k.startswith("n_fits")})
    report = dict(manifest=cfg["sha256"], code=code, total=total, checkpoints=done)
    phase3.atomic(Path(out) / "curves3b_summary.json", report)
    return report


# Data


def load_development(cfg, inputs, expected=PHASE3_INPUTS):
    """Read the development sections only, and check them against Phase 3's inputs.json."""
    known = lock.read(Path(inputs))
    if lock.digest(known) != expected:
        raise ValueError("inputs.json hash mismatch")
    dev = [i for i, r in enumerate(cfg["rows"]) if r["fold"] not in cfg["holdout"]]
    names = {cfg["rows"][i]["id"] for i in dev}
    sections, hashes = phase3.download(dict(cfg, rows=[cfg["rows"][i] for i in dev]))
    if hashes != {k: v for k, v in known.items() if k.split("/")[-2] in names}:
        raise ValueError("Development inputs differ from inputs.json")
    data = [None] * len(cfg["rows"])
    for i, section in zip(dev, sections):
        data[i] = section
    return dict(cfg, inputs=expected), data


def synthetic(
    genes=24, dim=16, spots=40, steps=5, components=10, donors=3, curves=None, seed=4
):
    """Two components per fold, one section per donor, plus sections without a donor."""
    rng = np.random.default_rng(seed)
    rows = []
    for k in range(components):
        for d in [*range(donors), None][: donors + (k % 3 == 0)]:
            rows.append(
                dict(
                    id=f"S{k}_{d}",
                    study=f"study{k}",
                    donor=None if d is None else f"study{k}|{d}",
                    component_id=f"study{k}",
                    n=spots + 3 * (len(rows) % 4),
                )
            )
    for fold, (_, val) in enumerate(lc.folds(rows, 5)):
        for i in val:
            rows[i]["fold"] = fold
    cfg = dict(
        phase3.synthetic()[0],
        rows=rows,
        panel=[f"g{j}" for j in range(genes)],
        folds=5,
        holdout=[3, 4],
        steps=steps,
        curves=curves
        or dict(
            cap=16, repeats=3, donors=[4, 8], studies=[2, 3], fixed_donors=3,
            coverage=[1, 2],
        ),
    )  # fmt: skip
    del cfg["sha256"]
    cfg["sha256"] = lock.digest(cfg)
    weights = rng.normal(size=(dim, genes)) / dim**0.5
    data = []
    for r in rows:
        x = rng.normal(size=(r["n"], dim)).astype(np.float16)
        c = rng.poisson(np.exp(0.5 + x @ weights)).astype("f")
        c[0] = 0  # Curves keep rows without counts.
        aux = np.column_stack((rng.random((len(x), 2)), c.sum(1) + 10)).astype("f")
        data.append((x, c, aux))
    return cfg, data


# Benchmark


def locked_workload():
    """Fits and scored spots of the locked manifest."""
    cfg = lock.load()
    spec, n = cfg["curves"], [r["n"] for r in cfg["rows"]]
    val = [s[2] for s in dev_splits(cfg)]
    settings = sum(len(spec[d]) for d in DESIGNS) * spec["repeats"]
    return dict(
        fits_per_design={
            d: len(val) * len(spec[d]) * spec["repeats"] for d in DESIGNS
        },
        shared_fits=len(val) * settings,
        naive_fits=sum(map(len, val)) * settings,
        scored_spots=sum(n[i] for v in val for i in v) * settings,
        steps=cfg["steps"],
    )


def pilot_estimate(work, path=lock.HERE / "gpu_pilot_report.json"):
    """A100 estimate from the pilot's mult arm, without any Phase 3B GPU measurement.

    The arm made 12 fits of 2,000 steps and scored each development spot once per seed.
    Its whole time is charged to the fits and again to the scoring.
    """
    if not path.exists():
        return None
    report = lock.read(path)
    arm = report["pilot_arms"]["mult"]
    fit = arm["elapsed_sec"] / arm["n_fits"]
    spots = report["pilot_train_spots"] + report["pilot_val_spots"]
    score = arm["elapsed_sec"] / (spots * len(report["pilot_seeds"]))
    return dict(
        basis="pilot mult arm on " + report["gpu_name"],
        fit_hours=work["shared_fits"] * fit / 3600,
        eval_hours=work["scored_spots"] * score / 3600,
        total_hours=(work["shared_fits"] * fit + work["scored_spots"] * score) / 3600,
        unshared_fit_hours=work["naive_fits"] * fit / 3600,
    )


def benchmark_one(cfg, data, device="cpu", fold=1, repeats=1):
    """Time one fold, and compare one query section with unshared experiment() calls."""
    device = torch.device(device)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    (split,) = dev_splits(cfg, [fold])
    fallbacks = m.Scorer.fallbacks
    t0 = time.perf_counter()
    tensors = Fold(cfg, data, split, device)
    sync(device)
    setup = time.perf_counter() - t0
    shared = {d: run_design(tensors, d, repeats) for d in DESIGNS}
    fallbacks = m.Scorer.fallbacks - fallbacks
    memory = peak_memory(device)  # Before the unshared calls, which need more.

    by_size = sorted(tensors.shared, key=lambda i: cfg["rows"][i]["n"])
    query = by_size[len(by_size) // 2]
    name = cfg["rows"][query]["id"]
    gaps, unshared = {}, {}
    for d in DESIGNS:
        t0 = time.perf_counter()
        rows = naive_rows(tensors, query, d, repeats)
        unshared[d] = (time.perf_counter() - t0) / len(rows)
        gaps[d] = parity(experiment_rows(shared[d], name), rows)

    timing = {d: shared[d]["timing"] for d in DESIGNS}
    work = locked_workload()
    spots = sum(
        s["query_spots"] for d in DESIGNS for f in shared[d]["fits"] for s in f["scores"]
    )
    rate = sum(t["eval_sec"] for t in timing.values()) / spots
    step_scale = work["steps"] / cfg["steps"]
    fit_total = sum(
        n
        * (timing[d]["fit_sec"] * step_scale + timing[d]["diagnostics_sec"])
        / timing[d]["n_fits_executed"]
        for d, n in work["fits_per_design"].items()
    )
    projected = (fit_total + rate * work["scored_spots"]) / 3600
    report = dict(
        device=torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
        fold=fold,
        query_section=name,
        shape=dict(
            train_spots=len(tensors.pool.x),
            query_sections=len(tensors.val),
            dim=tensors.pool.x.shape[1],
            genes=len(cfg["panel"]),
            steps=cfg["steps"],
            repeats=repeats,
        ),
        setup_sec=setup,
        timing=timing,
        unshared_sec_per_fit=unshared,
        parity_max=max(gaps.values()),
        parity_by_design=gaps,
        parity_ok=max(gaps.values()) <= TOLERANCE,
        numpy_fallback_sections=fallbacks,
        memory_plan=tensors.memory,
        **memory,
        locked_workload=work,
        # Measured seconds on this device and data shape, scaled to the locked fit count.
        projected_hours_this_device=projected,
        a100_estimate_from_pilot=pilot_estimate(work),
        connectivity={
            f"{d}={f['size']}": f["graph"] for d in DESIGNS for f in shared[d]["fits"]
        },
    )
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--mode", required=True, choices=["benchmark_one", "run"])
    parser.add_argument("--out", type=Path, help="output directory (required for run)")
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--inputs", type=Path, help="Phase 3 inputs.json")
    parser.add_argument("--inputs-sha256", default=PHASE3_INPUTS)
    parser.add_argument("--folds", type=phase3.fold_list, help="run: subset of 0,1,2")
    bench = parser.add_argument_group("benchmark_one")
    bench.add_argument("--data", choices=["synthetic", "cached"], default="synthetic")
    bench.add_argument("--fold", type=int, default=1)
    bench.add_argument("--repeats", type=int, default=1)
    bench.add_argument("--genes", type=int, default=1321)
    bench.add_argument("--dim", type=int, default=1536)
    bench.add_argument("--spots", type=int, default=300, help="per synthetic section")
    bench.add_argument("--steps", type=int, default=2000, help="synthetic data only")
    args = parser.parse_args(argv)
    cached = args.mode == "run" or args.data == "cached"
    if args.mode == "run" and args.out is None:
        parser.error("run needs --out")
    if cached and args.inputs is None:
        parser.error("Cached data needs --inputs")
    code = version()
    if cached:
        cfg = lock.load()
        dev_splits(cfg, args.folds if args.mode == "run" else [args.fold])
        cfg, data = load_development(cfg, args.inputs, args.inputs_sha256)
    else:
        spec = lock.load()["curves"]
        cfg, data = synthetic(
            args.genes, args.dim, args.spots, args.steps, 20, 3, spec
        )
    if args.mode == "run":
        report = run_all_curves(cfg, data, args.out, args.device, args.folds)
        print(json.dumps(dict(done=True, **report["total"])), flush=True)
        return
    report = benchmark_one(cfg, data, args.device, args.fold, args.repeats)
    report.update(data=args.data, code=code)
    if args.out:
        phase3.atomic(args.out / "phase3b_benchmark.json", report)
    print(json.dumps(report, indent=1), flush=True)
    if not report["parity_ok"]:
        raise SystemExit(f"Parity failure: {report['parity_max']}")


if __name__ == "__main__":
    main()
