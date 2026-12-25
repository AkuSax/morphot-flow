"""Local and VM runner. Validate the entire development cache before fitting."""

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import hashlib
import io
import json
import os
import re
import time
from pathlib import Path

import numpy as np
import torch

import learning_curves as lc
import manifest as lock
import metrics as m
import models as net


def indices(ix, limit):
    return (
        ix.ndim == 1
        and ix.dtype.kind in "iu"
        and len(np.unique(ix)) == len(ix)
        and (ix >= 0).all()
        and (ix < limit).all()
    )


def read_section(fetch, row, cfg):
    import anndata

    sid = row["id"]
    if not re.fullmatch("[A-Za-z0-9_-]+", sid) or sid not in cfg["sections"]:
        raise ValueError(sid)
    meta = json.loads(fetch("meta.json"))
    if (
        meta["id"] != sid
        or meta["is_integer_counts"] is not True
        or lock.digest(meta) != row["metadata_sha256"]
    ):
        raise ValueError("Cache version mismatch " + sid)
    with np.load(io.BytesIO(fetch("features.npz"))) as f:
        x = f["uni2h"]
        if (
            x.dtype != np.float16
            or x.shape != (row["n"], 1536)
            or not np.isfinite(x).all()
        ):
            raise ValueError("Invalid FP16 features " + sid)
    with np.load(io.BytesIO(fetch("units.npz"))) as f:
        idx, bc, full = f["st_row_idx"], f["barcodes"].astype(str), f["T_b"]
        patch = f["patch_row_idx"]
        aux = np.column_stack([f["tissue_fraction"], f["macenko_h_od"], full]).astype(
            "f"
        )
    data = anndata.read_h5ad(io.BytesIO(fetch(sid + ".h5ad")))
    if (
        not indices(idx, data.n_obs)
        or not indices(patch, meta["n_patches_raw"])
        or len(idx) != len(x)
        or len(patch) != len(x)
        or len(x) != meta["n_aligned"]
        or aux.shape != (len(x), 3)
        or not np.isfinite(aux).all()
        or not data.obs_names.is_unique
        or not data.var_names.is_unique
        or not np.array_equal(data.obs_names.to_numpy()[idx], bc)
        or len(np.unique(bc)) != len(x)
        or not all(bc)
    ):
        raise ValueError("Alignment failure " + sid)
    order = hashlib.sha256("\n".join(data.var_names).encode()).hexdigest()
    if order != row["gene_order"]:
        raise ValueError("Gene order mismatch " + sid)
    panel = cfg["panel"]
    if meta.get("has_gene_ids", False) != ("gene_ids" in data.var):
        raise ValueError("Gene ID schema mismatch " + sid)
    strip = lambda s: re.sub(r"^GRCh38_+", "", str(s))
    vn_clean = [strip(v) for v in data.var_names]
    vn_sym = {v: i for i, v in enumerate(vn_clean)}
    vn_ens = {v.split(".")[0]: i for i, v in enumerate(vn_clean)}
    gid_clean = (
        [strip(v).split(".")[0] for v in data.var["gene_ids"]]
        if "gene_ids" in data.var
        else None
    )
    gid_map = {}
    if gid_clean is not None:
        for i, g_id in enumerate(gid_clean):
            if g_id.startswith("ENSG"):
                gid_map.setdefault(g_id, i)
    ensembl_cfg = cfg.get("ensembl", {})
    cols_list = []
    for symbol in panel:
        ens = ensembl_cfg.get(symbol)
        idx_col = None
        if gid_clean is not None and ens is not None and ens in gid_map:
            idx_col = gid_map[ens]
        elif symbol in vn_sym:
            idx_col = vn_sym[symbol]
        elif ens is not None and ens in vn_ens:
            idx_col = vn_ens[ens]
        if idx_col is None:
            raise ValueError(f"Missing panel gene {symbol} ({ens}) in {sid}")
        if (
            gid_clean is not None
            and ens is not None
            and gid_clean[idx_col].startswith("ENSG")
            and gid_clean[idx_col] != ens
        ):
            raise ValueError(f"Ensembl mismatch {sid} {symbol} ({gid_clean[idx_col]} != {ens})")
        cols_list.append(idx_col)
    cols = np.asarray(cols_list, dtype=np.int64)
    if not indices(cols, data.n_vars):
        raise ValueError("Missing or duplicate panel genes " + sid)
    a = data.X[idx]
    values = a.data if hasattr(a, "toarray") else np.asarray(a)
    if (
        not np.isfinite(values).all()
        or (values < 0).any()
        or (values != np.floor(values)).any()
        or not np.array_equal(np.asarray(a.sum(1)).ravel(), full)
    ):
        raise ValueError("Invalid counts or totals " + sid)
    c = a[:, cols]
    c = (c.toarray() if hasattr(c, "toarray") else np.asarray(c)).astype("f")
    if not np.isfinite(c).all() or not (c.sum(1) > 0).any():
        raise ValueError("Invalid panel totals " + sid)
    return x, c, aux


def splits(cfg):
    rows = cfg["rows"]
    reserved = set(cfg.get("holdout", []))
    for fold, (train, val) in enumerate(lc.folds(rows, cfg["folds"])):
        train = [i for i in train if rows[i]["fold"] not in reserved]
        if any(rows[i]["fold"] != fold for i in val):
            raise ValueError("Fold mismatch")
        groups = sorted({rows[i]["component_id"] for i in train})
        if len(groups) < 3:
            raise ValueError("Need three calibration components")
        inner = []
        for block in np.array_split(groups, 3):
            a, b = [], []
            for i in train:
                (b if rows[i]["component_id"] in block else a).append(i)
            inner.append((a, b))
        yield fold, train, val.tolist(), inner


def join(data, ids, device, source):
    # Keep the cache in host FP16. Allocate one device matrix per split.
    sizes = [
        int((data[i][1].sum(1) > 0).sum()) if source else len(data[i][0]) for i in ids
    ]
    arrays = [
        torch.empty((sum(sizes), a.shape[1]), device=device, dtype=torch.float32)
        for a in data[ids[0]]
    ]
    start = 0
    for i, n in zip(ids, sizes):
        keep = data[i][1].sum(1) > 0 if source else slice(None)
        for dst, a in zip(arrays, data[i]):
            dst[start : start + n].copy_(torch.from_numpy(a[keep]))
        start += n
    return (*arrays, np.repeat(ids, sizes))


RAW_ARMS = ("raw", "normalized", "subtracted", "source_subtracted")


def siblings(cfg, name):
    """Arms that share one fit with this arm."""
    if cfg["arms"][name] == "control":
        return [k for k, v in cfg["arms"].items() if v == "control"]
    return list(RAW_ARMS) if name in RAW_ARMS else [name]


def deterministic(cfg, name):
    return (
        cfg["arms"][name] == "control" or name.startswith("ridge_") or name == "cosine"
    )


class FoldTensors:
    """Device tensors of one outer fold, copied from the host once.

    Training rows are stored with nonzero-count rows first, in join() order, so the outer
    source is a view. Inner splits gather their rows on the device.

    Budget in decimal GB for the largest locked fold (4) and for 606,335 x 219,879 spots:
      resident train X, C, aux                      6.9    6.9
      resident query X, C, aux, log1p(C)            2.4    3.7
      largest inner gather (512,115 + 94,220 rows)  6.4    6.4
      largest fit scratch (ridge statistics, 3 count copies of CV source rows; <=) 8.1  8.1
      total upper bound                            23.8   25.1
    An outer fit replaces the gather by scratch of at most 3 x 3.2 GB. Largest single
    prediction: 291,155 rows, 1.5 GB. Its fit scratch overlaps a smaller 5.4 GB gather.
    """

    def __init__(self, data, train, val, device):
        self.data, self.train, self.val = data, list(train), list(val)
        self.device = torch.device(device)
        self.kept = {i: data[i][1].sum(1) > 0 for i in [*self.train, *self.val]}
        n = sum(len(data[i][0]) for i in self.train)
        self.n_source = sum(int(self.kept[i].sum()) for i in self.train)
        self.arrays = [self._empty(n, a) for a in data[self.train[0]]]
        self.rows, self.source = {}, {}
        start, empty = 0, self.n_source
        for i in self.train:
            keep = self.kept[i]
            stop = start + int(keep.sum())
            stop_empty = empty + int((~keep).sum())
            for dst, a in zip(self.arrays, data[i]):
                dst[start:stop].copy_(torch.from_numpy(a if keep.all() else a[keep]))
                if stop_empty > empty:
                    dst[empty:stop_empty].copy_(torch.from_numpy(a[~keep]))
            pos = np.empty(len(keep), np.int64)
            pos[keep] = np.arange(start, stop)
            pos[~keep] = np.arange(empty, stop_empty)
            self.rows[i], self.source[i] = pos, pos[keep]
            start, empty = stop, stop_empty
        n = sum(len(data[i][0]) for i in self.val)
        self.query = [self._empty(n, a) for a in data[self.val[0]]]
        # NumPy's float32 log1p, because raw_r is defined on it.
        self.log_c = self._empty(n, data[self.val[0]][1])
        for i, sl in slices(data, self.val):
            for dst, a in zip(self.query, data[i]):
                dst[sl].copy_(torch.from_numpy(a))
            self.log_c[sl].copy_(torch.from_numpy(np.log1p(data[i][1])))
        self.basis = {
            i: m.linear_basis(data[i][2][self.kept[i], :2])
            for i in self.val
            if self.kept[i].any()
        }

    def _empty(self, n, a):
        return torch.empty((n, a.shape[1]), device=self.device, dtype=torch.float32)

    def _index(self, parts):
        return torch.as_tensor(np.concatenate(parts), device=self.device)

    def view(self, cfg, train, held):
        return View(self, cfg, train, held)


class View:
    """Source and image inputs of one split."""

    def __init__(self, fold, cfg, train, held):
        rows = cfg["rows"]
        self.outer = list(held) == fold.val
        self.held = list(held)
        if self.outer:
            if list(train) != fold.train:
                raise ValueError("Outer split mismatch")
            self.x, self.c, self.a = [t[: fold.n_source] for t in fold.arrays]
            self.q, self.aux = fold.query[0], fold.query[2][:, :2]
        else:
            ix = fold._index([fold.source[i] for i in train])
            self.x, self.c, self.a = [t[ix] for t in fold.arrays]
            # Only image inputs cross the prediction boundary.
            ix = fold._index([fold.rows[i] for i in held])
            self.q, self.aux = fold.arrays[0][ix], fold.arrays[2][ix, :2]
        labels = sorted({rows[i]["component_id"] for i in train})
        self.held_labels = sorted({rows[i]["component_id"] for i in held})
        if len(labels) < 2 or set(labels) & set(self.held_labels):
            raise ValueError("Component leakage")
        codes = {k: j for j, k in enumerate(labels)}
        self.labels = labels
        self.sections = np.repeat(train, [len(fold.source[i]) for i in train])
        lookup = np.array([codes.get(r["component_id"], -1) for r in rows])
        self.comp = lookup[self.sections]
        # Integer counts: float64 sums are exact in any order, so this equals m.reference.
        total = sum(b.sum(0, dtype=torch.float64) for b in self.c.split(65536))
        ref = total.cpu().numpy() + 0.5
        self.ref = ref / ref.sum()
        self.p_ref = self.ref.tolist()
        self.device = fold.device


def predict(cfg, view, names, seed):
    """Fit once for arms that share a fit. Yield (arm, device rates, penalty, inner audit)."""
    x, c, q = view.x, view.c, view.q
    device, steps, name = view.device, cfg["steps"], names[0]
    if cfg["arms"][name] == "control":
        out = net.controls(x, c, q, view.aux[:, 0], view.aux[:, 1])
        for name in names:
            yield name, out[name], 100 if name in ("total", "separable") else None, []
    elif name in RAW_ARMS:
        raw = net.fit(x, c, q, "raw", steps, seed)
        for name in names:
            if name == "raw":
                r = raw
            elif name == "normalized":
                # Apply the floor once before row normalization.
                r = torch.nn.functional.normalize(raw.clamp_min(m.FLOOR), p=1)
            else:
                offset = c.log1p().mean(0) if name == "source_subtracted" else None
                r = net.posthoc(raw, offset)[1]
            yield name, r, None, []
            del r
    elif name.startswith("ridge_"):
        _, kind, eps = name.split("_")
        inner = []
        _, r, alpha = net.ridge_cv(
            x,
            c,
            q,
            torch.as_tensor(view.comp, device=device),
            torch.as_tensor(view.sections, device=device),
            kind,
            float(eps),
            cfg["ridge_grid"],
            inner,
        )
        yield name, r, alpha, inner
    elif name in ("cosine", "bleep"):
        yield (
            name,
            net.retrieve(
                x,
                c,
                view.comp,
                set(range(len(view.labels))),
                q,
                steps if name == "bleep" else 0,
                seed=seed,
            ),
            None,
            [],
        )
    elif name.startswith("challenge_"):
        _, orth, contrast = name.split("_")
        genes = c.shape[1]
        pathway = np.zeros((genes, genes), bool)
        for g in cfg["programs"].values():
            pathway[np.ix_(g, g)] = True
        r = net.fit(
            x,
            c,
            q,
            **cfg["simple"],
            steps=steps,
            seed=seed,
            contrast=None if contrast == "None" else contrast,
            orth=orth == "True",
            pathway=torch.as_tensor(pathway, device=device),
        )
        yield name, r, None, []
    elif name in ("shared", "separate", "detached"):
        yield name, net.fit(x, c, q, "mult", steps, seed, name), None, []
    else:
        yield name, net.fit(x, c, q, name, steps, seed), None, []


def slices(data, ids):
    start = 0
    for i in ids:
        stop = start + len(data[i][0])
        yield i, slice(start, stop)
        start = stop


def rates64(r, name):
    """Host float64 rates as scored and hashed. Normalized rates keep values below the floor."""
    r = np.asarray(r).astype(float, order="C")
    return r if name == "normalized" else np.maximum(r, m.FLOOR, out=r)


def prediction_hash(r, name, chunk=8192):
    sha = hashlib.sha256()
    for start in range(0, len(r), chunk):
        sha.update(rates64(r[start : start + chunk], name))
    return sha.hexdigest()


class Hasher:
    """Hash predictions on host threads while the GPU continues.

    Only float32 copies wait here. submit() blocks above the budget, so the host holds at
    most BUDGET bytes, or one prediction if that is larger.
    """

    BUDGET = 16 * 10**9

    def __init__(self):
        workers = max(1, min(8, (os.cpu_count() or 2) - 2))
        self.pool = ThreadPoolExecutor(max_workers=workers)
        self.pending = []

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.pool.shutdown(cancel_futures=True)

    def submit(self, r, name):
        size = r.numel() * r.element_size()
        self.pending = [(f, n) for f, n in self.pending if not f.done()]
        while self.pending and size + sum(n for _, n in self.pending) > self.BUDGET:
            wait([f for f, _ in self.pending], return_when=FIRST_COMPLETED)
            self.pending = [(f, n) for f, n in self.pending if not f.done()]
        future = self.pool.submit(prediction_hash, r.cpu().numpy(), name)
        self.pending.append((future, size))
        return future


def use_torch_scoring(device):
    return torch.device(device).type != "cpu"


def score_oof(cfg, data, fold, view, scorer, name, r):
    """Temperature curves of all held sections of one prediction."""
    rows = cfg["rows"]
    pairs = list(slices(data, view.held))
    if scorer is None:
        r = r.numpy()
        return m.oof_curves(
            [
                (rows[i]["component_id"], data[i][1], rates64(r[sl], name), view.ref)
                for i, sl in pairs
            ],
            cfg["grid"],
        )
    counts, out = fold.arrays[1], []
    for i, sl in pairs:
        start = int(fold.rows[i][0])
        c = (
            counts[start : start + len(fold.rows[i])]
            if fold.kept[i].all()
            else counts[fold._index([fold.rows[i]])]
        )
        out.append(scorer.curve(rows[i]["component_id"], c, device_rates(r[sl], name)))
    return out


def device_rates(r, name):
    r = r.double()
    return r if name == "normalized" else r.clamp_min(m.FLOOR)


def score_final(cfg, data, fold, view, scorer, name, r, share, seeds, t):
    """For each held section, one score dictionary per seed."""
    pairs = list(slices(data, view.held))
    if scorer is None:
        r = r.numpy()

        def one(pair):
            i, sl = pair
            _, truth, units = data[i]
            rates = rates64(r[sl], name)
            return [
                m.section_scores(truth, rates, view.ref, units, share[sl], cfg, s, t)
                for s in seeds
            ]

        return m.parallel(one, pairs)
    return [
        scorer.section_scores(
            fold.query[1][sl],
            fold.log_c[sl],
            device_rates(r[sl], name),
            data[i][2],
            share[sl],
            seeds,
            t,
            fold.basis.get(i),
        )
        for i, sl in pairs
    ]


def group_records(cfg, data, split, names, device, cache, calibrated=None):
    """Checkpoint bodies for arms that share one fit.

    Each prediction is scored, copied for hashing and freed before the next fit.
    calibrated maps an arm to (inner audits, curve) of a fold with the same training rows.
    """
    fold, train, val, inner = split
    rows, seeds, calibrated = cfg["rows"], cfg["seeds"], calibrated or {}
    if "fold" not in cache:
        cache["fold"] = FoldTensors(data, train, val, device)
    tensors = cache["fold"]
    if tensors.train != list(train) or tensors.val != list(val):
        raise ValueError("Cache belongs to another fold")
    torch_scoring = use_torch_scoring(device)
    # A deterministic fit covers all seeds. Other fits cover one seed.
    same = deterministic(cfg, names[0])
    fits = [(seeds[0], seeds)] if same else [(s, [s]) for s in seeds]
    audit = {k: [] for k in names}
    curves = {k: [] for k in names}
    scores = {k: {} for k in names}
    temperature = {}

    def fitted(view, names, hasher, final):
        for seed, covered in fits:
            for name, r, penalty, folds in predict(cfg, view, names, seed):
                if not all(torch.isfinite(v) for v in r.aminmax()):
                    raise ValueError("Nonfinite prediction")
                sha = hasher.submit(r, name)
                for s in covered:
                    info = dict(
                        train=view.labels,
                        held=view.held_labels,
                        p_ref=view.p_ref,
                        inner=folds,
                        penalty=penalty,
                        seed=s,
                    )
                    if final:
                        info["share_penalty"] = 100
                    audit[name].append(dict(info, prediction_sha256=sha))
                yield name, covered, r
                del r

    with Hasher() as hasher:
        todo = [k for k in names if k not in calibrated]
        for tr, held in inner if todo else []:
            view = tensors.view(cfg, tr, held)
            scorer = m.Scorer(view.ref, cfg, device) if torch_scoring else None
            for name, covered, r in fitted(view, todo, hasher, False):
                found = score_oof(cfg, data, tensors, view, scorer, name, r)
                for _ in covered:
                    curves[name].extend(found)
                del r
            del view
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
        for name in names:
            if name in calibrated:
                audit[name], curve = calibrated[name]
                audit[name] = list(audit[name])
                temperature[name] = m.pick_temperature(curve, cfg["grid"]), curve
            else:
                temperature[name] = m.select_temperature(curves[name], cfg["grid"])
        view = tensors.view(cfg, train, val)
        if "share" not in cache:
            cache["share"] = (
                net.ridge(
                    view.x, view.c.sum(1, True) / view.a[:, 2:3], view.q, 100.0
                )
                .clamp(0.0001, 1)
                .cpu()
                .numpy()[:, 0]
            )
        share = cache["share"]
        scorer = m.Scorer(view.ref, cfg, device) if torch_scoring else None
        for name, covered, r in fitted(view, names, hasher, True):
            found = score_final(
                cfg, data, tensors, view, scorer, name, r, share, covered, temperature[name][0]
            )
            for k, s in enumerate(covered):
                scores[name][s] = [per_seed[k] for per_seed in found]
            del r
        for info in [a for v in audit.values() for a in v]:
            if not isinstance(info["prediction_sha256"], str):
                info["prediction_sha256"] = info["prediction_sha256"].result()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    out = {}
    for name in names:
        t, curve = temperature[name]
        records = [
            dict(
                arm=name,
                fold=fold,
                seed=seed,
                section=rows[i]["id"],
                component_id=rows[i]["component_id"],
                donor=rows[i]["donor"] or "unknown:" + rows[i]["study"],
                T=t,
                scores=section,
            )
            for seed in seeds
            for i, section in zip(val, scores[name][seed])
        ]
        out[name] = dict(records=records, audit=audit[name], curve=curve)
    return out


def arm_records(cfg, data, split, name, device, cache):
    return group_records(cfg, data, split, [name], device, cache)[name]


def atomic(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf8") as f:
        json.dump(obj, f, allow_nan=False)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


def code_hash():
    return lock.digest(
        {
            p.name: p.read_text(encoding="utf8")
            for p in lock.HERE.glob("*.py")
            if p.name
            in (
                "manifest.py",
                "run.py",
                "metrics.py",
                "learning_curves.py",
                "models.py",
            )
        }
    )


def write_checkpoint(path, obj, cfg, version):
    obj = dict(obj, manifest=cfg["sha256"], code=version, inputs=cfg.get("inputs"))
    obj["checksum"] = lock.digest(obj)
    atomic(path, obj)


def read_checkpoint(path, cfg, version):
    obj = lock.read(path)
    if (
        obj.pop("checksum") != lock.digest(obj)
        or obj["manifest"] != cfg["sha256"]
        or obj["code"] != version
        or obj["inputs"] != cfg.get("inputs")
    ):
        raise ValueError(f"Invalid checkpoint {path}")
    return obj


def reuse_calibration(cfg, out, split, names, version):
    """Inner audits and curves from finished folds with the same training rows.

    Both holdout folds train on all development sections. Their inner splits, seeds and
    therefore calibration fits are the same.
    """
    found = {}
    n = len(split[3]) * len(cfg["seeds"])
    for other in splits(cfg):
        if other[0] == split[0] or other[1] != split[1] or other[3] != split[3]:
            continue
        for name in names:
            path = out / "done" / f"{other[0]}_{name}.json"
            if name not in found and path.exists():
                obj = read_checkpoint(path, cfg, version)
                found[name] = obj["audit"][:n], obj["curve"]
    return found


def run(cfg, out, data=None, device="cpu", folds=None):
    lock.validate(cfg)
    version = code_hash()
    for split in splits(cfg):
        if folds is not None and split[0] not in folds:
            continue
        cache = {}
        for arm in cfg["arms"]:
            path = out / "done" / f"{split[0]}_{arm}.json"
            if not path.exists():
                if data is None:
                    raise ValueError(f"Missing {path}")
                # Fit missing arms that share this fit together. Nothing outlives the call.
                names = [
                    k
                    for k in siblings(cfg, arm)
                    if not (out / "done" / f"{split[0]}_{k}.json").exists()
                ]
                reused = reuse_calibration(cfg, out, split, names, version)
                objs = group_records(cfg, data, split, names, device, cache, reused)
                for k, obj in objs.items():
                    target = out / "done" / f"{split[0]}_{k}.json"
                    write_checkpoint(target, obj, cfg, version)
                    print(
                        json.dumps(dict(checkpoint=str(target), arm=k, fold=split[0])),
                        flush=True,
                    )
            obj = read_checkpoint(path, cfg, version)
            expected = {
                (cfg["rows"][i]["id"], s) for i in split[2] for s in cfg["seeds"]
            }
            records = obj["records"]
            if (
                len(records) != len(expected)
                or {(r["section"], r["seed"]) for r in records} != expected
                or any(r["arm"] != arm or r["fold"] != split[0] for r in records)
            ):
                raise ValueError("Incomplete checkpoint")
            yield from records


def select_winners(cfg, records):
    rows = {r["id"]: r for r in cfg["rows"]}
    candidates = sorted(k for k, v in cfg["arms"].items() if v == "candidate")
    programs = [*cfg["programs"], "near_identical"]
    values = {}
    for r in records:
        row = rows[r["section"]]
        key = r["arm"], r["section"], r["seed"]
        if (
            key in values
            or r["component_id"] != row["component_id"]
            or r["fold"] != row["fold"]
            or r["donor"] != (row["donor"] or "unknown:" + row["study"])
        ):
            raise ValueError("Invalid pairing")
        s = r["scores"]

        def error(z):
            return sum(abs(z["pred"][k] - z["obs"][k]) for k in ("cov", "contrast"))

        vector = [
            s["raw_r"],
            s["G"],
            s["panel"],
            *[-error(s["programs"][k]) for k in programs],
        ]
        if not np.isfinite(vector).all():
            raise ValueError("Nonfinite comparison")
        values[key] = vector
    expected = {(a, i, s) for a in cfg["arms"] for i in rows for s in cfg["seeds"]}
    if values.keys() != expected:
        raise ValueError("Incomplete comparison")

    def summarize(arm, test):
        return m.aggregate(
            (
                r["component_id"],
                r["donor"] or "unknown:" + r["study"],
                np.mean([values[arm, i, s] for s in cfg["seeds"]], 0),
            )
            for i, r in rows.items()
            if (r["fold"] in cfg["holdout"]) == test
        )

    dev = {a: np.mean(list(summarize(a, False).values()), 0) for a in candidates}
    rule = cfg["rule"]

    def eligible(delta):
        return bool(
            delta[1] >= rule["G"]
            and delta[2] >= rule["panel"]
            and (delta[3:] >= -rule["program_tolerance"]).all()
        )

    a = max(candidates, key=lambda k: dev[k][0])
    b = max(
        [k for k in candidates if eligible(dev[k] - dev[a])],
        key=lambda k: dev[k][1],
        default=a,
    )
    left, right = summarize(a, True), summarize(b, True)
    if not left or not dev or not cfg["holdout"]:
        raise ValueError("Need independent comparison folds")
    delta = np.stack([right[i] - left[i] for i in sorted(left)])
    tests = {}
    endpoints = ["G", "panel", *programs]
    for name, d in zip(endpoints, delta.T[1:]):
        mean, p, ci = m.inference(d)
        tests[name] = dict(
            mean=float(mean),
            adjusted_p=min(1.0, float(p) * len(endpoints)),
            ci=ci.tolist(),
        )
    return dict(
        rule_A=a,
        rule_B=b,
        selection_only={k: v.tolist() for k, v in dev.items()},
        independent_components=sorted(left),
        independent_B_minus_A=tests,
        advance=eligible(delta.mean(0))
        and all(tests[k]["adjusted_p"] <= rule["alpha"] for k in ("G", "panel")),
    )


def synthetic():
    rng = np.random.default_rng(4)
    rows = [
        dict(id=str(i), study=str(i), donor=str(i), component_id=str(i))
        for i in range(6)
    ]
    for j, (_, val) in enumerate(lc.folds(rows, 6)):
        rows[val[0]]["fold"] = j
    cfg = dict(
        rows=rows,
        panel=list("ABCDEF"),
        programs={"A": [0, 1, 2]},
        pairs=[[3, 4]],
        folds=6,
        holdout=[4, 5],
        arms=lock.ROLES,
        steps=2,
        seeds=[0, 1],
        simple=dict(kind="mult", mode="separate"),
        grid=lock.GRID,
        rule=lock.RULE,
        ridge_grid=[1, 100, 10000],
        synthetic_seed=4,
    )
    cfg["sha256"] = lock.digest(cfg)
    data = []
    for _ in rows:
        c = rng.poisson(4, (12, 6)).astype("f")
        data.append(
            (
                rng.normal(size=(12, 8)).astype("f"),
                c,
                np.column_stack((rng.random((12, 2)), c.sum(1) + 10)).astype("f"),
            )
        )
    return cfg, data


def download(cfg):
    import gcsfs

    # Read a completion marker before downloading the matching section.
    # The local summary is an inventory. The marker pins the actual cache revision.
    rows = cfg["rows"]

    def _load_one(row):
        fs = gcsfs.GCSFileSystem()
        marker = json.loads(fs.cat_file(cfg["cache"] + "done/" + row["id"] + ".json"))
        if lock.digest(marker) != row["metadata_sha256"]:
            raise ValueError("Completion marker mismatch " + row["id"])
        root = cfg["cache"] + "sections/" + row["id"] + "/"
        local_hashes = {}

        def fetch(name):
            blob = fs.cat_file(root + name)
            local_hashes[root + name] = hashlib.sha256(blob).hexdigest()
            return blob

        sec = read_section(fetch, row, cfg)
        return sec, local_hashes

    data, hashes = [], {}
    with ThreadPoolExecutor(max_workers=12) as ex:
        for sec, lh in ex.map(_load_one, rows):
            data.append(sec)
            hashes.update(lh)
    return data, hashes


# One arm per cost family.
PILOT_ARMS = {
    "separable": "controls",
    "ridge_pearson_0.5": "ridge",
    "cosine": "cosine",
    "bleep": "bleep",
    "raw": "raw_group",
    "mult": "head",
    "challenge_True_pathway": "challenge",
}
VRAM_LIMIT_GB = 36.0
RSS_LIMIT_GB = 70.0


def family(cfg, name):
    if name in RAW_ARMS:
        return "raw_group"
    if name in ("cosine", "bleep"):
        return name
    if cfg["arms"][name] == "control":
        return "controls"
    for prefix in ("ridge", "challenge"):
        if name.startswith(prefix + "_"):
            return prefix
    return "head"


def project_hours(cfg, seconds, pilot_fold, setup_sec, dl_sec, margin=1.15):
    """Scale measured seconds per family to all folds, counting each shared fit once.

    Steps are fixed, but every family is scaled as if its cost grew with the scored rows,
    and retrieval as if it grew with source-query pairs. Folds that share training rows
    with an earlier fold only refit the outer split. That is charged at its row share.
    """
    n = [r["n"] for r in cfg["rows"]]

    def rows(ids):
        return sum(n[i] for i in ids)

    load, setup, seen = {}, {}, []
    for fold, train, val, inner in splits(cfg):
        pairs = inner if (train, inner) not in seen else []
        seen.append((train, inner))
        # The pilot itself is measured with full calibration.
        full = [*inner, (train, val)]
        todo = full if fold == pilot_fold else [*pairs, (train, val)]
        # Fits take a fixed step count, so never charge less than their share of splits.
        load[fold] = (
            sum(rows(b) for _, b in todo),
            sum(rows(a) * rows(b) for a, b in todo),
            len(todo),
        )
        setup[fold] = rows(train) + rows(val)
    groups = {siblings(cfg, a)[0]: family(cfg, a) for a in cfg["arms"]}
    base = load[pilot_fold]
    hours = {}
    for fold, work in load.items():
        total = setup_sec * setup[fold] / setup[pilot_fold]
        for kind in groups.values():
            if kind == "cosine":
                scale = work[1] / base[1]
            elif kind == "bleep":
                scale = max(w / b for w, b in zip(work, base))
            else:
                scale = max(work[0] / base[0], work[2] / base[2])
            total += seconds[kind] * scale
        hours[fold] = total * margin / 3600
    return {str(k): round(v, 2) for k, v in hours.items()}, round(
        sum(hours.values()) + dl_sec / 3600, 2
    )


def scoring_parity(cfg, data, ids, device, seeds):
    """Largest difference between torch and NumPy scores, relative above one."""
    worst = 0.0

    def compare(a, b):
        nonlocal worst
        if isinstance(a, dict):
            if a.keys() != b.keys():
                raise ValueError("Score schema mismatch")
            for k in a:
                compare(a[k], b[k])
        elif isinstance(a, (list, tuple)):
            for u, v in zip(a, b, strict=True):
                compare(u, v)
        else:
            gap = abs(float(a) - float(b)) / max(1.0, abs(float(b)))
            # A NaN must not pass.
            worst = max(worst, gap if np.isfinite(gap) else np.inf)

    rng = np.random.default_rng(0)
    for i in ids:
        _, c, units = data[i]
        noise = rng.gamma(2.0, 1.0, c.shape).astype("f")
        ref, share = m.reference(c), np.full(len(c), 0.5, "f")
        flat = np.repeat(noise[:, :1], c.shape[1], 1)
        scorer = m.Scorer(ref, cfg, device)
        c_t = torch.as_tensor(c, device=device)
        log_t = torch.as_tensor(np.log1p(c), device=device)
        for r in (c * 0.5 + noise, flat):
            r = rates64(r, "raw")
            r_t = torch.as_tensor(r, device=device)
            a = scorer.curve("x", c_t, r_t)[1]
            b = m._oof_section_curve(("x", c, r, ref), cfg["grid"])[1]
            compare(a, b)
            if m.pick_temperature(a, cfg["grid"]) != m.pick_temperature(b, cfg["grid"]):
                worst = np.inf
            for t in (0.0, 0.5, 2.0):
                compare(
                    scorer.section_scores(c_t, log_t, r_t, units, share, seeds, t),
                    [m.section_scores(c, r, ref, units, share, cfg, s, t) for s in seeds],
                )
    return float(worst)


def _host_rss_mb():
    try:
        import resource

        return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)
    except Exception:
        return None


def gpu_pilot(cfg, data, out, device, dl_sec):
    """Real GPU pilot on development data only (never scores holdout folds 3/4).

    1. Checks torch scores against NumPy on the smallest, median and largest query sections.
    2. Runs one arm per cost family on development fold 1 (largest query) with all seeds,
       through the production path, and always recomputes so the timings are real.
    3. Verifies shared-fit resume and zero-recompute recovery.
    4. Measures peak memory at the largest training shape (all 302 development sections)
       with fold 1 as query, and at the largest nested split of that shape.
    """
    lock.validate(cfg)
    cuda = torch.cuda.is_available()

    def reset():
        if cuda:
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats(device)

    def usage():
        def mb(f):
            return round(f(device) / 1024**2, 1) if cuda else 0.0

        return dict(
            peak_cuda_alloc_mb=mb(torch.cuda.max_memory_allocated),
            peak_cuda_reserved_mb=mb(torch.cuda.max_memory_reserved),
            peak_host_rss_mb=_host_rss_mb(),
        )

    all_splits = list(splits(cfg))
    size = [r["n"] for r in cfg["rows"]]
    target_split = max(
        [sp for sp in all_splits if sp[0] not in cfg["holdout"]],
        key=lambda sp: sum(size[i] for i in sp[2]),
    )
    fold, tr_ids, val_ids, _ = target_split
    version = code_hash()

    order = sorted(val_ids, key=lambda i: size[i])
    picks = sorted({order[0], order[len(order) // 2], order[-1]})
    parity = scoring_parity(cfg, data, picks, device, cfg["seeds"])
    print(json.dumps(dict(pilot_scoring_parity=parity)), flush=True)
    if parity > 1e-12:
        raise ValueError(f"Scoring parity failure: {parity}")

    reset()
    t0 = time.time()
    cache = {"fold": FoldTensors(data, tr_ids, val_ids, device)}
    if cuda:
        torch.cuda.synchronize(device)
    setup_sec = time.time() - t0
    arm_stats, seconds, written = {}, {}, []
    for arm, kind in PILOT_ARMS.items():
        reset()
        m.Scorer.fallbacks = 0
        t0 = time.time()
        names = siblings(cfg, arm)
        objs = group_records(cfg, data, target_split, names, device, cache)
        for k, obj in objs.items():
            path = out / "done" / f"{fold}_{k}.json"
            write_checkpoint(path, obj, cfg, version)
            written.append(path)
        seconds[kind] = time.time() - t0
        arm_stats[arm] = dict(
            elapsed_sec=round(seconds[kind], 2),
            reused=False,
            arms=names,
            n_fits=(len(target_split[3]) + 1)
            * (1 if deterministic(cfg, arm) else len(cfg["seeds"])),
            n_records=sum(len(o["records"]) for o in objs.values()),
            T=objs[arm]["records"][0]["T"],
            numpy_fallback_sections=m.Scorer.fallbacks,
            **usage(),
        )
        print(json.dumps(dict(pilot_arm=arm, fold=fold, **arm_stats[arm])), flush=True)

    # Simulated restart: every checkpoint validates without computation.
    t0 = time.time()
    n_reloaded = sum(len(read_checkpoint(p, cfg, version)["records"]) for p in written)
    resume_sec = round(time.time() - t0, 4)
    cache.clear()
    reset()

    # Development sections only. Query rows also occur in the source; only shapes matter here.
    dev = [i for i, r in enumerate(cfg["rows"]) if r["fold"] not in cfg["holdout"]]
    nested = max(
        (pair for sp in all_splits if sp[1] == dev for pair in sp[3]),
        key=lambda pair: sum(size[i] for i in pair[0]),
        default=target_split[3][0],
    )
    tensors = FoldTensors(data, dev, val_ids, device)
    x, c, _ = [t[: tensors.n_source] for t in tensors.arrays]
    q = tensors.query[0]
    labels = np.array([r["component_id"] for r in cfg["rows"]])
    _, code = np.unique(labels, return_inverse=True)
    sections = np.repeat(dev, [len(tensors.source[i]) for i in dev])
    comp = code[sections]
    pathway = np.zeros((c.shape[1],) * 2, bool)
    for group in cfg["programs"].values():
        pathway[np.ix_(group, group)] = True
    pathway = torch.as_tensor(pathway, device=device)

    def pearson_cv(x, c, q, comp, sections):
        ids = [torch.as_tensor(a, device=device) for a in (comp, sections)]
        return net.ridge_cv(x, c, q, *ids, "pearson", grid=cfg["ridge_grid"])[1]

    def nested_cv():
        view = tensors.view(cfg, *nested)
        return pearson_cv(view.x, view.c, view.q, view.comp, view.sections)

    def bank(steps):
        return net.retrieve(x, c, comp, set(comp.tolist()), q, steps)

    def challenge():
        return net.fit(
            x, c, q, **cfg["simple"], steps=cfg["steps"], orth=True,
            contrast="pathway", pathway=pathway,
        )  # fmt: skip

    stress = {}
    for tag, fn in (
        ("ridge_max", lambda: pearson_cv(x, c, q, comp, sections)),
        ("ridge_nested_max", nested_cv),
        ("cosine_max", lambda: bank(0)),
        ("bleep_max", lambda: bank(cfg["steps"])),
        ("challenge_max", challenge),
        ("posthoc_max", lambda: net.posthoc(net.fit(x, c, q, "raw", cfg["steps"]))[1]),
    ):
        reset()
        t0 = time.time()
        pred = fn()
        if not all(torch.isfinite(v) for v in pred.aminmax()):
            raise ValueError("Nonfinite stress prediction " + tag)
        dt = time.time() - t0
        shape = list(pred.shape)
        del pred
        stress[tag] = dict(
            elapsed_sec=round(dt, 2),
            train_spots=int(len(x)),
            query_spots=shape[0],
            n_genes=shape[1],
            **usage(),
        )
        print(json.dumps(dict(pilot_stress=tag, **stress[tag])), flush=True)
    del x, c, q, tensors
    reset()

    per_fold, est_total_hrs = project_hours(cfg, seconds, fold, setup_sec, dl_sec)
    peaks = [*arm_stats.values(), *stress.values()]
    peak_vram = max(s["peak_cuda_reserved_mb"] for s in peaks) * 1024**2 / 1e9
    peak_rss = (_host_rss_mb() or 0.0) * 1024**2 / 1e9
    report = dict(
        manifest_sha256=cfg["sha256"],
        inputs_sha256=cfg.get("inputs"),
        code_sha256=version,
        device=str(device),
        gpu_name=torch.cuda.get_device_name(0) if cuda else "cpu",
        n_sections_validated=len(data),
        n_genes=len(cfg["panel"]),
        download_sec=round(dl_sec, 2),
        pilot_fold=fold,
        pilot_train_spots=sum(size[i] for i in tr_ids),
        pilot_val_spots=sum(size[i] for i in val_ids),
        pilot_seeds=cfg["seeds"],
        fold_setup_sec=round(setup_sec, 2),
        scoring_parity_max=parity,
        pilot_arms=arm_stats,
        checkpoint_resume_verified=True,
        checkpoint_resume_sec=resume_sec,
        checkpoint_resume_records=n_reloaded,
        max_shape_stress=stress,
        peak_cuda_reserved_gb=round(peak_vram, 2),
        peak_host_rss_gb=round(peak_rss, 2),
        memory_within_limits=bool(
            peak_vram <= VRAM_LIMIT_GB and peak_rss <= RSS_LIMIT_GB
        ),
        projected_fold_hours=per_fold,
        projected_full_shootout_hours=est_total_hrs,
        fits_24h_vm_limit=bool(est_total_hrs < 20.0),
    )
    atomic(out / "gpu_pilot_report.json", report)
    print(
        json.dumps(
            dict(
                gpu_pilot_done=True,
                projected_hours=est_total_hrs,
                resume_sec=resume_sec,
                memory_within_limits=report["memory_within_limits"],
            )
        ),
        flush=True,
    )
    return report


def curves(cfg, data, out, device):
    rows = cfg["rows"]
    spec = cfg["curves"]
    for fold, train, val, _ in splits(cfg):
        if fold in cfg["holdout"]:
            continue
        x, c, _, idx = join(data, train, device, False)
        components = np.array([r["component_id"] for r in rows])[idx]
        donors = np.array([r["donor"] for r in rows], object)[idx]
        ref = m.reference(c.cpu().numpy())
        for i in val:
            q, y, _ = data[i]
            query = torch.as_tensor(q, device=device, dtype=torch.float32)
            for design in ("donors", "studies", "coverage"):
                path = out / "curves" / f"{rows[i]['id']}_{design}.json"
                result = list(
                    lc.experiment(
                        x,
                        c,
                        components,
                        donors,
                        query,
                        y,
                        ref,
                        design,
                        spec[design],
                        spec["cap"],
                        cfg["steps"],
                        spec["repeats"],
                        spec["fixed_donors"],
                        query_studies=[rows[i]["component_id"]],
                        query_donors=[rows[i]["donor"]],
                    )
                )
                atomic(path, dict(manifest=cfg["sha256"], fold=fold, results=result))


def fold_list(text):
    try:
        folds = [int(k) for k in text.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError("Use comma-separated fold numbers") from None
    if len(set(folds)) != len(folds) or min(folds) < 0:
        raise argparse.ArgumentTypeError("Repeated or negative fold")
    return sorted(folds)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        required=True,
        choices=["pilot", "gpu_pilot", "shootout", "select", "curves"],
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--device", default="cuda")
    parser.add_argument(
        "--folds", type=fold_list, help="run only these folds, such as 0,1 (shootout)"
    )
    args = parser.parse_args()
    if args.folds is not None and args.mode not in ("pilot", "shootout"):
        parser.error("--folds applies to shootout and pilot only")
    out = args.out
    data = None
    dl_sec = 0.0
    if args.mode == "pilot":
        torch.set_num_threads(1)
        cfg, data = synthetic()
        args.device = "cpu"
    else:
        cfg = lock.load()
        list(splits(cfg))
        if args.mode == "select":
            hashes = lock.read(out / "inputs.json")
        else:
            t_dl = time.time()
            data, hashes = download(cfg)
            dl_sec = time.time() - t_dl
            atomic(out / "inputs.json", hashes)
        cfg["inputs"] = lock.digest(hashes)
    if args.mode == "curves":
        curves(cfg, data, out, args.device)
    elif args.mode == "gpu_pilot":
        gpu_pilot(cfg, data, out, args.device, dl_sec)
    else:
        if args.folds is not None and args.folds[-1] >= cfg["folds"]:
            parser.error(f"Folds are 0 to {cfg['folds'] - 1}")
        records = run(cfg, out, data, args.device, args.folds)
        if args.folds is not None and len(args.folds) < cfg["folds"]:
            n = sum(1 for _ in records)
            print(
                json.dumps(
                    dict(
                        shard_done=True,
                        folds=args.folds,
                        checkpoints=len(args.folds) * len(cfg["arms"]),
                        records=n,
                        next="run --mode select once every fold is in done/",
                    )
                ),
                flush=True,
            )
            return
        atomic(out / "selection.json", select_winners(cfg, records))


if __name__ == "__main__":
    main()
