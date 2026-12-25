"""Sections in the layout of SPEC section 1, and the old local NE08 cache in the same form.

PB set: root of the Phase B layout. PB unset (or "old"): the historical cache, which is complete for few sections only (NE08).
PB_HEADS: folder with frozen.npz and lora.npz (W, genes). Default: $PB/heads, then heads/ next to this file, then the local caches.
"""
import io
import json
import os
import tarfile
from functools import cached_property
from pathlib import Path

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PREDICTORS = ("lora", "frozen")
SEALED = ("250346", "319940", "s-biad2339", "s-biad1600", "distal lung")


def csr(path):
    c = sparse.load_npz(path).tocsr()
    c.sum_duplicates()
    c.eliminate_zeros()
    c.sort_indices()                                            # the count stream of acquired.py runs along rows, then genes
    if c.nnz and (c.data.min() < 0 or c.data.dtype.kind not in "iu"):
        raise ValueError("invalid counts")
    return c


def finite(x, n, name):
    if x.ndim != 2 or len(x) != n or not all(np.isfinite(x[k:k + 50000]).all() for k in range(0, len(x), 50000)):
        raise ValueError(f"{name}: wrong shape or nonfinite values")
    return x


def open_study(info):
    if any(s in json.dumps(info).lower() for s in SEALED):
        raise SystemExit("sealed or fresh study")
    return info


class Section:
    """old_order: put the cells in the order of the 10,000-cell cache (complete sections only), which repeats its count streams."""

    def __init__(self, i, root, old_order=False):
        self.id, self.root = i, Path(root)
        self.info = open_study(json.loads((self.root / f"meta/{i}.json").read_text(encoding="utf-8")))
        self.study = self.info["study"]
        with np.load(self.root / f"cells/{i}.npz") as z:
            self.um, self.he, self.genes, old = z["um"].astype(float), z["he"].astype(float), z["genes"].astype(str), z["old_row"]
        self.order = None
        self.counts = csr(self.root / f"counts/{i}.npz")
        if old_order:
            if (old < 0).any():
                raise ValueError("old order needs a complete old cache")
            self.order = np.argsort(old, kind="stable")
            self.um, self.he, self.counts = self.um[self.order], self.he[self.order], self.counts[self.order]
        finite(self.um, len(self.um), "um")
        if self.counts.shape != (len(self.um), len(self.genes)):
            raise ValueError("count shape")

    def feat(self, p):
        x = finite(np.load(self.root / f"feat/{p}/{self.id}.npy"), len(self.um), "cell features")
        return x if self.order is None else x[self.order]

    def _tiles(self, kind):
        with np.load(self.root / f"{kind}/{self.id}.npz") as z:
            return {k: z[k] for k in z.files}

    @cached_property
    def tiles(self):
        return self._tiles("tiles")

    @cached_property
    def wide(self):
        return self._tiles("wide") if (self.root / f"wide/{self.id}.npz").exists() else None

    def tilef(self, p, kind="tile"):
        return finite(np.load(self.root / f"{kind}f/{p}/{self.id}.npy"), len((self.tiles if kind == "tile" else self.wide)["um"]), "tile features")

    def external(self):
        """S2-omics windows: s2omics/ID.json = {"0": [[x, y] x 4], "1": ...}, lower corners in um of 300 um squares, acquisition side of half 0 and 1."""
        f = Path(os.environ.get("PB_EXT", self.root / "s2omics")) / f"{self.id}.json"
        return {int(h): np.asarray(v, float).reshape(-1, 2) for h, v in json.loads(f.read_text()).items() if h in ("0", "1")} if f.exists() else {}


class Old(Section):
    """local/explore/new and last_runs.tar. No nuclei per tile (so no density design), no LoRA tile features. Its tiles stand in for `wide`."""

    def __init__(self, i, root=None):
        self.id, base = i, ROOT / "local/explore"
        self.new, self.tar = base / "new", base / "runs23dec/last_runs.tar"
        self.info = open_study(json.loads((self.new / f"x/{i}.json").read_text()))
        if self.info["sampled"] != self.info["inside"]:
            raise ValueError("the old cache holds a sample of this section")
        self.study = self.info["study"]
        with np.load(self.new / f"x/{i}.cells.npz") as z:
            self.um, self.he, self.genes = z["um"].astype(float), z["he"], z["genes"].astype(str)
        self.counts = csr(self.new / f"x/{i}.counts.npz")

    def member(self, name):
        with tarfile.open(self.tar) as t:
            return np.load(io.BytesIO(t.extractfile(name).read()))

    def feat(self, p):
        return finite(self.member(f"data/gpu/lora/{self.id}.npy") if p == "lora" else np.load(self.new / f"features/uni2h_56/{self.id}.npy"), len(self.um), "cell features")

    @cached_property
    def tiles(self):
        z = self.member(f"data/tiles/{self.id}.npz")
        return {k: z[k] for k in z.files}

    @cached_property
    def wide(self):
        n = len(self.tiles["um"])
        return dict(self.tiles, component=np.zeros(n, int), in_assay=np.ones(n, bool), stand_in=True)

    def tilef(self, p, kind="tile"):
        if p != "frozen":
            raise FileNotFoundError("no LoRA tile features in the old cache")
        return finite(self.member(f"data/tilef/{self.id}.npy"), len(self.tiles["um"]), "tile features")

    def external(self):
        return {}


def root():
    p = os.environ.get("PB", "old")
    return None if p in ("", "old") else Path(p)


def section(i, old_order=False):
    return Old(i) if root() is None else Section(i, root(), old_order)


def tissue_count(tiles):
    t = np.asarray(tiles["tissue"])
    return int(t) if t.size == 1 else len(t)


def head(p):
    """(W, genes) of the public model: 512 x genes."""
    places = [Path(os.environ["PB_HEADS"])] if "PB_HEADS" in os.environ else [*([root() / "heads"] if root() else []), HERE / "heads"]
    for d in places:
        if (d / f"{p}.npz").exists():
            z = np.load(d / f"{p}.npz")
            return z["W"], z["genes"].astype(str)
    if p == "frozen":
        z = np.load(ROOT / "explore/v2/a3_calibration/cache/W_new.npz")
    else:
        with tarfile.open(ROOT / "local/explore/runs23dec/last_runs.tar") as t:
            z = np.load(io.BytesIO(t.extractfile("data/gpu/head.npz").read()))
    return z["W"], z["genes"].astype(str)


def public(genes, p):
    """Nominal panel (columns of the section that the head covers, in section order) and its weights, as run_benchmark.Public."""
    W, names = head(p)
    at = {g: k for k, g in enumerate(names)}
    col = np.array([k for k, g in enumerate(genes) if g in at], int)
    return col, W[:, [at[g] for g in genes[col]]].astype(np.float64)
