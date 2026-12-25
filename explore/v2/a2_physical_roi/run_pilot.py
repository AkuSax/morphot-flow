"""Physical windows chosen from the image, then all cells inside them labelled.

python run_pilot.py plan                   cells and candidates per section and window size; no RNA value and no score is read
python run_pilot.py run SHARD OF           designs, calibration and scores of every section -> .cache/rows/ID.json
python run_pilot.py check ID ...           choices and scores of some designs again in plain NumPy, from the raw files

Fixed before any score was seen
  geometry      four windows; `lattice` = corners every half side, designs without overlap; `fov` = one fixed grid of adjoining squares.
                At least half of a window is tissue. At most 100 candidates (as in H22), drawn once per half and shared by all rules.
  evaluation    all cached cells beyond a 200 um guard band at the median tile; the same cells for every rule, size and geometry.
  V-optimal     Gamma = I, a = 1e-4, kappa = 2.5 cells per tissue tile (values of H22 and grid.py), whatever the real density.
  calibration   ridge correction of the public weights, scale 2e-5 (H22), the same for every design.
  score         mean over genes of the correlation divided by sqrt(reliability); genes with reliability of at least .10 in the evaluation half.
  main sizes    pilot 1: 250 and 500 um; pilot 2: the smallest size at which a random design has at least 75 cached cells in the median
                half of every study (from `plan`).
  averages      halves, sections, donors, studies; one-sided exact sign flip over studies.
Controls beyond the request: windows with the same share of tissue as the chosen ones, the fullest windows, and equal numbers of cells.
"""
import json
import sys
import time
import zlib
from pathlib import Path

import numpy as np

import selector as S

HERE = Path(__file__).resolve().parent
CACHE = HERE / ".cache"
R, MOST, FEWEST, SCALE, GAIN, KAPPA = 4, 100, 8, 2e-5, 1e-4, 2.5
RANDOM, MATCHED, EQUAL = 20, 10, 2
CONFIGS = [("lattice", 250), ("lattice", 300), ("lattice", 500), ("lattice", 800), ("fov", 300), ("fov", 500)]
ABLATE = {"a=1e-05": 1e-5, "a=3e-05": 3e-5, "a=3e-04": 3e-4, "a=1e-03": 1e-3, "a=1e-02": 1e-2, "a=auto": None}
IDS = sorted(p.stem for p in CACHE.glob("[NT]*.npz"))


class Section:
    def __init__(self, i):
        d = np.load(CACHE / f"{i}.npz")
        self.i, self.um = i, d["um"]
        self.d = d = {k: d[k] for k in d.files}
        self.tum = d["tile_um"]
        self.ax, self.c, self.low, self.high = S.cut(self.tum)
        if abs(self.c - float(d["cut"])) > 1e-9 or self.ax != int(d["ax"]):
            raise ValueError("another cut")
        self.image, self.kept = bool(d["image_only"]), float(d["kept"])
        self.kappa = KAPPA / self.kept if self.image else 1.                      # TENX132: a crop is one cell and not a tile

    def side(self, h):
        """Tiles of the acquisition side, tiles of the target side, box of the acquisition side."""
        box = self.d["box"].copy()
        box[1 - h, self.ax] = self.c - 100 if h == 0 else self.c + 100
        return (self.low, self.high, box) if h == 0 else (self.high, self.low, box)

    def pool(self, h, geometry, side):
        box = self.side(h)[2]
        p = S.windows(self.tum, box, side, geometry, most=MOST, rng=np.random.default_rng([zlib.crc32(self.i.encode()), h, side]),
                      **(dict(kept=self.kept) if self.image else dict(min_tissue=0, least=10)))
        return p if len(p) >= FEWEST and S.packing(p, np.ones(len(p), bool)) >= R else None, p.found


class Fit:
    """Correction of the public weights and its score on the evaluation half."""

    def __init__(self, s, h):
        d = s.d
        self.g, self.root = d[f"{h}|g"], np.sqrt(d[f"{h}|rel"])
        self.W0, self.G = d["W0"][:, self.g], d[f"{h}|G"].astype(np.float32)
        self.t = [(d[f"{h}|x{n}"].astype(np.float32), d[f"{h}|v{n}"]) for n in "BC"]
        self.Z, self.y, self.seen = d["Z"], d["y"], {}

    def score(self, W):
        q = np.einsum("ij,ij->j", W, self.G @ W).astype(float).clip(0)
        r = 0
        for x, v in self.t:
            n = np.sqrt(q * v)
            r = r + np.where(n > 1e-9, np.einsum("ij,ij->j", W, x) / np.maximum(n, 1e-9), 0) / 2
        return float((r / self.root).mean())

    def shift(self, rows, scale=SCALE):
        z = self.Z[rows].astype(float)
        z -= z.mean(0)
        v = self.y[rows][:, self.g].astype(float)
        v = (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
        Q = v - z @ self.W0
        if len(z) < 512:
            return z.T @ np.linalg.solve(z @ z.T + np.eye(len(z)) / scale, Q)
        return np.linalg.solve(z.T @ z + np.eye(512) / scale, z.T @ Q)

    def __call__(self, rows, scale=SCALE):
        key = np.sort(rows).tobytes() + str(scale).encode()
        if key not in self.seen:
            self.seen[key] = self.score((self.W0 + self.shift(rows, scale)).astype(np.float32)) if len(rows) > 1 else self.score(self.W0)
        return self.seen[key]


def prior_factor(unit):
    """Learned Gamma of shift.py without the unit of the section, mixed with I and scaled as there."""
    z = next(q for q in (np.load(p) for p in (CACHE / "gamma").glob("*.npz")) if str(q["unit"]) == unit)
    w, E = np.linalg.eigh((z["gamma"] + z["gamma"].T) / 2)
    G, spread = (E * w.clip(0)) @ E.T, np.load(CACHE / "gamma/spread.npy")
    return np.linalg.cholesky(.5 * np.eye(512) + .5 * G * np.trace(spread) / (G * spread).sum())


def designs(s, h, geometry, side, lab, factor, ablate=True):
    pool, n = s.pool(h, geometry, side)
    if pool is None:
        return None, None, n, {}
    a, b, _ = s.side(h)
    rng = np.random.default_rng([zlib.crc32(s.i.encode()), h, side, geometry == "fov"])
    rival, out, ms = S.Rivals(s.d["tile_z"], a, b, pool, R, rng, lab), {}, {}
    Z = s.d["tile_z"].astype(float)

    def timed(name, f):
        t = time.perf_counter()
        out[name] = [f()]
        ms[name] = 1e3 * (time.perf_counter() - t)
    rule = []

    def first():
        rule.append(S.VOptimal(Z, b, pool, GAIN, s.kappa))
        return S.greedy(pool, R, rule[0])
    timed("vopt", first)
    timed("vopt_gamma", lambda: S.greedy(pool, R, S.VOptimal(Z, b, pool, GAIN, s.kappa, factor)))
    if ablate:
        for name, a_ in ABLATE.items():
            timed(name, lambda: S.greedy(pool, R, rule[0].rescaled(a_ or S.auto_scale(Z, b))))
    timed("mix_target", rival.mix_target)
    timed("mix_section", rival.mix_section)
    timed("s2_balance", lambda: rival.s2(False))
    timed("s2_full", lambda: rival.s2(True))
    timed("kmeans", rival.kmeans)
    timed("kmedoids", lambda: rival.kmeans(True))
    timed("tissue", rival.tissue)
    far = np.abs(pool.lo[:, s.ax] + side / 2 - (s.c + (100 if h == 0 else -100)))
    out["random"] = [rival.random() for _ in range(RANDOM)]
    out["distance"] = [rival.matched(out["vopt"][0], far) for _ in range(MATCHED)]
    out["same_tissue"] = [rival.matched(out["vopt"][0], pool.tissue) for _ in range(MATCHED)]
    return pool, out, n, dict(ms=ms, far=far)


def one(i):
    s, rows, factor = Section(i), [], None
    factor = prior_factor(str(s.d["unit"]))
    for h in (0, 1):
        if f"{h}|g" not in s.d:
            rows.append(dict(id=i, half=h, skipped="too few test cells or reliable genes"))
            continue
        a, b, _ = s.side(h)
        lab = S.clusters(s.d["tile_z"], np.concatenate([a, b]), np.random.default_rng([zlib.crc32(i.encode()), h, 3]))
        fit = Fit(s, h)
        train = np.flatnonzero(s.um[:, s.ax] < s.c - 100) if h == 0 else np.flatnonzero(s.um[:, s.ax] > s.c + 100)
        base = dict(id=i, half=h, study=str(s.d["study"]), patient=str(s.d["patient"]), genes=len(fit.g), n_test=int(s.d[f"{h}|n"]), n_side=len(train),
                    public=fit.score(fit.W0), whole_side=fit(train), share=int(s.d["cached"]) / int(s.d["eligible"]), tissue_mm2=len(a) / s.kept * S.TILE ** 2 / 1e6)
        for geometry, side in CONFIGS:
            fit.seen = {}
            full = s.d["cached"] / s.d["eligible"] > .8
            if side == 250 and not full:                                          # too few cached cells there, see plan
                continue
            main = geometry == "lattice" and (side == 500 or side == 250 and full)
            pool, plan, n, info = designs(s, h, geometry, side, lab, factor, ablate=main)
            if pool is None:
                rows.append(dict(base, geometry=geometry, side=side, candidates=n, skipped="no room for four windows"))
                continue
            cells = [pool.inside(s.um, j) for j in range(len(pool))]
            take = lambda ch: np.concatenate([cells[j] for j in ch])
            fewest = min(len(take(ch)) for d in plan.values() for ch in d)
            rng, r, eq, alt = np.random.default_rng([zlib.crc32(i.encode()), h, side, 11]), {}, {}, {}
            for name, d in plan.items():
                r[name] = float(np.mean([fit(take(ch)) for ch in d]))
                if main and fewest >= 20 and name in ("vopt", "random", "mix_target", "s2_full", "s2_balance"):
                    eq[name] = float(np.mean([fit(rng.permutation(take(ch))[:fewest]) for ch in d for _ in range(1 if len(d) > 1 else 5)]))
                if main and full and name in ("vopt", "random", "mix_target", "s2_full", "s2_balance"):
                    alt[name] = {str(q): float(np.mean([fit(take(ch), q) for ch in d[:10]])) for q in (5e-6, 1e-5, 4e-5)}
            m = lambda f: {name: float(np.mean([f(ch) for ch in d])) for name, d in plan.items()}
            rows.append(dict(base, geometry=geometry, side=side, candidates=n, r=r, equal=eq, equal_cells=fewest, alt=alt, cells=m(lambda ch: len(take(ch))),
                             per_window=m(lambda ch: np.median([len(cells[j]) for j in ch])), empty=m(lambda ch: np.mean([len(cells[j]) < 5 for j in ch])),
                             tissue=m(lambda ch: pool.tissue[ch].mean()), far=m(lambda ch: info["far"][ch].mean()), ms=info["ms"],
                             chosen={k: [pool.lo[j].tolist() for j in d[0]] for k, d in plan.items()}))
    (CACHE / "rows").mkdir(exist_ok=True)
    (CACHE / f"rows/{i}.json").write_text(json.dumps(rows))


def plan():
    """Counts only."""
    out = []
    for i in IDS:
        s = Section(i)
        for geometry, side in CONFIGS:
            for h in (0, 1):
                pool, n = s.pool(h, geometry, side)
                k = [len(pool.inside(s.um, j)) for j in range(len(pool))] if pool else [0]
                out.append(dict(id=i, study=str(s.d["study"]), half=h, geometry=geometry, side=side, ok=pool is not None, candidates=n, design=4 * float(np.mean(k)),
                                share=int(s.d["cached"]) / int(s.d["eligible"]), test=f"{h}|g" in s.d))
    (CACHE / "plan.json").write_text(json.dumps(out))
    for geometry, side in CONFIGS:
        q = [o for o in out if (o["geometry"], o["side"]) == (geometry, side) and o["test"]]
        print(geometry, side, "halves with room", sum(o["ok"] for o in q), "of", len(q))
        for u in sorted({o["study"] for o in q}):
            v = [o for o in q if o["study"] == u]
            w = [o["design"] for o in v if o["ok"]]
            print(f"   {u[:34]:34s} room {len(w)}/{len(v)}  cells per design: median {np.median(w) if w else 0:7.0f}  least {min(w) if w else 0:6.0f}  no room: {sorted({o['id'] for o in v if not o['ok']})}")


def check(ids):
    """Raw files, own geometry, matrix inversion for every candidate at every step, np.linalg and np.corrcoef."""
    import io
    import tarfile

    import prepare as Q
    from scipy import sparse
    done = {}
    for i in ids:
        X = Q.home.X if i in Q.home.IDS else Q.confirm.NEW / "x"
        c, Y, names = np.load(X / f"{i}.cells.npz"), sparse.load_npz(X / f"{i}.counts.npz").tocsr(), None
        d, stored = np.load(CACHE / f"{i}.npz"), json.loads((CACHE / f"rows/{i}.json").read_text())
        keep = np.arange(Y.shape[0]) if i in Q.COMPLETE + Q.NEARLY else np.flatnonzero(~c["dense"])
        Y, um, names = Y[keep], c["um"][keep], list(c["genes"])
        with tarfile.open(Q.TAR) as tar:
            t = np.load(io.BytesIO(tar.extractfile(f"data/tiles/{i}.npz").read()))
            tz = np.load(io.BytesIO(tar.extractfile(f"data/tilef/{i}.npy").read())).astype(float)
        tu, Z = t["um"], np.load(Q.confirm.NEW / f"features/uni2h_56/{i}.npy")[keep].astype(float)
        B = Y.copy()
        B.data = np.random.default_rng([zlib.crc32(i.encode()), 9, 1]).binomial(Y.data, .5)
        norm = lambda M: np.log1p(100 * M / np.maximum(M.sum(1, keepdims=True), 1))
        std = lambda v: (v - v.mean(0)) / np.maximum(v.std(0), 1e-6)
        ax = int(np.ptp(tu[:, 1]) > np.ptp(tu[:, 0]))
        m, worst = np.median(tu[:, ax]), 0
        for o in [o for o in stored if o.get("r") and (o["geometry"], o["side"]) == ("lattice", 500)]:
            h = o["half"]
            te = np.flatnonzero(um[:, ax] > m + 100) if h == 0 else np.flatnonzero(um[:, ax] < m - 100)
            tb = np.flatnonzero(tu[:, ax] > m + 100) if h == 0 else np.flatnonzero(tu[:, ax] < m - 100)
            C, inside = np.cov(tz[tb].T, bias=True), lambda p, lo: np.flatnonzero((p[:, 0] >= lo[0]) & (p[:, 0] < lo[0] + 500) & (p[:, 1] >= lo[1]) & (p[:, 1] < lo[1] + 500))
            pool = Section(i).pool(h, "lattice", 500)[0].lo
            ch, eye = [np.array(q) for q in o["chosen"]["vopt"]], np.eye(512)
            k_ = 2.5 * int(t["tissue"]) / len(tu)
            for step in range(4):                                           # the stored window must have the largest expected drop of the error
                def drop(q):
                    z = tz[np.concatenate([inside(tu, x) for x in ch[:step] + [q]])]
                    z = z - z.mean(0)
                    return -np.trace(np.linalg.solve(eye * 1e4 + k_ * z.T @ z, C))
                free = [q for q in pool if all((np.abs(q - x) >= 500 - 1e-6).any() for x in ch[:step])]
                free = free if len(free) <= 40 else [free[j] for j in np.random.default_rng(step).permutation(len(free))[:40]]
                if max(drop(q) for q in free) > drop(ch[step]) + 1e-9 * abs(drop(ch[step])):
                    done.setdefault("other choice", []).append([i, h, step])
            g = d[f"{h}|g"]
            col, W0 = [names.index(x) for x in d["genes"][g]], d["W0"][:, g].astype(float)
            y, b, r = (norm(M.toarray())[:, col] for M in (Y, B, Y - B))
            for name in ("vopt", "s2_full", "mix_target"):
                x = np.concatenate([inside(um, np.array(q)) for q in o["chosen"][name]])
                if len(x) != o["cells"][name] or set(x) & set(te):
                    raise SystemExit("other cells")
                z = Z[x] - Z[x].mean(0)
                W = W0 + np.linalg.inv(z.T @ z + eye / 2e-5) @ (z.T @ (std(y[x]) - z @ W0))
                P = Z[te] @ W
                v = np.mean([(np.corrcoef(P[:, a], b[te, a])[0, 1] + np.corrcoef(P[:, a], r[te, a])[0, 1]) / 2 / np.sqrt(np.corrcoef(b[te, a], r[te, a])[0, 1]) for a in range(len(g))])
                worst = max(worst, abs(v - o["r"][name]))
        done[i] = worst
        print(i, "scores differ by at most", f"{worst:.1e}", done.get("other choice", "same choices"), flush=True)
    (CACHE / f"check_{ids[0]}.json").write_text(json.dumps(done))
    if any(v > 1e-5 for k, v in done.items() if k != "other choice"):
        raise SystemExit("NumPy disagrees")


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "plan":
        plan()
    elif a[1] == "check":
        check(a[2:])
    else:
        for i in IDS[int(a[2])::int(a[3])]:
            if not (CACHE / f"rows/{i}.json").exists():
                t = time.time()
                one(i)
                print(i, round(time.time() - t), "s", flush=True)
