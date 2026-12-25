"""Sections as sparse RNA plus compact features, one at a time, and the public weights. Reads local/explore only; writes to cache/ next to this file.

python data_a3.py designs                region designs of H21/H22/H24 and the learned Gamma of every unit (from method_runs.tgz)
python data_a3.py public                 public ridge weights without each HEST unit, and from all of HEST for the new sections
python data_a3.py context SIGMA_UM       the same on features joined with a Gaussian mean of the neighbouring cells' features
"""
import io
import json
import sys
import tarfile
import zlib
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import cho_factor, cho_solve
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
HEST, NEW, RUNS, CACHE = ROOT / "local/explore/h11", ROOT / "local/explore/new", ROOT / "local/explore/runs23dec", HERE / "cache"
IDS = sorted(p.name[:-10] for p in (HEST / "features/x").glob("*.cells.npz"))
KEEP = json.loads((NEW / "gate.json").read_text())["keep"]
FORBIDDEN, ENC, PENALTY, WITHIN = "GSE250346", "uni2h_56", 1e6, 1e5


@lru_cache(1)
def tar():
    return tarfile.open(RUNS / "last_runs.tar")


def member(name):
    return io.BytesIO(tar().extractfile(name).read())


def lognorm(C, total):
    C = C.astype(np.float64)
    C.data = np.log1p(100 * C.data / np.repeat(np.maximum(total, 1), np.diff(C.indptr))).astype(np.float32).astype(np.float64)
    return C


def panel(i):
    return np.load((HEST / "features/x" if i in IDS else NEW / "x") / f"{i}.cells.npz")["genes"]


class Section:
    def __init__(self, i, backbone="frozen", rna=True):
        self.id, self.new = i, i not in IDS
        X = NEW / "x" if self.new else HEST / "features/x"
        info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
        if FORBIDDEN in json.dumps(info):
            raise SystemExit("sealed study")
        keep = ~z["dense"]
        self.study, self.organ, self.um, self.all_um, self.keep = info["study"], info["organ"], z["um"][keep], z["um"], keep
        p = info["patient"]
        self.patient = f"{self.study}|{p}" if self.new else (i if p in ("nan", "None", "", None) else f"{self.study}|{p}")
        self.genes = np.array([str(g) for g in z["genes"]])
        path = (NEW if self.new else HEST) / f"features/{ENC}/{i}.npy"
        self.full = np.load(member(f"data/gpu/lora/{i}.npy") if backbone == "lora" else path)
        self.Z = self.full[keep].astype(np.float64)
        if rna:
            Y = sparse.csr_matrix(sparse.load_npz(X / f"{i}.counts.npz"))[np.flatnonzero(keep)]
            Y.sum_duplicates()
            Y.eliminate_zeros()
            Y.sort_indices()
            rng = np.random.default_rng([zlib.crc32(i.encode()), 9] if self.new else IDS.index(i))
            half = rng.binomial(Y.data.astype(np.int64), .5)                       # zeros draw nothing, so this is the split of home.py and confirm.py
            B, C = Y.copy(), Y.copy()
            B.data, C.data = half, Y.data.astype(np.int64) - half
            self.y, self.B, self.C = (lognorm(m, np.asarray(m.sum(1)).ravel()) for m in (Y, B, C))

    def halves(self, gap=200.):
        ax = int(np.ptp(self.um[:, 1]) > np.ptp(self.um[:, 0]))
        cut = np.median(self.um[:, ax])
        a, b = np.flatnonzero(self.um[:, ax] < cut - gap / 2), np.flatnonzero(self.um[:, ax] > cut + gap / 2)
        return [(a, b), (b, a)]

    def context(self, sigma):
        """Gaussian mean of the features of the other cached cells within three sigma; the cell itself where it has no neighbour. Images only."""
        W = cKDTree(self.um).sparse_distance_matrix(cKDTree(self.all_um), 3 * sigma, output_type="coo_matrix").tocsr()
        W.data = np.where(W.data > 1e-6, np.exp(-W.data ** 2 / 2 / sigma ** 2), 0)      # distance 0 is the cell itself
        total = np.asarray(W.sum(1)).ravel()
        out = W @ self.full.astype(np.float64) / np.maximum(total, 1e-300)[:, None]
        out[total <= 0] = self.Z[total <= 0]
        return out


def correlation(B, C):
    """Column correlations of two sparse matrices."""
    n, mb, mc = B.shape[0], np.asarray(B.mean(0)).ravel(), np.asarray(C.mean(0)).ravel()
    ss = lambda M, m: np.asarray(M.multiply(M).sum(0)).ravel() - n * m ** 2
    d = np.sqrt(np.maximum(ss(B, mb) * ss(C, mc), 0))
    return np.where(d > 1e-9, (np.asarray(B.multiply(C).sum(0)).ravel() - n * mb * mc) / np.maximum(d, 1e-9), 0)


def units(info):
    """{section: unit} as stats.units: 10x datasets that share an organ are one unit, and so are organs that share a dataset."""
    unit, groups = {}, []
    for i, (study, organ) in info.items():
        unit.setdefault(f"10x|{organ}" if i.startswith("TENX") else study, set()).add(study)
    for g in unit.values():
        hit = [x for x in groups if x & g]
        groups = [x for x in groups if not x & g] + [set().union(g, *hit)]
    return {i: next(sorted(g)[0] for g in groups if s in g) for i, (s, _) in info.items()}


@lru_cache(1)
def hest_units():
    return units({i: (lambda d: (d["study"], d["organ"]))(json.loads((HEST / f"features/x/{i}.json").read_text())) for i in IDS})


def unit_names():
    return sorted(set(hest_units().values()))


def pool(grams, sums, name, chunk):
    """One weight file per left-out unit and one from all sections. grams: sections x features^2, sums: {section: (cross, genes)}"""
    U, names, p = hest_units(), unit_names(), len(sums[IDS[0]][0])
    at = {j: {g: k for k, g in enumerate(sums[j][1])} for j in IDS}
    for q, u in enumerate([*names, None]):
        inside = [j for j in IDS if U[j] != u]
        wanted, groups = sorted({g for j in IDS if u is None or U[j] == u for g in at[j]}), {}
        for g in wanted:
            groups.setdefault(tuple(j for j in inside if g in at[j]), []).append(g)
        groups.pop((), None)
        cols, W, groups = [], [], list(groups.items())
        for k in range(0, len(groups), chunk):
            part = groups[k:k + chunk]
            A = np.array([[j in set(who) for j in IDS] for who, _ in part], grams.dtype) @ grams            # the sums of all groups in one product
            for a, (who, gs) in zip(A, part):
                a = a.reshape(p, p).astype(np.float64)
                a[np.diag_indices(p)] += PENALTY
                W.append(cho_solve(cho_factor(a, overwrite_a=True, check_finite=False), sum(sums[j][0][:, [at[j][g] for g in gs]].astype(np.float64) for j in who), check_finite=False))
                cols += gs
        np.savez(CACHE / f"{name}_{'new' if u is None else q}.npz", W=np.concatenate(W, 1).astype(np.float32), genes=np.array(cols), unit=u or "none")
        print(name, u, len(cols), len(groups), flush=True)


def designs():
    with tarfile.open(RUNS / "method_runs.tgz") as t:
        out, gamma = {}, {}
        for m in t:
            n = m.name.lstrip("/")
            if m.isfile() and n.endswith(".npz") and n.startswith(("w/r6/", "w/r_new/")):
                z = np.load(io.BytesIO(t.extractfile(m).read()))
                for h in "01":
                    if f"{h}|genes" in z:
                        p = f"{Path(n).stem}|{h}|"
                        out.update({p + "chosen": z[f"{h}|i|4x75|chosen"], p + "genes": z[f"{h}|genes"], p + "rel": z[f"{h}|rel"], p + "public": z[f"{h}|r|public"][0],
                                    p + "within": z[f"{h}|r|within"][0], p + "ridge": z[f"{h}|r|4x75|chosen"][1], p + "both": z[f"{h}|r|4x75|chosen"][0]})
            elif m.isfile() and n.endswith(".npz") and n.startswith(("w/ln6/", "w/ln_new/")):
                z = np.load(io.BytesIO(t.extractfile(m).read()))
                gamma[str(z["unit"])] = z["gamma"]
    for i in KEEP:
        z = np.load(member(f"w/h24/{i}.npz"))
        for h in "01":
            if f"region|{h}|genes" in z:
                p = f"lora:{i}|{h}|"
                out.update({p + "chosen": z[f"region|{h}|i|4x75|chosen"], p + "genes": z[f"region|{h}|genes"], p + "rel": z[f"region|{h}|rel"], p + "public": z[f"region|{h}|r|public"][0],
                            p + "within": z[f"region|{h}|r|within"][0], p + "ridge": z[f"region|{h}|r|4x75|chosen"][1], p + "both": z[f"region|{h}|r|4x75|chosen"][0],
                            p + "mlp": z[f"mlp|{h}|public"]})
    np.savez(CACHE / "designs.npz", **out)
    U = {f"{u}": g for u, g in gamma.items()}
    np.savez(CACHE / "gamma.npz", units=np.array(list(U)), gamma=np.stack(list(U.values())))
    print(len(out), len(U))


def spread():
    """Mean feature covariance of the public slides, which scales the learned Gamma."""
    return sum(z["gram"] / float(z["n"]) for z in (np.load(HEST / f"sums/{ENC}/{i}.npz") for i in IDS)) / len(IDS)


def public():
    np.save(CACHE / "spread.npy", spread())
    sums, grams = {}, np.empty((len(IDS), 512 ** 2))
    for k, i in enumerate(IDS):
        z = np.load(HEST / f"sums/{ENC}/{i}.npz")
        grams[k], sums[i] = z["gram"].ravel(), (z["cross"].astype(np.float32), [str(g) for g in z["genes"]])
    pool(grams, sums, "W", 48)


def context(sigma):
    sums, grams = {}, np.empty((len(IDS), 1024 ** 2), np.float32)
    for k, i in enumerate(IDS):
        s = Section(i)
        Z = np.hstack([s.Z, s.context(sigma)])
        Z -= Z.mean(0)
        m = np.asarray(s.y.mean(0)).ravel()
        sd = np.maximum(np.sqrt(np.maximum(np.asarray(s.y.multiply(s.y).mean(0)).ravel() - m ** 2, 0)), 1e-6)
        grams[k], sums[i] = (Z.T @ Z).ravel(), (((s.y.T @ Z).T / sd).astype(np.float32), list(s.genes))            # Z is centred, so the target means drop out
    pool(grams, sums, f"C{int(sigma)}", 12)


if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    dict(designs=designs, public=public).get(sys.argv[1], lambda: context(float(sys.argv[2])))()
