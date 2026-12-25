"""One small file per section for the pilots, so that no pilot loads the public sums or a full count matrix.

python prepare.py ID ...

Geometry: the cut and the box come from the tissue tiles alone (TENX132 has no cached tiles; there cell-centred crops stand in for them,
which is not image-only and is reported apart). Evaluation: every eligible cell on the far side of the 200 um guard band.
Cells: `all` = both samples of prep.py (dense and spread). In the complete sections this is every eligible cell. In the others the dense block
is left out, because it is a patch of full density in a thinned section.
Features are already standardized and rotated; nothing is rescaled here. RNA is stored for the fit and the score and never reaches selector.py.
"""
import io
import json
import sys
import tarfile
import zlib
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "explore/vm"), str(HERE)]
import confirm  # noqa: E402
import home  # noqa: E402
import ladder as L  # noqa: E402
import selector  # noqa: E402
import shift  # noqa: E402
from final import new_ids  # noqa: E402
from ladder import F, centre, corr, zscore  # noqa: E402
from stats import units  # noqa: E402

TAR, CACHE = ROOT / "local/explore/runs23dec/last_runs.tar", HERE / ".cache"
COMPLETE = ("TENX132", "NE04", "NE05", "NE06", "NE07", "NE08")
NEARLY = ("NE01", "NE02", "NE03")                                         # 99, 83 and 85% of the eligible cells are cached


def prepare(i, T, U, C, tar):
    out = CACHE / f"{i}.npz"
    if out.exists():
        return
    hest = i in home.IDS
    X, feats = (home.X, home.HOME / "features") if hest else (confirm.NEW / "x", confirm.NEW / "features")
    info, z = json.loads((X / f"{i}.json").read_text()), np.load(X / f"{i}.cells.npz")
    if "distal lung" in str(info["study"]).lower() or "250346" in json.dumps(info):
        raise SystemExit("sealed study")
    full = i in COMPLETE + NEARLY
    keep = np.arange(len(z["dense"])) if full else np.flatnonzero(~z["dense"])
    if i in COMPLETE and len(keep) != info["n_cells"]:
        raise ValueError(f"{i} is not complete")
    um, Z = z["um"][keep], np.load(feats / f"uni2h_56/{i}.npy")[keep].astype(np.float32)
    if hest:
        tum, tz, tissue = um, Z, len(um)
    else:
        t = np.load(io.BytesIO(tar.extractfile(f"data/tiles/{i}.npz").read()))
        tum, tz, tissue = t["um"], np.load(io.BytesIO(tar.extractfile(f"data/tilef/{i}.npy").read())).astype(np.float32), int(t["tissue"])
    if len(tum) != len(tz) or Z.shape[1] != 512 or tz.shape[1] != 512:
        raise ValueError(f"{i}: shapes")
    ax, c, a, b = selector.cut(tum)
    box = np.array([tum.min(0) - 28, tum.max(0) + 28])
    genes = [str(g) for g in z["genes"]]
    pool = {j: t for j, t in T.items() if U[j] != U.get(i)}
    pub = [k for k, g in enumerate(genes) if any(g in t["col"] for t in pool.values())]
    Y = sparse.load_npz(X / f"{i}.counts.npz").tocsr()[keep]
    total = np.maximum(np.asarray(Y.sum(1)).ravel(), 1)
    # thinned halves drawn on the sparse counts, one seed per section
    B = Y.copy()
    B.data = np.random.default_rng([zlib.crc32(i.encode()), 9, 1]).binomial(Y.data, .5)
    R = Y - B

    def norm(M, tot=None):
        tot = np.maximum(np.asarray(M.sum(1)).ravel(), 1) if tot is None else tot
        M = M.tocsc()[:, pub].tocsr().astype(np.float32)
        M.data = np.log1p(100 * M.data / np.repeat(tot, np.diff(M.indptr))).astype(np.float32)
        return M
    y, B, R = norm(Y, total), norm(B), norm(R)
    d, any_good, sides = {}, np.zeros(len(pub), bool), {}
    for h, te in enumerate((np.flatnonzero(um[:, ax] > c + 100), np.flatnonzero(um[:, ax] < c - 100))):
        rel = np.zeros(len(pub))
        for q in np.array_split(np.arange(len(pub)), max(len(pub) // 500, 1)):
            rel[q] = corr(torch.tensor(B[te][:, q].toarray()).to(F), torch.tensor(R[te][:, q].toarray()).to(F)).numpy()
        good = rel >= L.MIN_REL
        sides[h] = te, rel, good
        any_good |= good
    use = np.flatnonzero(any_good)
    W0 = shift.pooled_one(pool, [genes[pub[k]] for k in use]).numpy()
    for h, (te, rel, good) in sides.items():
        g = np.flatnonzero(good[use])
        if len(te) < L.MIN_TEST or len(g) < L.MIN_GENES:
            continue
        zt = centre(torch.tensor(Z[te]).to(F))
        d.update({f"{h}|g": g, f"{h}|rel": rel[use][g], f"{h}|n": len(te), f"{h}|G": (zt.T @ zt).numpy()})
        for name, M in (("B", B), ("C", R)):
            v = centre(torch.tensor(M[te][:, use[g]].toarray()).to(F))
            d.update({f"{h}|x{name}": (zt.T @ v).numpy(), f"{h}|v{name}": v.pow(2).sum(0).numpy()})
    study = U[i] if hest else info["study"]
    np.savez(out, um=um, Z=Z, y=y[:, use].toarray(), W0=W0.astype(np.float32), tile_um=tum, tile_z=tz, kept=len(tum) / tissue, box=box, ax=ax, cut=c, study=study,
             patient=str(info["patient"]) if info["patient"] not in ("nan", "None", "", None) else i, eligible=info["n_cells"], cached=len(keep), genes=np.array([genes[pub[k]] for k in use]),
             unit=U.get(i, "none"), image_only=not hest, **d)
    print(i, len(keep), "of", info["n_cells"], "genes", [len(d.get(f"{h}|g", [])) for h in (0, 1)], "test cells", [d.get(f"{h}|n", 0) for h in (0, 1)], flush=True)


def check(i):
    """The stored moments against np.corrcoef on the cells, and the rows against the convention of the paper (features never rescaled)."""
    d, h = np.load(CACHE / f"{i}.npz"), 0
    hest = i in home.IDS
    X = home.X if hest else confirm.NEW / "x"
    z, Y = np.load(X / f"{i}.cells.npz"), sparse.load_npz(X / f"{i}.counts.npz").tocsr()
    keep = np.arange(Y.shape[0]) if i in COMPLETE + NEARLY else np.flatnonzero(~z["dense"])
    Y = Y[keep]
    B = Y.copy()
    B.data = np.random.default_rng([zlib.crc32(i.encode()), 9, 1]).binomial(Y.data, .5)
    names, W = list(z["genes"]), d["W0"].astype(float)
    te = np.flatnonzero(d["um"][:, int(d["ax"])] > float(d["cut"]) + 100)
    P, worst, s = d["Z"][te].astype(float) @ W, 0, lambda M: np.log1p(100 * M / np.maximum(M.sum(1, keepdims=True), 1))
    b, r = s(B[te].toarray()), s((Y - B)[te].toarray())
    G, k = d[f"{h}|G"], d[f"{h}|g"]
    q = (W[:, k] * (G @ W[:, k])).sum(0)
    mine = sum((W[:, k] * d[f"{h}|x{n}"]).sum(0) / np.sqrt(q * d[f"{h}|v{n}"]) for n in "BC") / 2
    for a in range(0, len(k), max(len(k) // 12, 1)):
        j = names.index(d["genes"][k[a]])
        plain = (np.corrcoef(P[:, k[a]], b[:, j])[0, 1] + np.corrcoef(P[:, k[a]], r[:, j])[0, 1]) / 2
        worst = max(worst, abs(plain - mine[a]), abs(np.corrcoef(b[:, j], r[:, j])[0, 1] - d[f"{h}|rel"][a]))
    print(i, "moments against NumPy", f"{worst:.1e}")
    if worst > 1e-5:
        raise SystemExit("differs")


if __name__ == "__main__":
    torch.set_num_threads(4)
    if sys.argv[1] == "check":
        for i in sys.argv[2:]:
            check(i)
    else:
        first, step = (int(v) for v in sys.argv[1:3])
        T = home.sums(shift.ENC)
        with tarfile.open(TAR) as tar:
            for i in (list(COMPLETE[:1]) + new_ids())[first::step]:
                prepare(i, T, units(T), None, tar)
