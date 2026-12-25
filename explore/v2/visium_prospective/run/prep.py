"""VM stage 1: units, full-panel totals, targets, tissue mask, 112 um patches and the 0.50 um/px image of every section."""
import gzip
import io
import json
import os
import shutil
import sys
import tarfile
import time
import zipfile
from pathlib import Path

import numpy as np
from scipy import sparse

import common as C

sys.path.insert(0, str(C.P2))
import gates_vm as G  # noqa: E402

W, RAW = Path("/ssd/work"), Path("/ssd/raw")


def log(*a):
    print(time.strftime("%H:%M:%S"), "prep", *a, flush=True)


def open_tar(cohort):
    name = {"L": "lung.tar", "B-V": "brca.tar", "B-HD": "brca.tar"}[cohort]
    tf = tarfile.open(RAW / name)
    return tf, {Path(m.name).name: m for m in tf.getmembers() if m.isfile()}


def h5_matrix(path):
    import h5py
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        X = sparse.csc_matrix((m["data"][()], m["indices"][()], m["indptr"][()]), shape=tuple(m["shape"][()]))
        bc = np.array([b.decode() for b in m["barcodes"][()]])
        names = [x.decode() for x in m["features/name"][()]]
        types = [x.decode() for x in m["features/feature_type"][()]]
    return X, bc, names, types


def load_inputs(s, d):
    """Returns rgb (deposited orientation), positions, X (features x barcodes), barcodes, names, types."""
    sid = s["sid"]
    d.mkdir(parents=True, exist_ok=True)
    if s["cohort"] == "H":
        z = zipfile.ZipFile(RAW / "liver.zip")
        pre = f"VisiumHD_updated/{s['capture']}/"
        pos = G.read_positions(z.read(s["positions_file"]), s["positions_file"])
        (d / "m.h5").write_bytes(z.read(pre + "filtered_feature_bc_matrix_8um.h5"))
        X = h5_matrix(d / "m.h5")
        with z.open(pre + "fullres_image.tif") as a, open(d / "img.tif", "wb") as b:
            shutil.copyfileobj(a, b, 1 << 24)
        sub = None
        if s["subset"]:
            bins = {l.strip().split(",")[0].strip('"') for l in z.read(pre + "M6_bins_8um.csv").decode().splitlines()}
            m6 = np.array([b in bins for b in pos["barcode"]])
            sub = m6 if s["subset"] == "M6" else ~m6
        return G.load_rgb(d / "img.tif"), pos, sub, X
    tf, mem = open_tar(s["cohort"])
    pick = lambda suf, excl="SIMPlex": [n for n in mem if n.startswith(sid + "_") and n.endswith(suf) and (excl is None or excl not in n)]
    rd = lambda n: gzip.decompress(tf.extractfile(mem[n]).read())
    if s["cohort"] == "L":
        pos = G.read_positions(rd(pick("tissue_positions_list.csv.gz")[0]), "x.csv")
        from scipy.io import mmread
        X = mmread(io.BytesIO(rd(pick("matrix.mtx.gz")[0]))).tocsc()
        ft = [l.split("\t") for l in rd(pick("features.tsv.gz")[0]).decode().splitlines()]
        bc = np.array(rd(pick("barcodes.tsv.gz")[0]).decode().split())
        assert X.shape == (len(ft), len(bc))
        mat = (X, bc, [r[1] for r in ft], [r[2] if len(r) > 2 else "Gene Expression" for r in ft])
        return G.load_rgb(RAW / "zen" / s["image_file"]), pos, None, mat
    pn = (pick("tissue_positions.parquet.gz") or pick("tissue_positions.csv.gz"))[0]
    pos = G.read_positions(rd(pn), pn[:-3])
    (d / "m.h5").write_bytes(tf.extractfile(mem[pick("filtered_feature_bc_matrix.h5")[0]]).read())
    mat = h5_matrix(d / "m.h5")
    he = pick("_HE.tif.gz", excl=None)[0]
    G.gunzip_to(tf.extractfile(mem[he]), d / "img.tif")
    return G.load_rgb(d / "img.tif"), pos, None, mat


def gene_counts(mat, cohort):
    """T_b over ALL Gene Expression features (before any gene selection), then the G* columns (barcodes x genes)."""
    X, bc, names, types = mat
    ge = np.flatnonzero(np.array([t == "Gene Expression" for t in types]))
    Xg = X.tocsr()[ge]
    T = np.asarray(Xg.sum(0)).ravel().astype(np.float64)
    up = [names[i].strip().upper() for i in ge]
    where = {}
    for j, n in enumerate(up):
        where.setdefault(n, []).append(j)
    genes = json.loads((C.P2 / C.GSTAR[cohort]).read_text())["genes"]
    assert all(len(where.get(g, [])) == 1 for g in genes), "G* symbol missing or duplicated"
    Cg = Xg[[where[g][0] for g in genes]].T.tocsr()
    return Cg, T, bc, genes


def run(s):
    import cv2
    sid = s["sid"]
    out = W / sid
    d = RAW / "tmp" / sid
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    rgb, pos, sub, mat = load_inputs(s, d)
    mpp = s["mpp"]
    masks, _, mstat = G.tissue_mask_and_gray(rgb, mpp)
    mask = masks["min"]
    tr = s["transform"]
    if tr != "identity":
        k = G.ORIENT.index(tr)
        assert tr == "fliplr"
        mask = G.transform_mask(mask, k)
        rgb = np.ascontiguousarray(G.transform_mask(rgb, k))
    Cg, T, bc, genes = gene_counts(mat, s["cohort"])
    bc_index = {b: i for i, b in enumerate(bc)}
    row_of = np.array([bc_index.get(b, -1) for b in pos["barcode"]])
    px, py = pos["px"].copy(), pos["py"].copy()
    if s.get("affine"):
        A, t = np.array(s["affine"]["A"]), np.array(s["affine"]["t"])
        he = (np.c_[px, py] - t) @ np.linalg.inv(A).T
        px, py = he[:, 0], he[:, 1]
    it = pos["in_tissue"] == 1
    if sub is not None:
        it = it & sub
    ar, ac = pos["arow"].astype(int), pos["acol"].astype(int)
    meta = dict(s, genes=genes, image_hw=list(rgb.shape[:2]), mask_threshold=mstat["min"]["otsu_threshold"],
                white_point=mstat["white_point"], flagged_bicubic=bool(mpp > 0.50))
    u = {}
    if s["kind"] == "visium":
        sel = np.flatnonzero(it)
        assert (row_of[sel] >= 0).all(), "in-tissue spot absent from the matrix"
        ux, uy, uar, uac = px[sel], py[sel], ar[sel], ac[sel]
        M = sparse.csr_matrix((np.ones(len(sel)), (np.arange(len(sel)), row_of[sel])), shape=(len(sel), len(T)))
        M2, nin = None, None
    else:
        # lattice affine: pixel = Ml @ (acol*8, arow*8) + tl  (frame of the image used)
        Al = np.c_[ac * 8.0, ar * 8.0, np.ones(len(ar))]
        sol = np.linalg.lstsq(Al, np.c_[px, py], rcond=None)[0]
        meta["lattice"] = dict(M=sol[:2].T.tolist(), t=sol[2].tolist(),
                               residual_px=float(np.sqrt(((Al @ sol - np.c_[px, py]) ** 2).sum(1).mean())))
        key = (ar // 12).astype(np.int64) * 100000 + (ac // 12)
        uk, inv = np.unique(key, return_inverse=True)
        n_bins = np.bincount(inv)
        n_in = np.bincount(inv, weights=it.astype(float)).astype(int)
        cx = np.bincount(inv, weights=px) / n_bins
        cy = np.bincount(inv, weights=py) / n_bins
        keep = np.flatnonzero((n_bins == 144) & (n_in >= 108))
        newid = np.full(len(uk), -1)
        newid[keep] = np.arange(len(keep))
        ux, uy, uar, uac, nin = cx[keep], cy[keep], uk[keep] // 100000, uk[keep] % 100000, n_in[keep]
        tile = newid[inv]
        central = ((ar % 12) >= 3) & ((ar % 12) <= 8) & ((ac % 12) >= 3) & ((ac % 12) <= 8)
        def member(flag):
            b = np.flatnonzero(flag & it & (tile >= 0) & (row_of >= 0))
            return sparse.csr_matrix((np.ones(len(b)), (tile[b], row_of[b])), shape=(len(keep), len(T)))
        M, M2 = member(np.ones(len(ar), bool)), member(central)
        meta["n_tiles_total"] = int(len(uk))
        meta["n_tiles_incomplete"] = int((n_bins != 144).sum())
        meta["n_tiles_ge108"] = int(len(keep))
    H, Wm = mask.shape
    sx, sy = ux * mpp / G.MASK_UM_PER_PX, uy * mpp / G.MASK_UM_PER_PX
    ii = G.integral(mask)
    tf, inside, _ = G.box_mean(ii, sy, sx, G.PATCH_UM / 2 / G.MASK_UM_PER_PX, H, Wm)
    foot_um = 48.7 if s["kind"] == "visium" else 96.0
    tff, _, _ = G.box_mean(ii, sy, sx, foot_um / 2 / G.MASK_UM_PER_PX, H, Wm)
    from scipy import ndimage as ndi
    r = int(round(G.ERODE_UM / G.MASK_UM_PER_PX))
    yy, xx = np.ogrid[-r:r + 1, -r:r + 1]
    er = ndi.binary_erosion(mask, structure=(yy ** 2 + xx ** 2 <= r * r), border_value=0)
    ci, cj = np.clip(np.round(sy).astype(int), 0, H - 1), np.clip(np.round(sx).astype(int), 0, Wm - 1)
    interior = er[ci, cj] & (sy >= 0) & (sy < H) & (sx >= 0) & (sx < Wm)
    el = np.flatnonzero((inside >= 0.999) & (tf >= 0.50))
    el = el[np.lexsort((uac[el], uar[el]))]                      # raster order
    n = len(el)
    meta["n_units"] = int(n)
    meta["gate_eligible_reproduced"] = None if s["gate_eligible"] is None else bool(n == s["gate_eligible"])
    Ct = (M[el] @ Cg).toarray().astype(np.float32)
    Tt = np.asarray(M[el] @ T).ravel()
    u.update(px=ux[el], py=uy[el], arow=uar[el], acol=uac[el], tf=tf[el], tf_foot=tff[el], interior=interior[el], C=Ct, T=Tt,
             n_in=nin[el] if nin is not None else np.ones(n))
    if M2 is not None:
        u.update(C2=(M2[el] @ Cg).toarray().astype(np.float32), T2=np.asarray(M2[el] @ T).ravel())
    np.savez(out / "units.npz", **u)
    # patches: 112 um -> 224 px
    Hi, Wi = rgb.shape[:2]
    w = G.PATCH_UM / mpp
    side = int(round(w))
    P = np.full((n, 224, 224, 3), 255, np.uint8)
    for k in range(n):
        x0, y0 = int(round(u["px"][k] - w / 2)), int(round(u["py"][k] - w / 2))
        tile_ = np.full((side, side, 3), 255, np.uint8)
        xa, ya, xb, yb = max(x0, 0), max(y0, 0), min(x0 + side, Wi), min(y0 + side, Hi)
        tile_[ya - y0:yb - y0, xa - x0:xb - x0] = rgb[ya:yb, xa:xb]
        P[k] = tile_ if side == 224 else cv2.resize(tile_, (224, 224), interpolation=cv2.INTER_AREA if side > 224 else cv2.INTER_CUBIC)
    np.save(out / "patches.npy", P)
    f = mpp / 0.50
    img = cv2.resize(rgb, (int(round(Wi * f)), int(round(Hi * f))), interpolation=cv2.INTER_AREA if f < 1 else cv2.INTER_CUBIC)
    np.save(out / "img05.npy", img)
    (out / "meta.json").write_text(json.dumps(meta))
    (out / "PREP_DONE").touch()
    shutil.rmtree(d, ignore_errors=True)
    log(sid, "units", n, "gate", s["gate_eligible"], "T=0", int((Tt == 0).sum()), "img05", img.shape[:2], round(time.time() - t0), "s")


if __name__ == "__main__":
    for s in C.sections():
        if (W / s["sid"] / "PREP_DONE").exists() or (W / s["sid"] / "SCORE_DONE").exists():
            continue
        try:
            run(s)
        except Exception as e:  # noqa
            import traceback
            traceback.print_exc()
            (W / s["sid"]).mkdir(parents=True, exist_ok=True)
            (W / s["sid"] / "FAILED").write_text("prep: " + repr(e))
    log("ALL")
