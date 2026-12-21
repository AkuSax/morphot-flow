"""s06 full-field local registration verification driver (read-only on all existing records).

    python -B -m phase2.s06.geometry.run inventory          # which samples have both inputs
    python -B -m phase2.s06.geometry.run sample CODE        # one sample, e.g. B01 or extra0
    python -B -m phase2.s06.geometry.run all                # every available sample, one process each
    python -B -m phase2.s06.geometry.run summarize          # pooled tables from per-sample JSON

Outputs go to the ignored local/phase2/s06/geometry/. Codes only leave that folder.
Single CPU thread, streamed I/O; a process stops itself above MEM_LIMIT_GB.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s06.geometry import core

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "local/phase2/s06/geometry"
B1 = ROOT / "local/phase2/b1-s01"
TMA5 = ROOT / "local/phase2/s05"
PROBE = TMA5 / "coord_probe"
MEM_LIMIT_GB = 2.8
BAND_ROWS = 128  # result-neutral (chunk-invariant); lowers peak memory on the largest images
# Transform records read (never written) by this module; hashed before and after each run.
TRANSFORM_FILES = [PROBE / "candidate_translations.json", PROBE / "provenance.json",
                   ROOT / "phase2/feasibility/reconstruction/single_sample.py"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


class HashingReader(io.RawIOBase):
    """Pass-through reader that hashes every byte read."""

    def __init__(self, f):
        self.f, self.h, self.n = f, hashlib.sha256(), 0

    def readable(self):
        return True

    def readinto(self, b):
        data = self.f.read(len(b))
        self.h.update(data)
        self.n += len(data)
        b[:len(data)] = data
        return len(data)

    def drain(self):
        for blk in iter(lambda: self.f.read(1 << 22), b""):
            self.h.update(blk)
            self.n += len(blk)
        return self.h.hexdigest()


class PrefixStream:
    """Bytes already read from a stream, followed by the rest of the stream."""

    def __init__(self, prefix, stream):
        self.prefix, self.stream = bytes(prefix), stream

    def read(self, n):
        if self.prefix:
            out, self.prefix = self.prefix[:n], self.prefix[n:]
            if len(out) < n:
                out += self.stream.read(n - len(out))
            return out
        return self.stream.read(n)


def mem_gb():
    import psutil
    info = psutil.Process().memory_info()
    return float(getattr(info, "peak_wset", info.rss)) / 2 ** 30


def guard():
    if mem_gb() > MEM_LIMIT_GB:
        raise MemoryError(f"peak working set above {MEM_LIMIT_GB} GB")


# --------------------------------------------------------------------------- inventory
def inventory():
    """All 24 B1 codes and 6 TMA5 codes with input paths, expected hashes and transform."""
    codes = json.loads((B1 / "evidence_codes_private.json").read_text(encoding="utf-8"))
    manifest = json.loads((B1 / "manifest.json").read_text(encoding="utf-8"))
    expected = {}
    # Local receipt first; the VM receipt fills names the local one lacks (restored supplements).
    for receipt in (B1 / "vm/fetch.jsonl", B1 / "fetch.jsonl"):
        for r in map(json.loads, receipt.read_text(encoding="utf-8").splitlines()):
            if r.get("local_sha256"):
                expected[r["name"]] = r["local_sha256"]
    rows = []
    for e in manifest["samples"]:
        gsm = e["sample"]
        paths = {}
        for kind in ("he", "transcripts"):
            name = e["files"][kind]["name"]
            hits = [p for p in (B1 / "inputs" / gsm / name, ROOT / "local/phase2/downloads/pilot" / gsm / name,
                                ROOT / "local/phase2/downloads/gse250346" / name) if p.exists()]
            paths[kind] = dict(path=str(hits[0]) if hits else None, sha256=expected.get(name))
        rows.append(dict(code=codes[gsm], cohort="B1", slide=f"TMA{e['tma']}", diagnosis=e["diagnosis"],
                         origin_um=[0.0, 0.0], transform="GEO registered image; protocol origin (0, 0)",
                         he=paths["he"], coords=dict(kind="transcripts", **paths["transcripts"])))
    prov = json.loads((PROBE / "provenance.json").read_text(encoding="utf-8"))
    fits = json.loads((PROBE / "candidate_translations.json").read_text(encoding="utf-8"))
    with (TMA5 / "tma5_release_map.csv").open() as f:
        dx = {r["accession"]: r["diagnosis"] for r in csv.DictReader(f)}
    for i, (ent, fit) in enumerate(zip(prov["entries"], fits, strict=True)):
        if ent["accession"] != fit["accession"] or ent["origin_um"] != fit["origin_um"]:
            raise ValueError("TMA5 transform records disagree")
        rows.append(dict(code=ent["code"], cohort="TMA5", slide="TMA5", diagnosis=dx[ent["accession"]],
                         origin_um=[float(v) for v in ent["origin_um"]],
                         transform="s05 candidate translation (fit on first 8 MiB of transcripts)",
                         he=dict(path=str(PROBE / f"{i}.tif.gz"), sha256=ent["files"]["tif.gz"]),
                         coords=dict(kind="nuclear_npz", path=str(PROBE / f"{i}.nuclear.npz"),
                                     sha256=ent["files"]["nuclear.npz"]),
                         fit_points=dict(path=str(PROBE / f"{i}.npy"), sha256=ent["files"]["npy"])))
    for r in rows:
        r["available"] = bool(r["he"]["path"] and r["coords"]["path"])
    return rows


# ------------------------------------------------------------------------------- image
def scan_image(path, origin_um, P=core.PARAMS):
    """One streaming pass: nucleus candidates, 1-um haematoxylin map, 10-um tissue map, hash."""
    with open(path, "rb") as raw:
        hr = HashingReader(raw)
        with gzip.GzipFile(fileobj=io.BufferedReader(hr, 1 << 22)) as gz:
            head = gz.read(1 << 16)
            hdr = ss.parse_tiff_header(head)
            off = hdr["strip_offset"]
            stream = PrefixStream(head[off:], gz) if off < len(head) else gz
            w, h = hdr["width"], hdr["height"]
            ds = P["ds"]
            det = core.StreamDetector(P)
            hem1 = core.BinAccumulator(w // ds, h // ds, core.PX_UM * ds, P["xcorr_bin_um"])
            tis = core.BinAccumulator(w, h, core.PX_UM, P["tissue_bin_um"])
            pad_px = 0
            ds_row = 0
            for r0, band in ss.iter_bands(stream, hdr, BAND_ROWS, consumed=min(off, len(head)) if off < len(head) else len(head)):
                hem, tissue, pad = core.stain_band(band)
                pad_px += int(pad.sum())
                tis.add(r0, tissue.astype(np.float32), np.ones(tissue.shape, np.float32))
                d = core.pool2(hem)
                if len(d):
                    notpad = core.pool2((~pad).astype(np.float32))
                    det.push(d)
                    hem1.add(ds_row, d * notpad, notpad)
                    ds_row += len(d)
                guard()
            gz.read()
        digest = hr.drain()
    cand = det.finish()
    return dict(header=dict(width=w, height=h, x_resolution=hdr["x_resolution"]), sha256=digest,
                candidates=cand, hem_map=hem1.mean().astype(np.float32),
                hem_valid=(hem1.cnt >= 0.5 * (hem1.cnt.max() or 1)), tissue=tis.mean() > 0.5,
                pad_fraction=pad_px / float(w * h))


# -------------------------------------------------------------------------- coordinates
def read_b1_coords(path, origin_um, shape1, min_n):
    """Stream transcripts: qv >= 20, non-control, nuclear. Returns centroids, 1-um count map, hash."""
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    counts = np.zeros(shape1, dtype=np.int32)
    parts = []
    tally = dict(n_raw=0, n_nuclear_kept=0)
    with open(path, "rb") as raw:
        hr = HashingReader(raw)
        with gzip.GzipFile(fileobj=io.BufferedReader(hr, 1 << 22)) as gz:
            for ch in pd.read_csv(gz, usecols=cols, chunksize=500_000,
                                  dtype={"cell_id": str, "feature_name": str}):
                tally["n_raw"] += len(ch)
                keep = (ch["qv"].to_numpy(float) >= ss.PROTOCOL["qv_min"]) \
                    & (ch["overlaps_nucleus"].to_numpy() == 1) \
                    & ~ch["feature_name"].map(ss.is_control).to_numpy(bool)
                k = ch.loc[keep, ["cell_id", "x_location", "y_location"]]
                tally["n_nuclear_kept"] += len(k)
                xy = k[["x_location", "y_location"]].to_numpy(np.float64)
                core.add_counts(counts, xy, origin_um, core.PARAMS["xcorr_bin_um"])
                k = k[k["cell_id"].notna() & (k["cell_id"] != "UNASSIGNED")]
                parts.append(k.groupby("cell_id", sort=False).agg(
                    sx=("x_location", "sum"), sy=("y_location", "sum"), n=("x_location", "size")))
                guard()
            gz.read()
        digest = hr.drain()
    g = pd.concat(parts).groupby(level=0, sort=True).sum()
    g = g[g["n"] >= min_n]
    cents = np.stack([g["sx"] / g["n"], g["sy"] / g["n"]], axis=1).astype(np.float64)
    return cents, counts, digest, tally


def read_tma5_coords(path, origin_um, shape1, min_n):
    digest = sha256(path)
    with np.load(path) as d:
        xy, groups = d["xy"], d["groups"]
    cents, _ = core.centroids(xy, groups, min_n)
    counts = core.count_map(xy, origin_um, shape1, core.PARAMS["xcorr_bin_um"])
    return cents, counts, digest, dict(n_nuclear_kept=int(len(xy)))


def fit_region(path, origin_um, margin_um=50.0):
    """Bounding box (Xenium um) of the nuclear points used to fit the TMA5 translation, + margin."""
    p = np.load(path)
    p = p[p[:, 2] == 1][:, :2].astype(np.float64)
    lo, hi = p.min(axis=0) - margin_um, p.max(axis=0) + margin_um
    return lo.tolist(), hi.tolist(), int(len(p))


# ------------------------------------------------------------------------------ sample
def analyse(row):
    P, C = core.PARAMS, core.CRITERIA
    t0 = time.perf_counter()
    before = {str(p.relative_to(ROOT)): sha256(p) for p in TRANSFORM_FILES}
    origin = np.asarray(row["origin_um"], dtype=np.float64)
    img = scan_image(row["he"]["path"], origin)
    t_img = time.perf_counter() - t0
    hem_map = img["hem_map"]
    if row["coords"]["kind"] == "transcripts":
        xe, cnt, cdig, tally = read_b1_coords(row["coords"]["path"], origin, hem_map.shape, P["min_nuclear_tx"])
    else:
        xe, cnt, cdig, tally = read_tma5_coords(row["coords"]["path"], origin, hem_map.shape, P["min_nuclear_tx"])
    hashes = dict(he=dict(observed=img["sha256"], expected=row["he"]["sha256"]),
                  coords=dict(observed=cdig, expected=row["coords"]["sha256"]))
    for v in hashes.values():
        v["match"] = v["expected"] is not None and v["observed"] == v["expected"]

    w_um = img["header"]["width"] * core.PX_UM
    h_um = img["header"]["height"] * core.PX_UM
    rel = xe - origin
    inside = (rel[:, 0] >= 0) & (rel[:, 1] >= 0) & (rel[:, 0] < w_um) & (rel[:, 1] < h_um)

    # H&E nuclei: per-image Otsu on log response among candidates on tissue (image-only rule).
    cand = img["candidates"]
    he_xy = core.detections_to_um(cand, origin)
    tb = np.floor((he_xy - origin) / P["tissue_bin_um"]).astype(np.int64)
    tissue = img["tissue"]
    tb[:, 0] = np.clip(tb[:, 0], 0, tissue.shape[1] - 1)
    tb[:, 1] = np.clip(tb[:, 1], 0, tissue.shape[0] - 1)
    on_tissue = tissue[tb[:, 1], tb[:, 0]]
    thr = core.otsu(np.log10(cand[on_tissue, 2]))
    he_sel = he_xy[on_tissue & (np.log10(np.maximum(cand[:, 2], 1e-12)) > thr)]
    # Sensitivity: count-matched threshold (top-N candidates on tissue, N = Xenium nuclei inside).
    n_in = int(inside.sum())
    order = np.argsort(-cand[on_tissue, 2])
    he_count = he_xy[on_tissue][order[:n_in]]

    xe_in = xe[inside]
    R = P["match_radius_um"]
    d, ix, ih = core.match(he_sel, xe_in, R)
    dist = np.hypot(d[:, 0], d[:, 1])

    # Border: distance from tissue boundary (10-um mask) or from the image edge.
    from scipy import ndimage as ndi
    coremask = core.core_mask(tissue, P["tissue_bin_um"])
    dt = ndi.distance_transform_edt(np.pad(coremask, 1, constant_values=False))[1:-1, 1:-1] * P["tissue_bin_um"]
    pb = np.floor((xe_in[ix] - origin) / P["tissue_bin_um"]).astype(np.int64)
    pb[:, 0] = np.clip(pb[:, 0], 0, tissue.shape[1] - 1)
    pb[:, 1] = np.clip(pb[:, 1], 0, tissue.shape[0] - 1)
    rp = xe_in[ix] - origin
    edge_dist = np.minimum.reduce([rp[:, 0], rp[:, 1], w_um - rp[:, 0], h_um - rp[:, 1]])
    border = (dt[pb[:, 1], pb[:, 0]] < P["border_um"]) | (edge_dist < P["border_um"])

    # Null (chance) and injection (sensitivity) controls on the same detections.
    s = P["null_shift_um"]
    null = [core.match(he_sel, xe_in + o, R)[0] for o in ((s, 0), (-s, 0), (0, s), (0, -s))]
    null_d = np.concatenate([np.hypot(v[:, 0], v[:, 1]) for v in null])
    inj = core.match(he_sel, xe_in + (P["inject_um"], 0.0), R)
    inj_field = core.tile_field(xe_in[inj[1]] + (P["inject_um"], 0.0), inj[0],
                                P["tile_um"], P["min_pairs_tile"])
    dc, _, _ = core.match(he_count, xe_in, R)

    field = core.tile_field(xe_in[ix], d, P["tile_um"], P["min_pairs_tile"], xe_all=xe_in)

    # P2 primary: displacement-vote mode per tile, with split-half and +3 um injection controls.
    T = P["tile_um"]
    vf = core.vote_field(xe_in, he_sel, T)
    cf = core.confident(vf)
    vfc = {k: v[cf] for k, v in vf.items()}
    halves = [core.vote_field(xe_in, he_sel, T, parity=q) for q in (0, 1)]
    hk = [{(a, b): (x, y) for a, b, x, y, c in zip(h["tx"], h["ty"], h["dx"], h["dy"], core.confident(h)) if c}
          for h in halves]
    half = np.array([np.hypot(hk[0][k][0] - hk[1][k][0], hk[0][k][1] - hk[1][k][1]) for k in hk[0] if k in hk[1]])
    vi = core.vote_field(xe_in, he_sel, T, shift=(P["inject_um"], 0.0))
    vic = vi["dx"][core.confident(vi)]
    var = core.neighbour_variation(vfc)
    mags = vfc["mag"]
    ta = np.floor(xe_in / T).astype(np.int64)
    _, tcnt = np.unique(ta[:, 1] * (1 << 32) + ta[:, 0], return_counts=True)
    eligible = int((tcnt >= core.VOTE["min_nuclei"]).sum())

    # P3 window cross-correlation on the 1-um grid.
    k = int(round(P["tissue_bin_um"] / P["xcorr_bin_um"]))
    ri = np.minimum(np.arange(hem_map.shape[0]) // k, tissue.shape[0] - 1)
    ci = np.minimum(np.arange(hem_map.shape[1]) // k, tissue.shape[1] - 1)
    valid = img["hem_valid"] & coremask[np.ix_(ri, ci)]
    xc = core.xcorr_field(hem_map, cnt, valid, P["xcorr_win_um"], P["xcorr_max_um"],
                          P["xcorr_min_points"], P["xcorr_min_r"])
    xc_inj = core.xcorr_field(hem_map, cnt, valid, P["xcorr_win_um"], P["xcorr_max_um"],
                              P["xcorr_min_points"], P["xcorr_min_r"], inject_px=int(P["inject_um"]))
    xconf = [r for r in xc if r["confident"]]
    xmag = np.array([np.hypot(r["dx"], r["dy"]) for r in xconf])
    xinj = [r for r in xc_inj if r["confident"]]

    # Agreement P2 vs P3 where a 200-um window contains confident 100-um tiles.
    agree = []
    if len(vfc["tx"]) and xconf:
        tv = {(int(a), int(b)): (dx, dy) for a, b, dx, dy in zip(vfc["tx"], vfc["ty"], vfc["dx"], vfc["dy"])}
        for r in xconf:
            ox_t = int(np.floor((origin[0] + r["x0"]) / P["tile_um"]))
            oy_t = int(np.floor((origin[1] + r["y0"]) / P["tile_um"]))
            vs = [tv[k] for k in ((ox_t, oy_t), (ox_t + 1, oy_t), (ox_t, oy_t + 1), (ox_t + 1, oy_t + 1)) if k in tv]
            if vs:
                m = np.median(np.array(vs), axis=0)
                agree.append(float(np.hypot(m[0] - r["dx"], m[1] - r["dy"])))

    res = dict(code=row["code"], cohort=row["cohort"], slide=row["slide"], diagnosis=row["diagnosis"],
               transform=dict(origin_um=row["origin_um"], pixel_um=core.PX_UM, note=row["transform"],
                              applied_unchanged=True),
               inputs_hash=hashes, params=P, criteria=C,
               image=dict(width_px=img["header"]["width"], height_px=img["header"]["height"],
                          pad_fraction=img["pad_fraction"], tissue_area_mm2=float(tissue.sum()) * 1e-4,
                          core_area_mm2=float(coremask.sum()) * 1e-4,
                          border_pair_fraction=float(border.mean()) if len(border) else None),
               xenium=dict(nuclei=int(len(xe)), inside=n_in, coverage=float(inside.mean()) if len(xe) else None,
                           **tally),
               he=dict(candidates=int(len(cand)), on_tissue=int(on_tissue.sum()), selected=int(len(he_sel)),
                       log10_threshold=thr),
               P1=dict(pairs=distance_stats_all(dist, n_in, len(he_sel)),
                       vector=dict(median_dx=float(np.median(d[:, 0])) if len(d) else None,
                                   median_dy=float(np.median(d[:, 1])) if len(d) else None),
                       interior=core.distance_stats(dist[~border]), border=core.distance_stats(dist[border]),
                       null=core.distance_stats(null_d), count_matched=core.distance_stats(np.hypot(*dc.T)) if len(dc) else {}),
               P2=dict(estimator="vote mode", vote=core.VOTE, tiles=int(len(vf["mag"])),
                       confident_tiles=int(len(mags)), eligible_tiles=eligible,
                       coverage=len(mags) / eligible if eligible else None,
                       magnitude=core.distance_stats(mags),
                       median_dx=float(np.median(vfc["dx"])) if len(mags) else None,
                       median_dy=float(np.median(vfc["dy"])) if len(mags) else None,
                       contrast=core.distance_stats(vf["contrast"]) if len(vf["mag"]) else {},
                       split_half=core.distance_stats(half),
                       neighbour_variation=core.distance_stats(var),
                       tiles_gt5=int((mags > 5).sum()),
                       agreed=agreed_stats(vfc, hk),
                       inject=dict(injected_dx=P["inject_um"], expected_change=-P["inject_um"],
                                   recovered_dx=float(np.median(vic)) if len(vic) else None,
                                   baseline_dx=float(np.median(vfc["dx"])) if len(mags) else None)),
               P2nn=dict(estimator="median of mutual-NN pair vectors (attenuated; diagnostic)",
                         confident_tiles=int(len(field["mag"])), magnitude=core.distance_stats(field["mag"]),
                         split_half=core.distance_stats(field["half"]),
                         inject=dict(injected_dx=P["inject_um"],
                                     recovered_dx=float(np.median(inj_field["dx"])) if len(inj_field["dx"]) else None,
                                     baseline_dx=float(np.median(field["dx"])) if len(field["dx"]) else None)),
               P3=dict(windows=len(xc), confident=len(xconf), magnitude=core.distance_stats(xmag),
                       median_dx=float(np.median([r["dx"] for r in xconf])) if xconf else None,
                       median_dy=float(np.median([r["dy"] for r in xconf])) if xconf else None,
                       median_r=float(np.median([r["r"] for r in xconf])) if xconf else None,
                       inject=dict(expected_dx=-P["inject_um"],
                                   recovered_dx=float(np.median([r["dx"] for r in xinj])) if xinj else None),
                       agreement_with_P2=core.distance_stats(agree)))
    if row["cohort"] == "TMA5":
        lo, hi, npts = fit_region(row["fit_points"]["path"], origin)
        p = xe_in[ix]
        fit_mask = (p[:, 0] >= lo[0]) & (p[:, 1] >= lo[1]) & (p[:, 0] <= hi[0]) & (p[:, 1] <= hi[1])
        vp = np.stack([(vfc["tx"] + 0.5) * T, (vfc["ty"] + 0.5) * T], axis=1) if len(mags) else np.empty((0, 2))
        vfit = (vp[:, 0] >= lo[0]) & (vp[:, 1] >= lo[1]) & (vp[:, 0] <= hi[0]) & (vp[:, 1] <= hi[1])
        hold_field = dict(mag=mags[~vfit], dx=vfc["dx"][~vfit] if len(mags) else np.empty(0),
                          dy=vfc["dy"][~vfit] if len(mags) else np.empty(0))
        res["holdout"] = dict(fit_nuclear_points=npts, fit_bbox_um=[lo, hi],
                              fit_region_pairs=int(fit_mask.sum()), holdout_pairs=int((~fit_mask).sum()),
                              fit_region=core.distance_stats(dist[fit_mask]),
                              holdout=core.distance_stats(dist[~fit_mask]),
                              holdout_tiles=core.distance_stats(hold_field["mag"]),
                              fit_region_tiles=core.distance_stats(mags[vfit]),
                              holdout_median_dx=float(np.median(hold_field["dx"])) if len(hold_field["dx"]) else None,
                              holdout_median_dy=float(np.median(hold_field["dy"])) if len(hold_field["dy"]) else None,
                              fit_points_sha256=sha256(row["fit_points"]["path"]),
                              fit_points_expected=row["fit_points"]["sha256"])
    res["flags"] = flags(res)
    after = {str(p.relative_to(ROOT)): sha256(p) for p in TRANSFORM_FILES}
    res["transform_records"] = dict(sha256=before, unchanged=before == after)
    res["compute"] = dict(wall_s=round(time.perf_counter() - t0, 1), image_s=round(t_img, 1),
                          peak_mem_gb=round(mem_gb(), 3), threads=1)
    tiles = {f"vote_{k}": v for k, v in vf.items()}
    tiles.update({f"nn_{k}": v for k, v in field.items() if isinstance(v, np.ndarray)})
    return res, tiles, dict(d=d.astype(np.float32), xe=xe_in[ix].astype(np.float32), border=border)


def agreed_stats(vfc, hk, tol=2.0):
    """Secondary view (added after the B07 smoke run, before the other samples): confident tiles
    whose two parity halves are both confident and agree within tol um."""
    keep = np.array([(a, b) in hk[0] and (a, b) in hk[1] and np.hypot(
        hk[0][(a, b)][0] - hk[1][(a, b)][0], hk[0][(a, b)][1] - hk[1][(a, b)][1]) <= tol
        for a, b in zip(vfc["tx"], vfc["ty"])], bool)
    if not len(keep):
        return dict(n=0)
    return dict(tiles=int(keep.sum()), fraction_of_confident=float(keep.mean()),
                magnitude=core.distance_stats(vfc["mag"][keep]))


def distance_stats_all(dist, n_xe, n_he):
    s = core.distance_stats(dist)
    s["unmatched_xenium_fraction"] = 1.0 - len(dist) / n_xe if n_xe else None
    s["unmatched_he_fraction"] = 1.0 - len(dist) / n_he if n_he else None
    return s


def flags(res):
    C = core.CRITERIA
    p2 = res["P2"]
    out = []
    if not (res["inputs_hash"]["he"]["match"] and res["inputs_hash"]["coords"]["match"]):
        out.append("input_hash_mismatch")
    if p2["coverage"] is None or p2["coverage"] < C["tile_coverage_min"]:
        out.append("insufficient_tile_coverage")
    m = p2["magnitude"]
    if m.get("n"):
        if m["median"] > C["tile_median_max_um"]:
            out.append("tile_median_gt_2um")
        if m["p95"] > C["tile_p95_max_um"]:
            out.append("tile_p95_gt_5um")
        if m["frac_le_5"] < C["tile_frac_le5_min"]:
            out.append("tile_frac_le5_lt_0.90")
    inj = p2["inject"]
    if inj["recovered_dx"] is None or inj["baseline_dx"] is None or \
            abs(inj["recovered_dx"] - inj["baseline_dx"] - inj["expected_change"]) > C["inject_tol_um"]:
        out.append("injection_not_recovered")
    if "holdout" in res and res["holdout"]["holdout_tiles"].get("n", 0) == 0:
        out.append("no_holdout_tiles")
    status = "pass"
    if "input_hash_mismatch" in out or "insufficient_tile_coverage" in out or "injection_not_recovered" in out:
        status = "insufficient"
    if any(f.startswith("tile_") for f in out):
        status = "fail" if status == "pass" else status + "+fail"
    return dict(status=status, reasons=out)


def run_sample(code):
    rows = {r["code"]: r for r in inventory()}
    row = rows[code]
    if not row["available"]:
        raise SystemExit(f"{code}: inputs not in the local cache")
    res, tiles, pairs = analyse(row)
    dest = OUT / "samples"
    dest.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dest / f"{code}.tiles.npz", **tiles)
    np.savez_compressed(dest / f"{code}.pairs.npz", **pairs)
    (dest / f"{code}.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print(json.dumps(dict(code=code, status=res["flags"], wall_s=res["compute"]["wall_s"],
                          peak_gb=res["compute"]["peak_mem_gb"])), flush=True)


def run_all(codes=None, jobs=1, min_free_gb=2.5):
    """One process per sample; a second job starts only if free memory exceeds min_free_gb."""
    import psutil
    rows = [r for r in inventory() if r["available"] and (not codes or r["code"] in codes)]
    todo = [r["code"] for r in rows if not (OUT / "samples" / f"{r['code']}.json").exists()]
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    running = {}
    while todo or running:
        free = psutil.virtual_memory().available / 2 ** 30
        if todo and (not running or (len(running) < jobs and free >= min_free_gb)):
            c = todo.pop(0)
            fh = open(OUT / "logs" / f"{c}.log", "w")
            running[c] = (subprocess.Popen([sys.executable, "-B", "-W", "error", "-m", "phase2.s06.geometry.run",
                                            "sample", c], cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT),
                          fh, time.perf_counter(), len(running) + 1)
            time.sleep(20)
            continue
        time.sleep(5)
        for c, (p, fh, t0, conc) in list(running.items()):
            if p.poll() is None:
                continue
            fh.close()
            rec = dict(code=c, exit=p.returncode, wall_s=round(time.perf_counter() - t0, 1), concurrent=conc)
            with open(OUT / "run.jsonl", "a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
            print(json.dumps(rec), flush=True)
            del running[c]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("inventory", "sample", "all", "summarize"))
    ap.add_argument("codes", nargs="*")
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args(argv)
    if a.action == "inventory":
        rows = inventory()
        for r in rows:
            print(r["code"], r["cohort"], r["slide"], r["diagnosis"], "available" if r["available"] else
                  f"missing he={bool(r['he']['path'])} coords={bool(r['coords']['path'])}")
        print(json.dumps(dict(total=len(rows), available=sum(r["available"] for r in rows))))
    elif a.action == "sample":
        for c in a.codes:
            run_sample(c)
    elif a.action == "all":
        run_all(a.codes, a.jobs)
    else:
        from phase2.s06.geometry import summarize
        summarize.main()


if __name__ == "__main__":
    main()
