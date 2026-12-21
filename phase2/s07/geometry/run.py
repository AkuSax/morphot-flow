"""s07 Workstream F driver: empirical geometric sensitivity (frozen protocol).

    python -B -m phase2.s07.geometry.run sample CODE      # one sample (B01 ... B24, extra0 ... extra5)
    python -B -m phase2.s07.geometry.run all [--group primary|TMA5|other]

Reads (never writes) production inputs, the s06 per-sample records and the s06 vector fields.
Uses only H&E pixels via the production tissue rule, pooled transcript coordinates (x, y, qv,
overlaps_nucleus, cell_id; no feature name), nucleus centroids and s06 fields.
Outputs: local/phase2/s07/geometry/samples/CODE.{npz,json} and logs/CODE.log (ignored folder).
One process, single thread; stops above MEM_LIMIT_GB.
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
import zlib

import numpy as np

from phase2.feasibility.reconstruction import single_sample as ss
from phase2.s06.geometry import core as s06core
from phase2.s06.geometry import run as s06run
from phase2.s07.geometry import sens

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "local/phase2/s07/geometry"
S06 = ROOT / "local/phase2/s06/geometry/samples"
B1 = ROOT / "local/phase2/b1-s01"
MEM_LIMIT_GB = 2.5
BAND_ROWS = 128
MIN_NUC_TX = 8
FREEZE = ROOT / "phase2/s07/geometry/FREEZE.json"
PROTOCOL = ROOT / "phase2/s07/GEOMETRIC_SENSITIVITY_PROTOCOL.md"


def guard():
    if s06run.mem_gb() > MEM_LIMIT_GB:
        raise MemoryError(f"peak working set above {MEM_LIMIT_GB} GB")


def file_sha(p):
    return s06run.sha256(p)


def check_freeze():
    rec = json.loads(FREEZE.read_text(encoding="utf-8"))
    ok = file_sha(PROTOCOL) == rec["sha256"]
    return dict(protocol_sha256=rec["sha256"], frozen_utc=rec["frozen_utc"], protocol_unchanged=ok)


def code_hashes():
    here = Path(__file__).parent
    return {p.name: file_sha(p) for p in sorted(here.glob("*.py"))}


def groups():
    d = json.loads((ROOT / "phase2/s06/cohorts.json").read_text(encoding="utf-8"))
    return {s["code"]: s["group"] for s in d["samples"]}


def donor_of(row):
    """Donor key (kept in the ignored output only; never printed)."""
    if row["cohort"] == "B1":
        codes = json.loads((B1 / "evidence_codes_private.json").read_text(encoding="utf-8"))
        inv = {v: k for k, v in codes.items()}
        man = json.loads((B1 / "manifest.json").read_text(encoding="utf-8"))
        return {e["sample"]: e["donor"] for e in man["samples"]}[inv[row["code"]]], inv[row["code"]]
    prov = json.loads((s06run.PROBE / "provenance.json").read_text(encoding="utf-8"))
    acc = {e["code"]: e["accession"] for e in prov["entries"]}[row["code"]]
    with (s06run.TMA5 / "tma5_release_map.csv").open() as f:
        return {r["accession"]: r["donor"] for r in csv.DictReader(f)}[acc], None


# ------------------------------------------------------------------ image
def pool_counts(a, rstarts, cstarts):
    return np.add.reduceat(np.add.reduceat(a, rstarts, axis=0, dtype=np.int64), cstarts, axis=1,
                           dtype=np.int64)


def scan_tissue(path):
    """Stream the H&E once: per 16-px bin tissue and pixel counts (production tissue rule), hash."""
    with open(path, "rb") as raw:
        hr = s06run.HashingReader(raw)
        with gzip.GzipFile(fileobj=io.BufferedReader(hr, 1 << 22)) as gz:
            head = gz.read(1 << 16)
            hdr = ss.parse_tiff_header(head)
            off = hdr["strip_offset"]
            stream = s06run.PrefixStream(head[off:], gz) if off < len(head) else gz
            w, h = hdr["width"], hdr["height"]
            B = sens.BIN_PX
            nbr, nbc = -(-h // B), -(-w // B)
            tis = np.zeros((nbr, nbc), np.int64)
            pix = np.zeros((nbr, nbc), np.int64)
            cst = np.arange(0, w, B)
            for r0, band in ss.iter_bands(stream, hdr, BAND_ROWS,
                                          consumed=min(off, len(head)) if off < len(head) else len(head)):
                m = ss.tissue_mask(band)
                rst = np.arange(0, band.shape[0], B)
                br = r0 // B
                tis[br:br + len(rst)] += pool_counts(m, rst, cst)
                pix[br:br + len(rst)] += pool_counts(np.ones(m.shape, np.uint8), rst, cst)
                guard()
            gz.read()
        digest = hr.drain()
    return dict(width=w, height=h, tissue=tis, pix=pix, sha256=digest)


def tile_fraction(img):
    """Exact production tile tissue fraction from 16-px bin counts (tiles = 16 x 16 bins)."""
    k = sens.TILE_PX // sens.BIN_PX
    nc, nr = img["width"] // sens.TILE_PX, img["height"] // sens.TILE_PX
    t = img["tissue"][:nr * k, :nc * k].reshape(nr, k, nc, k).sum(axis=(1, 3))
    return (t / float(sens.TILE_PX * sens.TILE_PX)).ravel()


def bin_centres(img, origin):
    B = sens.BIN_PX
    w, h = img["width"], img["height"]
    cs = np.arange(0, w, B); ce = np.minimum(cs + B, w)
    rs = np.arange(0, h, B); re = np.minimum(rs + B, h)
    gx, gy = np.meshgrid((cs + ce) / 2.0, (rs + re) / 2.0)
    return np.asarray(origin) + np.stack([gx.ravel(), gy.ravel()], axis=1) * sens.PX_UM


# ------------------------------------------------------------------ coordinates
def read_b1(path):
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "x_location", "y_location", "qv"]
    pooled, nucpool, parts = [], [], []
    n_raw = 0
    with open(path, "rb") as raw:
        hr = s06run.HashingReader(raw)
        with gzip.GzipFile(fileobj=io.BufferedReader(hr, 1 << 22)) as gz:
            for ch in pd.read_csv(gz, usecols=cols, chunksize=500_000, dtype={"cell_id": str}):
                n_raw += len(ch)
                q = ch["qv"].to_numpy(float) >= ss.PROTOCOL["qv_min"]
                xy = ch[["x_location", "y_location"]].to_numpy(np.float64)
                pooled.append(xy[q])
                nm = q & (ch["overlaps_nucleus"].to_numpy() == 1)
                nucpool.append(xy[nm])
                k = ch.loc[nm, ["cell_id", "x_location", "y_location"]]
                k = k[k["cell_id"].notna() & (k["cell_id"] != "UNASSIGNED")]
                parts.append(k.groupby("cell_id", sort=False).agg(
                    sx=("x_location", "sum"), sy=("y_location", "sum"), n=("x_location", "size")))
                guard()
            gz.read()
        digest = hr.drain()
    g = pd.concat(parts).groupby(level=0, sort=True).sum()
    g = g[g["n"] >= MIN_NUC_TX]
    nuclei = np.stack([g["sx"] / g["n"], g["sy"] / g["n"]], axis=1).astype(np.float64)
    return np.concatenate(pooled), np.concatenate(nucpool), nuclei, digest, dict(n_raw=n_raw)


def read_tma5(path):
    digest = s06run.sha256(path)
    with np.load(path) as d:
        xy, grp = d["xy"].astype(np.float64), d["groups"]
    nuclei, _ = s06core.centroids(xy, grp, MIN_NUC_TX)
    return xy, None, nuclei, digest, dict(n_nuclear=int(len(xy)))


# ------------------------------------------------------------------ sample
def run_sample(code):
    t0 = time.perf_counter()
    rows = {r["code"]: r for r in s06run.inventory()}
    row = rows[code]
    s06rec = json.loads((S06 / f"{code}.json").read_text(encoding="utf-8"))
    log = []
    say = lambda s: (log.append(f"{time.perf_counter() - t0:7.1f}s {s}"), print(log[-1], flush=True))
    res = dict(code=code, cohort=row["cohort"], group=groups()[code], slide=row["slide"],
               diagnosis=row["diagnosis"], origin_um=row["origin_um"], freeze=check_freeze(),
               code_sha256=code_hashes(), checks={})
    if not res["freeze"]["protocol_unchanged"]:
        raise SystemExit("protocol file changed since freeze")
    donor, gsm = donor_of(row)
    img = scan_tissue(row["he"]["path"])
    say(f"image {img['width']}x{img['height']} scanned")
    he_ok = img["sha256"] == s06rec["inputs_hash"]["he"]["observed"]
    frac = tile_fraction(img)
    c0 = None
    if row["cohort"] == "B1":
        ref = np.load(B1 / "vm" / "run1" / gsm / "tile_tissue_fraction.npy")
        c0 = bool(ref.shape == frac.shape and np.array_equal(ref, frac))
        res["checks"]["C0_tissue_fraction_exact"] = dict(passed=c0, max_abs=float(np.max(np.abs(ref - frac)))
                                                         if ref.shape == frac.shape else None)
    else:
        res["checks"]["C0_tissue_fraction_exact"] = dict(passed=None, note="no TMA5 production run on disk")
    if row["cohort"] == "B1":
        pooled, nucpool, nuclei, cdig, tally = read_b1(row["coords"]["path"])
    else:
        pooled, nucpool, nuclei, cdig, tally = read_tma5(row["coords"]["path"])
    say(f"coords pooled={len(pooled)} nuclei={len(nuclei)}")
    co_ok = cdig == s06rec["inputs_hash"]["coords"]["observed"]
    tiles_npz = S06 / f"{code}.tiles.npz"
    res["checks"]["C5_inputs"] = dict(passed=bool(he_ok and co_ok), he=he_ok, coords=co_ok,
                                      s06_tiles_sha256=file_sha(tiles_npz))
    res["tally"] = tally
    lat = sens.Lattice(row["origin_um"], img["width"], img["height"], frac)
    bins = bin_centres(img, row["origin_um"])
    S = sens.Sample(lat, pooled, nuclei, bins, img["tissue"].ravel(), img["pix"].ravel(), nucpool=nucpool,
                    bin_shape=img["tissue"].shape, img_px=(img["width"], img["height"]),
                    rng_seed=[sens.SEED, zlib.crc32(code.encode())])
    res["quadrature"] = dict(f_pool=S.f_pool, f_nucpool=S.f_nucpool, n_pool=int(len(S.sets["pool"])),
                             n_lattice=int(len(S.sets["lat"])), n_bins_region=int(len(S.bins)),
                             lattice_density=sens.LATTICE_DENSITY, inv_iters=sens.INV_ITERS)
    del pooled, nucpool, img
    guard()
    lo, hi = S.extent()
    salt = zlib.crc32(code.encode())
    shapes = {}
    for seed in (1, 2, 3, 4):
        shapes[f"grf100_{seed}"] = sens.grf_shape(lo, hi, 100.0, np.random.default_rng([sens.SEED, 100, seed, salt]))
        shapes[f"grf400_{seed}"] = sens.grf_shape(lo, hi, 400.0, np.random.default_rng([sens.SEED, 400, seed, salt]))
    with np.load(tiles_npz) as z:
        conf = z["vote_contrast"] >= s06core.VOTE["min_contrast"]
        has_s06 = int(conf.sum()) >= 3
        has_nn = len(z["nn_dx"]) >= 3
        if has_s06:
            shapes["s06vote"] = sens.s06_shape(z["vote_tx"][conf], z["vote_ty"][conf], z["vote_dx"][conf],
                                               z["vote_dy"][conf], lo, hi)
        if has_nn:
            shapes["s06nn"] = sens.s06_shape(z["nn_tx"], z["nn_ty"], z["nn_dx"], z["nn_dy"], lo, hi)
        res["s06_field"] = dict(n_vote=int(len(conf)), n_confident=int(conf.sum()), n_nn=int(len(z["nn_dx"])))
    perts = sens.perturbations(has_s06=has_s06, has_nn=has_nn)
    say(f"{len(perts)} perturbations, kept tiles={len(lat.kept)}")
    M = np.full((len(perts), len(lat.kept), len(sens.METRICS)), np.nan, np.float32)
    flips, ach = np.zeros((len(perts), 2), np.int64), np.full(len(perts), np.nan)
    resid = np.zeros((len(perts), 2))
    order = sorted(range(len(perts)), key=lambda i: (perts[i].get("shape", ""), i))  # one cached shape at a time
    for j, i in enumerate(order):
        p = perts[i]
        out, fl, a, rr = S.evaluate(p, shapes)
        M[i], flips[i], ach[i], resid[i] = out, fl, a, rr
        if j % 50 == 0:
            guard()
            say(f"pert {j}/{len(perts)}")
    # sanity checks C1-C4
    zero = [i for i, p in enumerate(perts) if p["m"] == 0]
    ones = [k for k, n in enumerate(sens.METRICS) if n not in ("new", "pert_frac", "pert_frac_lat", "pert_frac_latc")]
    c1_vals = M[zero][:, :, ones]
    kc = sens.METRICS.index("pert_frac_latc")
    c1 = bool(np.all(np.isnan(c1_vals) | (np.abs(c1_vals - 1) < 1e-9)) and flips[zero, 1].sum() == 0
              and np.allclose(M[zero][:, :, kc], lat.frac[lat.kept][None, :], atol=1e-6))
    c2d = []
    for i, p in enumerate(perts):
        if p["family"] in ("axis", "diagonal") and 0 < p["m"] <= 30:
            c2d.append(abs(float(np.nanmedian(M[i, :, 0])) - sens.analytic_iou(*p["d"])))
    c3d = [abs(ach[i] - p["m"]) / p["m"] for i, p in enumerate(perts)
           if p["kind"] in ("rotation", "scale", "shape") and p["m"]]
    perm = [i for i, p in enumerate(perts) if p["variant"] == "permute"][0]
    res["checks"].update(
        C1_identity=dict(passed=c1),
        C2_axis_analytic=dict(passed=bool(max(c2d) <= 0.01), max_abs=max(c2d)),
        C3_calibration=dict(passed=bool(max(c3d) <= 0.01), max_rel=max(c3d)),
        A1_inverse_validity=dict(passed=None, n_invalid=int(np.sum(resid[:, 0] > sens.INV_VALID_UM)),
                                 invalid=[[perts[i]["family"], perts[i]["m"], perts[i]["variant"]]
                                          for i in range(len(perts)) if resid[i, 0] > sens.INV_VALID_UM],
                                 note="image-side metrics of these cells are excluded from interpretation"),
        C4_permutation=dict(passed=bool(np.nanmean(M[perm, :, 3]) <= 0.05),
                            mean_jac=float(np.nanmean(M[perm, :, 3]))))
    # base tile table
    nuc_count = np.bincount(np.maximum(S.a["nuc"], 0)[S.a["nuc"] >= 0], minlength=lat.n_full)[lat.kept]
    OUTS = OUT / "samples"
    OUTS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUTS / f"{code}.npz", M=M, flips=flips, achieved=ach, inv_resid=resid,
                        tile_idx=lat.kept, centres=lat.centres(), edge=lat.edge_flags(),
                        nuclei=nuc_count, frac0=lat.frac[lat.kept], n_nonkept=int((~lat.keep).sum()))
    res.update(donor_key=hashlib.sha256(f"s07|{donor}".encode()).hexdigest()[:12],
               n_kept=int(len(lat.kept)), n_full=int(lat.n_full), r_med_um=S.r_med,
               perturbations=perts, metrics=list(sens.METRICS),
               wall_s=round(time.perf_counter() - t0, 1), peak_mem_gb=round(s06run.mem_gb(), 3))
    res["checks_all_pass"] = all(v.get("passed") in (True, None) for v in res["checks"].values())
    (OUTS / f"{code}.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    say(f"done checks_all_pass={res['checks_all_pass']} {json.dumps({k: v.get('passed') for k, v in res['checks'].items()})}")
    (OUT / "logs").mkdir(exist_ok=True)
    (OUT / "logs" / f"{code}.log").write_text("\n".join(log) + "\n", encoding="utf-8")
    return res


# representative first (one per cohort), then primary and TMA5 interleaved, then other
ORDER = ["B01", "extra0", "B04", "extra4", "B02", "extra1", "B03", "extra2", "B07", "extra3", "B08",
         "extra5", "B09", "B10", "B11", "B13", "B14", "B17", "B18", "B19", "B20",
         "B05", "B06", "B12", "B15", "B16", "B21", "B22", "B23", "B24"]


def run_all(group=None, skip_done=True, deadline_min=None, codes=None):
    g = groups()
    codes = codes or [c for c in ORDER if group is None or g[c] == group]
    (OUT / "logs").mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    current = code_hashes()
    for c in codes:
        if deadline_min is not None and time.perf_counter() - t_start > 60 * deadline_min:
            print(f"deadline reached before {c}", flush=True)
            with (OUT / "run.jsonl").open("a", encoding="utf-8") as f:
                f.write(json.dumps(dict(code=c, status="not started (deadline)")) + "\n")
            continue
        done = OUT / "samples" / f"{c}.json"
        if skip_done and done.exists() and json.loads(done.read_text(encoding="utf-8")).get("code_sha256") == current:
            print(f"{c} done with current code, skipped", flush=True)
            continue
        t = time.perf_counter()
        r = subprocess.run([sys.executable, "-B", "-m", "phase2.s07.geometry.run", "sample", c], cwd=ROOT,
                           capture_output=True, text=True)
        (OUT / "logs" / f"{c}.stdout").write_text(r.stdout + "\n--- stderr ---\n" + r.stderr, encoding="utf-8")
        status = "ok" if r.returncode == 0 else f"FAILED rc={r.returncode}"
        line = json.dumps(dict(code=c, status=status, wall_s=round(time.perf_counter() - t, 1),
                               tail=r.stdout.strip().splitlines()[-1:] if r.stdout else r.stderr[-300:]))
        with (OUT / "run.jsonl").open("a", encoding="utf-8") as f:
            f.write(line + "\n")
        print(line, flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sample"); s.add_argument("code")
    a = sub.add_parser("all"); a.add_argument("--group", default=None); a.add_argument("--redo", action="store_true")
    a.add_argument("--deadline-min", type=float, default=None); a.add_argument("--codes", nargs="*", default=None)
    args = ap.parse_args(argv)
    if args.cmd == "sample":
        run_sample(args.code)
    else:
        run_all(args.group, skip_done=not args.redo, deadline_min=args.deadline_min, codes=args.codes)


if __name__ == "__main__":
    main()
