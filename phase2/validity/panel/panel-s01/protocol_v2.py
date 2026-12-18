"""Candidate protocol v2: locked 343-gene panel with pre-QV raw target verification.

Offline helper module for panel-s01. Never modifies sealed v1 code or outputs.
Reuses geometry, TIFF streaming, registration, tiling, and batch helpers from
phase2.feasibility.reconstruction.single_sample with original thresholds intact.
"""
from collections import Counter
from collections.abc import Mapping, Sequence
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from phase2.data import make_batch
from phase2.feasibility import reconstruction as rc
from phase2.feasibility.reconstruction import single_sample as ss

PROTOCOL_VERSION = "v2-candidate"
LOCKED_PANEL_LEN = 343
LOCKED_PANEL_SHA256 = "ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158"
CONTROL_PREFIXES = ss.PROTOCOL["controls"]
QV_MIN = float(ss.PROTOCOL["qv_min"])
NORM_SCALE = 10_000.0
_EXTRA_CONTROL_PREFIXES = ("negcontrol", "unassignedcodeword", "blank", "deprecatedcodeword",
                           "intergenic", "genomiccontrol")


def panel_sha256(names):
    """SHA-256 of ordered feature names joined by newlines (UTF-8)."""
    return hashlib.sha256("\n".join(names).encode("utf-8")).hexdigest()


def verify_locked_panel(reference, expected_len=LOCKED_PANEL_LEN,
                        expected_sha256=LOCKED_PANEL_SHA256):
    """Validate and return the locked sorted reference panel as a tuple of strings.

    Raises ValueError on empty input, non-string/whitespace names, duplicates,
    case-fold collisions, unsorted order, control probe prefixes, length mismatch,
    or SHA-256 checksum mismatch.
    """
    if isinstance(reference, (str, bytes)) or not isinstance(reference, Sequence):
        raise ValueError("panel must be an ordered sequence of strings")
    names = []
    for item in reference:
        if not isinstance(item, str) or not item or item != item.strip() or "\x00" in item:
            raise ValueError("panel contains empty, non-string, or padded gene name")
        names.append(item)
    if not names:
        raise ValueError("panel is empty")
    if len(names) != len(set(names)):
        dups = sorted(k for k, v in Counter(names).items() if v > 1)
        raise ValueError(f"panel contains duplicate gene name(s): {dups[:5]}")
    folded = {}
    for name in names:
        key = name.casefold()
        if key in folded:
            raise ValueError(f"panel contains case-fold collision: {folded[key]} vs {name}")
        folded[key] = name
    if any(n.startswith(CONTROL_PREFIXES) or n.casefold().startswith(_EXTRA_CONTROL_PREFIXES)
           for n in names):
        raise ValueError("panel contains control-probe name(s)")
    if names != sorted(names):
        raise ValueError("locked panel must be sorted")
    if expected_len is not None and len(names) != expected_len:
        raise ValueError(f"panel length {len(names)} != expected {expected_len}")
    digest = panel_sha256(names)
    if expected_sha256 is not None and digest != expected_sha256:
        raise ValueError(f"panel sha256 mismatch: {digest} != {expected_sha256}")
    return tuple(names)


def load_and_verify_panel(panel_path, expected_len=LOCKED_PANEL_LEN,
                          expected_sha256=LOCKED_PANEL_SHA256):
    """Load a JSON list of gene names and verify it against the locked panel spec."""
    data = json.loads(Path(panel_path).read_text(encoding="utf-8"))
    return verify_locked_panel(data, expected_len=expected_len, expected_sha256=expected_sha256)


def verify_raw_targets(raw_non_control_counts, kept_non_control_counts, panel):
    """Verify pre-QV raw target membership against the locked panel.

    Distinguishes:
      - ``missing_raw_targets``: panel gene absent BEFORE quality filtering (FAIL; never zero-fill).
      - ``measured_zero_retained``: panel gene observed BEFORE QV filtering with 0 kept post-QV (PASS with flag).
      - ``unexpected_raw_targets``: non-control raw feature outside the locked panel (FAIL).
      - ``ambiguous_casefold_targets``: raw feature differing from a panel gene only by case (FAIL).
    """
    if not isinstance(raw_non_control_counts, Mapping) or not isinstance(kept_non_control_counts, Mapping):
        raise ValueError("target counts must be mappings")
    if not isinstance(panel, Sequence) or isinstance(panel, (str, bytes)) or not panel:
        raise ValueError("panel must be a nonempty sequence")
    panel_list = list(panel)
    if len(panel_list) != len(set(panel_list)):
        raise ValueError("panel contains duplicate gene names")
    panel_set = set(panel_list)
    folded_panel = {}
    for g in panel_list:
        k = g.casefold()
        if k in folded_panel:
            raise ValueError(f"panel contains case-fold collision: {folded_panel[k]} vs {g}")
        folded_panel[k] = g

    raw_nonzero = {g for g, c in raw_non_control_counts.items() if c > 0}
    kept_nonzero = {g for g, c in kept_non_control_counts.items() if c > 0}

    missing_raw = sorted(panel_set - raw_nonzero)
    unexpected_raw = sorted(raw_nonzero - panel_set)
    ambiguous_casefold = sorted(
        g for g in unexpected_raw if g.casefold() in folded_panel
    )
    # Any kept target not in raw_nonzero is logically inconsistent.
    inconsistent_kept = sorted(kept_nonzero - raw_nonzero)
    measured_zero_retained = sorted(
        g for g in panel_set if g in raw_nonzero and g not in kept_nonzero
    )
    problems = []
    if missing_raw:
        problems.append(f"{len(missing_raw)} unverified panel target(s) missing before QV filtering")
    if unexpected_raw:
        problems.append(f"{len(unexpected_raw)} unexpected non-control target(s) before QV filtering")
    if ambiguous_casefold:
        problems.append(f"{len(ambiguous_casefold)} ambiguous case-fold target mapping(s)")
    if inconsistent_kept:
        problems.append(f"{len(inconsistent_kept)} kept target(s) absent from pre-QV raw counts")

    return dict(
        protocol=PROTOCOL_VERSION,
        n_panel=len(panel_list),
        panel_sha256=panel_sha256(panel_list),
        n_raw_non_control_unique=len(raw_nonzero),
        n_kept_non_control_unique=len(kept_nonzero),
        missing_raw_targets=missing_raw,
        unexpected_raw_targets=unexpected_raw,
        ambiguous_casefold_targets=ambiguous_casefold,
        inconsistent_kept_targets=inconsistent_kept,
        measured_zero_retained={g: int(raw_non_control_counts[g]) for g in measured_zero_retained},
        problems=problems,
        passed=not problems,
    )


def read_transcripts_v2(path, panel, qv_min=QV_MIN, control_prefixes=CONTROL_PREFIXES,
                        chunksize=500_000):
    """Stream transcripts, verifying ALL raw non-control targets BEFORE QV filtering.

    Returns dict with kept arrays (x, y, feature, nuclear, cell), tally, and
    ``target_report`` from ``verify_raw_targets``.
    """
    import pandas as pd
    cols = ["cell_id", "overlaps_nucleus", "feature_name", "x_location", "y_location", "qv"]
    xs, ys, fs, nuc, cells = [], [], [], [], []
    raw_non_ctrl = Counter()
    kept_non_ctrl = Counter()
    tally = dict(n_raw=0, n_low_qv=0, n_control=0, n_control_low_qv=0, n_qv_eq_threshold=0)
    prefixes = tuple(control_prefixes)
    for ch in pd.read_csv(path, usecols=cols, chunksize=chunksize,
                          dtype={"cell_id": str, "feature_name": str}):
        tally["n_raw"] += len(ch)
        fn = ch["feature_name"]
        ctrl = fn.map(lambda s: s.startswith(prefixes)).to_numpy(bool)
        qv = ch["qv"].to_numpy(float)
        low = ~(qv >= qv_min)
        tally["n_low_qv"] += int(low.sum())
        tally["n_control"] += int(ctrl.sum())
        tally["n_control_low_qv"] += int((ctrl & low).sum())
        tally["n_qv_eq_threshold"] += int(((~ctrl) & (qv == qv_min)).sum())
        raw_non_ctrl.update(fn.to_numpy(object)[~ctrl])
        keep = ~(ctrl | low)
        k = ch[keep]
        if len(k):
            kf = k["feature_name"].to_numpy(object)
            kept_non_ctrl.update(kf)
            xs.append(k["x_location"].to_numpy(np.float64))
            ys.append(k["y_location"].to_numpy(np.float64))
            fs.append(kf)
            nuc.append(k["overlaps_nucleus"].to_numpy() == 1)
            cells.append(k["cell_id"].to_numpy(object))
    x = np.concatenate(xs) if xs else np.empty(0, dtype=np.float64)
    y = np.concatenate(ys) if ys else np.empty(0, dtype=np.float64)
    feature = np.concatenate(fs) if fs else np.empty(0, dtype=object)
    nuclear = np.concatenate(nuc) if nuc else np.empty(0, dtype=bool)
    cell = np.concatenate(cells) if cells else np.empty(0, dtype=object)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("nonfinite transcript coordinates")
    tally["n_kept"] = int(len(x))
    report = verify_raw_targets(raw_non_ctrl, kept_non_ctrl, panel)
    return dict(x=x, y=y, feature=feature, nuclear=nuclear, cell=cell, tally=tally,
                target_report=report)


def project_genes(counts, panel, target_genes):
    """Project [P, G] counts onto an ordered subset ``target_genes`` of ``panel``."""
    arr = np.asarray(counts)
    if arr.ndim != 2:
        raise ValueError("counts must be 2D")
    panel_list = list(panel)
    if len(panel_list) != arr.shape[1] or len(set(panel_list)) != len(panel_list):
        raise ValueError("panel must match counts columns with unique names")
    targets = list(target_genes)
    if not targets or len(set(targets)) != len(targets):
        raise ValueError("target_genes must be nonempty and unique")
    pos = {g: i for i, g in enumerate(panel_list)}
    missing = [g for g in targets if g not in pos]
    if missing:
        raise ValueError(f"target_genes missing from panel: {missing[:5]}")
    idx = np.asarray([pos[g] for g in targets], dtype=np.int64)
    return arr[:, idx].copy()


def normalize_counts(counts, scale=NORM_SCALE):
    """Scale rows to ``scale`` total counts and apply log1p.

    Zero-total tiles remain exact zeros (no NaN/Inf). Returns ``(norm_float64, zero_mask)``.
    """
    if scale <= 0 or not np.isfinite(scale):
        raise ValueError("scale must be positive and finite")
    arr = np.asarray(counts, dtype=np.float64)
    if arr.ndim != 2 or not np.isfinite(arr).all() or np.any(arr < 0):
        raise ValueError("counts must be finite, nonnegative, and 2D")
    totals = arr.sum(axis=1)
    zero_mask = totals == 0.0
    safe_totals = np.where(zero_mask, 1.0, totals)[:, None]
    norm = np.where(zero_mask[:, None], 0.0, np.log1p(arr * (float(scale) / safe_totals)))
    return norm, zero_mask


def insert_zero_column(matrix, names_without, target_gene, full_panel):
    """Insert a single zero column for ``target_gene`` into ``matrix`` to match ``full_panel``."""
    arr = np.asarray(matrix)
    if arr.ndim != 2 or arr.shape[1] != len(names_without):
        raise ValueError("matrix columns must match names_without")
    if target_gene not in full_panel or target_gene in names_without:
        raise ValueError("target_gene must be in full_panel and absent from names_without")
    idx = list(full_panel).index(target_gene)
    rebuilt_names = list(names_without[:idx]) + [target_gene] + list(names_without[idx:])
    if rebuilt_names != list(full_panel):
        raise ValueError("inserting target_gene does not match full_panel order")
    zero = np.zeros((arr.shape[0], 1), dtype=arr.dtype)
    return np.concatenate([arr[:, :idx], zero, arr[:, idx:]], axis=1)


def run_v2(transcripts, he, sha256sums, panel_path, donor_map_path, sample, out,
           band_rows=256, expected_panel_sha256=LOCKED_PANEL_SHA256):
    """Execute candidate protocol v2 for a single sample, keeping v1 geometry & thresholds."""
    t0 = time.perf_counter()
    P = dict(ss.PROTOCOL, protocol_version=PROTOCOL_VERSION)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    res = dict(protocol=P, steps={}, criteria={})

    # 1. Input SHA-256 verification
    expected = ss.read_sha256sums(sha256sums)
    got = {Path(p).name: ss.sha256_file(p) for p in (transcripts, he)}
    hashes_ok = all(expected.get(k) == v for k, v in got.items())
    res["steps"]["hashes"] = dict(match=hashes_ok, sha256=sorted(got.values()))
    if not hashes_ok:
        raise SystemExit("input hashes do not match SHA256SUMS")

    # 2. Locked panel verification & pre-QV raw target verification
    panel = load_and_verify_panel(panel_path, expected_len=P["n_genes"],
                                  expected_sha256=expected_panel_sha256)
    tx = read_transcripts_v2(transcripts, panel, qv_min=P["qv_min"],
                             control_prefixes=P["controls"])
    trep = tx["target_report"]
    res["criteria"]["panel"] = trep
    res["steps"]["transcripts"] = tx["tally"]
    if not trep["passed"]:
        # Never silently zero-fill unverified or unexpected targets.
        res["criteria"]["batch"] = dict(check_samples=False, passed=False,
                                        error="pre-QV panel verification failed")
        res["wall_s"] = time.perf_counter() - t0
        (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
        return res

    names = list(panel)
    lookup = {n: i for i, n in enumerate(names)}
    gene = np.fromiter((lookup[f] for f in tx["feature"]), dtype=np.int64, count=len(tx["feature"]))
    xy = np.stack([tx["x"], tx["y"]], axis=1)

    # 3. Image header, landmark candidates, single streaming pass (unchanged from v1)
    import gzip
    with gzip.open(he, "rb") as f:
        head = f.read(1 << 16)
    hdr = ss.parse_tiff_header(head)
    px = P["pixel_um"]
    res["steps"]["he_header"] = {k: hdr[k] for k in ("width", "height", "n_strips", "x_resolution",
                                                     "y_resolution", "resolution_unit")}
    res["steps"]["he_header"]["pixel_um_from_tags"] = (1.0 / hdr["x_resolution"]
                                                       if hdr["x_resolution"] else None)
    extent = (hdr["width"] * px, hdr["height"] * px)
    m = rc.pixel_to_um(px, *P["origin_um"])
    ox, oy = m[0, 2], m[1, 2]
    inside = ((xy[:, 0] >= ox) & (xy[:, 0] < ox + extent[0])
              & (xy[:, 1] >= oy) & (xy[:, 1] < oy + extent[1]))
    coverage = float(inside.mean())
    res["criteria"]["coverage"] = dict(value=coverage, n_inside=int(inside.sum()), n=int(len(xy)),
                                       threshold=P["coverage_min"], passed=coverage >= P["coverage_min"])
    cands = ss.landmark_candidates(tx["x"], tx["y"], tx["cell"], tx["nuclear"], 20, 15.0, extent, 20.0, 60)
    half = int(np.ceil(12.0 / px))
    crops = {}
    want = [(k, int(np.floor((cx - ox) / px)), int(np.floor((cy - oy) / px)))
            for k, (cx, cy) in enumerate(cands)]
    acc = ss.ImageAccumulator(hdr["width"], hdr["height"], px, P["bin_um"], P["tile_px"])
    with gzip.open(he, "rb") as f:
        for r0, band in ss.iter_bands(f, hdr, band_rows):
            acc.add(r0, band)
            for k, c, r in want:
                lo, hi = max(r - half, r0), min(r + half + 1, r0 + band.shape[0])
                if lo < hi:
                    crops.setdefault(k, {})[lo - (r - half)] = band[lo - r0:hi - r0, c - half:c + half + 1]
    if acc.rows_seen != hdr["height"]:
        raise ValueError("image stream incomplete")
    res["steps"]["he_stream"] = dict(rows=acc.rows_seen, padding_pixels=acc.pad_px)

    # Registration diagnostic (unchanged from v1)
    h_map, valid = acc.h_mean()
    shifts = ss.shift_grid(P["shift_max_um"], P["shift_step_um"])
    nm = tx["nuclear"]
    corr = ss.shift_correlation(h_map, tx["x"][nm] - ox, tx["y"][nm] - oy, P["bin_um"], shifts, valid)
    bx = np.clip(np.floor((tx["x"] - ox) / P["bin_um"]).astype(np.int64), 0, valid.shape[1] - 1)
    by = np.clip(np.floor((tx["y"] - oy) / P["bin_um"]).astype(np.int64), 0, valid.shape[0] - 1)
    res["steps"]["he_stream"].update(
        valid_bins=int(valid.sum()), bins=int(valid.size),
        fraction_transcripts_on_padding=float((~valid[by, bx]).mean()))
    dx, dy, r = ss.peak(corr, shifts)
    zero = corr[len(shifts) // 2, len(shifts) // 2]
    edge = bool(abs(dx) == shifts[-1] or abs(dy) == shifts[-1])
    res["criteria"]["registration_peak"] = dict(
        dx_um=dx, dy_um=dy, r_peak=r, r_zero=float(zero), r_median=float(np.nanmedian(corr)),
        peak_on_grid_edge=edge, n_nuclear=int(nm.sum()),
        passed=abs(dx) <= P["peak_tol_um"] and abs(dy) <= P["peak_tol_um"] and not edge)

    # 4. Tiles (unchanged from v1)
    frac, feats = acc.tile_table()
    origins_px = ss.full_tiles(hdr["width"], hdr["height"], P["tile_px"])
    keep = frac >= P["min_tissue"]
    origins_px, feats = origins_px[keep], feats[keep]
    res["steps"]["tiles"] = dict(n_full=int(len(frac)), n_kept=int(keep.sum()),
                                 n_ge_25pct=int((frac >= 0.25).sum()), n_any=int((frac > 0).sum()),
                                 tile_um=P["tile_px"] * px, lattice_px=[0, 0])
    row_ids = rc.patch_row_ids(sample, origins_px, P["tile_px"])
    origins_um = rc.apply_affine(origins_px.astype(np.float64), m)

    # 5. Counts aggregated onto locked 343-gene panel
    agg = rc.aggregate_transcripts(xy, gene, len(names), origins_um, P["tile_px"] * px)
    total = int(agg["counts"].sum()) + agg["n_unassigned"]
    res["criteria"]["counts"] = dict(patch_sum=int(agg["counts"].sum()), unassigned=agg["n_unassigned"],
                                     filtered=int(len(xy)), passed=total == len(xy))
    res["steps"]["counts"] = dict(
        fraction_in_kept_patches=float(agg["counts"].sum() / len(xy)) if len(xy) else 0.0,
        median_per_patch=float(np.median(agg["counts"].sum(axis=1))),
        n_zero_patches=int((agg["counts"].sum(axis=1) == 0).sum()))

    # 6-7. Rows and batch
    rows = rc.to_rows(sample, row_ids, feats, agg["counts"])
    donors = json.loads(Path(donor_map_path).read_text(encoding="utf-8"))
    if sample not in donors:
        raise SystemExit("sample not in donor map")
    mapping = {sample: donors[sample]}
    cs = rc.check_samples(mapping, [sample])
    try:
        batch = make_batch(rows, mapping, names) if cs["passed"] else None
        err = None if cs["passed"] else "check_samples failed"
    except ValueError as exc:
        batch, err = None, str(exc)
    res["criteria"]["batch"] = dict(check_samples=cs["passed"], passed=batch is not None, error=err)
    if batch is not None:
        np.save(out / "Y.npy", batch["Y"])
        np.save(out / "X.npy", batch["X"])
        (out / "row_ids.txt").write_text("\n".join(batch["row_id"].tolist()), encoding="utf-8")
        res["hashes"] = dict(Y=ss.sha_array(batch["Y"]), X=ss.sha_array(batch["X"]),
                             row_id=ss.sha_names(batch["row_id"].tolist()),
                             genes=ss.sha_names(names),
                             shape_X=list(batch["X"].shape), shape_Y=list(batch["Y"].shape))
    res["wall_s"] = time.perf_counter() - t0
    (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res
