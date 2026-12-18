"""panel-s02: Independent 24-sample inventory and serial protocol v2 verification.

Strictly read-only with respect to raw inputs, cached v1 artifacts, and panel-s01.
Writes all outputs under local/phase2/panel-s02/ (ignored). Real sample/donor IDs
never appear in committed code or summary exports.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import time

import numpy as np

from phase2.data import make_batch
from phase2.feasibility import reconstruction as rc
from phase2.feasibility.reconstruction import single_sample as ss

ROOT = Path(__file__).resolve().parents[4]
PANEL_S01_PROTOCOL = ROOT / "phase2" / "validity" / "panel" / "panel-s01" / "protocol_v2.py"
LOCKED_PANEL_LEN = 343
LOCKED_PANEL_SHA256 = "ae3a7df66c839af3b06ee65908c801b5676c29a3fd8dd44944f908dbf165f158"
PROTOCOL_VERSION = "v2-candidate"


def _load_protocol_v2():
    """Load sealed panel-s01/protocol_v2.py without modifying it."""
    spec = importlib.util.spec_from_file_location("panel_s01_protocol_v2_ro", PANEL_S01_PROTOCOL)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _find_input_files(sample_dir: Path, dl_dir: Path | None, gsm: str):
    """Locate transcripts.csv.gz, registered HE tif(f).gz, and optional SHA256SUMS."""
    tx_in = sorted(sample_dir.glob("*transcripts.csv.gz")) if sample_dir.is_dir() else []
    he_in = sorted(
        list(sample_dir.glob("*HE.tif.gz")) + list(sample_dir.glob("*HE.tiff.gz"))
    ) if sample_dir.is_dir() else []
    sums_in = sorted(sample_dir.glob("SHA256SUMS*")) if sample_dir.is_dir() else []

    tx_dl = sorted(dl_dir.glob(f"*{gsm}*transcripts.csv.gz")) if dl_dir and dl_dir.is_dir() else []
    he_dl = sorted(
        list(dl_dir.glob(f"*{gsm}*HE.tif.gz")) + list(dl_dir.glob(f"*{gsm}*HE.tiff.gz"))
    ) if dl_dir and dl_dir.is_dir() else []

    tx = tx_in[0] if tx_in else (tx_dl[0] if tx_dl else None)
    he = he_in[0] if he_in else (he_dl[0] if he_dl else None)
    sums = sums_in[0] if sums_in else None
    tx_src = "inputs" if tx_in else ("downloads" if tx_dl else None)
    he_src = "inputs" if he_in else ("downloads" if he_dl else None)
    return tx, he, sums, tx_src, he_src


_ROW_ID_RE = re.compile(r":x([0-9]+):y([0-9]+):s([0-9]+)$")


def _parse_tile_coords_from_row_ids(row_ids: list[str]) -> list[tuple[int, int, int]] | None:
    """Extract integer (x, y, s) tile coordinates from row_id strings (<id>:x<X>:y<Y>:s<S>)."""
    coords = []
    for rid in row_ids:
        m = _ROW_ID_RE.search(rid)
        if not m:
            return None
        coords.append((int(m.group(1)), int(m.group(2)), int(m.group(3))))
    return coords


def verify_input_hashes(transcripts: Path, he: Path, sha256sums: Path | None,
                        v1_expected_pair: list[str] | None):
    """Verify raw input SHA-256 against SHA256SUMS (if present) or v1 result pair."""
    got = {transcripts.name: ss.sha256_file(transcripts), he.name: ss.sha256_file(he)}
    got_pair = sorted(got.values())
    if sha256sums is not None and sha256sums.is_file():
        expected = ss.read_sha256sums(sha256sums)
        match = all(expected.get(k) == v for k, v in got.items())
        source = "SHA256SUMS"
    elif v1_expected_pair is not None:
        match = got_pair == sorted(v1_expected_pair)
        source = "v1_result_hashes"
    else:
        match = False
        source = "none"
    v1_pair_match = (got_pair == sorted(v1_expected_pair)) if v1_expected_pair is not None else None
    return dict(
        match=bool(match),
        source=source,
        v1_pair_match=v1_pair_match,
        sha256=got_pair,
    )


def compare_v2_to_v1(
    v2_dir: Path,
    v1_dir: Path,
    locked_panel: list[str] | tuple[str, ...],
    expected_zero_gene: str | None = None,
) -> dict:
    """Compare a v2 rebuild directory against cached v1 artifacts across all 9 checks."""
    v2_res = json.loads((v2_dir / "result.json").read_text(encoding="utf-8"))
    v1_res = json.loads((v1_dir / "result.json").read_text(encoding="utf-8"))

    panel_list = list(locked_panel)
    locked_sha = hashlib.sha256("\n".join(panel_list).encode("utf-8")).hexdigest()
    trep = v2_res["criteria"]["panel"]

    # 1. Ordered gene identities and locked 343-gene SHA-256
    v2_genes_sha = v2_res.get("hashes", {}).get("genes")
    v1_genes_sha = v1_res.get("hashes", {}).get("genes")
    genes_locked_match = (v2_genes_sha == locked_sha) and (trep.get("panel_sha256") == locked_sha)
    v1_genes_locked_match = (v1_genes_sha == locked_sha)

    # 2. Row identities and ordering
    v2_rids = (v2_dir / "row_ids.txt").read_text(encoding="utf-8").splitlines()
    v1_rids = (v1_dir / "row_ids.txt").read_text(encoding="utf-8").splitlines()
    row_ids_exact = (v2_rids == v1_rids)

    # 3. Tile coordinates (from row_ids)
    v2_coords = _parse_tile_coords_from_row_ids(v2_rids)
    v1_coords = _parse_tile_coords_from_row_ids(v1_rids)
    tile_coords_exact = (v2_coords is not None) and (v2_coords == v1_coords)

    # 4. Image features (X)
    X2 = np.load(v2_dir / "X.npy")
    X1 = np.load(v1_dir / "X.npy")
    X_shape_exact = (X2.shape == X1.shape)
    X_exact = bool(X_shape_exact and np.array_equal(X2, X1))
    X_max_abs_diff = float(np.max(np.abs(X2 - X1))) if X_shape_exact and X1.size else 0.0

    # 5. RNA counts (Y)
    Y2 = np.load(v2_dir / "Y.npy")
    Y1 = np.load(v1_dir / "Y.npy")
    zero_gene_info = None
    if expected_zero_gene is None:
        Y_exact = bool(Y2.shape == Y1.shape and np.array_equal(Y2, Y1))
        Y_mode = "exact_v1"
        Y_max_abs_diff = float(np.max(np.abs(Y2 - Y1))) if Y2.shape == Y1.shape and Y1.size else None
    else:
        if expected_zero_gene not in panel_list:
            raise ValueError(f"expected_zero_gene {expected_zero_gene} not in locked panel")
        idx = panel_list.index(expected_zero_gene)
        v1_without = [g for g in panel_list if g != expected_zero_gene]
        if Y1.shape[1] != len(v1_without) or Y2.shape[1] != len(panel_list):
            Y_exact = False
            Y_max_abs_diff = None
            zero_gene_info = dict(gene=expected_zero_gene, index=idx, col_all_zero=False, col_sum=None)
        else:
            zero_col = np.zeros((Y1.shape[0], 1), dtype=Y1.dtype)
            Y1_ins = np.concatenate([Y1[:, :idx], zero_col, Y1[:, idx:]], axis=1)
            Y_exact = bool(Y2.shape == Y1_ins.shape and np.array_equal(Y2, Y1_ins))
            Y_max_abs_diff = float(np.max(np.abs(Y2 - Y1_ins))) if Y2.shape == Y1_ins.shape and Y1_ins.size else 0.0
            zero_gene_info = dict(
                gene=expected_zero_gene,
                index=idx,
                col_all_zero=bool(np.all(Y2[:, idx] == 0)),
                col_sum=int(Y2[:, idx].sum()),
            )
        Y_mode = f"v1_plus_zero_{expected_zero_gene}"

    # 6. Per-tile count totals
    t2 = Y2.sum(axis=1)
    t1 = Y1.sum(axis=1)
    tile_totals_exact = bool(t2.shape == t1.shape and np.array_equal(t2, t1))
    n_zero_tiles_v2 = int((t2 == 0).sum())
    n_zero_tiles_v1 = int((t1 == 0).sum())

    # 7. Transcript assignment and conservation
    c2 = v2_res["criteria"]["counts"]
    c1 = v1_res["criteria"]["counts"]
    tx_conserved_v2 = bool(c2["passed"] and (c2["patch_sum"] + c2["unassigned"] == c2["filtered"]))
    tx_conserved_v1 = bool(c1["passed"] and (c1["patch_sum"] + c1["unassigned"] == c1["filtered"]))
    tx_counts_exact = (
        c2["patch_sum"] == c1["patch_sum"]
        and c2["unassigned"] == c1["unassigned"]
        and c2["filtered"] == c1["filtered"]
    )
    tx_tally_exact = (
        v2_res["steps"]["transcripts"]["n_raw"] == v1_res["steps"]["transcripts"]["n_raw"]
        and v2_res["steps"]["transcripts"]["n_low_qv"] == v1_res["steps"]["transcripts"]["n_low_qv"]
        and v2_res["steps"]["transcripts"]["n_control"] == v1_res["steps"]["transcripts"]["n_control"]
        and v2_res["steps"]["transcripts"]["n_kept"] == v1_res["steps"]["transcripts"]["n_kept"]
    )

    # 8. Registration diagnostics
    r2 = v2_res["criteria"]["registration_peak"]
    r1 = v1_res["criteria"]["registration_peak"]
    reg_discrete_keys = ("dx_um", "dy_um", "peak_on_grid_edge", "n_nuclear", "passed")
    reg_float_keys = ("r_peak", "r_zero", "r_median")
    reg_discrete_exact = all(r2.get(k) == r1.get(k) for k in reg_discrete_keys)
    reg_diffs = {}
    for k in reg_float_keys:
        v2_val, v1_val = r2.get(k), r1.get(k)
        if v2_val is not None and v1_val is not None:
            reg_diffs[k] = abs(float(v2_val) - float(v1_val))
        else:
            reg_diffs[k] = float("inf")
    reg_max_abs_diff = max(reg_diffs.values()) if reg_diffs else 0.0
    reg_bitwise_exact = reg_discrete_exact and reg_max_abs_diff == 0.0
    reg_within_tol = reg_discrete_exact and reg_max_abs_diff <= 1e-6
    reg_exact = reg_within_tol

    # 9. Panel membership before and after QV filtering
    panel_pre_qv_ok = bool(
        trep.get("passed")
        and not trep.get("missing_raw_targets")
        and not trep.get("unexpected_raw_targets")
        and not trep.get("ambiguous_casefold_targets")
        and not trep.get("inconsistent_kept_targets")
    )
    measured_zero = trep.get("measured_zero_retained", {})
    if expected_zero_gene is None:
        panel_post_qv_expected = (len(measured_zero) == 0 and trep.get("n_kept_non_control_unique") == len(panel_list))
    else:
        panel_post_qv_expected = (
            list(measured_zero.keys()) == [expected_zero_gene]
            and trep.get("n_kept_non_control_unique") == len(panel_list) - 1
        )

    all_checks_pass = bool(
        genes_locked_match
        and row_ids_exact
        and tile_coords_exact
        and X_exact
        and Y_exact
        and tile_totals_exact
        and tx_conserved_v2
        and tx_counts_exact
        and tx_tally_exact
        and reg_exact
        and panel_pre_qv_ok
        and panel_post_qv_expected
    )

    return dict(
        all_checks_pass=all_checks_pass,
        Y_mode=Y_mode,
        genes_locked_match=genes_locked_match,
        v1_genes_locked_match=v1_genes_locked_match,
        row_ids_exact=row_ids_exact,
        tile_coords_exact=tile_coords_exact,
        X_exact=X_exact,
        X_max_abs_diff=X_max_abs_diff,
        Y_exact=Y_exact,
        Y_max_abs_diff=Y_max_abs_diff,
        zero_gene_info=zero_gene_info,
        tile_totals_exact=tile_totals_exact,
        n_rows=int(len(v2_rids)),
        v1_shape_Y=list(Y1.shape),
        v2_shape_Y=list(Y2.shape),
        total_counts_v2=int(t2.sum()),
        total_counts_v1=int(t1.sum()),
        n_zero_tiles_v2=n_zero_tiles_v2,
        n_zero_tiles_v1=n_zero_tiles_v1,
        tx_conserved_v2=tx_conserved_v2,
        tx_conserved_v1=tx_conserved_v1,
        tx_counts_exact=tx_counts_exact,
        tx_tally_exact=tx_tally_exact,
        n_raw=int(v2_res["steps"]["transcripts"]["n_raw"]),
        n_kept=int(v2_res["steps"]["transcripts"]["n_kept"]),
        n_control=int(v2_res["steps"]["transcripts"]["n_control"]),
        n_low_qv=int(v2_res["steps"]["transcripts"]["n_low_qv"]),
        reg_exact=reg_exact,
        reg_bitwise_exact=reg_bitwise_exact,
        reg_discrete_exact=reg_discrete_exact,
        reg_max_abs_diff=reg_max_abs_diff,
        reg_dx_um=r2.get("dx_um"),
        reg_dy_um=r2.get("dy_um"),
        reg_r_peak=r2.get("r_peak"),
        reg_passed=bool(r2.get("passed")),
        panel_pre_qv_ok=panel_pre_qv_ok,
        panel_post_qv_expected=panel_post_qv_expected,
        n_raw_non_control_unique=int(trep.get("n_raw_non_control_unique", -1)),
        n_kept_non_control_unique=int(trep.get("n_kept_non_control_unique", -1)),
        missing_raw_targets=list(trep.get("missing_raw_targets", [])),
        unexpected_raw_targets=list(trep.get("unexpected_raw_targets", [])),
        ambiguous_casefold_targets=list(trep.get("ambiguous_casefold_targets", [])),
        inconsistent_kept_targets=list(trep.get("inconsistent_kept_targets", [])),
        measured_zero_retained=dict(measured_zero),
        wall_s=round(float(v2_res.get("wall_s", 0.0)), 2),
        input_hashes_match=bool(v2_res["steps"]["hashes"]["match"]),
    )


def run_v2_sample(
    pv2,
    transcripts: Path,
    he: Path,
    sha256sums: Path | None,
    v1_expected_pair: list[str] | None,
    panel_path: Path,
    donor_map_path: Path,
    sample: str,
    out: Path,
    band_rows: int = 256,
    expected_panel_sha256: str = LOCKED_PANEL_SHA256,
) -> dict:
    """Execute candidate protocol v2 for one sample, supporting v1 hash pair fallback."""
    t0 = time.perf_counter()
    P = dict(ss.PROTOCOL, protocol_version=PROTOCOL_VERSION)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    res = dict(protocol=P, steps={}, criteria={})

    # 1. Input SHA-256 verification
    hash_check = verify_input_hashes(transcripts, he, sha256sums, v1_expected_pair)
    res["steps"]["hashes"] = hash_check
    if not hash_check["match"]:
        raise RuntimeError(f"input hashes failed verification via {hash_check['source']}")

    # 2. Locked panel & pre-QV raw target verification
    panel = pv2.load_and_verify_panel(
        panel_path, expected_len=P["n_genes"], expected_sha256=expected_panel_sha256
    )
    tx = pv2.read_transcripts_v2(
        transcripts, panel, qv_min=P["qv_min"], control_prefixes=P["controls"]
    )
    trep = tx["target_report"]
    res["criteria"]["panel"] = trep
    res["steps"]["transcripts"] = tx["tally"]
    if not trep["passed"]:
        # Never silently zero-fill unverified or unexpected targets.
        res["criteria"]["batch"] = dict(
            check_samples=False, passed=False, error="pre-QV panel verification failed"
        )
        res["wall_s"] = time.perf_counter() - t0
        (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
        return res

    names = list(panel)
    lookup = {n: i for i, n in enumerate(names)}
    gene = np.fromiter((lookup[f] for f in tx["feature"]), dtype=np.int64, count=len(tx["feature"]))
    xy = np.stack([tx["x"], tx["y"]], axis=1)

    # 3. Image header, streaming pass, registration diagnostic (unchanged from v1)
    with gzip.open(he, "rb") as f:
        head = f.read(1 << 16)
    hdr = ss.parse_tiff_header(head)
    px = P["pixel_um"]
    res["steps"]["he_header"] = {
        k: hdr[k] for k in ("width", "height", "n_strips", "x_resolution", "y_resolution", "resolution_unit")
    }
    res["steps"]["he_header"]["pixel_um_from_tags"] = (
        1.0 / hdr["x_resolution"] if hdr["x_resolution"] else None
    )
    extent = (hdr["width"] * px, hdr["height"] * px)
    m = rc.pixel_to_um(px, *P["origin_um"])
    ox, oy = m[0, 2], m[1, 2]
    inside = (
        (xy[:, 0] >= ox) & (xy[:, 0] < ox + extent[0])
        & (xy[:, 1] >= oy) & (xy[:, 1] < oy + extent[1])
    )
    coverage = float(inside.mean())
    res["criteria"]["coverage"] = dict(
        value=coverage,
        n_inside=int(inside.sum()),
        n=int(len(xy)),
        threshold=P["coverage_min"],
        passed=coverage >= P["coverage_min"],
    )
    acc = ss.ImageAccumulator(hdr["width"], hdr["height"], px, P["bin_um"], P["tile_px"])
    with gzip.open(he, "rb") as f:
        for r0, band in ss.iter_bands(f, hdr, band_rows):
            acc.add(r0, band)
    if acc.rows_seen != hdr["height"]:
        raise ValueError("image stream incomplete")
    res["steps"]["he_stream"] = dict(rows=acc.rows_seen, padding_pixels=acc.pad_px)

    h_map, valid = acc.h_mean()
    shifts = ss.shift_grid(P["shift_max_um"], P["shift_step_um"])
    nm = tx["nuclear"]
    corr = ss.shift_correlation(h_map, tx["x"][nm] - ox, tx["y"][nm] - oy, P["bin_um"], shifts, valid)
    bx = np.clip(np.floor((tx["x"] - ox) / P["bin_um"]).astype(np.int64), 0, valid.shape[1] - 1)
    by = np.clip(np.floor((tx["y"] - oy) / P["bin_um"]).astype(np.int64), 0, valid.shape[0] - 1)
    res["steps"]["he_stream"].update(
        valid_bins=int(valid.sum()),
        bins=int(valid.size),
        fraction_transcripts_on_padding=float((~valid[by, bx]).mean()),
    )
    dx, dy, r = ss.peak(corr, shifts)
    zero = corr[len(shifts) // 2, len(shifts) // 2]
    edge = bool(abs(dx) == shifts[-1] or abs(dy) == shifts[-1])
    res["criteria"]["registration_peak"] = dict(
        dx_um=dx,
        dy_um=dy,
        r_peak=r,
        r_zero=float(zero),
        r_median=float(np.nanmedian(corr)),
        peak_on_grid_edge=edge,
        n_nuclear=int(nm.sum()),
        passed=abs(dx) <= P["peak_tol_um"] and abs(dy) <= P["peak_tol_um"] and not edge,
    )

    # 4. Tiles (unchanged from v1)
    frac, feats = acc.tile_table()
    origins_px = ss.full_tiles(hdr["width"], hdr["height"], P["tile_px"])
    keep = frac >= P["min_tissue"]
    origins_px, feats = origins_px[keep], feats[keep]
    res["steps"]["tiles"] = dict(
        n_full=int(len(frac)),
        n_kept=int(keep.sum()),
        n_ge_25pct=int((frac >= 0.25).sum()),
        n_any=int((frac > 0).sum()),
        tile_um=P["tile_px"] * px,
        lattice_px=[0, 0],
    )
    row_ids = rc.patch_row_ids(sample, origins_px, P["tile_px"])
    origins_um = rc.apply_affine(origins_px.astype(np.float64), m)

    # 5. Counts aggregated onto locked 343-gene panel
    agg = rc.aggregate_transcripts(xy, gene, len(names), origins_um, P["tile_px"] * px)
    total = int(agg["counts"].sum()) + agg["n_unassigned"]
    res["criteria"]["counts"] = dict(
        patch_sum=int(agg["counts"].sum()),
        unassigned=agg["n_unassigned"],
        filtered=int(len(xy)),
        passed=total == len(xy),
    )
    res["steps"]["counts"] = dict(
        fraction_in_kept_patches=float(agg["counts"].sum() / len(xy)) if len(xy) else 0.0,
        median_per_patch=float(np.median(agg["counts"].sum(axis=1))),
        n_zero_patches=int((agg["counts"].sum(axis=1) == 0).sum()),
    )

    # 6-7. Rows and batch
    rows = rc.to_rows(sample, row_ids, feats, agg["counts"])
    donors = json.loads(Path(donor_map_path).read_text(encoding="utf-8"))
    if sample not in donors:
        raise RuntimeError("sample not in donor map")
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
        res["hashes"] = dict(
            Y=ss.sha_array(batch["Y"]),
            X=ss.sha_array(batch["X"]),
            row_id=ss.sha_names(batch["row_id"].tolist()),
            genes=ss.sha_names(names),
            shape_X=list(batch["X"].shape),
            shape_Y=list(batch["Y"].shape),
        )
    res["wall_s"] = time.perf_counter() - t0
    (out / "result.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res


def inventory_samples(root: Path = ROOT) -> list[dict]:
    """Independently inventory all 24 samples using anonymized codes only."""
    raw_codes = json.loads((root / "local/phase2/b1-s01/evidence_codes_private.json").read_text(encoding="utf-8"))
    code_to_gsm = {code: gsm for gsm, code in raw_codes.items()}
    inputs_root = root / "local/phase2/b1-s01/inputs"
    dl_root = root / "local/phase2/downloads/gse250346"
    v1_root = root / "local/phase2/b1-s01/vm/run1"
    s01_rb_root = root / "local/phase2/panel-s01/rebuild"
    s02_rb_root = root / "local/phase2/panel-s02/rebuild"

    rows = []
    for code in sorted(code_to_gsm):
        gsm = code_to_gsm[code]
        tx, he, sums, tx_src, he_src = _find_input_files(inputs_root / gsm, dl_root, gsm)
        v1_ok = (v1_root / gsm / "result.json").is_file()
        s01_ok = (s01_rb_root / code / "result.json").is_file()
        s02_ok = (s02_rb_root / code / "result.json").is_file()
        rows.append(dict(
            code=code,
            tx_present=tx is not None,
            tx_bytes=tx.stat().st_size if tx else None,
            tx_src=tx_src,
            he_present=he is not None,
            he_bytes=he.stat().st_size if he else None,
            he_src=he_src,
            sums_present=sums is not None,
            both_raw_present=(tx is not None and he is not None),
            v1_present=v1_ok,
            panel_s01_rebuild=s01_ok,
            panel_s02_rebuild=s02_ok,
        ))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("inventory", "verify-existing", "rebuild-remaining", "summarize"))
    parser.add_argument("--codes", nargs="*", help="Optional subset of anonymized codes (e.g. B01 B02)")
    args = parser.parse_args()

    out_root = ROOT / "local" / "phase2" / "panel-s02"
    out_root.mkdir(parents=True, exist_ok=True)
    panel_path = ROOT / "local/phase2/reconstruction-s01/panel_T8_sorted.json"
    donor_map_path = ROOT / "local/phase2/reconstruction-s01/documented_gsm_to_donor_lungmap.json"
    raw_codes = json.loads((ROOT / "local/phase2/b1-s01/evidence_codes_private.json").read_text(encoding="utf-8"))
    code_to_gsm = {code: gsm for gsm, code in raw_codes.items()}
    v1_root = ROOT / "local/phase2/b1-s01/vm/run1"
    s01_rb_root = ROOT / "local/phase2/panel-s01/rebuild"
    s02_rb_root = out_root / "rebuild"
    inputs_root = ROOT / "local/phase2/b1-s01/inputs"
    dl_root = ROOT / "local/phase2/downloads/gse250346"

    pv2 = _load_protocol_v2()
    locked_panel = pv2.load_and_verify_panel(panel_path, LOCKED_PANEL_LEN, LOCKED_PANEL_SHA256)

    if args.action == "inventory":
        inv = inventory_samples(ROOT)
        summary = dict(
            generated_utc=datetime.now(timezone.utc).isoformat(),
            n_total=len(inv),
            n_both_raw=sum(r["both_raw_present"] for r in inv),
            n_missing_tx=sum(not r["tx_present"] for r in inv),
            n_missing_he=sum(not r["he_present"] for r in inv),
            total_tx_gb=round(sum((r["tx_bytes"] or 0) for r in inv) / 1e9, 3),
            total_he_gb=round(sum((r["he_bytes"] or 0) for r in inv) / 1e9, 3),
            samples=inv,
        )
        (out_root / "inventory.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
        print(json.dumps({k: v for k, v in summary.items() if k != "samples"}, sort_keys=True))
        return

    if args.action == "verify-existing":
        targets = args.codes or ["B08", "B19", "B20"]
        results = {}
        for code in targets:
            gsm = code_to_gsm[code]
            tx, he, sums, _, _ = _find_input_files(inputs_root / gsm, dl_root, gsm)
            v1_res = json.loads((v1_root / gsm / "result.json").read_text(encoding="utf-8"))
            v1_pair = v1_res["steps"]["hashes"]["sha256"]
            hash_check = verify_input_hashes(tx, he, sums, v1_pair)
            zero_gene = "VPREB3" if code == "B19" else None
            cmp_res = compare_v2_to_v1(s01_rb_root / code, v1_root / gsm, locked_panel, zero_gene)
            cmp_res["raw_input_hash_recheck"] = hash_check
            results[code] = cmp_res
            print(f"{code}: pass={cmp_res['all_checks_pass']} hash={hash_check['match']}({hash_check['source']}) rows={cmp_res['n_rows']} mode={cmp_res['Y_mode']}", flush=True)
        (out_root / "existing_s01_verification.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
        return

    if args.action == "rebuild-remaining":
        inv = inventory_samples(ROOT)
        existing_done = {"B08", "B19", "B20"}
        if args.codes:
            todo = [r for r in inv if r["code"] in set(args.codes) and r["both_raw_present"]]
        else:
            todo = [r for r in inv if r["both_raw_present"] and r["code"] not in existing_done]
        # Process smallest samples first for fast early feedback.
        todo.sort(key=lambda r: (r["tx_bytes"] or 0) + (r["he_bytes"] or 0))
        comp_path = out_root / "comparisons.json"
        comparisons = json.loads(comp_path.read_text(encoding="utf-8")) if comp_path.is_file() else {}
        for idx, rec in enumerate(todo, 1):
            code = rec["code"]
            gsm = code_to_gsm[code]
            out_dir = s02_rb_root / code
            tx, he, sums, _, _ = _find_input_files(inputs_root / gsm, dl_root, gsm)
            v1_dir = v1_root / gsm
            v1_res = json.loads((v1_dir / "result.json").read_text(encoding="utf-8"))
            v1_pair = v1_res["steps"]["hashes"]["sha256"]
            t0 = time.perf_counter()
            print(f"[{idx}/{len(todo)}] {code}: starting ({round((rec['tx_bytes']+rec['he_bytes'])/1e6, 1)} MB raw)...", flush=True)
            v2_res = run_v2_sample(
                pv2, tx, he, sums, v1_pair, panel_path, donor_map_path, gsm, out_dir,
            )
            if v2_res["criteria"]["panel"]["passed"] and v2_res["criteria"]["batch"]["passed"]:
                cmp_res = compare_v2_to_v1(out_dir, v1_dir, locked_panel, expected_zero_gene=None)
            else:
                cmp_res = dict(
                    all_checks_pass=False,
                    panel_pre_qv_ok=bool(v2_res["criteria"]["panel"]["passed"]),
                    missing_raw_targets=v2_res["criteria"]["panel"].get("missing_raw_targets", []),
                    unexpected_raw_targets=v2_res["criteria"]["panel"].get("unexpected_raw_targets", []),
                    ambiguous_casefold_targets=v2_res["criteria"]["panel"].get("ambiguous_casefold_targets", []),
                    measured_zero_retained=v2_res["criteria"]["panel"].get("measured_zero_retained", {}),
                    wall_s=round(time.perf_counter() - t0, 2),
                )
            cmp_res["input_hash_source"] = v2_res["steps"]["hashes"]["source"]
            cmp_res["input_v1_pair_match"] = v2_res["steps"]["hashes"]["v1_pair_match"]
            comparisons[code] = cmp_res
            comp_path.write_text(json.dumps(comparisons, indent=1), encoding="utf-8")
            print(
                f"[{idx}/{len(todo)}] {code}: pass={cmp_res['all_checks_pass']} "
                f"rows={cmp_res.get('n_rows')} wall={cmp_res['wall_s']}s "
                f"unexp={len(cmp_res.get('unexpected_raw_targets', []))} "
                f"miss={len(cmp_res.get('missing_raw_targets', []))} "
                f"zero_ret={list(cmp_res.get('measured_zero_retained', {}).keys())}",
                flush=True,
            )
        return

    if args.action == "summarize":
        inv = json.loads((out_root / "inventory.json").read_text(encoding="utf-8"))["samples"]
        existing = json.loads((out_root / "existing_s01_verification.json").read_text(encoding="utf-8"))
        rebuilt = json.loads((out_root / "comparisons.json").read_text(encoding="utf-8")) if (out_root / "comparisons.json").is_file() else {}
        table = []
        for r in inv:
            code = r["code"]
            if code in rebuilt:
                c = rebuilt[code]
                status = "v2_pass" if c["all_checks_pass"] else "v2_fail"
                source = "panel-s02_rebuild"
            elif code in existing:
                c = existing[code]
                status = "v2_pass_flagged_zero" if (c["all_checks_pass"] and c["measured_zero_retained"]) else (
                    "v2_pass" if c["all_checks_pass"] else "v2_fail"
                )
                source = "panel-s01_verified"
            else:
                c = {}
                if not r["tx_present"] and not r["he_present"]:
                    status = "unresolved_missing_both"
                elif not r["tx_present"]:
                    status = "unresolved_missing_tx"
                elif not r["he_present"]:
                    status = "unresolved_missing_he"
                else:
                    status = "pending_local"
                source = "none"
            table.append(dict(
                code=code,
                status=status,
                source=source,
                tx_present=r["tx_present"],
                he_present=r["he_present"],
                all_checks_pass=c.get("all_checks_pass"),
                n_rows=c.get("n_rows"),
                total_counts=c.get("total_counts_v2"),
                n_zero_tiles=c.get("n_zero_tiles_v2"),
                n_raw=c.get("n_raw"),
                n_kept=c.get("n_kept"),
                n_raw_non_ctrl=c.get("n_raw_non_control_unique"),
                n_kept_non_ctrl=c.get("n_kept_non_control_unique"),
                missing_raw=c.get("missing_raw_targets"),
                unexpected_raw=c.get("unexpected_raw_targets"),
                measured_zero=c.get("measured_zero_retained"),
                Y_mode=c.get("Y_mode"),
                reg_dx_um=c.get("reg_dx_um"),
                reg_dy_um=c.get("reg_dy_um"),
                reg_r_peak=c.get("reg_r_peak"),
                reg_exact=c.get("reg_exact"),
                wall_s=c.get("wall_s"),
            ))
        out = dict(
            n_total=len(table),
            n_pass=sum(t["status"] in ("v2_pass", "v2_pass_flagged_zero") for t in table),
            n_fail=sum(t["status"] == "v2_fail" for t in table),
            n_unresolved=sum(t["status"].startswith("unresolved") for t in table),
            n_pending=sum(t["status"] == "pending_local" for t in table),
            samples=table,
        )
        (out_root / "all24_summary.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
        print(json.dumps({k: v for k, v in out.items() if k != "samples"}, sort_keys=True))


if __name__ == "__main__":
    main()
