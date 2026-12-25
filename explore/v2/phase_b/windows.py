"""Plan historical Phase B windows from H&E tiles and check local cache coverage."""

import argparse
import hashlib
import io
import json
import re
import tarfile
import zlib
from pathlib import Path
from time import perf_counter
from zipfile import BadZipFile

import numpy as np

from explore.v2.a2_physical_roi import selector as a2


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_SECTIONS = ("NE08", "NG01")
SIDE_UM, GAP_UM, WINDOWS, DRAWS = 300, 200, 4, 20
MIN_TISSUE, MIN_CANDIDATES, MAX_CANDIDATES, KAPPA = 0.5, 8, 100, 2.5
FEATURE_DIM = 512
CACHE_ERRORS = (OSError, ValueError, KeyError, TypeError, EOFError, BadZipFile, tarfile.TarError)


def _points(points):
    if points.ndim != 2 or points.shape[1] != 2 or not np.isfinite(points).all():
        raise ValueError("Expected finite x and y coordinates in µm")


def select_windows(section_id, tile_um, tile_z, tissue_tiles):
    """Return a JSON-compatible placement plan. This function takes only tile inputs."""
    _points(tile_um)
    if len(tile_um) != tissue_tiles or tissue_tiles <= 0:
        raise ValueError(f"Full tissue tile coverage required ({len(tile_um)} of {tissue_tiles})")
    if len(np.unique(tile_um, axis=0)) != tissue_tiles:
        raise ValueError("Duplicate tissue tile centres")
    if (tile_z.ndim != 2 or tile_z.shape[0] != tissue_tiles or not tile_z.shape[1]
            or not np.isfinite(tile_z).all()):
        raise ValueError("Expected one finite feature row per tissue tile")

    axis, cut_um, low, high = a2.cut(tile_um, gap=GAP_UM)
    box = np.array([tile_um.min(0) - a2.TILE / 2, tile_um.max(0) + a2.TILE / 2])
    section_seed = zlib.crc32(section_id.encode("utf-8"))
    directions = []
    for half, target in enumerate((high, low)):
        acquisition_box = box.copy()
        acquisition_box[1 - half, axis] = cut_um + (half - 0.5) * GAP_UM
        candidate_seed = [section_seed, half, SIDE_UM]
        pool = a2.windows(tile_um, acquisition_box, SIDE_UM, geometry="lattice",
                          min_tissue=MIN_TISSUE, most=MAX_CANDIDATES,
                          rng=np.random.default_rng(candidate_seed))
        mask = hashlib.sha256(target.astype("<i8").tobytes())
        mask.update(tile_um[target].astype("<f8").tobytes())
        direction = dict(half=half, acquisition_box_um=acquisition_box.tolist(),
                         target_tile_rows=target.tolist(), target_mask_sha256=mask.hexdigest(),
                         candidate_seed=candidate_seed, candidates_found=int(pool.found),
                         candidate_lo_um=pool.lo.tolist(), candidate_tissue=pool.tissue.tolist())
        directions.append(direction)
        if len(pool) < MIN_CANDIDATES or a2.packing(pool, np.ones(len(pool), bool)) < WINDOWS:
            direction["blocker"] = "Candidate pool cannot support the fixed four-window design"
            continue
        if len(target) < 2 or not np.any(np.ptp(tile_z[target], axis=0)):
            direction["blocker"] = "Target tiles have no feature variation"
            continue
        try:
            scale = a2.auto_scale(tile_z, target)
        except ZeroDivisionError:
            scale = 0
        if not np.isfinite(scale) or scale <= 0:
            direction["blocker"] = "Invalid V-optimal prior scale"
            continue
        rule = a2.VOptimal(tile_z, target, pool, a=scale, kappa=KAPPA)
        seeds = [candidate_seed + [draw] for draw in range(DRAWS)]
        random = []
        for seed in seeds:
            rng = np.random.default_rng(seed)
            random.append(a2.greedy(pool, WINDOWS, lambda chosen, options: rng.random(len(options))))
        direction.update(scale=scale, vopt=a2.greedy(pool, WINDOWS, rule),
                         random=random, random_seeds=seeds)
    return dict(axis=axis, cut_um=cut_um, box_um=box.tolist(), directions=directions)


def cell_rows(plan, half, cell_um):
    """Map cached cell coordinates to the fixed target and to each placement window."""
    _points(cell_um)
    direction = plan["directions"][half]
    lo_um = np.asarray(direction["candidate_lo_um"])
    axis, cut = plan["axis"], plan["cut_um"]
    if half == 0:
        target = np.flatnonzero(cell_um[:, axis] > cut + GAP_UM / 2)
    else:
        target = np.flatnonzero(cell_um[:, axis] < cut - GAP_UM / 2)

    def rows(placement):
        return [np.flatnonzero(((cell_um >= lo) & (cell_um < lo + SIDE_UM)).all(axis=1))
                for lo in lo_um[placement]]

    return dict(target=target, vopt=rows(direction["vopt"]),
                random=[rows(draw) for draw in direction["random"]])


def _read_member(archive, name):
    with archive.extractfile(name) as member:
        return io.BytesIO(member.read())


def _tile_plan(archive, section_id, result):
    with np.load(_read_member(archive, f"data/tiles/{section_id}.npz")) as tiles:
        tile_um, tissue = tiles["um"], tiles["tissue"].item()
    coverage = result["tile_coverage"] = dict(stored=len(tile_um), tissue=tissue)
    if len(tile_um) != tissue:
        raise ValueError(f"Full tissue tile coverage required ({len(tile_um)} of {tissue})")
    tile_z = np.load(_read_member(archive, f"data/tilef/{section_id}.npy"))
    coverage["feature_rows"] = len(tile_z)
    if tile_z.shape != (len(tile_um), FEATURE_DIM):
        raise ValueError(f"Expected {FEATURE_DIM} features per tissue tile")
    start = perf_counter()
    result["plan"] = select_windows(section_id, tile_um, tile_z, tissue)
    result["placement_seconds"] = round(perf_counter() - start, 3)


def _cell_cache(new, archive, section_id, result):
    blockers = result["blockers"]
    base = new / "x" / section_id
    with base.with_suffix(".json").open(encoding="utf-8") as file:
        info = json.load(file)
    if (info["id"] != section_id or info["study"] != result["study"]
            or info["organ"] != result["organ"]):
        raise ValueError("Cell metadata does not match the historical manifest")
    if not 0 < info["px"] <= 0.55:
        raise ValueError("Section is outside the 0.55 µm/pixel limit")
    with np.load(base.with_suffix(".cells.npz")) as cells:
        cell_um = cells["um"]
    _points(cell_um)
    stored, eligible = len(cell_um), info["inside"]
    assets = result["cell_cache"] = dict(stored=stored, eligible=eligible)
    if not 0 < stored <= eligible or stored != info["sampled"]:
        raise ValueError("Cell row count does not match the sampling metadata")
    if stored != eligible:
        blockers.append(f"Full eligible cell coverage required ({stored} of {eligible})")

    # Read only shape metadata from the sparse count archive.
    try:
        with np.load(base.with_suffix(".counts.npz")) as counts:
            assets["count_shape"] = counts["shape"].tolist()
        if assets["count_shape"] != [stored, info["genes"]]:
            blockers.append("Count shape does not match the cell and gene metadata")
    except CACHE_ERRORS as exc:
        blockers.append(f"Count shape unavailable: {exc}")

    features = {"frozen": new / "features" / "uni2h_56" / f"{section_id}.npy",
                "lora": f"data/gpu/lora/{section_id}.npy"}
    for backbone, path in features.items():
        try:
            if backbone == "frozen":
                shape = np.load(path, mmap_mode="r").shape
            elif archive is not None:
                shape = np.load(_read_member(archive, path)).shape
            else:
                raise ValueError("Historical archive unavailable")
            assets[f"{backbone}_shape"] = list(shape)
            if shape != (stored, FEATURE_DIM):
                blockers.append(f"{backbone} feature shape does not match the historical cell cache")
        except CACHE_ERRORS as exc:
            blockers.append(f"{backbone} feature shape unavailable: {exc}")

    for direction in result.get("plan", {}).get("directions", []):
        if "blocker" in direction:
            continue
        rows = cell_rows(result["plan"], direction["half"], cell_um)
        yields = dict(target=len(rows["target"]), vopt=[len(w) for w in rows["vopt"]],
                      random=[[len(w) for w in draw] for draw in rows["random"]])
        assets.setdefault("yields", []).append(dict(half=direction["half"], **yields))
        if yields["target"] < 2 or not all(yields["vopt"]) or any(not all(draw) for draw in yields["random"]):
            blockers.append(f"Half {direction['half']} has an empty window or fewer than two target cells")


def _historical_pair(root, section_ids):
    path = root / "explore/v2/a1_data_audit/manifest.json"
    with path.open(encoding="utf-8") as file:
        retained = json.load(file)["retained_sections"]
    # Require the retained external historical entries before opening any section asset.
    historical = {row["id"]: row for row in retained if row["sets"] == "external (gate keep)"
                  and row["tiles_in_last_runs"] and 0 < row["px_um_per_px"] <= 0.55
                  and not any(s in row["study"].lower() for s in ("250346", "distal lung", "319940", "s-biad2339"))}
    if len(section_ids) != 2 or any(i not in historical or not re.fullmatch(r"N[B-I][0-9]{2}", i)
                                   for i in section_ids):
        raise ValueError("Select two retained historical external section IDs")
    pair = [historical[i] for i in section_ids]
    if any(pair[0][key] == pair[1][key] for key in ("study", "organ")):
        raise ValueError("Select sections from different studies and organs")
    return pair


def preflight(section_ids=DEFAULT_SECTIONS, *, root=ROOT):
    """Inspect exactly two historical sections. Return plans and coverage blockers."""
    pair = _historical_pair(root, section_ids)
    start = perf_counter()
    local = root / "local/explore"
    path = local / "runs23dec/last_runs.tar"
    archive, archive_error = None, None
    try:
        archive = tarfile.open(path, mode="r:")
    except CACHE_ERRORS as exc:
        archive_error = f"Historical tile archive unavailable: {exc}"

    sections = []
    try:
        for entry in pair:
            section_id = entry["id"]
            result = dict(id=section_id, study=entry["study"], organ=entry["organ"], blockers=[])
            blockers = result["blockers"]
            if archive is None:
                blockers.append(archive_error)
            else:
                try:
                    _tile_plan(archive, section_id, result)
                except CACHE_ERRORS as exc:
                    blockers.append(f"Tile placement unavailable: {exc}")
            for direction in result.get("plan", {}).get("directions", []):
                if "blocker" in direction:
                    blockers.append(f"Half {direction['half']}: {direction['blocker']}")
            result["placement_ready"] = not blockers
            try:
                _cell_cache(local / "new", archive, section_id, result)
            except CACHE_ERRORS as exc:
                blockers.append(f"Cell cache unavailable: {exc}")
            result["complete"] = not blockers
            sections.append(result)
    finally:
        if archive is not None:
            archive.close()
    return dict(schema_version=1, side_um=SIDE_UM, gap_um=GAP_UM, windows=WINDOWS,
                area_mm2=WINDOWS * SIDE_UM ** 2 / 1e6, draws=DRAWS, gamma="identity", kappa=KAPPA,
                complete=all(section["complete"] for section in sections), sections=sections,
                preflight_seconds=round(perf_counter() - start, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["preflight"])
    parser.add_argument("--sections", nargs=2, metavar=("SECTION_1", "SECTION_2"), default=DEFAULT_SECTIONS)
    args = parser.parse_args()
    try:
        result = preflight(args.sections)
    except CACHE_ERRORS as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["complete"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
