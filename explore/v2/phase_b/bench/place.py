"""Placement from image tiles: V-optimal, 20 random, density, optional external windows; and the image-only replay of SPEC section 6.

plan() takes only the section ID and tile arrays. Cells enter in rows(), after all windows are fixed."""
import zlib

import numpy as np

from explore.v2.a2_physical_roi import selector as a2
from explore.v2.phase_b.windows import DRAWS, GAP_UM, SIDE_UM, WINDOWS, select_windows

CODE = dict(vopt=0, density=1 + DRAWS, s2omics=2 + DRAWS, **{f"random{d}": 1 + d for d in range(DRAWS)})      # numbers used in the subsample seeds


def inside(points, lo, side=SIDE_UM):
    return ((points >= lo) & (points < lo + side)).all(1)


def density(lo, tile_um, nuclei):
    """Greedy: the allowed candidate with the most nuclei, the lower index on ties. `allowed` keeps room for four, as for every rule."""
    pool = a2.Pool(np.asarray(lo, float), SIDE_UM, [], np.zeros(len(lo)))
    n = np.array([nuclei[inside(tile_um, c)].sum() for c in pool.lo], float)
    return a2.greedy(pool, WINDOWS, lambda chosen, options: n[options]), n


def plan(section_id, tile_um, tile_z, tissue, nuclei=None, external=None):
    """select_windows plus, per direction, designs = {name: lower corners (4 x 2)}. A direction without a valid pool keeps its blocker."""
    tile_um, tile_z = np.asarray(tile_um, float), np.asarray(tile_z)
    p = select_windows(section_id, tile_um, tile_z, tissue)
    for d in p["directions"]:
        if "blocker" in d:
            continue
        lo = np.array(d["candidate_lo_um"])
        d["designs"] = {"vopt": lo[d["vopt"]], **{f"random{k}": lo[r] for k, r in enumerate(d["random"])}}
        if nuclei is not None:
            d["density"], n = density(lo, tile_um, np.asarray(nuclei))
            d["candidate_nuclei"] = n.tolist()
            d["designs"]["density"] = lo[d["density"]]
        if external and d["half"] in external:
            w = np.asarray(external[d["half"]], float)
            box = np.array(d["acquisition_box_um"])
            gap = np.abs(w[:, None] - w[None]) + SIDE_UM * np.eye(len(w))[:, :, None]
            if w.shape != (WINDOWS, 2) or not np.isfinite(w).all() or (gap < SIDE_UM - 1e-6).all(-1).any():
                raise ValueError("external windows: four disjoint 300 um squares needed")
            a = p["axis"]                                       # they may leave the tile box, but never enter the guard band
            if (w[:, a] < box[0, a] - 1e-6).any() and d["half"] == 1 or (w[:, a] + SIDE_UM > box[1, a] + 1e-6).any() and d["half"] == 0:
                raise ValueError("external windows enter the guard band")
            d["designs"]["s2omics"] = w
    return p


def sides(p, half, cell_um):
    """(acquisition side, target side): all points beyond the guard band. The target equals windows.cell_rows."""
    x, cut = cell_um[:, p["axis"]], p["cut_um"]
    low, high = np.flatnonzero(x < cut - GAP_UM / 2), np.flatnonzero(x > cut + GAP_UM / 2)
    return (low, high) if half == 0 else (high, low)


def rows(lo, cell_um):
    return [np.flatnonzero(inside(cell_um, c)) for c in np.asarray(lo)]


def strips(index, cell_um, axis, k=4):
    """The side cut into strips of equal cell number along `axis`; row numbers ascend within a strip."""
    order = index[np.argsort(cell_um[index, axis], kind="stable")]
    return [np.sort(s) for s in np.array_split(order, k)]


def subsample(section_id, half, name, rep, windows, m):
    """m cells without replacement from the union of the windows, as windows. Uses cell numbers only."""
    size = np.array([len(w) for w in windows])
    if m > size.sum():
        raise ValueError("m exceeds the yield")
    take = np.random.default_rng([zlib.crc32(section_id.encode()), half, SIDE_UM, 77, CODE[name], rep]).choice(size.sum(), m, replace=False)
    keep = np.zeros(size.sum(), bool)
    keep[take] = True
    return [w[k] for w, k in zip(windows, np.split(keep, np.cumsum(size)[:-1]))]


def image_tiles(wide):
    """Tiles of the tissue components that meet the assay area. This link between image and assay is the only use of the assay."""
    met = np.unique(wide["component"][np.asarray(wide["in_assay"], bool)])
    return np.flatnonzero(np.isin(wide["component"], met)), met


def image_plan(section_id, wide, frozen, external=None):
    use, met = image_tiles(wide)
    p = plan(section_id, wide["um"][use], frozen[use], len(use), wide["nuclei"][use] if "nuclei" in wide else None, external)
    p["tile_rows"], p["components"] = use, met.tolist()
    return p


def overlap(a, b):
    """Shared area of two sets of disjoint windows over the area of one set."""
    a, b = np.asarray(a), np.asarray(b)
    side = (np.minimum(a[:, None], b[None]) + SIDE_UM - np.maximum(a[:, None], b[None])).clip(0)
    return float(side.prod(-1).sum() / (len(a) * SIDE_UM ** 2))


def replay(p, tile_um, q, wide):
    """Assay-rectangle plan p against image-only plan q."""
    box, use = np.array(p["box_um"]), q["tile_rows"]
    um, met = np.asarray(wide["um"], float), np.asarray(wide["in_assay"], bool)
    key = lambda x: {tuple(np.round(v, 3)) for v in x}
    out = dict(components=q["components"], tiles_assay=len(tile_um), tiles_image=len(use), axis=[p["axis"], q["axis"]], cut_um=[p["cut_um"], q["cut_um"]],
               cut_shift_um=q["cut_um"] - p["cut_um"] if p["axis"] == q["axis"] else None, component_link="assay-derived", directions=[])
    for d, e in zip(p["directions"], q["directions"]):
        a, b = key(tile_um[d["target_tile_rows"]]), key(um[use][e["target_tile_rows"]])
        r = dict(half=d["half"], target_mask_jaccard=len(a & b) / max(len(a | b), 1), candidates_found=[d["candidates_found"], e["candidates_found"]],
                 same_candidates=len(key(np.reshape(d["candidate_lo_um"], (-1, 2))) & key(np.reshape(e["candidate_lo_um"], (-1, 2)))),
                 blockers=[d.get("blocker"), e.get("blocker")], designs={})
        for name in e.get("designs", {}):
            lo = e["designs"][name]
            cover = ((np.minimum(lo + SIDE_UM, box[1]) - np.maximum(lo, box[0])).clip(0).prod(1) / SIDE_UM ** 2)
            t = [met[use][inside(um[use], c)] for c in lo]
            r["designs"][name] = dict(assay_area_share=cover.tolist(), assay_tile_share=[float(x.mean()) if len(x) else None for x in t],
                                      area_shared_with_assay_plan=overlap(d["designs"][name], lo) if name in d.get("designs", {}) else None)
        if r["designs"]:
            v = [x for g in r["designs"].values() for x in g["assay_area_share"]]
            r.update(windows_fully_covered=float(np.mean(np.array(v) > 1 - 1e-9)), vopt_fully_covered=float(np.mean(np.array(r["designs"]["vopt"]["assay_area_share"]) > 1 - 1e-9)))
        out["directions"].append(r)
    return out


def tile_truth(cell_he, counts, tile_he, side, least=5):
    """Summed counts of the cells inside each tile crop (H&E pixel frame, half-open). Returns tile rows with enough cells, their sums, cells per tile."""
    from scipy import sparse
    from scipy.spatial import cKDTree
    near = cKDTree(tile_he).query(cell_he, p=np.inf)[1]
    ok = np.flatnonzero(((cell_he >= tile_he[near] - side / 2) & (cell_he < tile_he[near] + side / 2)).all(1))
    n = np.bincount(near[ok], minlength=len(tile_he))
    keep = np.flatnonzero(n >= least)
    at = np.full(len(tile_he), -1)
    at[keep] = np.arange(len(keep))
    ok = ok[at[near[ok]] >= 0]
    J = sparse.csr_matrix((np.ones(len(ok), np.int32), (at[near[ok]], ok)), (len(keep), counts.shape[0]))
    S = (J @ counts).tocsr()
    S.sort_indices()
    return keep, S, n[keep]
