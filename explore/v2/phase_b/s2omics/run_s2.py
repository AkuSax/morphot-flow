"""The released S2-omics (functions of run_roi_selection_single.py, unchanged) on one rendered acquisition side.

python run_s2.py SRC_REPO DIR MODEL CKPT_DIR      DIR = .../ID_h0 from render.py; writes DIR/result_ds{1,10}.json

Primary: down_samp_step 1 (every 8 um superpixel). Secondary: down_samp_step 10 (the software default), on the features of
every tenth superpixel taken from the same extraction, not a second one. rotation_seg 1 (the software's option for squares without
rotation), num_roi 4, roi_size 0.3 x 0.3 mm, everything else as in run_roi_selection_single.py.
Only the ROI centres are taken from the software; a 300 um square is put on each centre of its drawn rectangle.
"""
import json
import os
import pickle
import resource
import shutil
import sys
import time
from pathlib import Path

import numpy as np

SIDE, ROI_MM, ROTATION_SEG, NUM_ROI = 300.0, 0.3, 1, 4
WEIGHTS, PRIOR, N_CLUSTERS, TARGET_CLUSTERS, BATCH, WORKERS = [0.33, 0.33, 0.33], 2, 20, 15, 128, 8


def load(p):
    with open(p, "rb") as f:
        return pickle.load(f)


def overlap(a, b):
    return float(np.prod(np.clip(np.minimum(a + SIDE, b + SIDE) - np.maximum(a, b), 0, None)))


def union(los):
    g = np.arange(2.5, SIDE, 5)
    points = {tuple(np.round((lo + [x, y]) / 5).astype(int)) for lo in los for x in g for y in g}
    return len(points) * 25.0


def select(S, work, save, model, ds, geom):
    start = time.time()
    S["segment"](work, save, foundation_model=model, down_samp_step=ds, clustering_method="kmeans", n_clusters=N_CLUSTERS)
    S["merge"](work, save, target_n_clusters=TARGET_CLUSTERS)
    seg = time.time() - start
    S["roi"](work, save, down_samp_step=ds, roi_size=[ROI_MM, ROI_MM], rotation_seg=ROTATION_SEG, num_roi=NUM_ROI,
             fusion_weights=WEIGHTS, emphasize_clusters=[], discard_clusters=[], prior_preference=PRIOR)
    best = load(f"{save}/roi_selection_detailed_output/rectangle_roi_size_{ROI_MM}_{ROI_MM}/prior_preference_{PRIOR}/best_roi.pickle")
    rois, rotations, scores = best[0][-1], best[1][-1], best[4][-1]
    shape = load(f"{save}/pickle_files/shapes.pickle")["tiles"]
    clusters = Path(save) / "pickle_files" / "adjusted_cluster_image.pickle"
    clusters = load(clusters if clusters.exists() else Path(save) / "pickle_files" / "cluster_image.pickle")
    window = int(125 * ROI_MM / ds)
    cell = 8.0 * ds
    lo_box, hi_box = np.array(geom["acquisition_box_um"])
    los, inside_area = [], []
    for roi in rois:
        row, col = roi[0]
        centre = lo_box + (np.array([col, row]) + window / 2) * cell          # the rectangle the software draws on the H&E
        lo = centre - SIDE / 2
        los.append(lo)
        inside_area.append(float(np.prod(np.clip(np.minimum(lo + SIDE, hi_box) - np.maximum(lo, lo_box), 0, None))) / SIDE ** 2)
    pairs = sum(overlap(los[a], los[b]) for a in range(len(los)) for b in range(a))
    outside = [round(1 - v, 4) for v in inside_area]
    notes = []
    if len(los) != NUM_ROI:
        notes.append(f"{len(los)} ROIs returned")
    if pairs > 0:
        notes.append(f"ROIs overlap (union {union(los) / 1e6:.4f} mm2)")
    if max(outside) > 0:
        notes.append(f"ROI leaves the acquisition box (max {max(outside):.1%} of one square)")
    return dict(
        lo_um=[lo.tolist() for lo in los], status="ok" if len(los) == NUM_ROI else "failed", reason="; ".join(notes),
        rotations=[float(r) for r in rotations], fraction_outside_box=outside, pairwise_overlap_um2=pairs, union_um2=union(los),
        scores=dict(zip(("roi", "scale", "coverage", "balance"), (float(v) for v in scores))),
        roi_cells=window, cell_um=cell, software_roi_um=window * cell,
        search_samples_per_call=100 * int(np.ceil(shape[0] * shape[1] / int(125 * ROI_MM) ** 2)), search_calls=4,
        superpixels_with_feature=int((clusters > -1).sum()), clusters=len(np.unique(clusters[clusters > -1])),
        segmentation_seconds=round(seg, 1), roi_seconds=round(time.time() - start - seg, 1))


def main(src, d, model, ckpt):
    sys.path.insert(0, src)
    import matplotlib
    matplotlib.use("Agg")
    import torch
    from s2omics.p1_histology_preprocess import histology_preprocess
    from s2omics.p2_superpixel_quality_control import superpixel_quality_control
    from s2omics.p3_feature_extraction import histology_feature_extraction
    from s2omics.single_section.p4_get_histology_segmentation import get_histology_segmentation
    from s2omics.single_section.p5_merge_over_clusters import merge_over_clusters
    from s2omics.single_section.p6_roi_selection_rectangle import roi_selection_for_single_section
    S = dict(segment=get_histology_segmentation, merge=merge_over_clusters, roi=roi_selection_for_single_section)
    d = Path(d)
    work, geom, seconds = str(d) + "/", json.loads((d / "geom.json").read_text()), {}
    save1, save10 = str(d / "ds1"), str(d / "ds10")

    def timed(name, f, *a, **k):
        t = time.time()
        f(*a, **k)
        seconds[name] = round(time.time() - t, 1)

    timed("preprocess", histology_preprocess, work, show_image=False)
    timed("quality_control", superpixel_quality_control, work, save1, show_image=False)
    timed("features", histology_feature_extraction, work, save1, foundation_model=model, ckpt_path=ckpt, device="cuda:0",
          batch_size=BATCH, down_samp_step=1, num_workers=WORKERS)

    # features of every tenth superpixel, for the software's default step
    files = Path(save1) / "pickle_files"
    ny, nx = (int(v) for v in load(files / "num_patches.pickle"))
    keep, start, part = [], 0, 0
    while (p := files / f"{model}_embeddings_downsamp_1_part_{part}.pickle").exists():
        for k, v in enumerate(load(p), start):
            if (k // nx) % 10 == 0 and (k % nx) % 10 == 0:
                keep.append(v)
        start += len(load(p))
        part += 1
    if start != ny * nx:
        raise SystemExit(f"{start} features for {ny} x {nx} superpixels")
    (Path(save10) / "pickle_files").mkdir(parents=True, exist_ok=True)
    for name in ("shapes.pickle", "qc_preserve_indicator.pickle"):
        shutil.copy(files / name, Path(save10) / "pickle_files" / name)
    with open(Path(save10) / "pickle_files" / f"{model}_embeddings_downsamp_10_part_0.pickle", "wb") as f:
        pickle.dump(keep, f)

    for ds, save in ((10, save10), (1, save1)):
        try:
            res = select(S, work, save, model, ds, geom)
        except Exception as e:
            import traceback
            traceback.print_exc()
            res = dict(lo_um=[], status="failed", reason=f"{type(e).__name__}: {e}")
        shared = sum(seconds.values())
        res["seconds"] = round(shared + res.get("segmentation_seconds", 0) + res.get("roi_seconds", 0), 1)
        res["shared_seconds"] = seconds
        res["memory"] = dict(peak_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 20, 2),
                             peak_gpu_gb=round(torch.cuda.max_memory_allocated() / 2 ** 30, 2), gpu=torch.cuda.get_device_name())
        res["parameters"] = dict(
            foundation_model=model, down_samp_step=ds, clustering="kmeans", n_clusters=N_CLUSTERS, target_n_clusters=TARGET_CLUSTERS,
            roi_shape="rectangle", roi_size_mm=[ROI_MM, ROI_MM], rotation_seg=ROTATION_SEG, num_roi=NUM_ROI, fusion_weights=WEIGHTS,
            emphasize_clusters=[], discard_clusters=[], prior_preference=PRIOR, density_thresh=100, min_size=10, patch_size=16,
            batch_size=BATCH, num_workers=WORKERS, seeds="setup_seed(42) of the software", overlap_constraint="none in the software",
            box_constraint="none in the software (centres on tissue superpixels of the cropped image)", square_um=SIDE)
        res["geometry"] = geom
        (d / f"result_ds{ds}.json").write_text(json.dumps(res, indent=1))
        print(d.name, "ds", ds, res["status"], res["reason"], res["seconds"], flush=True)
    for p in files.glob("*_embeddings_downsamp_1_part_*.pickle"):
        os.unlink(p)


if __name__ == "__main__":
    main(*sys.argv[1:5])
