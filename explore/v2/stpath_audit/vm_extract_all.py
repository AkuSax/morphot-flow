"""Full extraction sweep across P1 (39 external Xenium sections) and P2 (33 Visium / HD sections).

Overlaps multi-core CPU patch cropping & async GCS checkpoint uploads with A100 GPU forward passes
so the A100 stays saturated. Runs STPath strictly in zero-context mode with BOTH assigned organ_type
AND organ_type='Others' sensitivity (costs < 0.3s/section!).

Writes per-section checkpoints to /ssd/work/{p1,p2}/{sid}/ and uploads to:
  gs://agrosbio-morphot-data/experiments/stpath_multibackbone/{p1,p2}/{sid}/
"""
import concurrent.futures
import json
import os
import queue
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np
from scipy import sparse

from audit_config import P1_SECTION_ORGAN, P2_COHORT_TECH, P2_SECTION_ORGAN
from encoders import EncoderBundle
from patch_builders import build_p1_patches, build_p2_patches, maybe_cleanup_p1_image
from stpath_wrapper import STPathRunner

GCS_OUT = "gs://agrosbio-morphot-data/experiments/stpath_multibackbone"


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def upload_section(kind, sid, local_dir):
    files = [
        str(local_dir / f)
        for f in ("gigapath.npy", "dinov2.npy", "phikon.npy", "stpath.npz", "stpath_others.npz", "meta.json")
        if (local_dir / f).exists()
    ]
    subprocess.run(
        ["gcloud", "storage", "cp", "-q", *files, f"{GCS_OUT}/{kind}/{sid}/"],
        check=True,
    )
    subprocess.run(
        ["gcloud", "storage", "cp", "-q", str(local_dir / "DONE"), f"{GCS_OUT}/{kind}/{sid}/DONE"],
        check=True,
    )


def save_and_enqueue_upload(upload_q, kind, sid, feats, st_main, st_others, meta, genes_req):
    od = Path(f"/ssd/work/{kind}/{sid}")
    od.mkdir(parents=True, exist_ok=True)
    for enc_name, arr in feats.items():
        np.save(od / f"{enc_name}.npy", arr.astype(np.float16))
    for fname, st in (("stpath.npz", st_main), ("stpath_others.npz", st_others)):
        if st is None:
            continue
        np.savez_compressed(
            od / fname,
            preds=st["preds"].astype(np.float16),
            genes=np.array(st["mapped_genes"]),
            orig_indices=st["orig_indices"],
            tech_type=st["tech_type"], tech_id=st["tech_id"],
            organ_type=st["organ_type"], organ_id=st["organ_id"],
            coords_min=np.array(st["coords_min"]), coords_max=np.array(st["coords_max"]),
            n_requested=len(genes_req), n_collisions=st["n_ensembl_collisions"],
        )
    (od / "meta.json").write_text(json.dumps(meta, indent=1))
    (od / "DONE").touch()
    upload_q.put((kind, sid, od))


def build_p1_list():
    sids = sorted(p.stem for p in Path("/ssd/p1_cache/ridge").glob("*.npz"))
    assert len(sids) == 39, f"Expected 39 P1 sections, got {len(sids)}"
    # Group by WSI image path so shared slides (NC, NE, NH, NI) stay warm in /ssd/p1_raw
    def img_key(sid):
        a = json.loads((Path("/ssd/p1_stored/align") / f"{sid}.align.json").read_text())
        return a["image"]
    return sorted(sids, key=lambda s: (img_key(s), s))


def build_p2_list():
    sdirs = sorted(p.name for p in Path("/ssd/p2_cache/sections").iterdir() if p.is_dir())
    assert len(sdirs) == 33, f"Expected 33 P2 sections, got {len(sdirs)}"
    # Put cohort H last, L/B-V/B-HD grouped together
    order = {"L": 0, "B-V": 1, "B-HD": 2, "H": 3}
    items = []
    for sid in sdirs:
        m = json.loads((Path("/ssd/p2_cache/sections") / sid / "meta.json").read_text())
        items.append(m)
    return sorted(items, key=lambda m: (order[m["cohort"]], m["sid"]))


def main():
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    t_start = time.time()

    # Load models
    enc = EncoderBundle("/ssd/model_cache", device="cuda").load_all()
    stp = STPathRunner("/ssd/STPath", "/ssd/model_cache/stpath/stfm.pth", device="cuda", query_chunk=256)

    # Check which sections are already DONE (including smoke test outputs)
    p1_sids = build_p1_list()
    p2_items = build_p2_list()
    p2_sids = [m["sid"] for m in p2_items]

    # Background uploader thread pool (overlaps GCS uploads with GPU compute)
    upload_q = queue.Queue()
    upload_errors = []

    def uploader():
        while True:
            item = upload_q.get()
            if item is None:
                break
            kind, sid, od = item
            try:
                upload_section(kind, sid, od)
                log("UPLOADED", kind, sid)
            except Exception as ex:
                upload_errors.append((kind, sid, repr(ex)))
                log("UPLOAD_ERR", kind, sid, repr(ex))

    up_threads = [threading.Thread(target=uploader, daemon=True) for _ in range(3)]
    for t in up_threads:
        t.start()

    # Upload smoke sections if already DONE without stpath_others.npz
    for kind, sid in (("p1", "NB01"), ("p2", "GSM8427428"), ("p2", "GSM10279704")):
        od = Path(f"/ssd/work/{kind}/{sid}")
        if (od / "DONE").exists() and not (od / "stpath_others.npz").exists():
            # Compute stpath_others quickly from saved gigapath.npy
            gp = np.load(od / "gigapath.npy").astype(np.float32)
            if kind == "p1":
                coords = np.load(f"/ssd/p1_cache/spots/{sid}.npz")["he"]
                genes = [str(g) for g in np.load(f"/ssd/p1_cache/ridge/{sid}.npz")["genes"]]
                tech = "Xenium"
            else:
                m = json.loads((Path("/ssd/p2_cache/sections") / sid / "meta.json").read_text())
                u = np.load(Path("/ssd/p2_cache/sections") / sid / "units.npz")
                coords = np.column_stack([u["px"], u["py"]])
                genes = m["genes"]
                tech = P2_COHORT_TECH[m["cohort"]]
            st_o = stp.predict_zero_context(coords, gp, tech_type=tech, organ_type="Others", gene_symbols=genes)
            np.savez_compressed(
                od / "stpath_others.npz",
                preds=st_o["preds"].astype(np.float16),
                genes=np.array(st_o["mapped_genes"]),
                orig_indices=st_o["orig_indices"],
                tech_type=st_o["tech_type"], tech_id=st_o["tech_id"],
                organ_type=st_o["organ_type"], organ_id=st_o["organ_id"],
                coords_min=np.array(st_o["coords_min"]), coords_max=np.array(st_o["coords_max"]),
                n_requested=len(genes), n_collisions=st_o["n_ensembl_collisions"],
            )
            upload_q.put((kind, sid, od))

    # Build unified work list so CPU prefetcher stays 1 section ahead of GPU!
    tasks = []
    for idx, sid in enumerate(p1_sids):
        if (Path(f"/ssd/work/p1/{sid}/DONE")).exists():
            continue
        tasks.append(("p1", sid, idx, None))
    for idx, m in enumerate(p2_items):
        if (Path(f"/ssd/work/p2/{m['sid']}/DONE")).exists():
            continue
        tasks.append(("p2", m["sid"], idx, m))
    # Put kidney NH* sections VERY LAST so the A100 never blocks waiting for Zenodo download!
    tasks.sort(key=lambda t: (1 if t[1].startswith("NH") else 0))
    log(f"REMAINING_TASKS={len(tasks)} (P1 total={len(p1_sids)}, P2 total={len(p2_items)}, NH_last=True)")

    # Single-item lookahead CPU patch prefetcher (bounded RAM: max 1 section ahead)
    patch_q = queue.Queue(maxsize=1)
    prefetch_err = []

    def prefetcher():
        try:
            for idx_t, (kind, sid, _, m) in enumerate(tasks):
                if kind == "p1":
                    if sid.startswith("NH"):
                        while not Path("/ssd/KIDNEY_READY").exists():
                            time.sleep(5)
                    p, pinfo = build_p1_patches(sid)
                    rem = [t[1] for t in tasks[idx_t + 1:] if t[0] == "p1"]
                    # Keep kidney image until all NH* are finished
                    maybe_cleanup_p1_image(sid, pinfo["img_path"], rem)
                else:
                    p, pinfo = build_p2_patches(m)
                patch_q.put((kind, sid, m, p, pinfo))
        except Exception as ex:
            prefetch_err.append(ex)
            import traceback
            traceback.print_exc()
        finally:
            patch_q.put(None)

    pf = threading.Thread(target=prefetcher, daemon=True)
    pf.start()

    done_count = 0
    while True:
        item = patch_q.get()
        if item is None:
            break
        kind, sid, m, patches, pinfo = item
        t0 = time.perf_counter()
        feats, estats = enc.extract_all(patches)
        del patches  # free RAM immediately

        if kind == "p1":
            spot = np.load(f"/ssd/p1_cache/spots/{sid}.npz")
            coords = spot["he"]
            genes = [str(g) for g in np.load(f"/ssd/p1_cache/ridge/{sid}.npz")["genes"]]
            tech = "Xenium"
            organ = P1_SECTION_ORGAN[sid]
        else:
            u = np.load(Path("/ssd/p2_cache/sections") / sid / "units.npz")
            coords = np.column_stack([u["px"], u["py"]])
            genes = m["genes"]
            tech = P2_COHORT_TECH[m["cohort"]]
            organ = P2_SECTION_ORGAN[sid]

        t_stp = time.perf_counter()
        st_main = stp.predict_zero_context(coords, feats["gigapath"], tech_type=tech, organ_type=organ, gene_symbols=genes)
        st_oth = stp.predict_zero_context(coords, feats["gigapath"], tech_type=tech, organ_type="Others", gene_symbols=genes)
        dt_stp = round(time.perf_counter() - t_stp, 2)

        if kind == "p2":
            expected_g = 1357 if m["cohort"] == "L" else 1364
            assert len(st_main["mapped_genes"]) == expected_g, f"{sid}: expected {expected_g}, got {len(st_main['mapped_genes'])}"
            assert st_main["n_ensembl_collisions"] == 0, f"{sid}: Ensembl collision!"

        meta = {
            "kind": kind, "sid": sid, "patch_info": pinfo,
            "encoder_stats": estats, "stpath_seconds": dt_stp,
            "total_gpu_s": round(time.perf_counter() - t0, 2),
            "gene_count_requested": len(genes),
            "gene_count_mapped": len(st_main["mapped_genes"]),
            "missing_genes": st_main["missing_genes"],
            "n_ensembl_collisions": st_main["n_ensembl_collisions"],
            "tech_type": tech, "tech_id": st_main["tech_id"],
            "organ_type": organ, "organ_id": st_main["organ_id"],
            "coords_min": st_main["coords_min"], "coords_max": st_main["coords_max"],
            "pred_stats": {k: st_main[k] for k in ("pred_min", "pred_max", "pred_mean", "pred_std")},
        }
        save_and_enqueue_upload(upload_q, kind, sid, feats, st_main, st_oth, meta, genes)
        done_count += 1
        log(f"DONE [{done_count}/{len(tasks)}] {kind}/{sid} n={len(coords)} g={len(st_main['mapped_genes'])}/{len(genes)} "
            f"gp={estats['gigapath']['patches_per_sec']}p/s d2={estats['dinov2']['patches_per_sec']}p/s "
            f"ph={estats['phikon']['patches_per_sec']}p/s stp={dt_stp}s")

    pf.join()
    if prefetch_err:
        raise prefetch_err[0]
    for _ in up_threads:
        upload_q.put(None)
    for t in up_threads:
        t.join()
    if upload_errors:
        raise RuntimeError(f"Upload errors: {upload_errors}")

    elapsed = round(time.time() - t_start, 1)
    log(f"EXTRACT_ALL_COMPLETE elapsed={elapsed}s")
    Path("/ssd/work/EXTRACT_ALL_DONE").write_text(json.dumps({"elapsed_s": elapsed, "tasks_run": done_count}))


if __name__ == "__main__":
    main()
