"""End-to-end FIXTURE check of the extractor (synthetic data, not evidence about any encoder).

Creates a synthetic 40-patch fixture under local/vision/fixture/, runs partial then resumed
extraction, a cached rerun, a weight-change invalidation, a barcode refusal and a missing-weights
refusal, then writes results/vision/fixture_run.json.
    python -m streams.vision.fixture_check
"""
import json
import shutil
from pathlib import Path

import numpy as np

from streams.vision import extract as ex
from streams.vision.tests.test_extract import make_patch, spec_for, CountingBackend

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "local" / "vision" / "fixture"
OUT = WORK / "out"
EVID = ROOT / "results" / "vision" / "fixture_run.json"


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    WORK.mkdir(parents=True, exist_ok=True)
    patch = WORK / "FIXTURE_patches.h5"
    ids = [f"FX-{i:03d}" for i in range(40)]
    make_patch(patch, ids, n_img=40, size=32, seed=11)
    spec = spec_for(name="FIXTURE_check", weight="FIXTURE-WEIGHTS-A", dim=16)
    steps = {}
    be = CountingBackend(dim=16)
    steps["partial_max_2_chunks"] = ex.extract_slide(patch, "FX", spec, be, out_root=OUT,
                                                     batch_size=4, chunk_size=8, max_chunks=2)
    be = CountingBackend(dim=16)
    steps["resume_to_complete"] = dict(ex.extract_slide(patch, "FX", spec, be, out_root=OUT,
                                                        batch_size=4, chunk_size=8), rows_encoded=be.rows)
    be = CountingBackend(dim=16)
    steps["cached_rerun"] = dict(ex.extract_slide(patch, "FX", spec, be, out_root=OUT,
                                                  batch_size=4, chunk_size=8), rows_encoded=be.rows)
    be = CountingBackend(dim=16)
    steps["weight_change_invalidates"] = dict(ex.extract_slide(
        patch, "FX", spec_for(name="FIXTURE_check", weight="FIXTURE-WEIGHTS-B", dim=16), be,
        out_root=OUT, batch_size=4, chunk_size=8), rows_encoded=be.rows)
    steps["stale_folders_kept"] = sorted(p.name for p in (OUT / "FIXTURE_check").iterdir()
                                         if ".stale-" in p.name)
    got_ids, emb, meta = ex.load_embeddings(OUT / "FIXTURE_check" / "FX")
    steps["barcode_join_exact"] = got_ids == ids
    steps["output_shape"] = list(emb.shape)
    steps["output_dtype"] = str(emb.dtype)
    steps["finite"] = bool(np.isfinite(emb).all())
    steps["evidence_flag"] = meta["evidence"]
    steps["row_digest_sha256"] = meta["row_digest_sha256"]
    steps["patch_file_bytes"] = meta["patch_file_bytes"]
    steps["weight_sha256_prefix"] = meta["weight_sha256"][:16]
    shifted = ids[:-1] + ["FX-999"]
    try:
        ex.extract_slide(patch, "FX", spec, CountingBackend(dim=16), out_root=OUT, frozen_ids=shifted)
        steps["missing_key_refused"] = False
    except ex.MissingKeysError as e:
        steps["missing_key_refused"] = e.missing
    try:
        ex.weights_digest(WORK / "no_weights_here")
        steps["missing_weights_refused"] = False
    except FileNotFoundError as e:
        steps["missing_weights_refused"] = str(e).split(":")[0]
    rec = {"label": "FIXTURE synthetic check; not evidence about any pathology encoder",
           "code_version": ex.CODE_VERSION, "steps": steps}
    EVID.write_text(json.dumps(rec, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(steps, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
