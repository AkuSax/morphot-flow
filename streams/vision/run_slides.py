"""Driver: extract all frozen slides for one named encoder, one at a time, lock-gated and resumable.

Refuses to run unless --lock exists and every SHA256 under its "code" key matches the file on
disk (streams/vision/* only). Finished slides are re-verified (hashes, encoder label, weight
digest) and skipped; a failed verification stops the run rather than recomputing silently.
Progress is one plain line per slide in local/vision/<encoder>/progress.txt.

Examples (Windows, repository root):
  .\\run.ps1 python -m streams.vision.run_slides --encoder phikon --lock config\\lock-phikon-dev-v1.json --weights-dir local\\vision\\weights\\phikon --batch-size 8
  .\\run.ps1 python -m streams.vision.run_slides --encoder untrained_vitb16 --lock config\\lock-phikon-dev-v1.json --batch-size 8
"""
import argparse
import datetime as dt
import json
import time
from pathlib import Path

from streams.vision import extract as ex
from streams.vision import phikon as ph
from streams.vision import untrained as un

ROOT = ex.ROOT
ENCODERS = ("phikon", "untrained_vitb16")


class LockError(ex.VisionError):
    pass


def check_lock(lock_path):
    p = Path(lock_path)
    if not p.is_file():
        raise LockError(f"lock file missing: {p}")
    lock = json.loads(p.read_text(encoding="utf-8"))
    code = lock.get("code")
    if not isinstance(code, dict) or not code:
        raise LockError("lock has no 'code' SHA256 entries")
    for rel, sha in sorted(code.items()):
        if not rel.replace("\\", "/").startswith("streams/vision/"):
            raise LockError(f"unexpected code path in lock: {rel}")
        f = ROOT / rel
        if not f.is_file():
            raise LockError(f"locked file missing: {rel}")
        if ex.file_sha256(f) != sha:
            raise LockError(f"SHA256 mismatch for {rel}")
    return lock


def expected_weight_sha(encoder, out_root):
    if encoder == "phikon":
        return ph.PINNED["weights_sha256"]
    rec = Path(out_root) / encoder / "init_digest.json"
    return json.loads(rec.read_text(encoding="utf-8"))["weight_sha256"] if rec.is_file() else None


def _log(prog, slide, status, rows, sec):
    prog.parent.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    with open(prog, "a", encoding="utf-8") as f:
        f.write(f"{stamp} {slide} {status} rows={rows} seconds={sec:.1f}\n")


def run_encoder(encoder, lock_path, slides, patch_for, out_root=ex.OUT_ROOT, weights_dir=None,
                config_path=None, pins=None, frozen_for=None, batch_size=8, chunk_size=256):
    if encoder not in ENCODERS:
        raise LockError(f"unknown encoder {encoder!r}; choose one of {ENCODERS}")
    check_lock(lock_path)  # refuse before any work
    if encoder == "phikon" and weights_dir is None:
        raise LockError("--weights-dir required for phikon")
    out = Path(out_root)
    prog = out / encoder / "progress.txt"
    results = []
    for slide in slides:
        folder = out / encoder / slide
        t0 = time.perf_counter()
        if (folder / "metadata.json").is_file():
            try:
                meta = ex.verify_finished(folder, encoder, expected_weight_sha(encoder, out))
            except ex.VisionError as e:
                _log(prog, slide, f"verify-failed({e})", 0, time.perf_counter() - t0)
                raise
            _log(prog, slide, "skip-verified", meta["n_rows_stored"], time.perf_counter() - t0)
            results.append({"slide_id": slide, "status": "skip-verified"})
            continue
        frozen = frozen_for(slide) if frozen_for else None
        try:
            if encoder == "phikon":
                res = ph.run_phikon(patch_for(slide), slide, weights_dir, out_root=out,
                                    pins=pins or ph.PINNED, frozen_ids=frozen,
                                    batch_size=batch_size, chunk_size=chunk_size)
            else:
                res = un.run_untrained(patch_for(slide), slide, out_root=out,
                                       config_path=config_path or un.DEFAULT_CONFIG,
                                       pins=pins or ph.PINNED, frozen_ids=frozen,
                                       batch_size=batch_size, chunk_size=chunk_size)
        except Exception as e:
            _log(prog, slide, f"error({type(e).__name__}: {str(e)[:120]})", 0, time.perf_counter() - t0)
            raise
        _log(prog, slide, res["status"], res["n_rows"], time.perf_counter() - t0)
        results.append(res)
    return results


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--encoder", choices=ENCODERS, required=True)
    p.add_argument("--lock", required=True)
    p.add_argument("--weights-dir", help="phikon: local dir with pinned files")
    p.add_argument("--config-path", help="untrained: Phikon config.json (default local/vision/weights/phikon)")
    p.add_argument("--ids-dir", help="optional dir with <slide>.txt frozen barcode lists")
    p.add_argument("--batch-size", type=int, default=8)
    p.add_argument("--chunk-size", type=int, default=256)
    a = p.parse_args(argv)
    check_lock(a.lock)
    from tools.project import PLAN, path_for
    slides = PLAN["pilot"] + [PLAN["extra"]]
    base = path_for("MORPH_HEST") / "gatekeeper_option_a" / "patches"

    def frozen_for(slide):
        if not a.ids_dir:
            return None
        return [s.strip() for s in (Path(a.ids_dir) / f"{slide}.txt").read_text(encoding="utf-8").splitlines()
                if s.strip()]

    res = run_encoder(a.encoder, a.lock, slides, lambda s: base / f"{s}.h5", weights_dir=a.weights_dir,
                      config_path=a.config_path, frozen_for=frozen_for if a.ids_dir else None,
                      batch_size=a.batch_size, chunk_size=a.chunk_size)
    print(json.dumps({"encoder": a.encoder, "slides": len(res),
                      "statuses": [r["status"] for r in res]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
